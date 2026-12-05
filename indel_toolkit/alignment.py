"""Seeded full-query semiglobal alignment using Biopython, with explicit limits.

Scores combine Phred substitution log probabilities with affine gap penalties.
These are ranking scores, not calibrated posterior probabilities.
"""
from collections import defaultdict
from dataclasses import dataclass, field
import math
import numpy as np
from Bio.Align import PairwiseAligner
from .alleles import Edit, bounds, canonical_allele, normalize
from .reads import revcomp


@dataclass
class Placement:
    status: str
    reason: str = ""
    strand: str = "+"
    start: int = 0
    end: int = 0
    score: float | None = None
    ungapped_score: float | None = None
    edits: tuple = ()
    components: tuple = ()
    ref_spans: tuple = ()
    call_spans: tuple = ()
    coordinates: list = field(default_factory=list)
    aligned_query: str = ""
    aligned_phred: tuple = ()
    observations: dict = field(default_factory=dict, repr=False)

    def evidence(self):
        return {k: v for k, v in vars(self).items() if k != "observations"} | {
            "edits": [e.as_list() for e in self.edits], "components": [e.as_list() for e in self.components]}


def intervals(positions):
    result = []
    for p in sorted(set(positions)):
        if result and result[-1][1] == p:
            result[-1][1] += 1
        else:
            result.append([p, p+1])
    return tuple(tuple(x) for x in result)


class Mapper:
    def __init__(self, reference, settings, masks=(), targets=()):
        self.ref, self.cfg = reference, settings
        self.masks, self.targets = masks, targets
        k = settings.anchor
        self.index = defaultdict(list)
        for p in range(len(reference)-k+1):
            seed = reference[p:p+k]
            if "N" not in seed:
                self.index[seed].append(p)
        self.rcodes = np.array(["ACGTN".index(x) for x in reference], dtype=np.int32)
        self.matrix = np.zeros((310, 310))
        for base in range(5):
            for q in range(61):
                error = min(.75, 10**(-q/10))
                for querybase in range(5):
                    probability = .25 if base == 4 or querybase == 4 else 1-error if base == querybase else error/3
                    self.matrix[base, 5+5*q+querybase] = 2 + math.log(probability)
        self.aligner = PairwiseAligner(mode="global")
        self.aligner.substitution_matrix = self.matrix
        self.aligner.open_gap_score = -settings.gap_open
        self.aligner.extend_gap_score = -settings.gap_extend
        # Free reference overhangs; consume the complete query under every model.
        # Biopython 1.88 renamed the query-gap properties.
        if hasattr(self.aligner, "open_left_deletion_score"):
            for side in ("left", "right"):
                setattr(self.aligner, f"open_{side}_deletion_score", 0)
                setattr(self.aligner, f"extend_{side}_deletion_score", 0)
        else:
            for side in ("left", "right"):
                setattr(self.aligner, f"query_{side}_open_gap_score", 0)
                setattr(self.aligner, f"query_{side}_extend_gap_score", 0)

    def masked(self, start, end):
        return any(start < b and end > a or start == end and a <= start <= b for a, b in self.masks)

    def on_target(self, start, end):
        return not self.targets or any(start < b and end > a for a, b in self.targets)

    def _spans(self, observations):
        return intervals(p for p, (base, q) in observations.items()
                         if q >= self.cfg.min_baseq and base == self.ref[p] and base != "N" and not self.masked(p, p+1))

    def _exact(self, read):
        matches = []
        for strand, seq, quals in (("+", read.seq, read.quals), ("-", revcomp(read.seq), read.quals[::-1])):
            p = self.ref.find(seq)
            while p >= 0:
                matches.append((strand, p, seq, quals))
                if len(matches) > 1:
                    return Placement("unresolved", "equivalent_placements")
                p = self.ref.find(seq, p+1)
        if not matches:
            return None
        strand, start, seq, quals = matches[0]
        k = self.cfg.anchor
        if not any(min(quals[i:i+k]) >= self.cfg.min_baseq and len(self.index.get(seq[i:i+k], ())) == 1
                   for i in range(len(seq)-k+1)):
            return Placement("unresolved", "no_unique_high_quality_seed", strand=strand, start=start, end=start+len(seq))
        obs = {start+i: (base, q) for i, (base, q) in enumerate(zip(seq, quals))}
        spans = self._spans(obs)
        status = "reference" if self.on_target(start, start+len(seq)) else "off_target"
        return Placement(status, strand=strand, start=start, end=start+len(seq), ref_spans=spans,
                         call_spans=spans, coordinates=[[start, start+len(seq)], [0, len(seq)]],
                         aligned_query=seq, aligned_phred=quals, observations=obs)

    def _windows(self, sequence):
        k, pad = self.cfg.anchor, self.cfg.max_indel + self.cfg.anchor
        seeds = set()
        for i in range(len(sequence)-k+1):
            for p in self.index.get(sequence[i:i+k], ()):
                offset = p-i
                seeds.add((max(0, offset-pad), min(len(self.ref), offset+len(sequence)+pad)))
                if len(seeds) > 10000:
                    return None
        windows = []
        for start, end in sorted(seeds):
            if windows and start <= windows[-1][1]:
                windows[-1][1] = max(windows[-1][1], end)
            else:
                windows.append([start, end])
        if len(windows) > self.cfg.max_windows:
            return None
        return windows

    def _ungapped(self, target, query):
        n = len(target)-len(query)+1
        if n <= 0:
            return -math.inf
        scores = np.zeros(n)
        for i, base in enumerate(query):
            scores += self.matrix[target[i:i+n], base]
        return float(scores.max())

    def _decode(self, alignment, offset, seq, quals, strand):
        coords = alignment.coordinates.copy()
        coords[0] += offset
        obs, raw = {}, []
        start, end, errors = None, None, 0
        pending = None

        def flush():
            nonlocal pending
            if pending:
                norm = normalize(self.ref, Edit(*pending))
                if norm:
                    raw.append(norm)
                pending = None

        def change(a, b, alt):
            nonlocal pending
            if pending and pending[1] == a:
                pending[1], pending[2] = b, pending[2] + alt
            else:
                flush()
                pending = [a, b, alt]

        for col in range(coords.shape[1]-1):
            a, b = map(int, coords[0, col:col+2])
            x, y = map(int, coords[1, col:col+2])
            if x == y and x in (0, len(seq)):
                continue  # Unobserved reference overhang, not a deletion.
            start = a if start is None else min(start, a)
            end = b if end is None else max(end, b)
            if a == b:
                change(a, b, seq[x:y])
                errors += y-x
            elif x == y:
                change(a, b, "")
                errors += b-a
            else:
                for p, qpos in zip(range(a, b), range(x, y)):
                    obs[p] = (seq[qpos], quals[qpos])
                    if seq[qpos] == self.ref[p] and seq[qpos] != "N":
                        flush()
                    else:
                        change(p, p+1, seq[qpos])
                        errors += 1
        flush()
        raw = tuple(sorted(raw))
        reference_spans = list(self._spans(obs))
        # A reference coordinate projection hides inserted bases. Break the
        # reference-support intervals at every insertion so they cannot vote WT.
        for edit in raw:
            if edit.start == edit.end:
                split = []
                for left, right in reference_spans:
                    if left < edit.start < right:
                        split.extend(((left, edit.start), (edit.start, right)))
                    else:
                        split.append((left, right))
                reference_spans = split
        placement = Placement("allele" if raw else "reference", strand=strand, start=start or 0,
                              end=end or 0, score=float(alignment.score), edits=raw,
                              components=raw,
                              coordinates=coords.tolist(), aligned_query=seq, aligned_phred=quals,
                              observations=obs, ref_spans=tuple(reference_spans))
        if start is None:
            placement.status, placement.reason = "unresolved", "no_alignment"
            return placement
        # This error limit counts substitutions separately from supported indels.
        mismatch = sum(base != self.ref[p] for p, (base, _) in obs.items())
        if not obs or mismatch / len(obs) > self.cfg.max_error_fraction:
            placement.status, placement.reason = "unresolved", "excess_substitutions"
        elif any(max(e.end-e.start, len(e.alt)) > self.cfg.max_indel for e in raw):
            placement.status, placement.reason = "unresolved", "event_exceeds_limit"
        elif any(a.end > b.start for a, b in zip(raw, raw[1:])):
            placement.status, placement.reason = "unresolved", "overlapping_normalization"
        elif raw:
            lo, hi = bounds(self.ref, raw)
            k = self.cfg.anchor
            if self.masked(lo-k, hi+k):
                placement.status, placement.reason = "unresolved", "primer_mask"
            elif lo < k or hi+k > len(self.ref):
                placement.status, placement.reason = "unresolved", "insufficient_junction_coverage"
            elif any(p not in obs or obs[p][1] < self.cfg.min_baseq or obs[p][0] == "N"
                     for p in list(range(lo-k, lo)) + list(range(hi, hi+k))):
                placement.status, placement.reason = "unresolved", "insufficient_junction_coverage"
            elif any(q < self.cfg.min_baseq or base == "N" for base, q in zip(seq, quals)):
                placement.status, placement.reason = "unresolved", "low_base_quality"
            elif (len(self.index.get(self.ref[lo-k:lo], ())) != 1
                  or len(self.index.get(self.ref[hi:hi+k], ())) != 1):
                placement.status, placement.reason = "unresolved", "nonunique_junction_anchors"
        if placement.status in ("allele", "reference"):
            event_on_target = True
            if raw and self.targets:
                lo, hi = bounds(self.ref, raw)
                event_on_target = any(a <= lo and hi <= b for a, b in self.targets)
            if not self.on_target(placement.start, placement.end) or not event_on_target:
                placement.status, placement.reason = "off_target", "outside_target"
            elif raw and min(quals) >= self.cfg.min_baseq and not self.masked(start, end):
                placement.call_spans = ((start, end),)
            else:
                placement.call_spans = placement.ref_spans
        if not any(a.end > b.start for a, b in zip(raw, raw[1:])):
            placement.edits = canonical_allele(self.ref, raw)
            if any(abs(e.delta) > self.cfg.max_indel for e in placement.edits):
                placement.status, placement.reason = "unresolved", "event_exceeds_limit"
        return placement

    def map(self, read):
        if len(read.seq) < self.cfg.min_read_length:
            return Placement("failed_qc", "short_read")
        if read.seq.count("N") > len(read.seq)*.1:
            return Placement("failed_qc", "excess_N")
        exact = self._exact(read)
        if exact:
            return exact
        candidates, best_ungapped = [], -math.inf
        for strand, seq, quals in (("+", read.seq, read.quals), ("-", revcomp(read.seq), read.quals[::-1])):
            windows = self._windows(seq)
            if windows is None:
                return Placement("unresolved", "candidate_limit")
            query = np.array([5+5*min(q, 60)+"ACGTN".index(base) for base, q in zip(seq, quals)], dtype=np.int32)
            for a, b in windows:
                target = self.rcodes[a:b]
                best_ungapped = max(best_ungapped, self._ungapped(target, query))
                alignments = self.aligner.align(target, query)
                for i, alignment in enumerate(alignments):
                    if i >= self.cfg.max_paths:
                        return Placement("unresolved", "alignment_path_limit")
                    candidates.append(self._decode(alignment, a, seq, quals, strand))
        if not candidates:
            return Placement("unplaced", "no_seed")
        candidates.sort(key=lambda x: x.score, reverse=True)
        best = candidates[0]
        def identity(p):
            # Gap placements inside a repeat collapse only after DNA normalization.
            return p.strand, p.start, p.end, p.edits
        for other in candidates[1:]:
            if best.score-other.score >= self.cfg.score_margin:
                break
            if identity(best) != identity(other):
                best.status, best.reason = "unresolved", "allele_or_placement_competition"
                break
        best.ungapped_score = best_ungapped if math.isfinite(best_ungapped) else None
        if best.status == "allele" and any(e.delta for e in best.edits):
            if best.score - best_ungapped < self.cfg.score_margin:
                best.status, best.reason = "unresolved", "substitution_competition"
        return best
