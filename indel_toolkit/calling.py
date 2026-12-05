"""Resolve mates and retain local phasing without bridging unobserved gaps."""
from dataclasses import dataclass
from .alleles import allele_id, bounds, canonical_allele
from .reads import overlap_consensus


def covers(spans, start, end):
    return any(a <= start and b >= end for a, b in spans)


def edits_overlap(a, b):
    if a.start == a.end and b.start == b.end:
        return a.start == b.start
    if a.start == a.end:
        return b.start < a.start < b.end
    if b.start == b.end:
        return a.start < b.start < a.end
    return max(a.start, b.start) < min(a.end, b.end)


@dataclass
class Fragment:
    status: str
    reason: str
    alleles: tuple
    ref_spans: tuple
    call_spans: tuple
    mapped_spans: tuple
    orientations: tuple
    overlap: str
    placements: tuple

    def signature(self):
        # Pair-level intervals remain separate. Joining them could invent a
        # junction-spanning observation across a gap between unmerged mates.
        return {"status": self.status, "reason": self.reason,
                "alleles": [[e.as_list() for e in allele] for allele in self.alleles],
                "ref": sorted(set(self.ref_spans)), "call": sorted(set(self.call_spans)),
                "mapped": sorted(set(self.mapped_spans)),
                "orientations": self.orientations}


def call_pair(mapper, a, b=None):
    placements = [mapper.map(a)] + ([mapper.map(b)] if b else [])
    mapped = [p for p in placements if p.end > p.start]
    overlap = "single_end" if b is None else "unmerged"

    def result(status, reason="", alleles=()):
        accepted = [p for p in placements if p.status in ("allele", "reference")]
        return Fragment(status, reason, tuple(alleles),
                        tuple(span for p in accepted for span in p.ref_spans) if status in ("allele", "reference") else (),
                        tuple(span for p in accepted for span in p.call_spans) if status in ("allele", "reference") else (),
                        tuple((p.start, p.end) for p in mapped),
                        tuple(p.strand for p in mapped), overlap, tuple(placements))

    if len(mapped) == 2:
        p, q = mapped
        if p.strand == q.strand or (p.strand == "+" and p.start > q.end) or (p.strand == "-" and q.start > p.end):
            return result("unresolved", "discordant_mate_geometry")
        if max(p.end, q.end)-min(p.start, q.start) > mapper.cfg.max_fragment:
            return result("unresolved", "fragment_exceeds_limit")
        offset = None
        if p.status == q.status == "reference":
            # Unique genomic placements determine the overlap of ungapped WT
            # reads without a quadratic search over every possible read offset.
            offset = q.start-p.start if p.strand == "+" else p.end-q.end
        consensus, overlap = overlap_consensus(a, b, mapper.cfg, mapped_offset=offset)
        if consensus:
            merged = mapper.map(consensus)
            # A proposed overlap cannot manufacture a different genomic placement.
            if (merged.end > merged.start
                    and abs(merged.start-min(x.start for x in mapped)) <= mapper.cfg.max_indel
                    and abs(merged.end-max(x.end for x in mapped)) <= mapper.cfg.max_indel):
                placements = [merged]
                mapped = [merged]
            else:
                overlap = "overlap_placement_rejected"
    if any(p.status == "unresolved" for p in placements):
        return result("unresolved", next(p.reason for p in placements if p.status == "unresolved"))
    accepted = [p for p in placements if p.status in ("allele", "reference")]
    if not accepted:
        for status in ("failed_qc", "off_target", "unplaced"):
            if any(p.status == status for p in placements):
                return result(status, next(p.reason for p in placements if p.status == status))
    allele_sets = []
    for p in accepted:
        if not p.edits:
            continue
        for q in accepted:
            if p is q:
                continue
            # An overlapping reliable reference observation contradicts an allele.
            for e in p.components:
                lo, hi = bounds(mapper.ref, (e,))
                if covers(q.ref_spans, lo-mapper.cfg.anchor, hi+mapper.cfg.anchor):
                    return result("unresolved", "mate_allele_conflict")
                for f in q.components:
                    if e != f and edits_overlap(e, f):
                        return result("unresolved", "mate_allele_conflict")
        if p.edits not in allele_sets:
            allele_sets.append(p.edits)
    # Compatible, overlapping local observations can be phased. Disconnected
    # mates remain separate local alleles, with one count each at their loci.
    if len(allele_sets) == 2 and len(accepted) == 2:
        p, q = accepted
        if min(p.end, q.end) > max(p.start, q.start):
            joined = tuple(sorted(set(p.components) | set(q.components)))
            if any(x.end > y.start for x, y in zip(joined, joined[1:])):
                return result("unresolved", "overlapping_complex_alleles")
            allele_sets = [canonical_allele(mapper.ref, joined)]
    if allele_sets:
        return result("allele", alleles=sorted(allele_sets, key=allele_id))
    return result("reference")
