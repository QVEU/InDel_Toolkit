"""Reference-oriented, zero-based DNA replacements and downstream annotation."""
from dataclasses import dataclass
from Bio.Seq import Seq


@dataclass(frozen=True, order=True)
class Edit:
    start: int
    end: int
    alt: str

    @property
    def delta(self):
        return len(self.alt) - (self.end - self.start)

    @property
    def kind(self):
        if self.start == self.end:
            return "insertion"
        if not self.alt:
            return "deletion"
        return "substitution" if self.delta == 0 else "replacement"

    def as_list(self):
        return [self.start, self.end, self.alt]


def apply_edits(reference, edits):
    parts, cursor = [], 0
    for edit in sorted(edits):
        if edit.start < cursor or not 0 <= edit.start <= edit.end <= len(reference):
            raise ValueError("Overlapping or out-of-range DNA edits")
        parts.extend((reference[cursor:edit.start], edit.alt))
        cursor = edit.end
    return "".join(parts) + reference[cursor:]


def normalize(reference, edit):
    """Trim replacements and left-normalize pure indels; do not shift proteins."""
    s, e, a = edit.start, edit.end, edit.alt.upper()
    while s < e and a and reference[e - 1] == a[-1]:
        e, a = e - 1, a[:-1]
    while s < e and a and reference[s] == a[0]:
        s, a = s + 1, a[1:]
    if s == e and not a:
        return None
    if s == e:
        while s and reference[s - 1] == a[-1]:
            a = a[-1] + a[:-1]
            s, e = s - 1, e - 1
    elif not a:
        while s and reference[s - 1] == reference[e - 1]:
            s, e = s - 1, e - 1
    return Edit(s, e, a)


def canonical_allele(reference, edits):
    """One trimmed replacement for a locally observed haplotype.

    Different gap/substitution decompositions of the same observed sequence must
    not create separate alleles or imply a uniquely identified mutation mechanism.
    """
    if not edits:
        return ()
    start, end = min(e.start for e in edits), max(e.end for e in edits)
    alternate = apply_edits(reference[start:end], [Edit(e.start-start, e.end-start, e.alt) for e in edits])
    normalized = normalize(reference, Edit(start, end, alternate))
    return (normalized,) if normalized else ()


def equivalence_end(reference, edit):
    """Rightmost equivalent start, including rotations of inserted repeat units."""
    s, e, a = edit.start, edit.end, edit.alt
    if s == e:
        while e < len(reference) and reference[e] == a[0]:
            a = a[1:] + a[0]
            s, e = s + 1, e + 1
    elif not a:
        while e < len(reference) and reference[s] == reference[e]:
            s, e = s + 1, e + 1
    return s


def bounds(reference, edits):
    return (min(x.start for x in edits),
            max(x.end + equivalence_end(reference, x) - x.start for x in edits))


def allele_id(edits):
    return ";".join(f"{x.start}:{x.end}:{x.alt or '-'}" for x in edits)


def kind(edits):
    return edits[0].kind if len(edits) == 1 else "complex"


def vcf_allele(reference, edits):
    """One sequence-equivalent VCF allele, including a right anchor at base 1."""
    s, e = min(x.start for x in edits), max(x.end for x in edits)
    alt = apply_edits(reference[s:e], [Edit(x.start-s, x.end-s, x.alt) for x in edits])
    ref = reference[s:e]
    if not ref or not alt:
        if s:
            s -= 1
            ref, alt = reference[s] + ref, reference[s] + alt
        elif e < len(reference):
            ref, alt = ref + reference[e], alt + reference[e]
        else:
            return None  # Deletion of the complete reference has no VCF anchor.
    return s + 1, ref, alt


def protein_annotation(reference, edits, cds):
    if not cds:
        return {"consequence": "unannotated"}
    s, e, strand = cds["start"], cds["end"], cds["strand"]
    if any(x.start < s or x.end > e or x.start == x.end and x.start in (s, e) for x in edits):
        return {"consequence": "outside_or_crossing_cds"}
    before = reference[s:e]
    after = apply_edits(before, [Edit(x.start-s, x.end-s, x.alt) for x in edits])
    if strand == "-":
        before, after = str(Seq(before).reverse_complement()), str(Seq(after).reverse_complement())
    bp, ap = str(Seq(before[:len(before)//3*3]).translate()), str(Seq(after[:len(after)//3*3]).translate())
    delta = len(after) - len(before)
    consequence = "frameshift" if delta % 3 else ("synonymous" if bp == ap else "inframe_indel" if delta else "nonsynonymous")
    # Report the changed peptide segment; translation beyond the local allele is a
    # reference-background prediction, never a measured full-length haplotype.
    left = 0
    while left < min(len(bp), len(ap)) and bp[left] == ap[left]:
        left += 1
    right = 0
    if consequence != "frameshift":
        while right < min(len(bp), len(ap)) - left and bp[-right-1] == ap[-right-1]:
            right += 1
    return {"consequence": consequence, "aa_start_1based": left + 1,
            "reference_peptide": bp[left:len(bp)-right if right else None],
            "alternate_peptide": ap[left:len(ap)-right if right else None],
            "alternate_stop": "*" in ap[:-1], "context": "reference_background_prediction"}
