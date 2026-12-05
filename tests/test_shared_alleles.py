"""DNA truth tests independent of motif placement and peptide identity."""
from dataclasses import replace
import random
import pytest
from indel_toolkit.alignment import Mapper
from indel_toolkit.alleles import Edit, apply_edits, bounds, equivalence_end, normalize, protein_annotation, vcf_allele
from indel_toolkit.calling import call_pair, covers
from indel_toolkit.manifest import Settings
from indel_toolkit.reads import Read, consensus_base, overlap_consensus, revcomp


def dna(seed=73, length=1000):
    rng = random.Random(seed)
    return "".join(rng.choices("ACGT", k=length))


def read(sequence, reverse=False, quality=35, name="test"):
    return Read(name, revcomp(sequence) if reverse else sequence, (quality,)*len(sequence))


@pytest.fixture
def reference():
    return dna()


@pytest.fixture
def mapper(reference):
    return Mapper(reference, Settings())


@pytest.mark.parametrize("segment", ["CAAGGTGGT", "CCATGTGGT", "CCAGGTGGC", "CCAGGTTGT"])
@pytest.mark.parametrize("reverse", [False, True])
def test_hotspot_motif_creation_is_substitution_not_insertion(segment, reverse):
    ref = dna()[:250] + segment + dna(31)[259:]
    seq = ref[180:250]+"CCAGGTGGT"+ref[259:340]
    p = Mapper(ref, Settings()).map(read(seq, reverse))
    assert p.status == "allele", p.reason
    assert sum(e.delta for e in p.edits) == 0
    assert all(e.kind == "substitution" for e in p.edits)
    assert apply_edits(ref, p.edits)[180:340] == seq


@pytest.mark.parametrize("segment", ["CAAGGTGGT", "CCATGTGGT", "CCAGGTGGC", "CCAGGTTGT"])
@pytest.mark.parametrize("reverse", [False, True])
def test_real_insert_beside_hotspot_is_retained(segment, reverse):
    ref = dna()[:250] + segment + dna(31)[259:]
    insertion = "CCAGGTGGT"
    seq = ref[180:250]+insertion+ref[250:340]
    p = Mapper(ref, Settings()).map(read(seq, reverse))
    assert p.status == "allele", p.reason
    assert p.edits == (normalize(ref, Edit(250, 250, insertion)),)


@pytest.mark.parametrize("size", [1, 3, 6, 9, 30, 90])
@pytest.mark.parametrize("reverse", [False, True])
def test_deletion_dna_is_called_before_translation(reference, mapper, size, reverse):
    p = mapper.map(read(reference[150:250]+reference[250+size:420], reverse))
    assert p.status == "allele", p.reason
    assert p.edits == (normalize(reference, Edit(250, 250+size, "")),)


def test_snp_plus_deletion_is_complex(reference, mapper):
    alternate = "A" if reference[240] != "A" else "C"
    seq = reference[180:240]+alternate+reference[241:250]+reference[256:360]
    p = mapper.map(read(seq))
    assert p.status == "allele", p.reason
    assert p.edits[0].kind == "replacement"
    assert sum(e.delta for e in p.edits) == -6


def test_replacement_and_duplication_have_correct_net_length(reference, mapper):
    for end, expected in ((259, 0), (241, 18)):
        seq = reference[180:250]+"CCAGGTGGT"+reference[end:360]
        p = mapper.map(read(seq))
        assert p.status == "allele", p.reason
        assert sum(e.delta for e in p.edits) == expected
        assert apply_edits(reference, p.edits)[180:360+expected] == seq


@pytest.mark.parametrize("side", ["left", "right"])
def test_single_flank_never_confirms_insertion(reference, mapper, side):
    seq = reference[180:250]+"CCAGGTGGT" if side == "left" else "CCAGGTGGT"+reference[250:340]
    p = mapper.map(read(seq))
    assert p.status == "unresolved"


def test_low_quality_event_is_unresolved(reference, mapper):
    seq = reference[180:250]+"CCAGGTGGT"+reference[250:340]
    quals = [35]*len(seq)
    quals[73] = 5
    p = mapper.map(Read("low", seq, tuple(quals)))
    assert p.status == "unresolved"


def test_primer_mask_excludes_allele(reference):
    p = Mapper(reference, Settings(), masks=[[245, 255]]).map(read(reference[180:250]+"CCAGGTGGT"+reference[250:340]))
    assert p.status == "unresolved" and p.reason == "primer_mask"


def test_reference_mask_breaks_callable_intervals(reference):
    p = Mapper(reference, Settings(), masks=[[245, 255]]).map(read(reference[180:340]))
    assert p.status == "reference"
    assert not covers(p.ref_spans, 238, 262)


def test_insertion_reference_projection_cannot_vote_reference(reference, mapper):
    p = mapper.map(read(reference[180:250]+"CCAGGTGGT"+reference[250:340]))
    assert not covers(p.ref_spans, 238, 262)
    assert covers(p.call_spans, 238, 262)


def test_repeat_normalization_retains_breakpoint_range():
    ref = dna()[:150]+"AAAAAA"+dna(16)[156:]
    canonical = normalize(ref, Edit(154, 154, "A"))
    assert canonical.start <= 150
    assert equivalence_end(ref, canonical) >= 156
    assert apply_edits(ref, [canonical]) == apply_edits(ref, [Edit(154, 154, "A")])
    p = Mapper(ref, Settings()).map(read(ref[80:154]+"A"+ref[154:230]))
    assert p.status == "allele", p.reason
    assert p.edits == (canonical,)


def test_identical_repeated_loci_are_unresolved():
    unit = dna(length=180)
    p = Mapper(unit+"GGGG"+unit, Settings()).map(read(unit[20:160]))
    assert p.status == "unresolved" and p.reason == "equivalent_placements"


def test_one_spanning_mate_suffices_nonoverlapping_other_is_neutral(reference, mapper):
    a = read(reference[180:250]+"CCAGGTGGT"+reference[250:330])
    b = read(reference[450:600], reverse=True)
    f = call_pair(mapper, a, b)
    assert f.status == "allele", f.reason
    assert len(f.alleles) == 1
    assert f.overlap == "unmerged"


def test_nonoverlapping_mates_do_not_confirm_an_unsequenced_insertion(reference, mapper):
    f = call_pair(mapper, read(reference[100:240]), read(reference[270:420], reverse=True))
    assert f.status == "reference"
    assert not covers(f.call_spans, 238, 262)
    assert not f.alleles


def test_overlapping_mates_count_same_insertion_once(reference, mapper):
    seq = reference[180:250]+"CCAGGTGGT"+reference[250:400]
    f = call_pair(mapper, read(seq[:160]), read(seq[-160:], reverse=True))
    assert f.status == "allele", f.reason
    assert len(f.alleles) == 1
    assert f.overlap == "merged"


def test_reference_alternate_mate_conflict(reference, mapper):
    a = read(reference[180:250]+"CCAGGTGGT"+reference[250:340])
    b = read(reference[180:340], reverse=True)
    f = call_pair(mapper, a, b)
    assert f.status == "unresolved", f
    assert f.reason == "mate_allele_conflict"


def test_chimeric_same_strand_pair_is_unresolved(reference, mapper):
    f = call_pair(mapper, read(reference[100:250]), read(reference[350:500]))
    assert f.status == "unresolved" and f.reason == "discordant_mate_geometry"


def test_disconnected_variants_are_not_full_length_haplotype(reference, mapper):
    a = read(reference[100:160]+"CCAGGTGGT"+reference[160:250])
    b = read(reference[400:460]+reference[466:550], reverse=True)
    f = call_pair(mapper, a, b)
    assert f.status == "allele", f.reason
    assert len(f.alleles) == 2


def test_consensus_quality_and_conflict():
    base, q = consensus_base("A", 30, "A", 30)
    assert base == "A" and q > 30
    assert consensus_base("A", 35, "G", 35) == ("N", 0)
    assert consensus_base("A", 60, "G", 25) == ("N", 0)
    assert consensus_base("A", 35, "G", 5)[0] == "A"


def test_overlap_conflict_cannot_become_an_allele(reference, mapper):
    seq = reference[150:350]
    x = list(seq[-150:]);x[70] = "A" if x[70] != "A" else "G"
    f = call_pair(mapper, read(seq[:150]), read("".join(x), reverse=True))
    assert f.status == "unresolved"
    assert f.overlap == "merged_conflict"


@pytest.mark.parametrize("edit", [Edit(0, 0, "AC"), Edit(0, 3, ""), Edit(5, 5, "GG"), Edit(5, 8, ""), Edit(5, 8, "ACGT")])
def test_vcf_roundtrip(edit):
    ref = dna(length=50)
    pos, r, a = vcf_allele(ref, [edit])
    assert ref[pos-1:pos-1+len(r)] == r
    assert ref[:pos-1]+a+ref[pos-1+len(r):] == apply_edits(ref, [edit])


def test_annotation_preserves_dna_cross_codon_deletion():
    ref = "ATGAAACCCGGGTTTTAA"
    edit = Edit(4, 7, "")
    ann = protein_annotation(ref, [edit], {"start": 0, "end": len(ref), "strand": "+"})
    assert ann["consequence"] == "inframe_indel"
    assert edit == Edit(4, 7, "")
    assert protein_annotation(ref, [Edit(4, 5, "")], {"start": 0, "end": len(ref), "strand": "+"})["consequence"] == "frameshift"


def test_reverse_cds_annotation():
    ref = revcomp("ATGAAACCCGGGTTTTAA")
    ann = protein_annotation(ref, [Edit(9, 12, "")], {"start": 0, "end": len(ref), "strand": "-"})
    assert ann["consequence"] == "inframe_indel"
    assert ann["reference_peptide"] == "P"


def test_limits_explicit_not_silent_partial_search(reference):
    seq = reference[180:250]+"A"*101+reference[250:340]
    p = Mapper(reference, Settings(max_indel=30)).map(read(seq))
    assert p.status == "unresolved"


def test_low_quality_discriminant_cannot_uniquely_map_a_repeat():
    unit = dna(length=180)
    changed = unit[:90]+("A" if unit[90] != "A" else "T")+unit[91:]
    reference = unit+"GGGG"+changed
    qualities = [35]*140
    qualities[70] = 5
    result = Mapper(reference, Settings()).map(Read("repeat", unit[20:160], tuple(qualities)))
    assert result.status == "unresolved"
    assert result.reason == "no_unique_high_quality_seed"


def test_target_overlap_does_not_authorize_event_outside_target(reference):
    mapper = Mapper(reference, Settings(), targets=[[300, 600]])
    result = mapper.map(read(reference[180:250]+"CCAGGTGGT"+reference[250:340]))
    assert result.status == "off_target"


def test_partial_complex_allele_contradiction_is_not_hidden_by_envelope(reference):
    # The reference mate covers the insertion but not a farther SNP. Disable
    # overlap merging to exercise independent mate reconciliation explicitly.
    cfg = replace(Settings(), min_overlap=1000)
    mapper = Mapper(reference, cfg)
    snp = "A" if reference[310] != "A" else "T"
    a = read(reference[180:250]+"CCAGGTGGT"+reference[250:310]+snp+reference[311:370])
    b = read(reference[190:285], reverse=True)
    f = call_pair(mapper, a, b)
    assert f.status == "unresolved" and f.reason == "mate_allele_conflict"


def test_overlapping_complex_mates_phase_shared_components_once(reference):
    mapper = Mapper(reference, replace(Settings(), min_overlap=1000))
    mutation1 = "A" if reference[220] != "A" else "T"
    mutation2 = "A" if reference[310] != "A" else "T"
    a = read(reference[180:220]+mutation1+reference[221:250]+"CCAGGTGGT"+reference[250:290])
    b = read(reference[230:250]+"CCAGGTGGT"+reference[250:310]+mutation2+reference[311:370], reverse=True)
    f = call_pair(mapper, a, b)
    assert f.status == "allele", f.reason
    assert len(f.alleles) == 1
    expected = reference[:220]+mutation1+reference[221:250]+"CCAGGTGGT"+reference[250:310]+mutation2+reference[311:]
    assert apply_edits(reference, f.alleles[0]) == expected
