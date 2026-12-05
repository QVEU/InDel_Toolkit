"""Synthetic coordinate truth, CLI tests, and regression checks for Smelt."""
import importlib.util
import itertools
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("smelt", ROOT / "lib/smelt.py")
smelt = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(smelt)
CDS = "ATGGCTTTTCAAGGTAACTGCTATCGTAAAGACGAATGG"


def record(template=CDS, deletion=9, size=3, first=0, last=None, flag=0, soft=0):
    last = len(template) if last is None else last
    sequence = "A" * soft + template[first:deletion] + template[deletion + size:last]
    parts = [(soft, "S"), (deletion - first, "M"), (size, "D"), (last - deletion - size, "M")]
    cigar = "".join(str(n) + op for n, op in parts if n)
    return ["read", str(flag), "template", str(first + 1), "60", cigar, "*", "0", "0", sequence, "I" * len(sequence)]


@pytest.mark.parametrize("cigar,expected", [
    ("10M3D20M", [10]), ("10=3D20=", [10]), ("5M2X3M3D20M", [10]),
    ("5M10N5M3D20M", [20]), ("4S10M2I3D20M5H", [10]),
    ("10M2P3D20M3D5M", [10, 33]), ("10M6D3M3D2M", [19]),
])
def test_cigar_reference_offsets(cigar, expected):
    assert smelt.posParse([cigar], 3) == expected


@pytest.mark.parametrize("cigar", ["*", "", "10Mgarbage3D", "0M3D", "10M3", "M3D", "10Z3D"])
def test_malformed_cigar_rejected(cigar):
    with pytest.raises(smelt.InputError):
        smelt.parse_cigar(cigar)


@pytest.mark.parametrize("frame", [0, 1, 2])
@pytest.mark.parametrize("size", [3, 6, 9])
@pytest.mark.parametrize("flag", [0, 16])
def test_known_deletions_all_cds_frames_and_read_strands(frame, size, flag):
    template = "A" * frame + CDS + "AAA"
    deletion = frame + 9
    row, status = smelt.map_record(record(template, deletion, size, flag=flag),
                                    "template", template, size, frame, frame + len(CDS))
    assert status == "called"
    assert int(row[11]) == deletion + 1  # SAM-style, 1-based raw deletion
    assert int(row[15]) == deletion     # normalized codon, 0-based
    assert row[14] == str(list(range(deletion, deletion + size, 3)))
    assert len(row) == 16


@pytest.mark.parametrize("first", [0, 1, 2, 3])
def test_read_start_and_soft_clips_do_not_change_codon_coordinates(first):
    fields = record(first=first, soft=5)
    row, status = smelt.map_record(fields, "template", CDS, 3, 0, len(CDS))
    assert status == "called" and row[15] == "9"


def test_eq_and_x_with_synonymous_mismatch():
    fields = record()
    fields[5] = "5=1X3=3D27="
    fields[9] = fields[9][:5] + "C" + fields[9][6:]  # GCT -> GCC, both alanine
    row, status = smelt.map_record(fields, "template", CDS, 3, 0, len(CDS))
    assert status == "called" and row[11] == "10" and row[15] == "9"


def test_end_is_exclusive_and_limits_deletions():
    assert smelt.map_record(record(), "template", CDS, 3, 0, 9)[0] is None
    assert smelt.map_record(record(), "template", CDS, 3, 12, len(CDS))[0] is None
    assert smelt.map_record(record(), "template", CDS, 3, 0, 12)[1] == "called"


def test_terminal_codon_deletion_is_retained():
    fields = record(deletion=len(CDS) - 3)
    row, status = smelt.map_record(fields, "template", CDS, 3, 0, len(CDS))
    assert status == "called" and int(row[15]) == len(CDS) - 3


def test_ambiguous_translation_excluded():
    fields = record()
    fields[9] = fields[9][:-1] + "N"
    assert smelt.map_record(fields, "template", CDS, 3, 0, len(CDS))[1] == "peptide_not_supported"


@pytest.mark.parametrize("flag", [4, 256, 2048, 272, 2064])
def test_unmapped_secondary_and_supplementary_not_counted(flag):
    assert smelt.map_record(record(flag=flag), "template", CDS, 3, 0, len(CDS))[1] == "unmapped_or_nonprimary"


def test_spliced_and_complex_alignment_not_forced_into_simple_call():
    fields = record()
    fields[5] = "3M3N6M3D27M"
    template = CDS[:3] + "CCC" + CDS[3:]
    assert smelt.map_record(fields, "template", template, 3, 0, len(template))[1] == "no_simple_target_deletion"


def test_other_reference_is_not_mapped_to_wrong_template():
    fields = record()
    fields[2] = "different_contig"
    assert smelt.map_record(fields, "template", CDS, 3, 0, len(CDS))[1] == "other_reference"


@pytest.mark.parametrize("column,value", [(3, "0"), (1, "flag"), (5, "9M3D25M"), (10, "I")])
def test_malformed_mapped_record_rejected(column, value):
    fields = record()
    fields[column] = value
    with pytest.raises(smelt.InputError):
        smelt.map_record(fields, "template", CDS, 3, 0, len(CDS))


def test_peptide_normalization_matches_exhaustive_oracle():
    for length in range(2, 7):
        for residues in itertools.product("AC", repeat=length):
            ref = "".join(residues)
            for size in range(1, min(3, length)):
                for i in range(length - size + 1):
                    query = ref[:i] + ref[i + size:]
                    expected = next(j for j in range(length - size + 1)
                                    if ref[:j] + ref[j + size:] == query)
                    assert smelt.peptide_deletion(ref, query, size) == expected


def test_cli_synthetic_example(tmp_path):
    output = tmp_path / "nested/calls.tsv"
    result = subprocess.run([sys.executable, str(ROOT / "lib/smelt.py"),
                             str(ROOT / "examples/deletion_reads.sam"), "3", str(output),
                             str(ROOT / "examples/short_cds.fasta"), "0", "39"],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    rows = [line.split("\t") for line in output.read_text().splitlines()]
    assert len(rows) == 2 and all(row[15] == "9" for row in rows)
    assert "called\t2" in result.stdout


def test_bundled_sample_coordinates_and_filtering(tmp_path):
    output = tmp_path / "calls.tsv"
    template = next((ROOT / "lib/templates").glob("*.fasta"))
    counts = smelt.main([str(ROOT / "test/smelt_test.sam"), "3", str(output), str(template)])
    rows = [line.split("\t") for line in output.read_text().splitlines()]
    assert counts["total_records"] == 250 and counts["called"] == 3
    assert [int(row[15]) for row in rows] == [2782, 2782, 2989]
    assert counts["peptide_not_supported"] == 1


def test_input_error_preserves_existing_output(tmp_path):
    fasta, sam, output = tmp_path / "t.fa", tmp_path / "bad.sam", tmp_path / "calls.tsv"
    fasta.write_text(">template\n" + CDS + "\n")
    sam.write_text("\t".join(record()) + "\ninvalid\n")
    output.write_text("previous result\n")
    with pytest.raises(SystemExit, match="SAM line 2"):
        smelt.main([str(sam), "3", str(output), str(fasta), "0", str(len(CDS))])
    assert output.read_text() == "previous result\n"


@pytest.mark.parametrize("size", ["0", "-3", "1", "4"])
def test_invalid_deletion_size(size):
    with pytest.raises(SystemExit):
        smelt.parse_args(["reads.sam", size, "out.tsv", "t.fa"])


@pytest.mark.parametrize("extra", [["0"], ["-1", "30"], ["12", "9"], ["0", "999"]])
def test_invalid_cds_arguments(tmp_path, extra):
    fasta, sam = tmp_path / "t.fa", tmp_path / "r.sam"
    fasta.write_text(">template\n" + CDS + "\n")
    sam.write_text("\t".join(record()) + "\n")
    with pytest.raises(SystemExit):
        smelt.main([str(sam), "3", str(tmp_path / "out.tsv"), str(fasta)] + extra)


def test_multiple_fasta_records_rejected(tmp_path):
    fasta = tmp_path / "multi.fa"
    fasta.write_text(">a\nACGT\n>b\nTGCA\n")
    with pytest.raises(smelt.InputError):
        smelt.read_template(fasta)
