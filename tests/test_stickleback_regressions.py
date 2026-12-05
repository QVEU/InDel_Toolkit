"""Regression and command-line tests; all fixtures are synthetic."""
import csv
import gzip
import io
import random
import subprocess
import sys
from pathlib import Path

import edlib  # required by the test environment: never silently skip fuzzy tests
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
import stickleback_illumina as sb

QUERY = "AGCGGGAGACCGGGGTCTCTGAGCG"
SCRIPT = Path(sb.__file__).resolve()


@pytest.fixture
def template():
    rng = random.Random(321)
    return "".join(rng.choice("ACGT") for _ in range(1000))


def read(template, query=QUERY, j=100):
    return template[j - 30:j] + query + template[j:j + 30]


def test_two_insert_molecule_is_ambiguous_in_both_directions(template):
    mapper = sb.Mapper(QUERY, template, 16, False, 0)
    sequence = template[70:100] + QUERY + template[100:140] + QUERY + template[140:170]
    assert len(sequence) == 150
    for seq in (sequence, sb.revcomp(sequence)):
        assert mapper.mapRead(seq) == ("ambiguous", None, None)
        assert sb.combinePair(mapper.mapRead(seq), mapper.mapRead(read(template)))[0] == "ambiguous"
        assert sb.combinePair(mapper.mapRead(read(template)), mapper.mapRead(seq))[0] == "ambiguous"


def test_opposite_query_orientations_are_ambiguous(template):
    mapper = sb.Mapper(QUERY, template, 16, False, 0)
    sequence = template[70:100] + QUERY + template[100:140] + sb.revcomp(QUERY) + template[140:170]
    assert mapper.mapRead(sequence)[0] == "ambiguous"


def test_palindromic_query_does_not_invent_an_orientation(template):
    query = "ACGTACGT"
    assert sb.Mapper(query, template, 16, False, 0).mapRead(read(template, query))[0] == "ambiguous"


def test_tied_fuzzy_locations_are_ambiguous(template):
    changed = QUERY[:12] + ("A" if QUERY[12] != "A" else "C") + QUERY[13:]
    mapper = sb.Mapper(QUERY, template, 16, False, 1)
    sequence = read(template, changed) + read(template, changed, 300)
    assert mapper.mapRead(sequence)[0] == "ambiguous"
    assert mapper.mapRead(sb.revcomp(sequence))[0] == "ambiguous"


def test_unique_fuzzy_hit_is_still_placed(template):
    changed = QUERY[:12] + ("A" if QUERY[12] != "A" else "C") + QUERY[13:]
    mapper = sb.Mapper(QUERY, template, 16, False, 1)
    for seq in (read(template, changed), sb.revcomp(read(template, changed))):
        assert mapper.mapRead(seq) == ("placed", (101, "+"), 1)


@pytest.mark.parametrize("contents", [
    "", ">one\n", "ACGT\n", ">one\nACGT\n>two\nTGCA\n", ">\nACGT\n", ">t\nAC!T\n",
])
def test_invalid_fasta_rejected(tmp_path, contents):
    path = tmp_path / "template.fa"
    path.write_text(contents)
    with pytest.raises(sb.InputError):
        sb.readFasta(str(path))


@pytest.mark.parametrize("contents", [
    "read1\nACGT\n+\nIIII\n", "@\nACGT\n+\nIIII\n",
    "@r\nACGT\nwrong\nIIII\n", "@r\nACGT\n+\nI\n",
    "@r\nACGT\n+other\nIIII\n", "@r\nACGT\n+\nI II\n",
    "@r\nAC!T\n+\nIIII\n", "@r\nACGT\n+\n",
])
def test_invalid_fastq_rejected(contents):
    with pytest.raises(sb.InputError, match="record 1"):
        list(sb.fastqBlocks(io.StringIO(contents), "reads.fq"))


def test_lowercase_empty_and_repeated_identifier_fastq():
    data = "@r comment\nacgt\n+r\nIIII\n@empty\n\n+\n\n"
    assert list(sb.fastqBlocks(io.StringIO(data), "r.fq"))[0][1] == ["ACGT", ""]


@pytest.mark.parametrize("kwargs", [
    {"query": ""}, {"query": "ACNT"}, {"templateSeq": ""},
    {"k": 0}, {"k": 1001}, {"maxDist": -1}, {"maxDist": len(QUERY)},
])
def test_invalid_mapping_parameters(template, kwargs):
    params = dict(query=QUERY, templateSeq=template, k=16, circular=False, maxDist=0)
    params.update(kwargs)
    with pytest.raises(sb.InputError):
        sb.Mapper(**params)


def test_n_flanks_cannot_anchor_a_call(template):
    template = template[:70] + "N" * 60 + template[130:]
    assert sb.Mapper(QUERY, template, 16, False, 0).mapRead(read(template))[0] == "unplaced"


@pytest.mark.parametrize("circular", [False, True])
def test_terminal_coordinates(template, circular):
    mapper = sb.Mapper(QUERY, template, 16, circular, 0)
    assert mapper.mapRead(QUERY + template[:30])[1] == (1, "+")
    expected = 1 if circular else len(template) + 1
    assert mapper.mapRead(template[-30:] + QUERY)[1] == (expected, "+")


def test_pigz_failure_is_not_treated_as_success(tmp_path, monkeypatch):
    path = tmp_path / "broken.fq.gz"
    path.write_bytes(b"not really gzip")
    real_popen = subprocess.Popen
    def failing_decompressor(*args, **kwargs):
        return real_popen([sys.executable, "-c", "print('@r\\nACGT\\n+\\nIIII'); raise SystemExit(1)"], **kwargs)
    monkeypatch.setattr(sb.shutil, "which", lambda name: "fake-pigz")
    monkeypatch.setattr(sb.subprocess, "Popen", failing_decompressor)
    with pytest.raises(sb.InputError, match="pigz failed"):
        list(sb.readBlocks(str(path), None, 1))


def test_truncated_python_gzip_fails(tmp_path, monkeypatch):
    path = tmp_path / "broken.fq.gz"
    path.write_bytes(gzip.compress(b"@r\nACGT\n+\nIIII\n")[:-5])
    monkeypatch.setattr(sb.shutil, "which", lambda name: None)
    with pytest.raises((EOFError, OSError)):
        list(sb.readBlocks(str(path), None, 1))


def write_fastq(path, sequences):
    with gzip.open(path, "wt") as handle:
        for i, seq in enumerate(sequences):
            handle.write("@r{}\n{}\n+\n{}\n".format(i, seq, "I" * len(seq)))


def test_cli_pair_accounting_and_worker_equivalence(tmp_path, template):
    fasta = tmp_path / "template.fa"
    fasta.write_text(">t\n" + template + "\n")
    clean = read(template)
    ambiguous = template[70:100] + QUERY + template[100:140] + QUERY + template[140:170]
    r1, r2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"
    write_fastq(r1, [clean, ambiguous, "", read(template, j=200), QUERY])
    write_fastq(r2, [sb.revcomp(clean), clean, "", clean, QUERY])
    summaries = []
    for workers in (1, 2):
        prefix = tmp_path / ("out" + str(workers))
        subprocess.run([sys.executable, str(SCRIPT), "-1", str(r1), "-2", str(r2),
                        "-q", QUERY, "-t", str(fasta), "-o", str(prefix), "--procs", str(workers)],
                       check=True, capture_output=True, text=True)
        with open(str(prefix) + "_sites.csv") as handle:
            rows = list(csv.DictReader(handle))
        assert [(r["insPos_v"], r["orientation"], r["count"]) for r in rows] == [("101", "+", "1")]
        summary = dict(line.split("\t")[:2] for line in Path(str(prefix) + "_summary.txt").read_text().splitlines())
        assert summary["total_pairs"] == "5"
        assert all(summary[s + "_pairs"] == "1" for s in sb.STATUSES)
        summary.pop("minutes")
        summaries.append(summary)
    assert summaries[0] == summaries[1]


def test_cli_invalid_input_leaves_no_results(tmp_path, template):
    fasta, fastq, prefix = tmp_path / "t.fa", tmp_path / "r.fq", tmp_path / "out"
    fasta.write_text(">t\n" + template + "\n")
    fastq.write_text("@r\nACGT\n+\nI\n")
    result = subprocess.run([sys.executable, str(SCRIPT), "-1", str(fastq), "-q", QUERY,
                             "-t", str(fasta), "-o", str(prefix), "--procs", "1"],
                            capture_output=True, text=True)
    assert result.returncode != 0 and "lengths differ" in result.stderr
    assert "Traceback" not in result.stderr
    assert not Path(str(prefix) + "_sites.csv").exists()


def test_readme_example_matches_checked_in_truth(tmp_path):
    examples = SCRIPT.parent.parent / "examples" / "stickleback"
    prefix = tmp_path / "demo"
    subprocess.run([sys.executable, str(SCRIPT), "-1", str(examples / "R1.fastq"),
                    "-2", str(examples / "R2.fastq"), "-t", str(examples / "template.fasta"),
                    "-q", QUERY, "-o", str(prefix), "--procs", "1"], check=True, capture_output=True)
    assert Path(str(prefix) + "_sites.csv").read_text() == (examples / "expected_sites.csv").read_text()
