import csv
import gzip
import json
import os
from pathlib import Path
import random
import sqlite3
import subprocess
import sys
import pytest
from indel_toolkit.alleles import Edit, allele_id, normalize
from indel_toolkit.exports import compare, export_counts
from indel_toolkit.manifest import initialize, load_manifest
from indel_toolkit.pipeline import run
from indel_toolkit.reads import fastq, pairs, revcomp


def make_assay(tmp_path):
    rng = random.Random(101)
    ref = "".join(rng.choices("ACGT", k=1000))
    fasta = tmp_path / "reference.fasta"
    fasta.write_text(">synthetic\n"+ref+"\n")
    # Each fragment is 220 reference bases. Mates overlap but contribute once.
    sequences = [ref[180:400]]*2
    sequences += [ref[180:250]+"CCAGGTGGT"+ref[250:400]]*2
    sequences += [ref[180:280]+ref[286:400]]
    r1, r2 = tmp_path / "r1.fastq.gz", tmp_path / "r2.fastq.gz"
    for path, reverse in ((r1, False), (r2, True)):
        with gzip.open(path, "wt") as handle:
            for i, seq in enumerate(sequences):
                part = revcomp(seq[-160:]) if reverse else seq[:160]
                handle.write(f"@read{i}/{2 if reverse else 1}\n{part}\n+\n{'D'*len(part)}\n")
    manifest = tmp_path / "assay.json"
    initialize(manifest, fasta, r1, r2, "input")
    data = json.loads(manifest.read_text())
    data["designs"] = [
        {"id": "insertion", "edits": [[250, 250, "CCAGGTGGT"]]},
        {"id": "deletion", "edits": [[280, 286, ""]]},
        {"id": "unobserved", "edits": [[800, 800, "CCAGGTGGT"]]},
    ]
    data["samples"][0]["stage"] = "input"
    manifest.write_text(json.dumps(data))
    return manifest, ref


def table(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_pair_counts_local_denominators_and_missingness(tmp_path):
    manifest, ref = make_assay(tmp_path)
    out = tmp_path / "run"
    info = run(manifest, "input", out, batch_size=2)
    assert info["total_fragments"] == 5
    assert info["outcomes"] == {"reference": 2, "allele": 3}
    rows = {r["design_ids"]: r for r in table(out / "alleles.tsv")}
    insertion = rows["insertion"]
    assert insertion["alternate_pairs"] == "2"
    # The deletion at 280 does not affect the insertion's local comparison window.
    assert insertion["reference_pairs"] == "3"
    assert insertion["informative_pairs"] == "5"
    assert float(insertion["alternate_fraction"]) == .4
    assert rows["deletion"]["alternate_pairs"] == "1"
    assert rows["deletion"]["reference_pairs"] == "4"
    assert rows["unobserved"]["alternate_fraction"] == "NA"
    assert rows["unobserved"]["informative_pairs"] == "0"
    assert all(r["design_status"] == "unverified_design" for r in rows.values())
    with sqlite3.connect(out / "fragments.sqlite3") as conn:
        assert conn.execute("SELECT SUM(n) FROM fragments").fetchone()[0] == 5


def test_workers_and_batch_boundaries_identical(tmp_path):
    manifest, _ = make_assay(tmp_path)
    a, b = tmp_path / "one", tmp_path / "two"
    run(manifest, "input", a, workers=1, batch_size=1)
    run(manifest, "input", b, workers=2, batch_size=3)
    for name in ("alleles.tsv", "coverage.tsv", "unresolved.tsv"):
        assert (a/name).read_bytes() == (b/name).read_bytes()
    with gzip.open(a / "evidence.jsonl.gz") as x, gzip.open(b / "evidence.jsonl.gz") as y:
        assert x.read() == y.read()


def test_audit_limits_provenance_and_does_not_overwrite(tmp_path):
    manifest, _ = make_assay(tmp_path)
    out = tmp_path / "audit"
    info = run(manifest, "input", out, max_pairs=3, audit=True, evidence_limit=1, hash_inputs=True)
    assert info["total_fragments"] == 3 and info["audit_only"]
    assert "sha256" in info["inputs"]["r1"]
    assert not (out / "alleles.tsv").exists()
    assert info["evidence_records"] == 1
    with pytest.raises(FileExistsError):
        run(manifest, "input", out)


def test_reference_hash_and_strict_settings(tmp_path):
    manifest, _ = make_assay(tmp_path)
    data = json.loads(manifest.read_text())
    assert len(load_manifest(manifest)[4]) == 5
    data["settings"]["anchro"] = 12
    manifest.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="Unknown caller settings"):
        load_manifest(manifest)
    del data["settings"]["anchro"]
    data["reference"]["sequence_sha256"] = "0"*64
    manifest.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="SHA256"):
        load_manifest(manifest)


def test_equivalent_designs_share_counts(tmp_path):
    manifest, _ = make_assay(tmp_path)
    data = json.loads(manifest.read_text())
    data["designs"].append({"id": "same_sequence", "edits": data["designs"][0]["edits"]})
    data["designs_verified"] = True
    manifest.write_text(json.dumps(data))
    out = tmp_path / "run"
    run(manifest, "input", out)
    row = next(r for r in table(out / "alleles.tsv") if "same_sequence" in r["design_ids"])
    assert row["alternate_pairs"] == "2"
    assert row["design_ids"] == "insertion;same_sequence"
    assert row["design_status"] == "intended"


@pytest.mark.parametrize("payload", ["@x\nACGT\n+\nIII\n", "@x\nACGT\n", "@x\nACXT\n+\nIIII\n", "@x\nACGT\n+\n    \n"])
def test_malformed_fastq_rejected(tmp_path, payload):
    path = tmp_path / "bad.fastq"
    path.write_text(payload)
    with pytest.raises(ValueError):
        list(fastq(path))


def test_pair_names_and_truncation_rejected(tmp_path):
    a, b = tmp_path / "a.fq", tmp_path / "b.fq"
    a.write_text("@a/1\nACGT\n+\nIIII\n")
    b.write_text("@b/2\nACGT\n+\nIIII\n")
    with pytest.raises(ValueError, match="mates"):
        list(pairs(a, b))
    b.write_text("")
    with pytest.raises(ValueError, match="mates"):
        list(pairs(a, b))


def test_failed_run_marked_incomplete(tmp_path):
    manifest, _ = make_assay(tmp_path)
    data = json.loads(manifest.read_text())
    with gzip.open(data["samples"][0]["r2"], "wt") as handle:
        handle.write("@wrong\nACGT\n+\nIIII\n")
    out = tmp_path / "failed"
    with pytest.raises(ValueError):
        run(manifest, "input", out)
    assert not json.loads((out / "run.json").read_text())["complete"]


def test_count_export_and_censored_ratios(tmp_path):
    manifest, _ = make_assay(tmp_path)
    input_out, selected_out = tmp_path / "input", tmp_path / "selected"
    run(manifest, "input", input_out)
    data = json.loads(manifest.read_text())
    data["samples"][0].update(id="selected", stage="selected", input_sample="input")
    manifest.write_text(json.dumps(data))
    run(manifest, "selected", selected_out)
    export_counts([input_out, selected_out], tmp_path / "counts.tsv")
    counts = table(tmp_path / "counts.tsv")
    assert len(counts) == 6
    assert sum(r["status"] == "unobservable" for r in counts) == 2
    compare(input_out, selected_out, tmp_path / "comparison.tsv", min_input=2)
    rows = table(tmp_path / "comparison.tsv")
    assert {r["flag"] for r in rows} == {"descriptive_uncalibrated", "absent_or_low_input", "unobservable"}
    assert [r["log2_frequency_ratio"] for r in rows if r["flag"] == "descriptive_uncalibrated"] == ["0.0"]


def test_missing_allele_in_export_is_na_not_measured_zero(tmp_path):
    manifest, _ = make_assay(tmp_path)
    a, b = tmp_path / "a", tmp_path / "b"
    run(manifest, "input", a)
    data = json.loads(manifest.read_text())
    data["samples"][0]["id"] = "other"
    data["designs"] = []
    manifest.write_text(json.dumps(data))
    run(manifest, "other", b, max_pairs=2)
    export_counts([a, b], tmp_path / "counts.tsv")
    assert all(r["alternate_pairs"] == "NA" for r in table(tmp_path / "counts.tsv") if r["sample"] == "other")


def test_cli_insertion_view_and_error(tmp_path):
    manifest, _ = make_assay(tmp_path)
    out = tmp_path / "cli"
    result = subprocess.run([sys.executable, "-m", "indel_toolkit", "insertions", str(manifest), "--sample", "input", "-o", str(out)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert len(table(out / "insertions.tsv")) == 2
    assert len(table(out / "alleles.tsv")) == 3
    result = subprocess.run([sys.executable, "-m", "indel_toolkit", "validate", str(tmp_path / "absent")], capture_output=True, text=True)
    assert result.returncode == 2 and "error:" in result.stderr


def direct_args(data):
    sample = data["samples"][0]
    return ["-1", sample["r1"], "-2", sample["r2"], "-t", data["reference"]["path"]]


def cli(*args, **kwargs):
    return subprocess.run([sys.executable, "-m", "indel_toolkit", *map(str, args)], capture_output=True, text=True, **kwargs)


def test_direct_inputs_same_calls_as_manifest_without_setup_file(tmp_path):
    manifest, _ = make_assay(tmp_path)
    data = json.loads(manifest.read_text())
    data["designs"] = []
    manifest.write_text(json.dumps(data))
    old, direct = tmp_path / "configured", tmp_path / "direct"
    # Single-sample configurations no longer require repeating --sample either.
    result = cli("call", manifest, "-o", old)
    assert result.returncode == 0, result.stderr
    manifest.unlink()
    result = cli("call", *direct_args(data), "-o", direct, "--workers", 2, "--batch-size", 2)
    assert result.returncode == 0, result.stderr
    a, b = table(old / "alleles.tsv"), table(direct / "alleles.tsv")
    assert all(row["design_status"] == "not_requested" for row in b)
    for row in a + b:
        row.pop("design_status")
    assert a == b
    for name in ("coverage.tsv", "unresolved.tsv"):
        assert (old/name).read_bytes() == (direct/name).read_bytes()
    with gzip.open(old / "evidence.jsonl.gz") as x, gzip.open(direct / "evidence.jsonl.gz") as y:
        assert x.read() == y.read()
    info = json.loads((direct / "run.json").read_text())
    assert info["sample"] == "r1"
    assert info["warnings"] == []
    assert info["total_fragments"] == 5 and info["max_pairs"] is None
    assert info["manifest"]["reference"]["sequence_sha256"] == data["reference"]["sequence_sha256"]
    assert info["manifest"]["settings"] == data["settings"]
    assert not manifest.exists()


@pytest.mark.parametrize("mode,view", [("insertions", "insertions.tsv"), ("deletions", "deletions.tsv"), ("audit", None)])
def test_direct_report_modes_and_sample_override(tmp_path, mode, view):
    manifest, _ = make_assay(tmp_path)
    data = json.loads(manifest.read_text())
    out = tmp_path / mode
    result = cli(mode, *direct_args(data), "--sample", "custom", "-o", out)
    assert result.returncode == 0, result.stderr
    assert json.loads((out / "run.json").read_text())["sample"] == "custom"
    if view:
        assert len(table(out / view)) == 1
    else:
        assert (out / "coverage.tsv").exists()
        assert not (out / "alleles.tsv").exists()


def test_direct_single_end_and_effective_settings(tmp_path):
    manifest, _ = make_assay(tmp_path)
    data = json.loads(manifest.read_text())
    out = tmp_path / "single"
    result = cli("call", "-1", data["samples"][0]["r1"], "-t", data["reference"]["path"],
                 "--min-baseq", 30, "--anchor", 10, "--max-indel", 50, "-o", out)
    assert result.returncode == 0, result.stderr
    info = json.loads((out / "run.json").read_text())
    assert info["counting_unit"] == "single_reads"
    assert info["manifest"]["settings"]["min_baseq"] == 30
    assert info["manifest"]["settings"]["anchor"] == 10
    assert info["manifest"]["settings"]["max_indel"] == 50
    assert info["total_fragments"] == 5
    # Overrides go through the same validator for configuration-file runs.
    result = cli("call", manifest, "--min-baseq", 30, "-o", tmp_path / "configured_override")
    assert result.returncode == 0, result.stderr
    info = json.loads((tmp_path / "configured_override" / "run.json").read_text())
    assert info["manifest"]["settings"]["min_baseq"] == 30


@pytest.mark.parametrize("case", ["missing_r1", "missing_reference", "mixed_inputs", "invalid_quality", "multiple_samples"])
def test_direct_input_errors_before_creating_output(tmp_path, case):
    manifest, _ = make_assay(tmp_path)
    data = json.loads(manifest.read_text())
    args = direct_args(data)
    if case == "missing_r1":
        args = args[2:]
    elif case == "missing_reference":
        args = args[:-2]
    elif case == "mixed_inputs":
        args = [str(manifest), *args]
    elif case == "invalid_quality":
        args += ["--min-baseq", "99"]
    else:
        data["samples"].append({**data["samples"][0], "id": "second"})
        manifest.write_text(json.dumps(data))
        args = [str(manifest)]
    out = tmp_path / "bad"
    result = cli("call", *args, "-o", out)
    assert result.returncode == 2 and "error:" in result.stderr
    assert not out.exists()


@pytest.mark.parametrize("legacy", [False, True])
def test_slurm_script_accepts_direct_and_existing_submissions(tmp_path, legacy):
    manifest, _ = make_assay(tmp_path)
    data = json.loads(manifest.read_text())
    out = tmp_path / "job output"
    repo = Path(__file__).resolve().parents[1]
    args = [str(manifest), "input", str(out)] if legacy else [*direct_args(data), "-o", str(out)]
    env = dict(os.environ, INDEL_TOOLKIT_DIR=str(repo), SLURM_CPUS_PER_TASK="3",
               PATH=str(Path(sys.executable).parent)+os.pathsep+os.environ["PATH"], MODE="insertions")
    env.pop("MAX_PAIRS", None)
    result = subprocess.run(["bash", str(repo / "scripts" / "alleles.sbatch"), *args], env=env,
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    info = json.loads((out / "run.json").read_text())
    assert info["workers"] == 2 and info["total_fragments"] == 5
    assert info["max_pairs"] == (100000 if legacy else None)
    assert (out / "insertions.tsv").exists()


def test_recount_completed_run_without_fastqs_preserves_source(tmp_path):
    manifest, _ = make_assay(tmp_path)
    source = tmp_path / "source"
    info = run(manifest, "input", source)
    assert set(info["stage_seconds"]) == {"processing", "coverage", "summary"}
    assert all(t >= 0 for t in info["stage_seconds"].values())
    for path in info["inputs"].values():
        Path(path["path"]).unlink()
    before = (source / "fragments.sqlite3").read_bytes()
    old_info = (source / "run.json").read_bytes()
    out = tmp_path / "recount"
    result = cli("recount", source, "-o", out)
    assert result.returncode == 0, result.stderr
    assert (out / "alleles.tsv").read_bytes() == (source / "alleles.tsv").read_bytes()
    assert (source / "fragments.sqlite3").read_bytes() == before
    assert (source / "run.json").read_bytes() == old_info
    assert json.loads((out / "recount.json").read_text())["complete"]
    assert not (out / "run.json").exists()  # A recount is not a new FASTQ run.
    result = cli("recount", source, "-o", out)
    assert result.returncode == 2


@pytest.mark.parametrize("failure", ["incomplete", "wrong_reference", "counts"])
def test_recount_rejects_incomplete_or_inconsistent_source(tmp_path, failure):
    manifest, _ = make_assay(tmp_path)
    source = tmp_path / "source"
    run(manifest, "input", source)
    data = json.loads((source / "run.json").read_text())
    args = []
    if failure == "incomplete":
        data["complete"] = False
    elif failure == "wrong_reference":
        wrong = tmp_path / "wrong.fa"
        wrong.write_text(">synthetic\nACGT\n")
        args = ["-t", wrong]
    else:
        data["total_fragments"] += 1
    (source / "run.json").write_text(json.dumps(data))
    out = tmp_path / "bad_recount"
    result = cli("recount", source, "-o", out, *args)
    assert result.returncode == 2 and not out.exists()


def test_summary_failure_preserves_processing_timings_and_coverage(tmp_path, monkeypatch):
    import indel_toolkit.pipeline as pipeline
    manifest, _ = make_assay(tmp_path)
    out = tmp_path / "failed_summary"

    def fail(*args):
        assert (out / "coverage.tsv").exists()
        assert (out / "unresolved.tsv").exists()
        raise RuntimeError("interrupted summary")

    monkeypatch.setattr(pipeline, "summarize", fail)
    with pytest.raises(RuntimeError, match="interrupted summary"):
        run(manifest, "input", out)
    info = json.loads((out / "run.json").read_text())
    assert not info["complete"] and info["phase"] == "summarizing"
    assert info["total_fragments"] == 5
    assert info["stage_seconds"]["processing"] >= 0
