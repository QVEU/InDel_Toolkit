"""Count export and descriptive input/selected ratios, not calibrated fitness."""
import csv
import json
import math
from pathlib import Path
from .pipeline import _write_table


def read_run(path):
    path = Path(path)
    with open(path / "run.json") as handle:
        info = json.load(handle)
    if not info.get("complete") or info.get("audit_only"):
        raise ValueError(f"Not a complete allele-calling run: {path}")
    with open(path / "alleles.tsv") as handle:
        rows = {r["allele_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    return info, rows


def compatible(runs):
    signatures = {json.dumps({"reference": info["manifest"]["reference"]["sequence_sha256"],
                              "settings": info["manifest"].get("settings", {}),
                              "masks": info["manifest"].get("primer_masks", []),
                              "targets": info["manifest"].get("target_intervals", []),
                              "architecture": info["manifest"]["architecture"],
                              "counting_unit": info["counting_unit"]}, sort_keys=True) for info, _ in runs}
    if len(signatures) != 1:
        raise ValueError("Runs differ in reference, settings, masks, targets, or counting unit")


def export_counts(run_paths, output):
    runs = [read_run(path) for path in run_paths]
    compatible(runs)
    if len({info["sample"] for info, _ in runs}) != len(runs):
        raise ValueError("Duplicate sample IDs in count export")
    alleles = sorted({a for _, rows in runs for a in rows})
    def rows():
        for aid in alleles:
            for info, table in runs:
                sample = next(s for s in info["manifest"]["samples"] if s["id"] == info["sample"])
                row = table.get(aid)
                yield {"sample": info["sample"], "allele_id": aid,
                       "alternate_pairs": row["alternate_pairs"] if row else "NA",
                       "informative_pairs": row["informative_pairs"] if row else "NA",
                       "alternate_fraction": row["alternate_fraction"] if row else "NA",
                       "status": "observed" if row and int(row["informative_pairs"]) else "unobservable" if row else "not_evaluated_in_run",
                       "stage": sample.get("stage", "unknown"), "biological_replicate": sample.get("biological_replicate"),
                       "pcr_replicate": sample.get("pcr_replicate"), "input_sample": sample.get("input_sample")}
    _write_table(output, ["sample", "allele_id", "alternate_pairs", "informative_pairs", "alternate_fraction", "status",
                          "stage", "biological_replicate", "pcr_replicate", "input_sample"], rows())


def compare(input_path, selected_path, output, min_input=10):
    if min_input < 1:
        raise ValueError("min_input must be positive")
    runs = [read_run(input_path), read_run(selected_path)]
    compatible(runs)
    (ii, it), (si, st) = runs
    selected = next(s for s in si["manifest"]["samples"] if s["id"] == si["sample"])
    source = next(s for s in ii["manifest"]["samples"] if s["id"] == ii["sample"])
    if selected.get("input_sample") != ii["sample"] or source.get("stage") != "input" or selected.get("stage") != "selected":
        raise ValueError("Manifest must identify input/selected stages and the selected sample's input_sample")
    def rows():
        for aid in sorted(it.keys() | st.keys()):
            a, b = it.get(aid), st.get(aid)
            ratio = "NA"
            if not a or not b:
                flag = "not_evaluated_in_both"
            elif not int(a["informative_pairs"]) or not int(b["informative_pairs"]):
                flag = "unobservable"
            elif int(a["alternate_pairs"]) < min_input:
                flag = "absent_or_low_input"
            elif not int(b["alternate_pairs"]):
                flag = "selected_zero_censored"
            else:
                flag = "descriptive_uncalibrated"
                ratio = math.log2(float(b["alternate_fraction"])/float(a["alternate_fraction"]))
            yield {"allele_id": aid, "input_sample": ii["sample"], "selected_sample": si["sample"],
                   "input_pairs": a["alternate_pairs"] if a else "NA", "selected_pairs": b["alternate_pairs"] if b else "NA",
                   "log2_frequency_ratio": ratio, "flag": flag}
    _write_table(output, ["allele_id", "input_sample", "selected_sample", "input_pairs", "selected_pairs", "log2_frequency_ratio", "flag"], rows())
