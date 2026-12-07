"""Bounded-memory streaming, pair-level sufficient statistics, and count exports."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import platform
import sqlite3
import sys
import time
import Bio
import numpy as np
from . import __version__
from .alignment import Mapper
from .alleles import Edit, allele_id, bounds, equivalence_end, kind, protein_annotation, vcf_allele
from .calling import call_pair
from .manifest import direct_inputs, load_manifest
from .reads import pairs

_WORKER = None


def _initialize(reference, settings, masks, targets):
    global _WORKER
    _WORKER = Mapper(reference, settings, masks, targets)


def _block(block):
    results = []
    for a, b in block:
        fragment = call_pair(_WORKER, a, b)
        for placement in fragment.placements:
            placement.observations.clear()  # Alignment coordinates retain evidence.
        results.append((a.name, fragment, a, b))
    return results


def _batches(iterator, size):
    while batch := list(itertools.islice(iterator, size)):
        yield batch


def _bounded_results(executor, batches, workers):
    """Executor.map on Python 3.12 eagerly consumes inputs; bound submissions."""
    pending = []
    for batch in batches:
        pending.append(executor.submit(_block, batch))
        if len(pending) >= 2*workers:
            yield pending.pop(0).result()
    for future in pending:
        yield future.result()


def _write_table(path, fields, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def summarize(connection, reference, settings, designs, manifest, out):
    connection.execute("CREATE TABLE alleles (id TEXT PRIMARY KEY, edits TEXT NOT NULL)")
    connection.execute("CREATE TABLE supports (allele TEXT, fragment INTEGER, orientation TEXT, PRIMARY KEY(allele, fragment))")
    connection.execute("CREATE TABLE spans (id INTEGER PRIMARY KEY, fragment INTEGER, kind INTEGER)")
    connection.execute("CREATE VIRTUAL TABLE span_bounds USING rtree(id, start, end)")
    for _, edits in designs:
        connection.execute("INSERT OR IGNORE INTO alleles VALUES (?,?)", (allele_id(edits), json.dumps([e.as_list() for e in edits])))
    for fid, signature in connection.execute("SELECT rowid,signature FROM fragments"):
        fragment = json.loads(signature)
        for raw in fragment["alleles"]:
            edits = tuple(Edit(*e) for e in raw)
            aid = allele_id(edits)
            connection.execute("INSERT OR IGNORE INTO alleles VALUES (?,?)", (aid, json.dumps(raw)))
            connection.execute("INSERT OR IGNORE INTO supports VALUES (?,?,?)", (aid, fid, fragment["orientations"][0] if fragment["orientations"] else "?"))
        for category, key in enumerate(("ref", "call", "mapped")):
            for start, end in fragment[key]:
                sid = connection.execute("INSERT INTO spans(fragment,kind) VALUES (?,?)", (fid, category)).lastrowid
                connection.execute("INSERT INTO span_bounds VALUES (?,?,?)", (sid, start, end))
    connection.execute("CREATE INDEX span_fragment ON spans(fragment)")
    connection.commit()

    def span_query(category, lo, hi, overlap=False):
        # Returning fragment IDs rather than span rows counts overlapping mates once.
        clause = "b.start <= ? AND b.end >= ?"
        params = (hi, lo) if overlap else (lo, hi)
        return ("SELECT s.fragment FROM span_bounds b JOIN spans s ON s.id=b.id "
                f"WHERE s.kind={category} AND {clause}", params)

    def total(query, params):
        return connection.execute("SELECT COALESCE(SUM(n),0) FROM fragments WHERE rowid IN (" + query + ")", params).fetchone()[0]
    fields = ["allele_id", "kind", "edits_json", "net_length_change", "equivalent_start_ranges_json",
              "design_ids", "design_status", "alternate_pairs", "reference_pairs", "other_local_allele_pairs",
              "informative_pairs", "overlapping_unresolved_pairs", "alternate_fraction", "forward_pairs", "reverse_pairs",
              "vcf_pos_1based", "vcf_ref", "vcf_alt", "protein_json"]
    # Spatial queries evaluate observed intervals; neither read counts nor nucleotide
    # coverage are substituted for junction-callable pair counts.
    with open(out / "alleles.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for aid, raw in connection.execute("SELECT id,edits FROM alleles ORDER BY id"):
            edits = tuple(Edit(*e) for e in json.loads(raw))
            start, end = bounds(reference, edits)
            lo, hi = start-settings.anchor, end+settings.anchor
            counts = Counter()
            support = "SELECT fragment FROM supports WHERE allele=?"
            counts["alternate"] = total(support, (aid,))
            ref_query, ref_params = span_query(0, lo, hi)
            call_query, call_params = span_query(1, lo, hi)
            mapped_query, mapped_params = span_query(2, start, end, overlap=True)
            counts["reference"] = total(ref_query + " EXCEPT " + support, ref_params + (aid,))
            counts["other"] = total(call_query + " EXCEPT " + ref_query + " EXCEPT " + support, call_params + ref_params + (aid,))
            counts["unresolved"] = total(mapped_query + " EXCEPT " + call_query + " EXCEPT " + ref_query + " EXCEPT " + support,
                                          mapped_params + call_params + ref_params + (aid,))
            for orientation, label in (("+", "forward"), ("-", "reverse")):
                counts[label] = total(support + " AND orientation=?", (aid, orientation))
            depth = counts["alternate"] + counts["reference"] + counts["other"]
            names = [name for name, design in designs if edits == design]
            status = "intended" if names else "unexpected"
            if not manifest.get("designs_verified"):
                status = "unverified_design"
            if manifest.get("analysis_mode") == "reference_discovery":
                status = "not_requested"
            vcf = vcf_allele(reference, edits)
            row = {"allele_id": aid, "kind": kind(edits), "edits_json": raw,
                   "net_length_change": sum(e.delta for e in edits),
                   "equivalent_start_ranges_json": json.dumps([[e.start, equivalence_end(reference, e)] for e in edits]),
                   "design_ids": ";".join(names), "design_status": status,
                   "alternate_pairs": counts["alternate"], "reference_pairs": counts["reference"],
                   "other_local_allele_pairs": counts["other"], "informative_pairs": depth,
                   "overlapping_unresolved_pairs": counts["unresolved"],
                   "alternate_fraction": counts["alternate"] / depth if depth else "NA",
                   "forward_pairs": counts["forward"], "reverse_pairs": counts["reverse"],
                   "vcf_pos_1based": vcf[0] if vcf else "NA", "vcf_ref": vcf[1] if vcf else "NA", "vcf_alt": vcf[2] if vcf else "NA",
                   "protein_json": json.dumps(protein_annotation(reference, edits, manifest.get("cds")), sort_keys=True)}
            writer.writerow(row)
    return connection.execute("SELECT COUNT(*) FROM alleles").fetchone()[0]


def run(manifest_path, sample_id, output, workers=1, batch_size=1000, max_pairs=None,
        evidence_limit=10000, audit=False, hash_inputs=False, *,
        reference_path=None, r1=None, r2=None, settings_overrides=None):
    if workers < 1 or batch_size < 1 or evidence_limit < 0 or max_pairs is not None and max_pairs < 1:
        raise ValueError("Invalid workers, batch size, evidence limit, or max pairs")
    if manifest_path is not None:
        if any(value is not None for value in (reference_path, r1, r2)):
            raise ValueError("Use either a configuration file or direct -1/-2/-t inputs, not both")
        manifest, reference, settings, designs, warnings = load_manifest(manifest_path, settings_overrides)
    else:
        manifest, reference, settings, designs, warnings = direct_inputs(reference_path, r1, r2, sample_id, settings_overrides)
    if sample_id is None and len(manifest["samples"]) == 1:
        sample_id = manifest["samples"][0]["id"]
    selected = [s for s in manifest["samples"] if s["id"] == sample_id]
    if len(selected) != 1 or not selected[0].get("r1"):
        raise ValueError("Choose --sample from the configuration, with an R1 FASTQ")
    sample = selected[0]
    out = Path(output).resolve()
    out.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    qc, overlap_counts, reasons = Counter(), Counter(), Counter()
    mapped_depth = np.zeros(len(reference)+1, dtype=np.int64)
    ref_depth = np.zeros(len(reference)+1, dtype=np.int64)
    records = 0
    raw_quality = Counter()
    evidence_written = 0
    next_progress = 100000
    provenance = {"version": __version__, "python": platform.python_version(), "biopython": Bio.__version__,
                  "numpy": np.__version__, "manifest": manifest, "sample": sample_id, "warnings": warnings,
                  "counting_unit": "read_pairs" if sample.get("r2") else "single_reads", "workers": workers,
                  "batch_size": batch_size, "max_pairs": max_pairs, "audit_only": audit,
                  "evidence_limit": evidence_limit, "evidence_sampling": "first_nonreference_records_not_random",
                  "validation_status": "experimental_un-calibrated", "inputs": {}, "command": sys.argv}
    for key in ("r1", "r2"):
        if sample.get(key):
            path = Path(sample[key])
            stat = path.stat()
            provenance["inputs"][key] = {"path": str(path), "bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns}
            if hash_inputs:
                with path.open("rb") as handle:
                    provenance["inputs"][key]["sha256"] = hashlib.file_digest(handle, "sha256").hexdigest()
    with open(out / "run.json", "w") as handle:
        json.dump(provenance | {"complete": False}, handle, indent=2)
    source = pairs(sample["r1"], sample.get("r2"))
    if max_pairs:
        source = itertools.islice(source, max_pairs)
    connection = sqlite3.connect(out / "fragments.sqlite3")
    connection.execute("CREATE TABLE fragments (signature TEXT PRIMARY KEY, n INTEGER NOT NULL)")
    connection.execute("PRAGMA journal_mode=WAL")
    executor = None
    try:
        if workers == 1:
            _initialize(reference, settings, manifest.get("primer_masks", []), manifest.get("target_intervals", []))
            blocks = map(_block, _batches(source, batch_size))
        else:
            executor = ProcessPoolExecutor(max_workers=workers, initializer=_initialize,
                                           initargs=(reference, settings, manifest.get("primer_masks", []), manifest.get("target_intervals", [])))
            blocks = _bounded_results(executor, _batches(source, batch_size), workers)
        with gzip.open(out / "evidence.jsonl.gz", "wt") as evidence:
            for block in blocks:
                signatures = Counter()
                for name, fragment, a, b in block:
                    records += 1
                    qc[fragment.status] += 1
                    overlap_counts[fragment.overlap] += 1
                    if fragment.reason:
                        reasons[fragment.reason] += 1
                    for read in (a, b):
                        if read:
                            raw_quality.update({"bases": len(read.seq), "Q30_bases": sum(q >= 30 for q in read.quals),
                                                "N_bases": read.seq.count("N"), "reads": 1})
                    signatures[json.dumps(fragment.signature(), sort_keys=True, separators=(",", ":"))] += 1
                    # Ordinary coverage is explicitly not junction-callable depth.
                    for spans, array in ((fragment.mapped_spans, mapped_depth), (fragment.ref_spans, ref_depth)):
                        merged = []
                        for left, right in sorted(spans):
                            if merged and left <= merged[-1][1]:
                                merged[-1][1] = max(merged[-1][1], right)
                            else:
                                merged.append([left, right])
                        for left, right in merged:
                            array[left] += 1
                            array[right] -= 1
                    if fragment.status != "reference" and (not evidence_limit or evidence_written < evidence_limit):
                        item = {"read_id": name, "status": fragment.status, "reason": fragment.reason,
                                "overlap": fragment.overlap, "local_alleles": [[e.as_list() for e in allele] for allele in fragment.alleles],
                                "reads": [{"sequence": r.seq, "phred": r.quals} for r in (a, b) if r],
                                "placements": [p.evidence() for p in fragment.placements]}
                        evidence.write(json.dumps(item, allow_nan=False) + "\n")
                        evidence_written += 1
                connection.executemany("INSERT INTO fragments VALUES (?,?) ON CONFLICT(signature) DO UPDATE SET n=n+excluded.n", signatures.items())
                connection.commit()
                if records >= next_progress:
                    print(f"{records:,} fragments; {qc['allele']:,} allele, {qc['unresolved']:,} unresolved", file=sys.stderr, flush=True)
                    next_progress = records + 100000
        allele_count = 0 if audit else summarize(connection, reference, settings, designs, manifest, out)
        mapped, exact = np.cumsum(mapped_depth), np.cumsum(ref_depth)
        _write_table(out / "coverage.tsv", ["position_1based", "mapped_pair_depth", "hq_reference_base_pair_depth", "primer_masked"],
                     ({"position_1based": p+1, "mapped_pair_depth": int(mapped[p]), "hq_reference_base_pair_depth": int(exact[p]),
                       "primer_masked": int(any(a <= p < b for a, b in manifest.get("primer_masks", [])))} for p in range(len(reference))))
        _write_table(out / "unresolved.tsv", ["reason", "pairs"], ({"reason": r, "pairs": n} for r, n in sorted(reasons.items())))
        provenance.update({"complete": True, "total_fragments": records, "outcomes": dict(qc),
                           "overlap": dict(overlap_counts), "read_quality": dict(raw_quality), "alleles": allele_count,
                           "evidence_records": evidence_written, "nonreference_records": records-qc["reference"],
                           "seconds": time.monotonic()-started})
        with open(out / "run.json", "w") as handle:
            json.dump(provenance, handle, indent=2)
            handle.write("\n")
        return provenance
    finally:
        if executor:
            executor.shutdown(wait=True, cancel_futures=True)
        connection.close()
