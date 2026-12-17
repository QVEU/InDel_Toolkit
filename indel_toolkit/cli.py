"""Command-line interface for the shared experimental caller."""
import argparse
import csv
import json
from pathlib import Path
import sqlite3
import sys
from . import __version__
from .manifest import initialize, load_manifest
from .pipeline import run
from .exports import compare, export_counts
from .recount import recount


def main(argv=None):
    parser = argparse.ArgumentParser(description="Shared insertion/deletion DNA caller for fragmented amplicons (experimental).")
    parser.add_argument("--version", action="version", version=__version__)
    sub = parser.add_subparsers(dest="command", required=True)
    init = sub.add_parser("init", help="Create a provisional JSON manifest; never infer unknown primers/CDS/designs")
    init.add_argument("-t", "--reference", required=True)
    init.add_argument("-1", "--r1")
    init.add_argument("-2", "--r2")
    init.add_argument("--sample", default="sample")
    init.add_argument("--candidate-insert", help="Provenance only until the complete design is verified")
    init.add_argument("-o", "--output", required=True)
    validate = sub.add_parser("validate", help="Validate a manifest and report unknown assay metadata")
    validate.add_argument("manifest")
    for command in ("audit", "call", "insertions", "deletions"):
        p = sub.add_parser(command, help="Coverage audit" if command == "audit" else "Call all alleles using the shared core")
        p.add_argument("manifest", nargs="?", help="Optional JSON configuration, instead of -1/-2/-t")
        p.add_argument("-1", "--r1", help="R1 FASTQ, optionally gzip compressed")
        p.add_argument("-2", "--r2", help="R2 FASTQ; omit for single-end reads")
        p.add_argument("-t", "--reference", help="Reference FASTA")
        p.add_argument("--sample", help="Optional label; defaults to the R1 filename or the only configured sample")
        p.add_argument("-o", "--output", required=True, help="New output directory (existing directories are rejected)")
        p.add_argument("--workers", type=int, default=1)
        p.add_argument("--batch-size", type=int, default=1000)
        p.add_argument("--max-pairs", type=int)
        p.add_argument("--evidence-limit", type=int, default=10000, help="First nonreference records saved; 0 means all")
        p.add_argument("--hash-inputs", action="store_true", help="Hash original FASTQ files in an additional I/O pass")
        p.add_argument("--min-baseq", type=int, help="Minimum base quality (default: 25; overrides configuration)")
        p.add_argument("--anchor", type=int, help="Required flanking bases per side (default: 12; overrides configuration)")
        p.add_argument("--max-indel", type=int, help="Maximum indel length (default: 100; overrides configuration)")
    rec = sub.add_parser("recount", help="Rebuild allele counts from a completed run without reading FASTQs")
    rec.add_argument("run", help="Completed calling run directory")
    rec.add_argument("-o", "--output", required=True, help="New directory for alleles.tsv and recount.json")
    rec.add_argument("-t", "--reference", help="Reference path override; must match the recorded sequence checksum")
    export = sub.add_parser("export-counts", help="Long count table with explicit missingness and sample relationships")
    export.add_argument("runs", nargs="+")
    export.add_argument("-o", "--output", required=True)
    comp = sub.add_parser("compare", help="Descriptive input/selected frequency ratios with censoring; not fitness inference")
    comp.add_argument("--input", required=True)
    comp.add_argument("--selected", required=True)
    comp.add_argument("--min-input", type=int, default=10)
    comp.add_argument("-o", "--output", required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "init":
            initialize(args.output, args.reference, args.r1, args.r2, args.sample, args.candidate_insert)
            print(f"Wrote provisional manifest: {args.output}")
        elif args.command == "validate":
            data, ref, cfg, designs, warnings = load_manifest(args.manifest)
            print(json.dumps({"valid": True, "reference_length": len(ref), "warnings": warnings}, indent=2))
        elif args.command == "recount":
            print(json.dumps(recount(args.run, args.output, args.reference), indent=2))
        elif args.command == "export-counts":
            export_counts(args.runs, args.output)
        elif args.command == "compare":
            compare(args.input, args.selected, args.output, args.min_input)
        else:
            overrides = {key: getattr(args, key) for key in ("min_baseq", "anchor", "max_indel") if getattr(args, key) is not None}
            info = run(args.manifest, args.sample, args.output, args.workers, args.batch_size, args.max_pairs,
                       args.evidence_limit, args.command == "audit", args.hash_inputs,
                       reference_path=args.reference, r1=args.r1, r2=args.r2, settings_overrides=overrides)
            if args.command in ("insertions", "deletions"):
                # Filtered views preserve complex alleles as complete rows. The
                # all-allele table remains the authoritative nonduplicated output.
                with open(Path(args.output) / "alleles.tsv") as source, open(Path(args.output) / f"{args.command}.tsv", "w") as dest:
                    reader = csv.DictReader(source, delimiter="\t")
                    writer = csv.DictWriter(dest, reader.fieldnames, delimiter="\t", lineterminator="\n")
                    writer.writeheader()
                    for row in reader:
                        changes = [len(alt)-(end-start) for start, end, alt in json.loads(row["edits_json"])]
                        if any(x > 0 if args.command == "insertions" else x < 0 for x in changes):
                            writer.writerow(row)
            print(json.dumps({k: info[k] for k in ("total_fragments", "outcomes", "alleles", "seconds", "stage_seconds", "warnings")}, indent=2))
    except (ValueError, KeyError, OSError, sqlite3.Error) as exc:
        parser.exit(2, f"error: {exc}\n")


if __name__ == "__main__":
    main()
