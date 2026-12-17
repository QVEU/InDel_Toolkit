"""Synthetic summary-only benchmark; optionally compare an older pipeline.py.

PYTHONPATH=. python benchmark/alleles/counting.py --output /tmp/count-bench \
    --legacy-module /tmp/old_pipeline.py
The inputs are weighted fragment signatures, not simulated FASTQs or a claim
about experimental accuracy. SQLite input creation is excluded from timings.
"""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import random
import shutil
import sqlite3
import time

from indel_toolkit.alleles import Edit, normalize
from indel_toolkit.manifest import Settings
from indel_toolkit.pipeline import summarize


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--output", required=True)
    p.add_argument("--legacy-module")
    p.add_argument("--signatures", type=int, default=50000)
    p.add_argument("--alleles", type=int, default=500)
    p.add_argument("--seed", type=int, default=20261217)
    args = p.parse_args()
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=False)
    rng = random.Random(args.seed)
    reference = "".join(rng.choices("ACGT", k=10723))
    designs = []
    for i, position in enumerate(rng.sample(range(6200, 9900), args.alleles)):
        edit = Edit(position, position, "CCAGGTGGT") if i % 2 else Edit(position, position+6, "")
        designs.append((str(i), (normalize(reference, edit),)))
    source = out / "input.sqlite3"
    with sqlite3.connect(source) as conn:
        conn.execute("CREATE TABLE fragments(signature TEXT PRIMARY KEY,n INTEGER)")
        for i in range(args.signatures):
            a = rng.randrange(6000, 10000)
            b = a + rng.randrange(30, 300)
            mapped = [[a, a+150], [b, b+150]]
            category = rng.random()
            ref = mapped if category > .15 else []
            call = mapped if category > .12 else []
            alleles = []
            if .12 < category <= .15:
                design = rng.choice(designs)[1]
                # Include support outside its full callable window to exercise
                # the same support precedence as the original SQL.
                alleles = [[e.as_list() for e in design]]
            f = dict(status="allele" if alleles else "reference" if ref else "unresolved",
                     reason="", alleles=alleles, ref=ref, call=call, mapped=mapped,
                     orientations=["+", "-"] if i % 2 else ["-", "+"])
            conn.execute("INSERT INTO fragments VALUES (?,?) ON CONFLICT(signature) DO UPDATE SET n=n+excluded.n",
                         (json.dumps(f, sort_keys=True), rng.randrange(1, 21)))
    implementations = {"optimized": summarize}
    if args.legacy_module:
        spec = importlib.util.spec_from_file_location("indel_toolkit._legacy_pipeline", args.legacy_module)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        implementations["legacy"] = module.summarize
    result = {"seed": args.seed, "requested_signatures": args.signatures, "requested_alleles": args.alleles,
              "sqlite": sqlite3.sqlite_version, "seconds": {}, "sha256": {}}
    with sqlite3.connect(source) as conn:
        result["distinct_signatures"], result["weighted_pairs"] = conn.execute("SELECT COUNT(*),SUM(n) FROM fragments").fetchone()
    for name, method in implementations.items():
        target = out / name
        target.mkdir()
        shutil.copyfile(source, target / "fragments.sqlite3")
        with sqlite3.connect(target / "fragments.sqlite3") as conn:
            started = time.perf_counter()
            result["alleles"] = method(conn, reference, Settings(), designs, {}, target)
            result["seconds"][name] = time.perf_counter()-started
        result["sha256"][name] = hashlib.sha256((target / "alleles.tsv").read_bytes()).hexdigest()
    result["identical_tables"] = len(set(result["sha256"].values())) == 1
    (out / "benchmark.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))
    if not result["identical_tables"]:
        raise SystemExit("Count tables differ")


if __name__ == "__main__":
    main()
