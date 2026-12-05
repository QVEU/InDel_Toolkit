#!/usr/bin/env python3
"""Held-out synthetic sequence truth. No biological error-origin labels.

Run from the repository root: python -m benchmark.alleles.benchmark -o result.json
Truth is assessed by reconstructing the full mutant sequence, not by assuming a
particular repeat breakpoint or an aligner's chosen gap decomposition.
"""
import argparse
from collections import Counter, defaultdict
import json
import random
import time
from indel_toolkit import __version__
from indel_toolkit.alignment import Mapper
from indel_toolkit.alleles import apply_edits
from indel_toolkit.manifest import Settings
from indel_toolkit.reads import Read, revcomp


def benchmark(seed=20261206, cases=200):
    rng = random.Random(seed)
    metrics = defaultdict(Counter)
    started = time.monotonic()
    for case in range(cases):
        reference = "".join(rng.choices("ACGT", k=1200))
        mapper = Mapper(reference, Settings())
        site = rng.randrange(250, 900)
        insert = "".join(rng.choices("ACGT", k=rng.choice((3, 9, 15, 30))))
        deletion = rng.choice((3, 6, 9, 30))
        start = site-rng.randrange(25, 100)
        stop = site+rng.randrange(40, 120)
        mutation = "A" if reference[site-18] != "A" else "T"
        candidates = [
            ("reference", reference[start:stop], reference),
            ("insertion", reference[start:site]+insert+reference[site:stop], reference[:site]+insert+reference[site:]),
            ("deletion", reference[start:site]+reference[site+deletion:stop+deletion], reference[:site]+reference[site+deletion:]),
            ("snp_plus_deletion", reference[start:site-18]+mutation+reference[site-17:site]+reference[site+deletion:stop+deletion],
             reference[:site-18]+mutation+reference[site-17:site]+reference[site+deletion:]),
            ("one_flank", reference[start:site]+insert, None),
        ]
        for category, sequence, truth in candidates:
            reverse = bool(case % 2)
            seq = revcomp(sequence) if reverse else sequence
            result = mapper.map(Read(str(case), seq, (35,)*len(seq)))
            metrics[category]["total"] += 1
            if result.status in ("unresolved", "unplaced", "failed_qc"):
                metrics[category]["unresolved"] += 1
                metrics[category]["reason:"+result.reason] += 1
            elif truth is None:
                metrics[category]["false_resolved_allele" if result.edits else "reference_compatible"] += 1
            elif apply_edits(reference, result.edits) == truth:
                metrics[category]["correct"] += 1
            else:
                metrics[category]["incorrect"] += 1
        # Current diagnostic motifs, each embedded in a new random context.
        segment = rng.choice(("CAAGGTGGT", "CCATGTGGT", "CCAGGTGGC", "CCAGGTTGT"))
        native = reference[:site]+segment+reference[site+9:]
        observed = reference[start:site]+"CCAGGTGGT"+reference[site+9:stop]
        result = Mapper(native, Settings()).map(Read(str(case), observed, (35,)*len(observed)))
        m = metrics["motif_created_by_snv"]
        m["total"] += 1
        if result.status == "allele" and not any(e.delta for e in result.edits):
            m["correct"] += 1
        elif result.status == "allele":
            m["false_indel"] += 1
        else:
            m["unresolved"] += 1
    negative = metrics["reference"]["total"]+metrics["motif_created_by_snv"]["total"]
    false = metrics["reference"].get("incorrect", 0)+metrics["motif_created_by_snv"].get("false_indel", 0)
    return {"version": __version__, "seed": seed, "settings": vars(Settings()), "metrics": dict(metrics),
            "negative_cases": negative, "false_indel_calls": false,
            "zero_fp_one_sided_95pct_upper_rate": 1-.05**(1/negative) if false == 0 else None,
            "seconds": time.monotonic()-started,
            "limits": ["Synthetic sequence benchmark; not experimental calibration", "Q35 uniform qualities",
                       "No PCR/chimera/adapter error model; targeted regressions test these separately where implemented",
                       "No claim that zero observed false positives extrapolates to 77 million pairs"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-o", "--output", required=True)
    parser.add_argument("--seed", type=int, default=20261206)
    parser.add_argument("--cases", type=int, default=200)
    args = parser.parse_args()
    if args.cases < 1:
        parser.error("--cases must be positive")
    results = benchmark(args.seed, args.cases)
    with open(args.output, "w") as handle:
        json.dump(results, handle, indent=2)
        handle.write("\n")
    print(json.dumps(results, indent=2))
