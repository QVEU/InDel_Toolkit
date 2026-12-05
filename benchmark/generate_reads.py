#!/usr/bin/env python
"""Generate a reproducible SAM for timing Smelt (standard library only).

5% of alignments contain a 3-nt deletion, with no sequence errors. The template
uses the legacy frame (0-based start 1), allowing old/new CLI timing comparisons.
"""
import argparse
from pathlib import Path
import random


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--reads", type=int, default=100000)
    parser.add_argument("--seed", type=int, default=11)
    args = parser.parse_args()
    if args.reads < 1:
        parser.error("--reads must be positive")
    rng = random.Random(args.seed)
    template = "".join(rng.choice("ACGT") for _ in range(5000))
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "template.fasta").write_text(">template\n" + template + "\n")
    with (args.out / "reads.sam").open("w") as sam:
        sam.write("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:template\tLN:5000\n")
        for i in range(args.reads):
            start = 1 + 3 * rng.randrange(1500)
            if i % 20 == 0:
                sequence = template[start:start + 60] + template[start + 63:start + 153]
                cigar = "60M3D90M"
            else:
                sequence, cigar = template[start:start + 150], "150M"
            row = ["read" + str(i), "0", "template", str(start + 1), "60", cigar,
                   "*", "0", "0", sequence, "I" * len(sequence)]
            sam.write("\t".join(row) + "\n")
    print("{} records; {} target deletions".format(args.reads, (args.reads + 19) // 20))


if __name__ == "__main__":
    main()
