#!/usr/bin/env python
"""Map simple in-frame deletions from SAM to a single coding template.

Patrick T. Dolan, Quantitative Virology and Evolution Unit.
Usage: smelt.py input.sam deletion_size output.tsv template.fasta [start end]
start/end are a 0-based, half-open CDS interval on the forward reference strand.
"""
import argparse
from collections import Counter
import os
from pathlib import Path
import re
import sys
import tempfile

from Bio import SeqIO
from Bio.Seq import Seq

CIGAR = re.compile(r"([1-9][0-9]*)([MIDNSHP=X])")
REF_OPS = frozenset("MDN=X")
READ_OPS = frozenset("MIS=X")


class InputError(ValueError):
    """Invalid input, reported without a traceback by the CLI."""


def parse_cigar(cigar):
    """Parse all SAM operations, rejecting partial or malformed parses."""
    parts = CIGAR.findall(cigar)
    if not parts or "".join(n + op for n, op in parts) != cigar:
        raise InputError("invalid CIGAR: " + cigar)
    return [(int(n), op) for n, op in parts]


def posParse(cigarList, delSize):
    """0-based reference offsets of target deletions; all reference ops count."""
    offset, hits = 0, []
    for length, op in parse_cigar("".join(cigarList)):
        if op == "D" and length == int(delSize):
            hits.append(offset)
        if op in REF_OPS:
            offset += length
    return hits


def read_template(path):
    records = list(SeqIO.parse(path, "fasta"))
    if len(records) != 1 or not records[0].seq:
        raise InputError("template FASTA must contain exactly one nonempty record")
    record = records[0]
    sequence = str(record.seq).upper()
    if set(sequence) - set("ACGTN"):
        raise InputError("template must contain only A/C/G/T/N bases")
    return record.id, sequence


def project_read(sequence, operations, ref_start, lo, hi):
    """Project aligned bases into [lo, hi), tracking deletions and complex events.

    SAM SEQ is already in alignment orientation, including FLAG 0x10 records.
    """
    r, q = ref_start, 0
    bases, deletions = [], []
    complex_event = False
    for length, op in operations:
        if op in "M=X":
            a, b = max(r, lo), min(r + length, hi)
            if a < b:
                bases.append(sequence[q + a - r:q + b - r])
        elif op == "I" and lo <= r < hi:
            complex_event = True
        elif op in "DN" and r < hi and r + length > lo:
            if op == "N" or r < lo or r + length > hi:
                complex_event = True
            else:
                deletions.append((r, length))
        if op in REF_OPS:
            r += length
        if op in READ_OPS:
            q += length
    return "".join(bases), deletions, complex_event


def peptide_deletion(reference, peptide, size):
    """Leftmost contiguous amino-acid deletion that exactly explains the peptide.

    Repeated residues are left-normalized. Additional amino-acid changes and
    ambiguous translations are excluded rather than forced into deletion calls.
    """
    if len(reference) - len(peptide) != size or "X" in reference + peptide:
        return None
    # Matching prefix/suffix bounds avoid quadratic string copies.
    prefix = 0
    while prefix < len(peptide) and reference[prefix] == peptide[prefix]:
        prefix += 1
    suffix = len(peptide)
    while suffix > 0 and reference[suffix - 1 + size] == peptide[suffix - 1]:
        suffix -= 1
    return suffix if suffix <= prefix else None


def map_record(fields, template_name, template, size, start, end):
    """Return (output_fields or None, accounting_status) for one SAM record."""
    if len(fields) < 11:
        raise InputError("SAM alignment has fewer than 11 columns")
    try:
        flag, pos = int(fields[1]), int(fields[3])
    except ValueError as exc:
        raise InputError("SAM FLAG and POS must be integers") from exc
    if flag & (4 | 256 | 2048):
        return None, "unmapped_or_nonprimary"
    if fields[2] != template_name:
        return None, "other_reference"
    if pos < 1 or fields[9] == "*":
        raise InputError("mapped alignment requires POS >= 1 and a SEQ")
    operations = parse_cigar(fields[5])
    sequence = fields[9].upper()
    if set(sequence) - set("ACGTN"):
        raise InputError("SAM SEQ must contain only A/C/G/T/N bases")
    if sum(n for n, op in operations if op in READ_OPS) != len(sequence):
        raise InputError("CIGAR query length differs from SEQ length")
    if fields[10] != "*" and len(fields[10]) != len(sequence):
        raise InputError("SAM SEQ and QUAL lengths differ")
    r0 = pos - 1
    r1 = r0 + sum(n for n, op in operations if op in REF_OPS)
    if r1 > len(template):
        raise InputError("alignment extends beyond the template")
    if not any(op == "D" and n == size for n, op in operations):
        return None, "no_simple_target_deletion"
    # Use only full codons covered by the alignment and inside the selected CDS.
    lo, hi = max(r0, start), min(r1, end)
    lo += (start - lo) % 3
    hi -= (hi - start) % 3
    if lo >= hi:
        return None, "outside_cds"
    query, deletions, complex_event = project_read(sequence, operations, r0, lo, hi)
    if complex_event or len(deletions) != 1 or deletions[0][1] != size:
        return None, "no_simple_target_deletion"
    if len(query) % 3:
        return None, "peptide_not_supported"
    reference = str(Seq(template[lo:hi]).translate())
    peptide = str(Seq(query).translate())
    aa = peptide_deletion(reference, peptide, size // 3)
    if aa is None:
        return None, "peptide_not_supported"
    codons = [lo + 3 * i for i in range(aa, aa + size // 3)]
    result = fields[:11] + [str(deletions[0][0] + 1), reference, peptide,
                           str(codons), str(codons[0])]
    return result, "called"


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input", help="SAM aligned to the template (not BAM)")
    parser.add_argument("deletion_size", type=int, help="nt length; a positive multiple of 3")
    parser.add_argument("output", help="output TSV (no header; 16 columns)")
    parser.add_argument("template", help="single-record FASTA used for alignment")
    parser.add_argument("start", type=int, nargs="?", help="0-based first coding base")
    parser.add_argument("end", type=int, nargs="?", help="0-based exclusive CDS end")
    args = parser.parse_args(argv)
    if args.deletion_size <= 0 or args.deletion_size % 3:
        parser.error("deletion_size must be a positive multiple of 3")
    if (args.start is None) != (args.end is None):
        parser.error("provide both start and end, or neither")
    return args


def run(args):
    name, template = read_template(args.template)
    start, end = args.start, args.end
    if start is None:
        start, end = 1, len(template)
        print("WARNING: no CDS interval supplied; using the legacy translation frame "
              "(0-based start=1). Supply start and end for other coding sequences.", file=sys.stderr)
    if not 0 <= start < end <= len(template):
        raise InputError("CDS interval must satisfy 0 <= start < end <= template length")
    output = Path(args.output)
    if output.resolve() in (Path(args.input).resolve(), Path(args.template).resolve()):
        raise InputError("output must differ from the SAM and template paths")
    counts = Counter()
    temp_path = None
    try:
        with open(args.input) as source:
            output.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(mode="w", dir=output.parent, delete=False) as dest:
                temp_path = dest.name
                for line_no, line in enumerate(source, 1):
                    if line.startswith("@"):
                        continue
                    fields = line.rstrip("\r\n").split("\t")
                    try:
                        row, status = map_record(fields, name, template, args.deletion_size, start, end)
                    except InputError as exc:
                        raise InputError("{} at SAM line {}".format(exc, line_no)) from exc
                    counts["total_records"] += 1
                    counts[status] += 1
                    if row:
                        dest.write("\t".join(row) + "\n")
        os.replace(temp_path, output)
        temp_path = None
    finally:
        if temp_path is not None:
            os.unlink(temp_path)
    print("CDS interval (0-based, end exclusive): {}:{}".format(start, end))
    for status in ("total_records", "called", "unmapped_or_nonprimary", "other_reference",
                   "outside_cds", "no_simple_target_deletion", "peptide_not_supported"):
        print("{}\t{}".format(status, counts[status]))
    print("Wrote {}".format(output))
    return counts


def main(argv=None):
    args = parse_args(argv)
    try:
        return run(args)
    except (InputError, OSError) as exc:
        sys.exit("ERROR: " + str(exc))


if __name__ == "__main__":
    main()
