"""Strict streaming FASTQ and conservative quality-aware mate overlaps."""
from dataclasses import dataclass
import gzip
from itertools import zip_longest
import math
import numpy as np

_N = ord("N")
_COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(sequence):
    return sequence.translate(_COMP)[::-1]


@dataclass(frozen=True)
class Read:
    name: str
    seq: str
    quals: tuple

    def reverse(self):
        return Read(self.name, revcomp(self.seq), self.quals[::-1])


def fastq(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="ascii") as handle:
        number = 0
        while True:
            header = handle.readline()
            if not header:
                return
            number += 1
            seq = handle.readline().rstrip("\r\n").upper()
            plus = handle.readline()
            quality = handle.readline().rstrip("\r\n")
            if (not header.startswith("@") or not plus.startswith("+") or not seq
                    or len(seq) != len(quality) or set(seq) - set("ACGTN")):
                raise ValueError(f"Malformed FASTQ {path}, record {number}")
            quals = tuple(ord(c) - 33 for c in quality)
            if min(quals) < 0 or max(quals) > 93:
                raise ValueError(f"Invalid Phred+33 quality in {path}, record {number}")
            name = header[1:].split()[0]
            if name.endswith(("/1", "/2")):
                name = name[:-2]
            yield Read(name, seq, quals)


def pairs(r1, r2=None):
    if not r2:
        for read in fastq(r1):
            yield read, None
        return
    for a, b in zip_longest(fastq(r1), fastq(r2)):
        if a is None or b is None or a.name != b.name:
            raise ValueError("FASTQ mates differ in length, order, or read names")
        yield a, b


def consensus_base(a, qa, b, qb):
    if a == "N":
        return b, qb
    if b == "N":
        return a, qa
    if a != b and min(qa, qb) >= 25:
        return "N", 0
    ea, eb = 10 ** (-min(qa, 60)/10), 10 ** (-min(qb, 60)/10)
    ea, eb = min(ea, .75), min(eb, .75)
    weights = [(1-ea if x == a else ea/3) * (1-eb if x == b else eb/3) for x in "ACGT"]
    best = max(range(4), key=weights.__getitem__)
    err = max(1e-6, 1-weights[best]/sum(weights))
    return "ACGT"[best], min(60, round(-10*math.log10(err)))


def overlap_consensus(a, b, settings, mapped_offset=None):
    """Ungapped unique dovetail only. Nonoverlapping/indel-conflicting mates stay separate."""
    if b is None:
        return None, "single_end"
    b = b.reverse()
    candidates = []
    allowed = range(max(0, len(a.seq)-len(b.seq)), len(a.seq)-settings.min_overlap+1)
    offsets = allowed if mapped_offset is None else [mapped_offset] if mapped_offset in allowed else []
    offsets = np.asarray(offsets, dtype=np.intp)
    if len(offsets):
        # One vectorized pass over all offsets; row r compares a.seq[offset:] with b.seq[:length].
        n = len(a.seq)
        x = np.frombuffer(a.seq.encode() + b"\0"*n, dtype=np.uint8)
        y = np.frombuffer(b.seq[:n].encode().ljust(n, b"\0"), dtype=np.uint8)
        aa = np.lib.stride_tricks.sliding_window_view(x, n)[offsets]
        lengths = n - offsets
        valid = np.arange(n) < lengths[:, None]
        informative = ((aa != _N) & (y != _N) & valid).sum(axis=1)
        mismatch = (((aa != y) | (aa == _N)) & valid).sum(axis=1)
        for offset, length, inf, mis in zip(offsets.tolist(), lengths.tolist(), informative.tolist(), mismatch.tolist()):
            if inf >= settings.min_overlap and mis <= length * settings.max_overlap_mismatch:
                candidates.append((inf - 5*mis, offset))
    if not candidates:
        return None, "unmerged"
    candidates.sort(reverse=True)
    if len(candidates) > 1 and candidates[0][0] - candidates[1][0] < 10:
        return None, "ambiguous_overlap"
    offset = candidates[0][1]
    sequence, qualities = list(a.seq[:offset]), list(a.quals[:offset])
    conflicts = 0
    for i in range(len(a.seq)-offset):
        base, qual = consensus_base(a.seq[offset+i], a.quals[offset+i], b.seq[i], b.quals[i])
        conflicts += int(base == "N")
        sequence.append(base)
        qualities.append(qual)
    sequence.extend(b.seq[len(a.seq)-offset:])
    qualities.extend(b.quals[len(a.seq)-offset:])
    return Read(a.name, "".join(sequence), tuple(qualities)), "merged_conflict" if conflicts else "merged"
