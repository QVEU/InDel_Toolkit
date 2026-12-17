"""Compare interval sweeps with a direct per-pair counting oracle."""
import itertools
import json
import random
import sqlite3

import pytest

from indel_toolkit.alleles import Edit, allele_id, bounds, normalize
from indel_toolkit.counting import counted_alleles, prepare_counts, signed_points
from indel_toolkit.manifest import Settings


def oracle(reference, settings, designs, fragments):
    edits_by_id = {allele_id(edits): edits for _, edits in designs}
    for fragment, _ in fragments:
        for raw in fragment["alleles"]:
            edits = tuple(Edit(*e) for e in raw)
            edits_by_id[allele_id(edits)] = edits
    answer = {}
    for aid, edits in edits_by_id.items():
        start, end = bounds(reference, edits)
        lo, hi = start-settings.anchor, end+settings.anchor
        counts = dict.fromkeys(("alternate", "reference", "other", "unresolved", "forward", "reverse"), 0)
        for f, n in fragments:
            support = any(allele_id(tuple(Edit(*e) for e in raw)) == aid for raw in f["alleles"])
            if support:
                counts["alternate"] += n
                orientation = f["orientations"][0] if f["orientations"] else "?"
                if orientation in ("+", "-"):
                    counts["forward" if orientation == "+" else "reverse"] += n
            elif any(a <= lo and b >= hi for a, b in f["ref"]):
                counts["reference"] += n
            elif any(a <= lo and b >= hi for a, b in f["call"]):
                counts["other"] += n
            elif any(a <= end and b >= start for a, b in f["mapped"]):
                counts["unresolved"] += n
        answer[aid] = counts
    return answer


def database(fragments):
    conn = sqlite3.connect(":memory:")
    conn.execute("CREATE TABLE fragments(signature TEXT PRIMARY KEY,n INTEGER)")
    conn.executemany("INSERT INTO fragments VALUES (?,?) ON CONFLICT(signature) DO UPDATE SET n=n+excluded.n",
                     ((json.dumps(f), n) for f, n in fragments))
    conn.commit()
    return conn


def test_signed_union_exhaustive_small_coordinates():
    intervals = list(itertools.combinations_with_replacement(range(5), 2))
    for spans in itertools.combinations_with_replacement(intervals, 3):
        points = list(signed_points(spans))
        for x, y in itertools.product(range(-1, 7), repeat=2):
            assert sum(n for a, b, n in points if a <= x and b >= y) == int(any(a <= x and b >= y for a, b in spans))


@pytest.mark.parametrize("seed", range(20))
def test_weighted_counts_match_direct_pair_oracle(seed):
    rng = random.Random(seed)
    reference = "".join(rng.choices("ACGT", k=50)) + "ACACACACAC" + "".join(rng.choices("ACGT", k=60))
    settings = Settings(anchor=4)
    candidates = [(normalize(reference, Edit(p, p, "AC")),) for p in (0, 15, 35, 55, 90, 120)]
    candidates += [(normalize(reference, Edit(p, p+6, "")),) for p in (1, 28, 50, 70, 114)]
    candidates += [(Edit(10, 90, "T"),), (Edit(12, 13, "N"), Edit(85, 85, "G"))]
    fragments = []
    for i in range(300):
        mapped = [sorted(rng.sample(range(121), 2)) for _ in range(rng.randrange(4))]
        ref, call = [], []
        for dest in (ref, call):
            for a, b in mapped:
                if rng.random() < .7:
                    dest.append(sorted(rng.choices(range(a, b+1), k=2)))
        alleles = [rng.choice(candidates) for _ in range(rng.randrange(3))]
        fragments.append(({"status": "allele" if alleles else "reference", "reason": "",
                           "alleles": [[e.as_list() for e in a] for a in alleles],
                           "ref": ref, "call": call, "mapped": mapped,
                           "orientations": rng.choice([[], ["+"], ["-", "+"]])}, rng.randrange(1, 30)))
    designs = [(str(i), x) for i, x in enumerate(candidates)]
    with database(fragments) as conn:
        prepare_counts(conn, reference, settings, designs)
        actual = {aid: counts for aid, _, counts in counted_alleles(conn)}
        assert actual == oracle(reference, settings, designs, fragments)
        # Rebuilds are deterministic; original sufficient statistics survive.
        prepare_counts(conn, reference, settings, designs)
        assert {aid: counts for aid, _, counts in counted_alleles(conn)} == actual
        assert conn.execute("SELECT SUM(n) FROM fragments").fetchone()[0] == sum(n for _, n in fragments)


def test_many_windows_flush_batches_and_large_multiplicities():
    reference = "A"*12000
    settings = Settings(anchor=4)
    designs = [(str(i), (Edit(i, i+1, "C"),)) for i in range(10005)]
    f = dict(alleles=[], ref=[[0, 12000]], call=[[0, 12000]], mapped=[[0, 12000]], orientations=["+"])
    with database([(f, 2**32)]) as conn:
        prepare_counts(conn, reference, settings, designs)
        rows = list(counted_alleles(conn))
        assert len(rows) == 10005
        assert all(c["reference"] == (0 if int(a.split(":")[0]) < 4 else 2**32) for a, _, c in rows)


def test_invalid_spans_fail_instead_of_inventing_denominators():
    f = dict(alleles=[], ref=[[0, 90]], call=[], mapped=[[0, 40], [50, 90]], orientations=[])
    with database([(f, 1)]) as conn, pytest.raises(ValueError, match="outside mapped"):
        prepare_counts(conn, "A"*100, Settings(), [])
