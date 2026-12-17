"""Exact weighted pair counts without repeating fragment joins for every allele.

Each pair contributes the union of its interval predicates, not the union of
its covered bases: overlapping mates must not manufacture a spanning read.
Signed endpoint points represent that union. Offline dominance queries then
count all allele windows with one sweep per category and a Fenwick tree.
"""
from array import array
from collections import Counter
from functools import lru_cache
import json

from .alleles import Edit, allele_id, bounds


def maximal_spans(spans):
    """Remove duplicate/contained spans without joining adjacent intervals."""
    result = []
    for start, end in sorted(spans, key=lambda x: (x[0], -x[1])):
        if not result or end > result[-1][1]:
            result.append((start, end))
    return result


def signed_points(spans):
    """Union of a<=x,b>=y predicates, including queries spanning a mate gap.

    Maximal spans have strictly increasing starts and ends. Their eligible
    predicates form one contiguous run. Subtracting adjacent intersections
    therefore leaves exactly one vote whenever that run is nonempty.
    Negative points with start>end are intentional (for overlap queries).
    """
    spans = maximal_spans(spans)
    for i, (start, end) in enumerate(spans):
        yield start, end, 1
        if i:
            yield start, spans[i-1][1], -1


class Fenwick:
    def __init__(self, reference_length):
        self.tree = array("q", [0]) * (reference_length + 2)
        self.total = 0

    def add(self, end, weight):
        self.total += weight
        i = end + 1
        while i < len(self.tree):
            self.tree[i] += weight
            i += i & -i

    def at_least(self, end):
        # Prefix sum over endpoint coordinates strictly less than end.
        i = max(0, min(end, len(self.tree)-1))
        below = 0
        while i:
            below += self.tree[i]
            i -= i & -i
        return self.total - below


def prepare_counts(connection, reference, settings, designs, progress=None):
    """Create rebuildable, disk-backed TEMP statistics; leave fragments intact."""
    connection.execute("PRAGMA temp_store=FILE")
    connection.executescript("""
        DROP TABLE IF EXISTS temp.count_alleles;
        DROP TABLE IF EXISTS temp.count_points;
        DROP TABLE IF EXISTS temp.count_windows;
        CREATE TEMP TABLE count_alleles (
            id TEXT PRIMARY KEY, edits TEXT NOT NULL, start INTEGER, end INTEGER,
            alt INTEGER, ar INTEGER, au INTEGER, am INTEGER, fwd INTEGER, rev INTEGER);
        CREATE TEMP TABLE count_points (
            category INTEGER, start INTEGER, end INTEGER, n INTEGER,
            PRIMARY KEY(category,start,end)) WITHOUT ROWID;
        CREATE TEMP TABLE count_windows (
            start INTEGER, end INTEGER, r INTEGER DEFAULT 0,
            u INTEGER DEFAULT 0, m INTEGER DEFAULT 0,
            PRIMARY KEY(start,end)) WITHOUT ROWID;
    """)
    upsert = """INSERT INTO count_alleles VALUES (?,?,?,?,?,?,?,?,?,?)
        ON CONFLICT(id) DO UPDATE SET alt=alt+excluded.alt, ar=ar+excluded.ar,
        au=au+excluded.au, am=am+excluded.am, fwd=fwd+excluded.fwd, rev=rev+excluded.rev"""

    @lru_cache(maxsize=10000)
    def describe(edits):
        start, end = bounds(reference, edits)
        return allele_id(edits), json.dumps([e.as_list() for e in edits]), start, end

    for _, edits in designs:
        connection.execute(upsert, (*describe(edits), 0, 0, 0, 0, 0, 0))
    points, supports = Counter(), {}

    def flush():
        connection.executemany("""INSERT INTO count_points VALUES (?,?,?,?)
            ON CONFLICT(category,start,end) DO UPDATE SET n=n+excluded.n""",
                               ((*key, n) for key, n in points.items() if n))
        connection.executemany(upsert, supports.values())
        connection.commit()
        points.clear()
        supports.clear()

    for row_number, (signature, n) in enumerate(connection.execute("SELECT signature,n FROM fragments"), 1):
        fragment = json.loads(signature)
        ref, call, mapped = (fragment[key] for key in ("ref", "call", "mapped"))
        # A callable/reference span must lie inside an observed mapped span.
        # This ensures containment of an allele window implies event overlap.
        for a, b in (*mapped, *ref, *call):
            if not 0 <= a <= b <= len(reference):
                raise ValueError("Out-of-range fragment interval")
        if any(not any(a <= x and b >= y for a, b in mapped) for x, y in (*ref, *call)):
            raise ValueError("Callable/reference interval outside mapped spans")
        if type(n) is not int or n < 1:
            raise ValueError("Invalid fragment multiplicity")
        union = ref + call
        for category, spans in enumerate((ref, union, mapped)):
            for a, b, sign in signed_points(spans):
                points[category, a, b] += sign*n
        orientation = fragment["orientations"][0] if fragment["orientations"] else "?"
        seen = set()
        for raw in fragment["alleles"]:
            edits = tuple(Edit(*e) for e in raw)
            aid, encoded, start, end = describe(edits)
            if aid in seen:
                continue
            seen.add(aid)
            lo, hi = start-settings.anchor, end+settings.anchor
            ar = any(a <= lo and b >= hi for a, b in ref)
            au = any(a <= lo and b >= hi for a, b in union)
            am = any(a <= end and b >= start for a, b in mapped)
            row = supports.setdefault(aid, [aid, encoded, start, end, 0, 0, 0, 0, 0, 0])
            for column, value in enumerate((1, ar, au, am, orientation == "+", orientation == "-"), 4):
                row[column] += n*value
        if row_number % 10000 == 0 or len(points) >= 100000:
            flush()
        if progress and row_number % 100000 == 0:
            progress(f"Aggregated {row_number:,} distinct fragment signatures")
    flush()
    connection.execute("INSERT OR IGNORE INTO count_windows(start,end) SELECT start,end FROM count_alleles")
    connection.execute("CREATE INDEX temp.count_windows_end ON count_windows(end,start)")
    connection.commit()
    for category, column in enumerate(("r", "u", "m")):
        if progress:
            progress(f"Counting {'reference' if category == 0 else 'callable' if category == 1 else 'overlapping'} pairs")
        points_cursor = iter(connection.execute(
            "SELECT start,end,n FROM count_points WHERE category=? AND n!=0 ORDER BY start,end", (category,)))
        point = next(points_cursor, None)
        tree = Fenwick(len(reference))
        order = "end,start" if category == 2 else "start,end"
        updates = []
        for start, end in connection.execute(f"SELECT start,end FROM count_windows ORDER BY {order}"):
            x, y = (end, start) if category == 2 else (start-settings.anchor, end+settings.anchor)
            while point is not None and point[0] <= x:
                tree.add(point[1], point[2])
                point = next(points_cursor, None)
            updates.append((tree.at_least(y), start, end))
            if len(updates) == 10000:
                connection.executemany(f"UPDATE count_windows SET {column}=? WHERE start=? AND end=?", updates)
                updates.clear()
        connection.executemany(f"UPDATE count_windows SET {column}=? WHERE start=? AND end=?", updates)
        connection.commit()


def counted_alleles(connection):
    """Original support precedence: alternate, reference, other, unresolved."""
    query = """SELECT a.id,a.edits,a.alt,a.ar,a.au,a.am,a.fwd,a.rev,w.r,w.u,w.m
        FROM count_alleles a JOIN count_windows w ON a.start=w.start AND a.end=w.end
        ORDER BY a.id"""
    for aid, raw, alt, ar, au, am, fwd, rev, r, u, m in connection.execute(query):
        # U = R union C. Each subtraction removes support counted in a higher
        # priority class; a fragment is never counted twice at the same allele.
        counts = dict(alternate=alt, reference=r-ar, other=u-r-au+ar,
                      unresolved=m-u-am+au, forward=fwd, reverse=rev)
        if min(counts.values()) < 0:
            raise ValueError("Inconsistent fragment counts")
        yield aid, raw, counts
