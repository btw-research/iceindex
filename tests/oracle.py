#!/usr/bin/env python3
"""An independent, deliberately small exact reference. Standard library only."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path

RING = (0, 4, 5, 9, 2, 12)
ZERO = (0, 0, 0)
AXES = (9, 8, 12)  # 18 times (1/2,4/9,2/3), corresponding to GenIce file axes


def load(path):
    raw = json.loads(Path(path).read_text())
    n = raw["n"]
    bonds = [tuple(e) for e in raw["edges"]]
    if type(n) != int or n <= 0 or n > 1_000_000 or len(bonds) != 2 * n:
        raise ValueError("expected a nonempty quartic graph")
    seen = set()
    degree = [0] * n
    for edge in bonds:
        u, v, _x, _y, _z = edge
        if any(type(t) != int for t in edge) or not 0 <= u < v < n or (u, v) in seen:
            raise ValueError(f"invalid or repeated edge {edge}")
        seen.add((u, v))
        degree[u] += 1
        degree[v] += 1
    if set(degree) != {4}:
        raise ValueError("degree mismatch")
    return n, bonds


def enumerate_ice(n, bonds):
    """Every orientation with two incoming bonds per vertex, represented once."""
    if n > 24:
        raise ValueError("the independent exhaustive path is for small cells only")
    higher = [[] for _ in range(n)]
    for k, (i, j, *_) in enumerate(bonds):
        higher[i].append((k, j))
    incoming = [0] * n

    def visit(i, mask):
        if i == n:
            yield mask
            return
        pairs = higher[i]
        outgoing = len(pairs) + incoming[i] - 2
        if not 0 <= outgoing <= len(pairs):
            return
        for outs in combinations(pairs, outgoing):
            if any(incoming[j] == 2 for _, j in outs):
                continue
            new = mask
            for k, j in outs:
                incoming[j] += 1
                new |= 1 << k
            yield from visit(i + 1, new)
            for _, j in outs:
                incoming[j] -= 1

    yield from visit(0, 0)


def signed(axis, bonds):
    pos = neg = 0
    for k, edge in enumerate(bonds):
        c = edge[axis + 2]
        if c == 1:
            pos |= 1 << k
        elif c == -1:
            neg |= 1 << k
        elif c:
            raise ValueError("need single-cell image shifts")
    return pos, neg, neg.bit_count() - pos.bit_count()


def winding_map(bonds):
    axes = [signed(i, bonds) for i in range(3)]

    def winding(mask):
        return tuple(
            c + 2 * ((mask & p).bit_count() - (mask & q).bit_count())
            for p, q, c in axes
        )

    return winding


def ring_map(bonds, ring=RING):
    if len(set(ring)) != len(ring) or len(ring) < 3:
        raise ValueError("not a simple cycle")
    idx = {e[:2]: k for k, e in enumerate(bonds)}
    selected = positive = 0
    shift = [0, 0, 0]
    for i, j in zip(ring, ring[1:] + ring[:1]):
        k = idx[min(i, j), max(i, j)]
        bit = 1 << k
        for a in range(3):
            shift[a] += (1 if i < j else -1) * bonds[k][a + 2]
        selected |= bit
        if i < j:
            positive |= bit
    if any(shift):
        raise ValueError("the ring winds across the cell")

    def result(mask):
        return (
            1
            if mask & selected == positive
            else -1
            if mask & selected == selected ^ positive
            else 0
        )

    return result


def score(v):
    """54 times the cell statistic at replication one."""
    return sum(w * x * x for w, x in zip(AXES, v, strict=True))


def reference(bonds):
    winding = winding_map(bonds)
    ring = ring_map(bonds)
    rows = {m: (winding(m), ring(m)) for m in enumerate_ice(16, bonds)}
    bins = Counter(v for v, _ in rows.values())
    if len(rows) != 2970 or len(bins) != 85 or bins[ZERO] != 380:
        raise ArithmeticError("reference mismatch")
    all_ones = (1 << len(bonds)) - 1
    for m, (v, r) in rows.items():
        if rows[m ^ all_ones] != (tuple(-x for x in v), -r):
            raise ArithmeticError("edge reversal")
    return rows


def moments(data):
    size = sum(data.values())
    return [
        Fraction(sum(v[a] * v[b] * c for v, c in data.items()), size)
        for a in range(3)
        for b in range(a, 3)
    ]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "fixture",
        type=Path,
        nargs="?",
        default=Path(__file__).resolve().parents[1] / "src" / "iceindex" / "data" / "ih1.json",
    )
    cli.add_argument("--write", type=Path)
    opts = cli.parse_args()
    n, bonds = load(opts.fixture)
    if n != 16:
        cli.error("expected the GenIce 1h single-cell fixture")
    rows = reference(bonds)
    sectors = Counter(v for v, _ in rows.values())
    counts = Counter((v == ZERO, r) for v, r in rows.values())
    print("States", len(rows), "sectors", len(sectors), "zero", sectors[ZERO])
    print("Moments (xx xy xz yy yz zz)", *moments(sectors))
    print(
        "Eq. 8, uniform reference",
        Fraction(sum(score(v) * c for v, c in sectors.items()), 54 * len(rows)),
    )
    print(
        "Directed six-ring counts",
        sum(c for (z, r), c in counts.items() if r),
        "of which zero",
        counts[True, 1] + counts[True, -1],
    )
    if opts.write:
        opts.write.write_text(
            "x,y,z,states\n"
            + "".join(f"{x},{y},{z},{c}\n" for (x, y, z), c in sorted(sectors.items()))
        )
