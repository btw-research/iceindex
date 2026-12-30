"""Exhaust the W_x = W_y = -16 slice of the 128-water cell.

The enumeration uses only ih2.json. Rank checks cover the independently
generated states and cannot exclude duplicate ranks elsewhere in the index.
"""

import json
import os
from collections import Counter
from importlib.resources import files
from itertools import product
from math import comb

import numpy as np
import pytest
from iceindex import Index, population


def _seed(edges):
    """Match every bond to one of the two donor slots at its tail."""
    # Each cut has capacity 16. Attaining -16 fixes every crossing bond.
    for axis in (2, 3):
        assert sum(abs(edge[axis]) for edge in edges) == 16
    choices = []
    for u, v, dx, dy, _ in edges:
        assert not (dx and dy)
        if dx or dy:
            tail = u if dx + dy < 0 else v
            choices.append((tail,))
        else:
            choices.append((u, v))

    # An augmenting path can move earlier bonds to make room for this one.
    occupied = {}

    def place(i, visited):
        for tail in choices[i]:
            for slot in ((tail, 0), (tail, 1)):
                if slot in visited:
                    continue
                visited.add(slot)
                if slot not in occupied or place(occupied[slot], visited):
                    occupied[slot] = i
                    return True
        return False

    for i in range(len(edges)):
        if not place(i, set()):
            raise AssertionError(f"no donor slot for bond {i}")
    state = np.zeros(len(edges), dtype=bool)
    for (tail, _), i in occupied.items():
        state[i] = tail == edges[i][0]
    return state


def _rings(n, edges, state):
    """Two balanced orientations differ by directed cycles of free bonds."""
    free = []
    reach = [{v} for v in range(n)]
    for i, (u, v, dx, dy, _) in enumerate(edges):
        if not (dx or dy):
            a, b = (u, v) if state[i] else (v, u)
            free.append((a, b, i))
            reach[a].add(b)

    # Transitive closure. A cycle stays in one mutually reachable component.
    for k in range(n):
        for targets in reach:
            if k in targets:
                targets.update(reach[k])
    remaining = set(range(n))
    while remaining:
        v = next(iter(remaining))
        component = {u for u in reach[v] if v in reach[u]}
        remaining -= component
        if len(component) > 1:
            ring = [i for a, b, i in free if a in component and b in component]
            # Strong connectivity and one edge per vertex imply a single ring.
            assert len(ring) == len(component) == 8
            z = sum(edges[i][4] if state[i] else -edges[i][4] for i in ring)
            assert abs(z) == 1
            yield ring


@pytest.mark.skipif(os.getenv("ICE_LARGE") != "1", reason="set ICE_LARGE=1")
def test_extreme_slice():
    path = files("iceindex").joinpath("data").joinpath("ih2.json")
    cell = json.loads(path.read_text(encoding="utf-8"))
    n, edges = cell["n"], cell["edges"]
    assert (n, len(edges)) == (128, 256)
    assert all(u < v for u, v, *_ in edges)
    degree = Counter(v for edge in edges for v in edge[:2])
    assert degree == dict.fromkeys(range(n), 4)
    start = _seed(edges)
    rings = list(_rings(n, edges, start))
    assert len(rings) == 8

    box = Index(2)
    assert box.bonds.tolist() == edges
    shifts = np.asarray(edges)[:, 2:]
    ranks = set()
    counts = Counter()
    for flips in product((False, True), repeat=len(rings)):
        state = start.copy()
        for ring, flip in zip(rings, flips):
            state[ring] ^= flip
        tails = [u if bit else v for bit, (u, v, *_) in zip(state, edges)]
        assert Counter(tails) == dict.fromkeys(range(n), 2)
        winding = tuple((2 * state - 1) @ shifts)
        counts[winding] += 1
        rank = box.rank(state)
        assert 0 <= rank < box.size and rank not in ranks
        ranks.add(rank)
        assert np.array_equal(box.unrank(rank), state)
        assert tuple(box.winding(state)) == winding

    assert len(ranks) == 256
    assert counts == {(-16, -16, 2 * k - 8): comb(8, k) for k in range(9)}
    assert counts == {w: c for w, c in population(2).items() if w[:2] == (-16, -16)}
