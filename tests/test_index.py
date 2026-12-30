"""Check every small rank, including agreement with the independent bond oracle."""

import os
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from iceindex import Index, population, scaled_variance, second_moments

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oracle import enumerate_ice, winding_map


@pytest.fixture(scope="module", params=[1, 2])
def box(request, tmp_path_factory):
    r = request.param
    if r == 2 and os.environ.get("ICE_LARGE") != "1":
        pytest.skip("Set ICE_LARGE=1 to exercise the 128-molecule index.")
    return Index(r, cache=tmp_path_factory.mktemp("snap") / "index.bin")


def test_exact_statistics():
    for r, n, m, zero, x in [
        (1, 2970, 85, 380, Fraction(16784, 13365)),
        (
            2,
            389065475394799574428002,
            3553,
            17346906224742550961524,
            Fraction(772089003820050011620864, 583598213092199361642003),
        ),
    ]:
        counts = population(r)
        assert (sum(counts.values()), len(counts), counts[(0, 0, 0)]) == (n, m, zero)
        assert all(
            counts[(-a, -b, -c)] == count > 0 for (a, b, c), count in counts.items()
        )
        assert scaled_variance(r) == x
        assert all(isinstance(x, Fraction) for x in second_moments(r))
        counts.clear()
        assert population(r)
    for bad in [0, 3, -1, True, np.bool_(True), 1.2, None]:
        with pytest.raises((ValueError, TypeError)):
            Index(bad)


def test_full_reference():
    box = Index(1)
    edges = box.bonds.tolist()
    valid = set(enumerate_ice(16, edges))
    assert len(valid) == box.size == 2970
    wind = winding_map(edges)
    seen = Counter()
    for rank in range(box.size):
        s = box.unrank(rank)
        assert box.rank(s) == rank
        mask = int.from_bytes(np.packbits(s, bitorder="little"), "little")
        valid.remove(mask)
        w = tuple(box.winding(s))
        assert w == wind(mask)
        seen[w] += 1
    assert not valid and seen == population(1)


def test_bijection(box):
    for r in [0, 1, box.size // 2, box.size - 2, box.size - 1]:
        state = box.unrank(r)
        assert box.rank(state) == r
        state[0] = ~state[0]
        with pytest.raises(ValueError):
            box.rank(state)
        with pytest.raises(ValueError):
            box.winding(state)
    with pytest.raises(IndexError):
        box.unrank(box.size)
    with pytest.raises(ValueError):
        box.unrank(-1)
    actual = box.sample(400, seed=7783)
    assert actual.shape == (400, 32 * box.replication**3)
    assert np.array_equal(actual, box.sample(400, seed=7783))
    for a in actual:
        assert np.array_equal(box.unrank(box.rank(a)), a)
    assert (box.winding(~actual) == -box.winding(actual)).all()
    assert np.array_equal(
        box.winding(actual), (actual.astype(int) * 2 - 1) @ box.bonds[:, 2:]
    )
    assert np.array_equal(
        box.winding(actual[::-2]), box.winding(actual, verify=False)[::-2]
    )
    counts = box.sample(262, seed=99, zero=True)
    assert np.array_equal(counts[:7], box.sample(7, seed=99, zero=True))
    assert not np.any(box.winding(counts))
    assert box.winding(box.sample(0, seed=0)).shape == (0, 3)
    with pytest.raises(RuntimeError):
        box.sample(500, seed=5, zero=True, max_tries=0)


def test_errors(box):
    for bad in [
        np.ones(6),
        np.zeros(len(box.bonds)),
        [2] * len(box.bonds),
        [-1] * len(box.bonds),
        box.sample(2),
    ]:
        with pytest.raises(ValueError):
            box.rank(bad)
    for bad in [-1, True, False, 0.1, "1"]:
        with pytest.raises((ValueError, TypeError)):
            box.sample(bad)
    with pytest.raises(ValueError):
        box.sample(seed=2**64)
    with pytest.raises(TypeError):
        box.sample(zero="yes")
    data = box.bonds
    data[:] = 0
    assert box.bonds.any()


def test_snapshot(tmp_path):
    path = tmp_path / "small"
    a = Index(1, cache=path)
    saved = path.read_bytes()
    b = Index(1, cache=path)
    assert np.array_equal(a.sample(512, seed=5), b.sample(512, seed=5))
    with pytest.raises(ValueError):
        Index(2, cache=path)
    for broken in [b"", saved[:-1], saved + b"x", bytes([saved[0] ^ 1]) + saved[1:]]:
        path.write_bytes(broken)
        with pytest.raises(ValueError):
            Index(1, cache=path)
        assert path.read_bytes() == broken
    with pytest.raises(FileNotFoundError):
        Index(cache=tmp_path / "nonexistent" / "a")


def test_networkx(box):
    pytest.importorskip("networkx")
    g = box.digraph(box.unrank(1))
    assert len(g) == 16 * box.replication**3
    assert all(g.in_degree(a) == g.out_degree(a) == 2 for a in g)


def test_product(box):
    for zero in (False, True):
        states = box.sample(2048, seed=55601, zero=zero, method="product")
        assert np.array_equal(
            box.sample(163, seed=55601, zero=zero, method="product"), states[:163]
        )
        w = box.winding(states)
        if zero:
            assert not w.any()
        for x in states[::13]:
            assert np.array_equal(box.unrank(box.rank(x)), x)
    assert box.sample(0, method="product").shape == (0, len(box.bonds))
    with pytest.raises(RuntimeError):
        box.sample(3, zero=True, max_tries=0, method="product")
    with pytest.raises(ValueError):
        box.sample(1, method="unknown")
