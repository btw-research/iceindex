"""Validate ordered donors, seed isolation and complete file exports."""

from importlib.metadata import version
from inspect import signature
from io import BytesIO

import numpy as np
import pytest

from iceindex import GenIceBatch, GenIceReplay

nx = pytest.importorskip("networkx")
core = pytest.importorskip("genice_core")


def initial():
    # Two K4,4 graphs. A nontrivial node order exposes assumptions in
    # connected components and in splitting vertices left to right.
    g = nx.Graph()
    g.add_nodes_from(np.random.default_rng(888).permutation(16).tolist())
    for k in (0, 8):
        for u in [0, 3, 2, 1]:
            for v in [4, 6, 5, 7]:
                g.add_edge(k + u, k + v)
    return g


@pytest.mark.parametrize("periodic", [False, True])
def test_order_and_seed(periodic):
    g = initial()
    xyz = np.random.default_rng(128).random((16, 3)) if periodic else None
    h = GenIceReplay(g, xyz)
    old = np.random.get_state()
    for seed in [0, 1, 2, 7, 553, 621, 2**32 - 1]:
        args = {"first": 37 if periodic else 0}
        options = {
            "vertex_positions": xyz,
            "is_periodic_boundary": periodic,
            "dipole_optimization_cycles": args["first"],
        }
        if "seed" in signature(core.ice_graph).parameters:
            expect = core.ice_graph(g, seed=seed, **options)
        else:
            try:
                np.random.seed(seed)
                expect = core.ice_graph(g, **options)
            finally:
                np.random.set_state(old)
        result, s = h.draw(seed, stats=True, **args)
        assert s["fallback"] != h.accelerated
        assert np.array_equal(result, [expect.has_edge(i, j) for i, j in h.edges])
        other = h.draw(seed, as_graph=True, **args)
        assert list(other.nodes) == list(expect.nodes)
        assert list(other.edges) == list(expect.edges)
    after = np.random.get_state()
    assert (
        old[0] == after[0] and np.array_equal(old[1], after[1]) and old[2:] == after[2:]
    )
    g.clear()
    assert np.array_equal(result, h.draw(seed, **args))
    h._supported = False
    assert np.array_equal(result, h.draw(seed, **args))


def test_second_stage_rejects_small_negative_before_binning():
    points = np.zeros((5, 3), dtype=np.float64)
    points[:, 0] = np.arange(5) / 32
    points[0, 0] = -0.125
    replay = GenIceReplay(nx.complete_graph(5), points)
    with pytest.raises(ValueError, match="periodic cell positions"):
        replay.draw(7, second=1)


def test_legacy_failure_restores_state(monkeypatch):
    def fail(graph, vertex_positions, is_periodic_boundary, dipole_optimization_cycles):
        np.random.random()
        raise RuntimeError("reference failure")

    g = GenIceReplay(initial())
    g._supported = False
    monkeypatch.setattr(core, "ice_graph", fail)
    old = np.random.get_state()
    with pytest.raises(RuntimeError, match="reference failure"):
        g.draw(26)
    assert all(
        np.array_equal(a, b) for a, b in zip(old, np.random.get_state(), strict=True)
    )


def test_invalid_inputs():
    g = initial()
    for bad in [
        nx.DiGraph(g),
        nx.MultiGraph(g),
        nx.complete_graph(3),
        nx.path_graph(8),
    ]:
        with pytest.raises(ValueError):
            GenIceReplay(bad)
    r = GenIceReplay(g)
    for opts in (
        {"seed": -1},
        {"seed": True},
        {"seed": 2**32},
        {"seed": 1, "first": 1},
    ):
        with pytest.raises(ValueError):
            r.draw(**opts)
    for xy in [
        np.zeros((15, 3)),
        np.full((16, 3), np.nan),
        np.arange(48.0).reshape(16, 3),
    ]:
        with pytest.raises(ValueError):
            GenIceReplay(g, xy)
    with pytest.raises(ValueError):
        GenIceReplay(g, np.zeros((16, 3))).draw(0, second=1)


def source(**kw):
    pytest.importorskip("genice3")
    if version("genice3") != "3.1.3":
        pytest.skip("ordered template exporter uses GenIce3 3.1.3")
    from genice3.genice import GenIce3
    from genice3.unitcell.ice1h import UnitCell

    return GenIce3(unitcell=UnitCell(), **kw)


@pytest.mark.parametrize("model", ["tip3p", "tip4p2005", "spce"])
@pytest.mark.parametrize("first,second", [(1000, 0), (0, 25)])
def test_batch(first, second, model):
    g = source(pol_loop_1=first, pol_loop_2=second)
    from genice3.exporter import gromacs, parse_water_model_option

    t = GenIceBatch(g, model)
    assert np.array_equal(g.cell, t.cell)
    assert t.water_model == model
    template = parse_water_model_option(model)
    assert t.labels == tuple(template.labels)
    seeds = [14, 20, 8931, 2**32 - 1]
    frames = list(t.frames(seeds))
    for i, s in enumerate(seeds):
        g.seed = s
        assert frames[i] == gromacs.dumps(g, water_model=model) == t.gro(s)
        m = g.water_molecules(template)
        assert np.array_equal(np.stack([m[i].sites for i in range(16)]), t.positions(s))
    output = BytesIO()
    assert t.write_gro(output, iter(seeds)) == len(seeds)
    assert b"".join(f.encode("ascii") for f in frames) == output.getvalue()
    assert t.write_gro(output, iter([])) == 0
    assert t.accelerated == t._core.accelerated
    t._core._supported = False
    assert t.gro(seeds[0]) == frames[0]


def test_bad_model():
    with pytest.raises(ValueError):
        GenIceBatch(source(), "unknown")
    with pytest.raises(ValueError):
        GenIceBatch(source(target_pol=np.array([1.0, 0, 0])))
