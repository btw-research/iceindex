"""A prepared fast path for genice-core 1.6.1. See NOTICE.md.

Replay the stochastic construction, including the choice of the first
member of a connected component. This is distinct from the uniform
measure implemented by the finite index. No fixed bonds or defects.
"""

import itertools
import sys
from functools import lru_cache
from importlib.metadata import version
from operator import index as integer
from threading import local

import numpy as np


def _natural(x):
    if isinstance(x, (bool, np.bool_)) or integer(x) < 0:
        raise ValueError("expected a nonnegative integer")
    return integer(x)


@lru_cache(maxsize=1)
def _versions():
    return tuple(version(p) for p in ("genice-core", "networkx", "numpy"))


_random = local()


def _stream(seed):
    if not hasattr(_random, "state"):
        gen = np.random.MT19937(0)
        _random.state = (np.random.RandomState(gen), gen)
    rng, gen = _random.state
    rng.seed(seed)
    return rng, gen


def _best(rng, vectors, budget):
    """First strict improvement into tolerance, or earliest minimum.

    Batched 1-by-k products retain the shape of each reference dot.
    Keep the incoming order and avoid global random state.
    """
    k = len(vectors)
    # Never create an attempts-by-sites matrix of unbounded size.
    chunk = min(32, max(1, 2**17 // k))
    remaining = budget + 1
    best = np.inf
    choice = None
    while remaining:
        rows = min(chunk, remaining)
        p = rng.randint(2, size=(rows, k)) * 2 - 1
        net = p[:, None, :] @ vectors
        scores = (net @ net.transpose(0, 2, 1)).reshape(rows)
        start = 0
        if choice is None:
            best = scores[0]
            choice = p[0]
            start = 1
        if best == 0:
            break
        good = np.flatnonzero(scores[start:] < min(1e-4, best))
        if len(good):
            choice = p[start + good[0]]
            break
        i = int(scores.argmin())
        if scores[i] < best:
            best = scores[i]
            choice = p[i]
        remaining -= rows
        chunk = min(chunk * 4, max(1, 2**17 // k))
    return choice


class GenIceReplay:
    """Prepare repeated seeded orientations for a fixed NetworkX graph.

    Pass a simple undirected four-regular graph with nodes 0..n-1 in
    the exact insertion order used by genice-core. Without fractional
    coordinates, the target is ice_graph(graph, seed=...). With fractional
    coordinates it is the periodic call with an all-zero target vector.
    True means lower label donates, in lexicographic bond order.

    The optimized path is conservatively enabled on tested versions only.
    Other installations use genice-core itself. For the second stage
    we require connected cells, populated bins and at most one million
    attempts. If those conditions fail, use genice-core directly.
    As in genice-core, fallback calls must run apart from concurrent code
    using the legacy global NumPy RNG. Use separate processes for workers.
    """

    def __init__(self, graph, fractional=None):
        import networkx as nx

        from . import _native

        n = len(graph)
        if (
            not isinstance(graph, nx.Graph)
            or graph.is_multigraph()
            or graph.is_directed()
            or n < 5
            or n > 2_000_000
            or any(
                not isinstance(i, (int, np.integer))
                or isinstance(i, bool)
                or not 0 <= i < n
                for i in graph
            )
            or any(d != 4 for _, d in graph.degree())
            or nx.number_of_selfloops(graph)
        ):
            raise ValueError(
                "expected a simple undirected four-regular graph labelled 0..n-1"
            )
        self._graph = graph.copy()
        # Preserve the neighbor iteration order *after* the two copies
        # in ice_graph / noodlize. Graph.copy may reorder the neighbors.
        split = nx.Graph(graph.copy())
        self._edges = np.asarray(
            sorted((int(min(u, v)), int(max(u, v))) for u, v in split.edges),
            dtype=np.int64,
        )
        self._native = _native.Paths(
            np.array([list(split[i]) for i in range(n)], dtype=np.int32),
            np.asarray(list(split), dtype=np.int32),
        )
        self._lookup = {tuple(e): i for i, e in enumerate(self._edges.tolist())}
        self._neighbors = np.array([sorted(split[i]) for i in range(n)], dtype=np.int32)
        self._positions = None
        self._graph_engine = None
        if fractional is not None:
            pts = np.asarray(fractional)
            if (
                pts.dtype != np.float64
                or pts.shape != (n, 3)
                or not np.isfinite(pts).all()
            ):
                raise ValueError(
                    "expected an n by 3 array of finite float64 fractional coordinates"
                )
            pp = pts[self._edges[:, 0]] - pts[self._edges[:, 1]]
            if (
                np.max(np.abs(pp)) > 1.5
                or np.max(np.abs(pp - np.rint(pp))) > 0.5 - 1e-8
            ):
                raise ValueError("ambiguous or noncanonical image")
            self._positions = pts.copy()
            self._images = np.rint(pp).astype(np.int64)
            self._connected = nx.is_connected(split)
        self._supported = (
            sys.implementation.name == "cpython"
            and sys.version_info[:2] == (3, 12)
            and _versions() == ("1.6.1", "3.7", "2.5.5")
        )
        # A frozen input order avoids surprises in the fallback. If
        # copying changes iteration we retain the original adjacency
        # in a plain, independent Graph with that order restored.
        if any(list(self._graph[i]) != list(graph[i]) for i in graph):
            import copy

            self._graph = copy.deepcopy(graph)

    def _repair(self):
        from . import _native

        if self._graph_engine is not None:
            return self._graph_engine
        n = len(self._graph)
        side = int((n / 5) ** (1 / 3))
        if not self._connected:
            raise ValueError("second stage needs a connected graph")
        # Casting the bin index first would silently map small negatives to zero.
        if np.any((self._positions < 0) | (self._positions >= 1)):
            raise ValueError("second stage needs periodic cell positions in [0,1)")
        parts = [set() for _ in range(side**3)]
        addr = (self._positions * side).astype(np.int32)
        zones = addr @ np.array([side * side, side, 1], dtype=np.int32)
        for j, z in enumerate(zones):
            parts[z].add(j)
        if not all(parts):
            raise ValueError("empty second-stage target bin")
        order = np.fromiter(itertools.chain.from_iterable(parts), np.int32, count=n)
        bounds = np.cumsum([0] + [len(p) for p in parts], dtype=np.int32)
        self._graph_engine = _native.Repair(self._positions, side, zones, order, bounds)
        return self._graph_engine

    @property
    def edges(self):
        return self._edges.copy()

    @property
    def accelerated(self):
        return self._supported

    def _original(self, seed, first, second, as_graph):
        from inspect import signature

        import genice_core

        # GenIce2's pinned genice-core 1.2.1 reads NumPy's global
        # state directly and always returns a DiGraph. Later releases
        # can seed the call, perform a repair stage and return edges.
        params = signature(genice_core.ice_graph).parameters
        kwargs = {
            "vertex_positions": self._positions,
            "is_periodic_boundary": self._positions is not None,
            "dipole_optimization_cycles": first,
        }
        if "dipole_optimization_cycles2" in params:
            kwargs["dipole_optimization_cycles2"] = second
        elif second:
            raise ValueError("installed genice-core lacks second-stage targeting")
        edges = not as_graph and "return_edges" in params
        if edges:
            kwargs["return_edges"] = True
        if "seed" in params:
            g = genice_core.ice_graph(self._graph, seed=seed, **kwargs)
        else:
            previous = np.random.get_state()
            try:
                np.random.seed(seed)
                g = genice_core.ice_graph(self._graph, **kwargs)
            finally:
                np.random.set_state(previous)
        if g is None:
            raise RuntimeError("reference generator failed")
        if as_graph:
            return g
        x = np.zeros(len(self._edges), dtype=bool)
        for u, v in g if edges else g.edges:
            if u < v:
                x[self._lookup[u, v]] = True
        return x

    def _orient(self, vertices, bounds, first, rng):
        signs = np.ones(len(bounds) - 1, dtype=bool)
        if self._positions is None:
            return signs
        from . import _native

        active, vectors = _native.moments(self._positions, vertices, bounds)
        if len(active):
            if first:
                signs[active] = _best(rng, vectors, first) > 0
            else:
                signs[active] = rng.randint(2, size=len(active))
        return signs

    def draw(self, seed, *, first=0, second=0, as_graph=False, stats=False):
        """Match one call with the given stage budgets and a 32-bit seed.

        A budget of zero still randomizes wrapping cycle directions when
        fractional positions are supplied. stats=True also reports whether
        the reference path was used. A positive budget does not guarantee
        that the requested polarization will be reached.
        """
        return self._draw(seed, first, second, as_graph, stats, False)

    def _codes(self, heads):
        ports = (heads[:, :, None] > self._neighbors[:, None, :]).sum(
            axis=2, dtype=np.uint8
        )
        return 4 * ports[:, 0] + ports[:, 1]

    def _draw(self, seed, first, second, as_graph, stats, codes):
        seed, first, second = map(_natural, (seed, first, second))
        if seed >= 2**32:
            raise ValueError("seed must fit in 32 bits")
        if self._positions is None and (first or second):
            raise ValueError("polarization targeting requires fractional positions")
        if second > 1_000_000 or first > 1_000_000:
            raise ValueError("at most one million attempts per stage")
        if second:
            self._repair()

        def reference():
            value = self._original(seed, first, second, as_graph or codes)
            if codes:
                return self._codes(
                    np.array([list(value[i]) for i in range(len(value))])
                )
            return (value, {"fallback": True}) if stats else value

        if not self._supported:
            return reference()
        rng, gen = _stream(seed)
        with gen.lock:
            v, ids, offsets = self._native.cycles(gen.capsule)
        signs = self._orient(v, offsets, first, rng)
        if codes and not second:
            return self._native.ports(v, offsets, signs.view(np.uint8))
        values = np.empty(len(ids), dtype=bool)
        if self._positions is None:
            values[np.abs(ids) - 1] = ids > 0
        else:
            values[np.abs(ids) - 1] = (ids > 0) == np.repeat(signs, np.diff(offsets))
        directed = None
        trials = 0
        if second and ((values.astype(np.int64) * 2 - 1) @ self._images).any():
            # The first stage failed to reach zero. It consumed the
            # whole sign budget, so the stream is at the next draw.
            with gen.lock:
                raw, directed, trials = self._graph_engine.run(
                    self._native, v, offsets, signs.view(np.uint8), second, gen.capsule
                )
            values = raw.view(bool)
        if codes:
            if directed is None:
                return self._native.ports(v, offsets, signs.view(np.uint8))
            heads = np.empty((len(self._graph), 2), dtype=np.int32)
            heads[directed[::2, 0]] = directed[:, 1].reshape(-1, 2)
            return self._codes(heads)
        result = values
        if as_graph and directed is not None:
            import networkx as nx

            result = nx.DiGraph()
            result.add_nodes_from(directed[::2, 0].tolist())
            result.add_edges_from(directed.tolist())
        elif as_graph:
            import networkx as nx

            arcs = []
            seq = v.tolist()
            for i, positive in enumerate(signs):
                chain = seq[offsets[i] : offsets[i + 1]]
                chain.append(chain[0])
                if not positive:
                    chain.reverse()
                arcs.extend(itertools.pairwise(chain))
            result = nx.DiGraph()
            result.add_edges_from(arcs)
        return (result, {"fallback": False, "trials": trials}) if stats else result
