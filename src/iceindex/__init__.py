"""Exact finite ice Ih orientations and seeded GenIce3 frame batches."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import tempfile
from fractions import Fraction
from functools import lru_cache
from importlib.resources import files
from operator import index as integer
from pathlib import Path
from secrets import randbits

import numpy as np

from .batch import GenIceBatch
from .compat import GenIceReplay, _natural
from .molecules import Molecules

__all__ = [
    "GenIceBatch",
    "GenIceReplay",
    "Index",
    "Molecules",
    "population",
    "scaled_variance",
    "second_moments",
]


def _size(rep):
    if isinstance(rep, (bool, np.bool_)) or integer(rep) not in (1, 2):
        raise ValueError("replication must be 1 (16 waters) or 2 (128 waters)")
    return integer(rep)


def _data(name):
    return files(__name__).joinpath("data").joinpath(name).read_text(encoding="utf-8")


@lru_cache(maxsize=6)
def _population(rep):
    reader = csv.reader(_data(f"population{rep}.csv").splitlines())
    if next(reader) != ["x", "y", "z", "states"]:
        raise ValueError("invalid population header")
    return tuple(tuple(map(int, row)) for row in reader)


def population(replication=1):
    """Map (x, y, z) to the exact number of orientations. No index build."""
    return {(x, y, z): c for x, y, z, c in _population(_size(replication))}


def second_moments(replication=1):
    """Three exact E[W_i**2] values in GenIce 1h file order, x, y, z."""
    rows = _population(_size(replication))
    size = sum(row[-1] for row in rows)
    return tuple(
        Fraction(sum(row[a] ** 2 * row[-1] for row in rows), size) for a in range(3)
    )


def scaled_variance(replication=1):
    """Uniform reference for Eq. 8 of doi:10.1038/s41524-026-01998-y."""
    rep = _size(replication)
    x, y, z = second_moments(rep)
    return (9 * x + 8 * y + 12 * z) / (54 * rep)


_SNAPSHOTS = {
    1: (38, "2ddcbf878831657bcfb6a64a9dcdefa7e324ca6630180c4f5b33b6e5e1a2396b"),
    2: (63135118, "62205ee231c409a985b3a7f6176ff17a5f00189081dd5ce63fdf235ade300366"),
}


def _index(kind, rep, cache):
    if cache is None:
        return kind()
    path = Path(cache)
    size, expected = _SNAPSHOTS[rep]

    def check(raw):
        if len(raw) != size or hashlib.sha256(raw).hexdigest() != expected:
            raise ValueError(
                f"wrong or damaged iceindex snapshot for replication {rep}"
            )
        return raw

    def load():
        with path.open("rb") as f:
            return check(f.read(size + 1))

    try:
        raw = load()
    except FileNotFoundError:
        if not path.parent.is_dir():
            raise
    else:
        return kind(raw)
    built = kind()
    raw = check(built.snapshot())
    # Publish the complete file without clobbering another writer's work.
    fd, name = tempfile.mkstemp(dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as temp:
            temp.write(raw)
        try:
            os.link(name, path)
        except FileExistsError:
            load()
    finally:
        Path(name).unlink(missing_ok=True)
    return built


class _Orientations:
    def _configure(self, edges, order, core, total):
        self._edges = np.asarray(edges, dtype=np.int64)
        self._vertices = len(edges) // 2
        p = np.asarray(order, dtype=np.int64)
        if not np.array_equal(np.sort(abs(p)), np.arange(1, self._vertices * 2 + 1)):
            raise RuntimeError("invalid signed edge map")
        self._order = abs(p) - 1
        self._swap = p < 0
        self._core = core
        self._geometry = np.ascontiguousarray(self._edges, dtype=np.int16)
        self._size = int(core.size)
        if self._size != total:
            raise RuntimeError("index disagrees with the supplied population")

    @property
    def size(self):
        """Number of labelled configurations. Exceeds sys.maxsize for replication 2."""
        return self._size

    @property
    def bonds(self):
        """(tail, head, dx, dy, dz) for the True direction of each bond."""
        return self._edges.copy()

    def _state(self, state, *, batch=False):
        a = np.asarray(state)
        if a.ndim not in ((1, 2) if batch else (1,)) or a.shape[-1] != len(self._edges):
            raise ValueError(f"expected {len(self._edges)} directions per state")
        if a.dtype.kind not in "biu" or not np.all((a == 0) | (a == 1)):
            raise ValueError("directions must be binary integers or booleans")
        return a.astype(bool, copy=False)

    def _from_core(self, raw):
        present = np.empty(raw.shape, dtype=bool)
        present[..., self._order] = raw ^ self._swap
        return present

    def unrank(self, rank):
        """Return a fresh direction array. Ranks start at zero."""
        r = _natural(rank)
        if r >= self._size:
            raise IndexError("rank out of range")
        return self._from_core(self._core.unrank(str(r)))

    def rank(self, state):
        """Check the ice rule and return the unique rank of a direction array."""
        a = self._state(state)
        packed = np.ascontiguousarray(a[self._order] ^ self._swap, dtype=np.uint8)
        return int(self._core.rank(packed))

    def sample(self, n=1, *, seed=None, zero=False, max_tries=10000, method="rank"):
        """Draw n states with replacement. With zero=True condition on W=(0,0,0).

        The generator starts from 64 bits even when seed is omitted.
        In box 2 its first draw cannot cover all possible arrangements.
        For full-range ranks use unrank(secrets.randbelow(self.size)).
        'product' uses a faster randomized layer decoder with a separate
        stream convention. 'rank' keeps the original draws. The zero-sector
        rejection limit is per state. Exhaustion raises RuntimeError rather
        than returning a configuration outside the requested sector.
        """
        if method not in ("rank", "product"):
            raise ValueError("expected rank or product")
        if not isinstance(zero, (bool, np.bool_)):
            raise TypeError("zero must be boolean")
        value = randbits(64) if seed is None else _natural(seed)
        if value >= 2**64:
            raise ValueError("seed must fit in 64 bits")
        return self._from_core(
            self._core.draw(
                _natural(n), value, bool(zero), _natural(max_tries), method == "product"
            )
        )

    def winding(self, states, *, verify=True):
        """Sum signed image shifts. By default require balance at every vertex."""
        a = self._state(states, batch=True)
        if not isinstance(verify, (bool, np.bool_)):
            raise TypeError("verify must be boolean")
        data = np.ascontiguousarray(np.atleast_2d(a), dtype=np.uint8)
        out = self._core.winding(data, self._geometry, bool(verify))
        return out[0] if a.ndim == 1 else out

    def digraph(self, state):
        """Build the hydrogen-bond direction graph, requiring NetworkX."""
        import networkx as nx

        a = self._state(state)
        self.winding(a)
        g = nx.DiGraph()
        g.add_nodes_from(range(self._vertices))
        g.add_edges_from(
            (int(i), int(j)) if b else (int(j), int(i))
            for (i, j, *_), b in zip(self._edges, a, strict=True)
        )
        return g


class Index(_Orientations):
    """A bijection between ranks and labelled orientations in one cell.

    A state is a one-dimensional array of directions, one bit per bond.
    True means from the lower label to the higher one. The array of bonds
    is sorted lexicographically. Read the winding in GenIce file axes.
    """

    def __init__(self, replication=1, *, cache=None):
        """Optionally read or create a verified snapshot at an explicit file path.

        The directory must already exist and support hard links. No files are
        read or written outside package resources when cache is omitted.
        """
        from . import _native

        self._rep = _size(replication)
        raw = json.loads(_data(f"ih{self._rep}.json"))
        p = json.loads(_data(f"map{self._rep}.json"))
        core = _index(
            _native.Small if self._rep == 1 else _native.Large, self._rep, cache
        )
        self._configure(raw["edges"], p, core, sum(population(self._rep).values()))

    @property
    def replication(self):
        return self._rep

    def genice3(self, state):
        """Construct and check a GenIce3 object with every bond fixed."""
        from genice3.genice import GenIce3
        from genice3.unitcell import UnitCell
        from genice3.unitcell.ice1h import UnitCell as Ih

        source = GenIce3(
            unitcell=Ih(), replication_matrix=self._rep * np.eye(3, dtype=int)
        )
        intended = self.digraph(state)
        geometry = source.lattice_sites
        observed = []
        for u, v in sorted(tuple(sorted(e)) for e in source.graph.edges):
            delta = np.rint(geometry[u] - geometry[v]).astype(int)
            observed.append([u, v, *delta])
        if not np.array_equal(observed, self._edges):
            raise RuntimeError(
                "installed GenIce3 cell or numbering differs from the index"
            )
        fixed = UnitCell(
            cell=source.cell.copy(),
            lattice_sites=geometry.copy(),
            graph=source.graph.copy(),
            fixed=intended,
            coord="relative",
        )
        result = GenIce3(unitcell=fixed, pol_loop_1=0, pol_loop_2=0)
        if set(result.digraph.edges()) != set(intended.edges()):
            raise RuntimeError("GenIce3 changed a fixed orientation")
        if not np.allclose(result.cell, source.cell) or not np.allclose(
            result.lattice_sites, geometry
        ):
            raise RuntimeError("GenIce3 changed the cell")
        return result
