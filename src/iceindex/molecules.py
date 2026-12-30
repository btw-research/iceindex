"""Compile a pure ice cell to six GenIce3 outputs for repeated use."""

from __future__ import annotations

from itertools import combinations

import numpy as np

_MODELS = ("3site", "tip3p", "spce", "tip4p", "tip4p2005")


def prototypes(index):
    """Six ice-rule states cover every local choice exactly once at each site.

    Each port is a perfect matching, including the vertical port. Colour
    A in an even layer and B in an odd layer black. Send two matchings
    out of black and the other two out of white.
    """
    m = 2 * index.replication
    for pair in combinations(range(4), 2):
        out = np.isin(np.arange(4), pair)
        words = np.broadcast_to(out, (m, m * m, 4)).copy()
        words[1::2, :, :3] ^= True
        words[:, :, 3] ^= True
        yield index._from_core(words.reshape(-1))


class Molecules:
    """Reusable coordinates and GROMACS records in GenIce3 export order.

    Requires the optional genice dependencies at construction time.
    The box, water model and density are fixed. Only directions can vary.
    The source GenIce3 unit cell, including its density, is used unchanged.
    """

    def __init__(self, index, water_model="tip3p"):
        from genice3.exporter import gromacs, parse_water_model_option

        if water_model not in _MODELS:
            raise ValueError(f"water_model must be one of {_MODELS}")
        model = parse_water_model_option(water_model)
        self._index = index
        self._model = water_model
        self._labels = tuple(model.labels)
        n = index._vertices
        na = len(self._labels)
        ports = [[] for _ in range(n)]
        for i, (a, b, *_) in enumerate(index.bonds):
            ports[a].append((i, True))
            ports[b].append((i, False))
        self._slots = np.array(ports, dtype=np.int64)[:, :, 0]
        self._positive = np.array(ports, dtype=bool)[:, :, 1]
        self._sites = np.arange(n)
        self._local = np.full((n, 16), -1, dtype=np.int8)
        geometry = []
        records = []
        for q, state in enumerate(prototypes(index)):
            code = self._codes(state)
            if (self._local[self._sites, code] != -1).any():
                raise RuntimeError("duplicate local prototype")
            self._local[self._sites, code] = q

            g = index.genice3(state)
            molecules = g.water_molecules(water_model=model)
            geometry.append(np.stack([molecules[i].sites for i in range(n)]))
            gro = gromacs.dumps(g, water_model=water_model).splitlines(keepends=True)
            if len(gro) != 3 + n * na or int(gro[1]) != n * na:
                raise RuntimeError("unexpected GenIce3 topology")
            if q == 0:
                self._header = "".join(gro[:2])
                self._footer = gro[-1]
                self._cell = g.cell.copy()
            elif (
                self._header != "".join(gro[:2])
                or gro[-1] != self._footer
                or not np.array_equal(g.cell, self._cell)
            ):
                raise RuntimeError("nonconstant frame header or box")
            groups = []
            for v in self._sites:
                lines = gro[2 + v * na : 2 + (v + 1) * na]
                if any(
                    int(line[:5]) != v + 1
                    or int(line[15:20]) != v * na + j + 1
                    or line[10:15].strip() != self._labels[j]
                    for j, line in enumerate(lines)
                ):
                    raise RuntimeError("unexpected residue or atom order")
                groups.append("".join(lines).encode("ascii"))
            records.append(groups)
        self._xyz = np.stack(geometry)
        if not np.isfinite(self._xyz).all() or not np.isfinite(self._cell).all():
            raise RuntimeError("non-finite geometry")
        if len({len(row) for group in records for row in group}) != 1:
            raise RuntimeError("variable-width GROMACS records")
        self._records = np.asarray(records)
        if not np.array_equal((self._local >= 0).sum(axis=1), np.full(n, 6)):
            raise RuntimeError("incomplete prototype set")

    @property
    def cell(self):
        """3 x 3 matrix in nanometres. Vectors are rows."""
        return self._cell.copy()

    @property
    def labels(self):
        return self._labels

    @property
    def water_model(self):
        return self._model

    def _codes(self, a):
        donor = a[..., self._slots] == self._positive
        return donor.astype(np.int8) @ np.array([1, 2, 4, 8], dtype=np.int8)

    def _choose(self, states, *, batch):
        a = self._index._state(states, batch=batch)
        table = self._local[self._sites, self._codes(a)]
        if (table < 0).any():
            raise ValueError("not all sites have two outgoing bonds")
        return table

    def positions(self, states):
        """Coordinates in nm. Output ends in (waters, sites_per_water, 3)."""
        return self._xyz[self._choose(states, batch=True), self._sites]

    def gro(self, state):
        """Return one complete GROMACS frame as text."""
        q = self._choose(state, batch=False)
        return (
            self._header
            + self._records[q, self._sites].tobytes().decode("ascii")
            + self._footer
        )

    def frames(self, states):
        """Yield one complete GROMACS frame per row, preserving order."""
        q = self._choose(states, batch=True)
        if q.ndim != 2:
            raise ValueError("expected a batch of orientations")
        for row in q:
            yield (
                self._header
                + self._records[row, self._sites].tobytes().decode("ascii")
                + self._footer
            )
