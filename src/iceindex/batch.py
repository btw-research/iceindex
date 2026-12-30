"""Replay a batch of pure GenIce3 cells with labelled hydrogen positions."""

from importlib.metadata import version
from itertools import permutations

import numpy as np

from .compat import GenIceReplay
from .molecules import _MODELS


class GenIceBatch:
    """Compile a fixed GenIce3 source and water model for many explicit seeds.

    Works on fully occupied, four-neighbor pure water cells in GenIce3
    3.1.3. No guests, fixed bonds, defects or nonzero polarization targets.
    Compilation uses 12 ordered donor-pair templates per oxygen. Even the
    order of the otherwise interchangeable hydrogens is retained.

    gro(seed) returns the complete GROMACS text. positions(seed) returns
    Cartesian sites in the input cell in nm, before GROMACS box rotation.
    The source is read during construction. Later changes are ignored.
    """

    def __init__(self, source, water_model="tip3p"):
        import networkx as nx
        from genice3.exporter import gromacs, parse_water_model_option
        from genice3.genice import GenIce3, orientations

        if version("genice3") != "3.1.3":
            raise RuntimeError("the ordered template exporter expects GenIce3 3.1.3")
        if not isinstance(source, GenIce3):
            raise TypeError("expected a GenIce3 source")
        if water_model not in _MODELS:
            raise ValueError(f"water_model must be one of {_MODELS}")
        n = len(source.graph)
        if (
            source.fixed_edges.number_of_edges()
            or source.bjerrum_L_edges
            or source.bjerrum_D_edges
            or source.guests
            or source.spot_guests
            or source.anions
            or source.cations
            or source.spot_hydroniums
            or source.spot_hydroxides
            or any(x != "water" for x in source.site_occupants)
        ):
            raise ValueError(
                "only pure ice without fixed edges or defects is supported"
            )
        if np.any(source.target_pol):
            raise ValueError("only zero target polarization is supported")
        self._first = source.pol_loop_1
        self._second = source.pol_loop_2
        self._core = GenIceReplay(source.graph, source.lattice_sites)
        self._cell = source.cell.copy()
        self._model = water_model
        self._sites = np.arange(n)
        template = parse_water_model_option(water_model)
        self._labels = tuple(template.labels)
        k = len(self._labels)
        if k * n > 99999:
            raise ValueError("GROMACS residue and atom labels would be truncated")

        class Probe:
            # The exporter asks only for molecule geometry, ions and
            # guests. These virtual graphs specify local donors. They
            # are never exposed as valid ice configurations.
            cell = source.cell
            lattice_sites = source.lattice_sites
            site_occupants = source.site_occupants

            def water_molecules(self, water_model):
                # The same model provided the coordinates and text.
                # Hand the exporter the molecules already constructed.
                return self.molecules

            def guest_molecules(self):
                return []

            def substitutional_ions(self):
                return {}

        q = Probe()
        coords = np.zeros((16, n, k, 3), dtype=np.float64)
        table = [None] * 16
        self._head = None
        for i, j in permutations(range(4), 2):
            code = 4 * i + j
            view = nx.DiGraph()
            for u, row in enumerate(self._core._neighbors.tolist()):
                view.add_edge(u, row[i])
                view.add_edge(u, row[j])
            q.orientations = orientations(
                source.lattice_sites, view, source.cell, {}, {}, [], []
            )
            mols = GenIce3.water_molecules(q, water_model=template)
            q.molecules = mols
            coords[code] = np.stack([mols[p].sites for p in range(n)])
            text = gromacs.dumps(q, water_model=water_model)
            lines = text.splitlines(keepends=True)
            if len(lines) != 3 + n * k or int(lines[1]) != n * k:
                raise RuntimeError("unexpected exporter shape")
            head = "".join(lines[:2])
            if self._head is None:
                self._head = head
                self._tail = lines[-1]
            if head != self._head or lines[-1] != self._tail:
                raise RuntimeError("changing header or cell")
            groups = []
            for m in range(n):
                chunk = lines[2 + m * k : 2 + (m + 1) * k]
                for pos, line in enumerate(chunk):
                    if (
                        int(line[:5]) != m + 1
                        or line[10:15].strip() != self._labels[pos]
                        or int(line[15:20]) != m * k + pos + 1
                    ):
                        raise RuntimeError("unexpected atom or molecule ordering")
                groups.append("".join(chunk).encode("ascii"))
            table[code] = groups
        if (
            not np.isfinite(coords).all()
            or len({len(g) for row in table if row for g in row}) != 1
        ):
            raise ValueError("non-finite or variable width template")
        self._prefix = self._head.encode("ascii")
        self._suffix = self._tail.encode("ascii")
        self._xyz = coords
        self._records = np.asarray([t if t else table[1] for t in table])

    @property
    def cell(self):
        return self._cell.copy()

    @property
    def labels(self):
        return self._labels

    @property
    def water_model(self):
        return self._model

    @property
    def accelerated(self):
        """True if this installation supports the native seed replay."""
        return self._core.accelerated

    def _choose(self, seed):
        codes = self._core._draw(seed, self._first, self._second, False, False, True)
        if np.any(codes > 15) or np.any(codes % 5 == 0):
            raise ArithmeticError("invalid donor pair")
        return codes

    def positions(self, seed):
        """Return all coordinates in the input cell, in nm."""
        return self._xyz[self._choose(seed), self._sites]

    def gro(self, seed):
        """Return a complete GROMACS frame as text."""
        return self.gro_bytes(seed).decode("ascii")

    def gro_bytes(self, seed):
        """One complete ASCII GROMACS frame as bytes."""
        codes = self._choose(seed)
        return b"".join(
            (self._prefix, self._records[codes, self._sites].tobytes(), self._suffix)
        )

    def write_gro(self, stream, seeds):
        """Write frames to an open binary stream. Return the frame count.

        Each completed frame is valid on its own. An exception may leave
        partial output. Use a temporary file for all-or-nothing writes.
        """
        count = 0
        for key in seeds:
            data = self.gro_bytes(key)
            if stream.write(data) != len(data):
                raise OSError("incomplete GROMACS frame write")
            count += 1
        return count

    def frames(self, seeds):
        """Iterate in the supplied seed order, with bounded working memory."""
        for key in seeds:
            yield self.gro(key)
