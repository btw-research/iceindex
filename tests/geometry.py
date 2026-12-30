"""Recreate both integer fixtures from an installed GenIce3 cell."""

import argparse
import json
import math
from importlib.metadata import version
from pathlib import Path

import numpy as np


def canonical(m):
    """Yield (from, to, winding, (layer, row, column, port)), all zero-based."""
    for layer in range(m):
        for x in range(m):
            for z in range(m):
                a = (layer, 0, x, z)
                b = (layer, 1, x, z)
                shift = 1 if x % 2 else -1
                p = (layer, x, z)
                yield a, b, (0, 0, 0), p + (0,)
                yield (
                    a,
                    (layer, 1, x, (z + shift) % m),
                    (0, 0, (z + shift) // m),
                    p + (1,),
                )
                yield a, (layer, 1, (x + 1) % m, z), ((x + 1) // m, 0, 0), p + (2,)
                side = 1 - layer % 2
                yield (
                    (layer, side, x, z),
                    ((layer + 1) % m, side, x, z),
                    (0, (layer + 1) // m, 0),
                    p + (3,),
                )


def permutation(coords, m):
    labels = {}
    for i, (x, y, z) in enumerate(coords):
        u = math.floor(m * x)
        cell = (math.floor(m * y), int(m * x - u < 0.5), u, math.floor(m * z))
        if cell in labels:
            raise ValueError("coincident labels")
        labels[cell] = i
    if len(labels) != 2 * m**3:
        raise ValueError("wrong size")
    return labels


def extract(rep):
    from genice3.genice import GenIce3
    from genice3.unitcell.ice1h import UnitCell

    if version("genice3") != "3.1.3":
        raise RuntimeError("use the pinned genice extra")
    source = GenIce3(
        unitcell=UnitCell(),
        replication_matrix=rep * np.eye(3, dtype=int),
        pol_loop_1=0,
        pol_loop_2=0,
        seed=1,
    )
    graph, coords = source.graph, source.lattice_sites
    n = 16 * rep**3
    if (
        set(graph) != set(range(n))
        or graph.number_of_edges() != 2 * n
        or any(d != 4 for _, d in graph.degree())
        or source.fixed_edges.number_of_edges()
    ):
        raise ValueError("unexpected 1h graph")
    bonds = sorted({tuple(sorted((int(u), int(v)))) for u, v in graph.edges})
    if len(bonds) != 2 * n or any(u == v for u, v in bonds):
        raise ValueError("expected a simple graph")
    edges = []
    for u, v in bonds:
        delta = coords[u] - coords[v]
        shift = np.rint(delta)
        if not np.max(np.abs(delta - shift)) < 0.5 - 1e-10:
            raise ValueError("ambiguous periodic image")
        edges.append([u, v, *map(int, shift)])

    # Each layer bond maps to a one-based file slot. Its sign tells us
    # whether the donor convention agrees with the canonical direction.
    lookup = {pair: i for i, pair in enumerate(bonds)}
    m = 2 * rep
    vertex = permutation(coords, m)
    order = []
    for a, b, delta, _ in canonical(m):
        u, v = vertex[a], vertex[b]
        slot = lookup[min(u, v), max(u, v)]
        sign = 1 if u < v else -1
        if [sign * d for d in delta] != edges[slot][2:]:
            raise ArithmeticError(f"image differs on edge {u} to {v}")
        order.append(sign * (slot + 1))
    if sorted(map(abs, order)) != list(range(1, len(edges) + 1)):
        raise ArithmeticError("invalid signed permutation")
    return {f"ih{rep}.json": {"n": n, "edges": edges}, f"map{rep}.json": order}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="also save copies in a new directory")
    opts = parser.parse_args()
    if opts.out:
        opts.out.mkdir()
    data = Path(__file__).resolve().parents[1] / "src" / "iceindex" / "data"
    for rep in (1, 2):
        for name, obj in extract(rep).items():
            raw = json.dumps(obj, sort_keys=True) + "\n"
            if opts.out:
                (opts.out / name).write_text(raw, encoding="utf-8", newline="\n")
            if (data / name).read_text(encoding="utf-8") != raw:
                raise ArithmeticError(f"{name} differs from the extracted cell")
            print(f"Verified {name}")


if __name__ == "__main__":
    main()
