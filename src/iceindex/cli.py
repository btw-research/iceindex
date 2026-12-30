"""Write consecutive GenIce3 seeds to one GROMACS file."""

import argparse
import os
import sys
import tempfile
from pathlib import Path

import numpy as np

from .batch import GenIceBatch
from .molecules import _MODELS


def generate(args, stream):
    from genice3.exporter import gromacs
    from genice3.genice import GenIce3

    if args.ice == "1c":
        from genice3.unitcell.ice1c import UnitCell
    else:
        from genice3.unitcell.ice1h import UnitCell
    src = GenIce3(
        unitcell=UnitCell(),
        replication_matrix=args.rep * np.eye(3, dtype=int),
        pol_loop_1=args.first,
        pol_loop_2=args.second,
        seed=args.seed,
    )
    seeds = range(args.seed, args.seed + args.count)
    if args.count < 8:
        for k in seeds:
            src.seed = k
            stream.write(gromacs.dumps(src, water_model=args.water).encode("ascii"))
        return "stock"
    engine = GenIceBatch(src, args.water)
    if args.compare:
        for k in {seeds[0], seeds[-1]}:
            src.seed = k
            if engine.gro(k) != gromacs.dumps(src, water_model=args.water):
                raise ArithmeticError(f"GenIce3 differs at seed {k}")
    engine.write_gro(stream, seeds)
    return "native" if engine.accelerated else "reference fallback"


def main(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__,
        epilog="Requires the genice extra. Each frame is a configuration without physical time.",
    )
    p.add_argument(
        "output", type=Path, help="new file, never overwrites an existing path"
    )
    p.add_argument("--ice", choices=("1h", "1c"), default="1h")
    p.add_argument(
        "--rep", type=int, default=2, help="replication on each axis (default 2)"
    )
    p.add_argument("--water", choices=_MODELS, default="tip3p")
    p.add_argument("--seed", type=int, default=1, help="first seed, inclusive")
    p.add_argument("--count", type=int, required=True, help="number of frames")
    p.add_argument("--first", type=int, default=1000, help="first optimization budget")
    p.add_argument("--second", type=int, default=0, help="second optimization budget")
    p.add_argument(
        "--compare",
        action="store_true",
        help="check both endpoints against the exporter",
    )
    opts = p.parse_args(argv)
    if not (0 <= opts.seed < 2**32 and 1 <= opts.count <= 2**32 - opts.seed):
        p.error("provide a nonempty run of unsigned 32-bit seeds")
    if not (0 <= opts.first <= 1000000 and 0 <= opts.second <= 1000000):
        p.error("stage budgets must lie in 0..1000000")
    sites = 16 if opts.ice == "1h" else 8
    atoms = 4 if opts.water.startswith("tip4") else 3
    if opts.rep < 1 or atoms * sites * opts.rep**3 > 99999:
        p.error(
            "rep must be positive and the frame must fit the five-digit GROMACS atom field"
        )
    if opts.output.exists() or opts.output.is_symlink():
        p.error(f"output already exists: {opts.output}")
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(
            dir=opts.output.parent, delete=False
        ) as stream:
            tmp = Path(stream.name)
            method = generate(opts, stream)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(tmp, opts.output)
    except ImportError as exc:
        p.error(f"{exc}. Install the genice extra with CPython 3.12.")
    except (OSError, ValueError, RuntimeError, ArithmeticError) as exc:
        p.error(str(exc))
    finally:
        if tmp is not None:
            tmp.unlink(missing_ok=True)
    print(
        f"{opts.count} frames, seeds {opts.seed}..{opts.seed + opts.count - 1}, {method}, {opts.output}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
