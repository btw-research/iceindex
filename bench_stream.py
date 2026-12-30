"""Time stock and batched GenIce3 exports, then verify every output byte."""

import argparse
import hashlib
import json
import logging
import os
import platform
import statistics
import subprocess
import sys
from importlib.metadata import version
from pathlib import Path
from time import perf_counter


def prepare(label, seed, first, second):
    import numpy as np
    from genice3.genice import GenIce3
    from genice3.unitcell.ice1h import UnitCell

    rep = int(label[2:])
    source = GenIce3(
        unitcell=UnitCell(),
        replication_matrix=rep * np.eye(3, dtype=int),
        pol_loop_1=first,
        pol_loop_2=second,
        seed=seed,
    )
    if len(source.graph) != 16 * rep**3 or len(source.lattice_sites) != len(source.graph):
        raise ArithmeticError("unexpected number of waters")
    return source


def worker(path, which, label, base, count, model, first, second):
    # Match imports in the two fresh processes. Charge both for building the
    # cell and charge the batch for constructing its ordered donor templates.
    import genice3.unitcell.ice1h  # noqa: F401
    from genice3.exporter import gromacs
    from genice3.genice import GenIce3  # noqa: F401
    from iceindex import GenIceBatch

    start = perf_counter()
    source = prepare(label, base, first, second)
    geometry = perf_counter()
    batch = GenIceBatch(source, model) if which == "batch" else None
    if batch is not None and not batch.accelerated:
        raise RuntimeError("native replay unavailable, check Python and genice versions")
    setup = perf_counter()
    keys = range(base, base + count)
    with path.open("xb") as output:
        if batch is None:
            for key in keys:
                source.seed = key
                data = gromacs.dumps(source, water_model=model).encode("ascii")
                if output.write(data) != len(data):
                    raise OSError("incomplete stock frame write")
        elif batch.write_gro(output, keys) != count:
            raise OSError("incomplete batch")
        output.flush()
        os.fsync(output.fileno())
    stop = perf_counter()
    peak = None
    if sys.platform == "linux":
        import resource

        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return {
        "waters": len(source.graph),
        "geometry_s": geometry - start,
        "setup_s": setup - geometry,
        "encode_save_s": stop - setup,
        "total_s": stop - start,
        "peak_rss_kib": peak,
        "bytes": path.stat().st_size,
    }


def check_files(stock, batch, count, first, last):
    """Read two complete streams and compare against fresh endpoint exports."""
    size = len(first)
    digest = hashlib.sha256()
    changed = False
    with stock.open("rb") as left, batch.open("rb") as right:
        for i in range(count):
            ref, got = left.read(size), right.read(size)
            if len(ref) != size or ref != got:
                raise ArithmeticError(f"file mismatch at frame {i}")
            if (i == 0 and ref != first) or (i == count - 1 and ref != last):
                raise ArithmeticError(f"fresh exporter mismatch at frame {i}")
            changed |= ref != first
            digest.update(ref)
        if left.read(1) or right.read(1):
            raise ArithmeticError("trailing bytes")
    if count > 1 and not changed:
        raise ArithmeticError("changing seeds produced only one distinct frame")
    return digest.hexdigest()


def verify(paths, label, base, count, model, first, second):
    from genice3.exporter import gromacs

    def fresh(seed):
        source = prepare(label, seed, first, second)
        return gromacs.dumps(source, water_model=model).encode("ascii")

    initial = fresh(base)
    final = initial if count == 1 else fresh(base + count - 1)
    return check_files(paths["stock"], paths["batch"], count, initial, final)


def paired(directory, trial, settings):
    directory.mkdir()
    paths = {name: directory / f"{name}.gro" for name in ("stock", "batch")}
    order = list(paths)
    if trial % 2:
        order.reverse()
    times = {}
    for name in order:
        cmd = [
            sys.executable, __file__, "--run", str(paths[name]), name,
            json.dumps(settings),
        ]
        run = subprocess.run(cmd, check=True, stdout=subprocess.PIPE, text=True)
        times[name] = json.loads(run.stdout.strip().splitlines()[-1])
    digest = verify(paths, **settings)
    return {
        "trial": trial,
        **settings,
        **times,
        "order": order,
        "directory": directory.name,
        "sha256": digest,
        "speedup": times["stock"]["total_s"] / times["batch"]["total_s"],
    }


def compare(opts):
    opts.out.mkdir(parents=True, exist_ok=False)
    packages = ("iceindex", "genice3", "genice-core", "networkx", "numpy")
    header = {
        "python": platform.python_version(),
        "implementation": platform.python_implementation(),
        "system": platform.system(),
        "machine": platform.machine(),
        "versions": {key: version(key) for key in packages},
        "affinity": sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
        "threads": {
            key: os.environ.get(key)
            for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
        },
    }
    (opts.out / "environment.json").write_text(json.dumps(header, indent=2) + "\n")
    base = opts.base
    with (opts.out / "pairs.jsonl").open("x", encoding="utf-8") as log:
        for count in opts.count:
            ratios = []
            for trial in range(opts.rounds):
                settings = {
                    "label": opts.label, "model": opts.model, "base": base,
                    "first": opts.first, "second": opts.second, "count": count,
                }
                directory = opts.out / f"n{count}-trial{trial}"
                row = paired(directory, trial, settings)
                print(json.dumps(row, allow_nan=False), file=log, flush=True)
                ratios.append(row["speedup"])
                base += count
            print(json.dumps({
                "frames": count, "paired_ratios": ratios,
                "median_paired_ratio": statistics.median(ratios),
            }), flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("runs"), help="new result directory")
    parser.add_argument("--label", choices=["1h1", "1h2"], default="1h2")
    parser.add_argument("--model", choices=["tip3p", "spce", "tip4p2005"], default="tip3p")
    parser.add_argument("--first", type=int, default=1000)
    parser.add_argument("--second", type=int, default=0)
    parser.add_argument("--base", type=int, default=2950100000)
    parser.add_argument("--count", type=int, nargs="+", default=[1, 8, 256])
    parser.add_argument("--rounds", type=int, default=4)
    parser.add_argument("--run", nargs=3, help=argparse.SUPPRESS)
    opts = parser.parse_args(argv)
    if opts.run:
        path, name, settings = opts.run
        if name not in ("stock", "batch"):
            parser.error("invalid worker")
        print(json.dumps(worker(Path(path), name, **json.loads(settings)), allow_nan=False))
        return
    if min(opts.count) < 1 or len(set(opts.count)) != len(opts.count) or opts.rounds < 1:
        parser.error("choose distinct positive frame counts and at least one round")
    if not 0 <= opts.base <= 2**32 - sum(opts.count) * opts.rounds:
        parser.error("seed intervals must fit unsigned 32-bit integers")
    if not (0 <= opts.first <= 1_000_000 and 0 <= opts.second <= 1_000_000):
        parser.error("invalid stage budget")
    if opts.out.exists() or opts.out.is_symlink():
        parser.error("choose a new output directory")
    compare(opts)


if __name__ == "__main__":
    logging.disable(logging.CRITICAL)
    main()
