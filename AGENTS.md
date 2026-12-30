# Integrate Iceindex

Start with what your caller needs to reproduce. To revisit a proton
arrangement, store its rank, cell replication, bond convention and software
version. To repeat a generator run, keep the seeds, GenIce3 versions, water
model and optimization settings. Substituting a seed for a rank can silently
change the experiment. [Choose the operation](APPLICATIONS.md) first.

## Connect an existing calculation

- Use [`Index(1)` or `Index(2)`](src/iceindex/__init__.py) for the two
  bundled 1h cells. Retain the exact order of `ice.bonds`, including the
  image shifts. Do not remap oxygens by sorting coordinates. A bit set to
  one points from the lower oxygen label to the higher. Each oxygen must
  have two incoming and two outgoing arrows. Keep verification enabled.
- Read `population(rep)` for exact counts without constructing an index.
  [The tables and maps](src/iceindex/data/) live with the package so the
  installed code can load them. `second_moments` and `scaled_variance`
  use equal weights on labelled states.
- Build the index once per cell. [C++ headers](include/) hold layer and
  rank logic. [Bindings](src/binding.cpp) and the [split implementation](src/split_binding.cpp)
  provide the extension. The [table generator](src/sectors.cpp) is a
  separate CMake target. For box 2 an optional checked snapshot needs
  about 63 MB and hard-link support. Without `cache=`, no snapshot is
  written. Keep an existing file intact if it fails verification.
- For coordinates from an existing state, use [`Molecules`](src/iceindex/molecules.py).
  For a seed stream, use [the CLI](src/iceindex/cli.py),
  [`GenIceBatch`](src/iceindex/batch.py) or [`GenIceReplay`](src/iceindex/compat.py).
  See [paired measurements](evidence/README.md) before trading setup time
  for throughput.

Use this directory as the working directory. Run checks in an isolated environment. A clean source package and a separately installed wheel exercise both packaging paths.

## Build a wheel from the source distribution

Use CPython 3.12 with development headers, a C++17 compiler and CMake 3.18 or newer. The build backend installs its Python build requirements. A compiler without native 128-bit integers needs Boost.Multiprecision headers. The optional exact table generator always uses Boost. The commands below use a POSIX shell and a temporary directory outside the checkout.

```sh
set -eu
work=$(mktemp -d)
python3.12 -m venv "$work/builder"
"$work/builder/bin/python" -m pip install build
"$work/builder/bin/python" -m build --outdir "$work/dist"
tar -tzf "$work"/dist/*.tar.gz
python3.12 -m zipfile -l "$work"/dist/*.whl
python3.12 -m venv "$work/runtime"
. "$work/runtime/bin/activate"
wheel=$(printf '%s' "$work"/dist/*.whl)
python -m pip install "${wheel}[test,genice]"
python -m pip check
python -m pip freeze > "$work/runtime.txt"
python -VV
```

The wheel should include `_native`, five Python modules, six data files, five text notices, `iceindex/LICENSE.pybind11`, the distribution metadata, `LICENSE` and `NOTICE.md`. The source distribution should also contain the tests and all verification scripts. Keep generated frames, logs, build trees and caches outside both archives.

```sh
python -I - <<'PY'
from importlib.metadata import distribution
from importlib.resources import files
from iceindex import Index, _native

print(_native.__file__)
root = files("iceindex")
for name in ("LICENSE.pybind11", "notices/core.txt", "notices/numpy.txt",
             "notices/genice2.txt", "notices/genice3.txt", "notices/networkx.txt"):
    assert root.joinpath(name).read_bytes()
for rep in (1, 2):
    for name in (f"ih{rep}.json", f"map{rep}.json", f"population{rep}.csv"):
        assert root.joinpath("data", name).read_bytes()
assert Index(1).size == 2970
for package in ("genice3", "genice-core", "networkx", "numpy"):
    dist = distribution(package)
    print(package, dist.version)
    for entry in dist.files:
        if ".dist-info/" in str(entry) and entry.name.upper().startswith("LICENSE"):
            print(entry.locate())
PY
```

Use the printed paths to read the installed upstream terms. For a binary distribution, check any bundled libraries and preserve the corresponding notices. The build reads the pybind11 license from the version that supplied the headers. The optional NetworkX client supplies its own unmodified BSD notice at installation.

## Check the geometry and ranks

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -I tests/oracle.py --write "$work/one.csv"
cmp "$work/one.csv" src/iceindex/data/population1.csv
python tests/geometry.py --out "$work/geometry"
ICE_LARGE=1 python -m pytest -q -rs
ice-gro "$work/example.gro" --rep 2 --count 8 --seed 14517 --compare
```

For the full pinned run, investigate any skip, fallback, mismatch or failure. The small oracle has no dependencies. Its enumeration and winding sums share only the fixed input graph with the native index. The oracle checks 2,970 arrangements, 85 windings, 380 zero windings and reversal of every bond. The index tests additionally remove every decoded mask from the oracle set and compare every winding.

The [fixture extractor](tests/geometry.py) creates the standard 1h unit cell with each replication, checks degree four and sorts undirected pairs by oxygen label. For a pair `u < v`, the image shift is the nearest integer vector to the fractional position of `u` minus that of `v`. A half-cell ambiguity stops extraction. For each canonical layer edge, its signed one-based position in the sorted array specifies the bit order and direction. The script compares every integer and the serialized output against the bundled JSON. No GenIce installation is needed to read the resulting tables or to use the index.

The optional table generator emits the winding counts in traversal order. Compare sorted rows including the header. The second replication can take tens of minutes. Keep these calculations separate from any timed comparisons.

```sh
cmake -S . -B "$work/native" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/native" --parallel 2
ctest --test-dir "$work/native" --output-on-failure
for rep in 1 2
do
  "$work/native/ice-sectors" "$rep" > "$work/table$rep.csv"
  LC_ALL=C sort "$work/table$rep.csv" > "$work/computed"
  LC_ALL=C sort "src/iceindex/data/population$rep.csv" > "$work/fixture"
  cmp "$work/computed" "$work/fixture"
done
```

To split the calculation, `ice-sectors REPLICATION FIRST LAST` includes both
bounds. Use decimal integers. For replication 1, the index runs from 0 to 2.
For replication 2, it runs from 0 to 8. Each index `k` gives the rows with
`y = 2k - 4` or `y = 2k - 16` respectively, plus their sign reversals.
For example, `ice-sectors 1 2 2` gives only the rows with `y = 0`. Supply both
bounds or neither. A missing upper bound or a negative one is an error.
A partial table is insufficient for the total population.

## Verify the output contract

A short run compares one and eight frames on fresh seed intervals. Changing the model and starting seed checks another input. The [timing record](evidence/README.md#reproduce-the-comparison) gives the longer comparison. Use a fresh directory on the same local volume and keep the thread limits above. On Linux, pin the driver to one available CPU with `taskset -c` when comparing timings. Both child processes inherit its affinity.

```sh
python experiments/bench_stream.py --out "$work/tip3p" --count 1 8 --rounds 2 --base 18530211
python experiments/bench_stream.py --out "$work/spce" --model spce --count 1 8 --rounds 2 --base 18530511
cmp "$work/tip3p/n8-trial0/stock.gro" "$work/tip3p/n8-trial0/batch.gro"
```

Preserve the raw files, environment record and paired measurements for any reported result. The comparison reuses a stock GenIce3 object, times cell setup and real disk writes on both paths, and alternates process order. Its timer excludes interpreter launch and post-write validation. Caches and other jobs can affect timings. Report the one-frame row with the batch row, include all paired ratios and take their median. A mismatch invalidates the comparison. The tests deliberately change the middle frame, truncate a stream, append a byte and supply incorrect endpoints.

The CLI writes to a temporary file and links it to a new path. The lower-level `GenIceBatch.write_gro` writes directly to a binary stream and can leave partial output on error. Rebuild the batch after changing the cell, water model or optimization settings. On a fallback, isolate legacy global NumPy random state from concurrent users.
## Check the calling code

Run this from the installed environment. Use the last legal rank, then
try an out-of-range one. The comparison uses the directional convention
directly instead of asking the index to validate its own output.

```sh
python -I - <<'PY'
from collections import Counter
from iceindex import Index

ice = Index(1)
state = ice.unrank(ice.size - 1)
donors = Counter(int(u if bit else v) for bit, (u, v, *_) in zip(state, ice.bonds))
assert len(donors) == 16 and set(donors.values()) == {2}
assert ice.rank(state) == 2969
try:
    ice.unrank(ice.size)
except IndexError:
    print("Last rank 2969 round-trips. Rank 2970 refused.")
else:
    raise AssertionError("accepted a nonexistent rank")
PY
```

For a changed sector request, compare `ice.winding(state)` against the
sum of the shifts with signs chosen by `state`. Reversing every arrow
negates that sum. The two sampling methods use different random streams.
Record which method you use. With a zero-winding request, surface a
rejection-limit error to the caller instead of silently returning an
unrestricted sample.

## When to decline

The rank map covers only the two bundled periodic graphs. Reject any
other oxygen lattice or convention unless you can establish a bijection
that preserves directions and shifts. The batch path assumes pure water,
four unique neighbors per oxygen, unambiguous images, a zero polarization
target, and no fixed bonds, defects, ions or guests. Its second optimization
stage needs connectivity and populated target bins. Keep the 99,999-atom
limit per frame, the one-million-attempt cap per stage and the CLI's
32-bit seed interval. A changed generator needs fresh output comparisons.

Check [software terms, measurement credit and dependencies](NOTICE.md)
before copying code or distributing a wheel. Keep required notices with
the software. Original writing and embedded code have different terms.
