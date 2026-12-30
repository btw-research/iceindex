# Iceindex

**Iceindex is a Python and C++ library for numbering the possible proton
arrangements in two periodic cells of ice Ih.** Give it a number to get an
arrangement, or give it an arrangement to recover its number. You can also
replay GenIce3 seeds to write starting coordinates for GROMACS.

## Why this exists

Two simulations can start with the same oxygen positions and different
hydrogen bonds. If you save a random seed, you can repeat a generator run.
But in the 128-water cell below, **even trying every 64-bit seed would
reach less than 0.005% of the arrangements on the first draw**.

There are more [arrangements](#how-many-ranks-are-there) than seeds. Iceindex assigns each one a
distinct integer, called a *rank*. Save the rank to revisit a particular
state. Use a [seed](APPLICATIONS.md#replay-a-genice3-seed-batch) when
you need to repeat a collaborator’s export.

## What's inside

- The [Python interface](src/iceindex/__init__.py) uses a [C++ index](include/index.hpp)
  to convert between ranks and bonds, take samples and measure winding.
- [Count tables](src/iceindex/data/) and a [small independent counter](tests/oracle.py)
  let you check which states a simulation includes or excludes.
- [Molecular coordinates](src/iceindex/molecules.py) and the
  [batch exporter](src/iceindex/batch.py) turn states or seeds into frames.
  [Paired measurements](evidence/README.md) show when preparing the cell
  once saves time and when it costs more.

[Choose a workflow](APPLICATIONS.md) · [Integrate and verify](AGENTS.md)

## How do you number an ice crystal?

Each oxygen has four neighbors. Each bond has one proton closer to one
end. Draw an arrow from that end to the other. Two arrows must point out
of each oxygen and two must point in. These are the ice rules.

Imagine listing all legal arrow diagrams in order. To find number 101
you could start at zero and skip 101 diagrams. Iceindex skips whole groups
instead. It cuts the crystal into layers and records the arrows crossing
each cut. The [layer counter](include/layer.hpp) tells you how many ways
you can finish after each choice. If a group contains 90 possibilities,
rank 101 is number 11 in the remaining list. Reading the choices in
reverse adds the skipped counts back.

The box repeats in three directions. Count how many arrows cross each
boundary in the positive direction, then subtract those crossing back.
The three totals give the *winding*. A zero total on every axis is an
extra condition, even when every oxygen obeys the ice rules.

## Try the 16-water cell

From the repository root, run the independent counter with Python 3.10
or newer. It uses only the standard library.

```sh
python3 tests/oracle.py
```

The first line is `States 2970 sectors 85 zero 380`. The 2,970 arrangements
fall into 85 groups by winding. Only 380 have zero winding. The counter
tries the choices at each oxygen and rejects branches that would force
a third incoming bond. It also checks the result of reversing all arrows.

To select one arrangement, use a fresh Python environment with development
headers and a C++17 compiler. The build backend obtains CMake and pybind11.
Compilers without 128-bit integers need Boost headers. OpenMP is optional.

```sh
python -m pip install .
```

```python
from iceindex import Index, population

ice = Index(1)
state = ice.unrank(101)
print(ice.rank(state), ice.size, population(1)[0, 0, 0])
starts = ice.sample(32, zero=True, seed=42)
assert not ice.winding(starts).any()
```

Expect `101 2970 380`. A true bit in `state` points from the lower oxygen
label to the higher one in the corresponding row of `ice.bonds`. The last
three columns record the shift to the neighboring cell in that direction.
Reversing a bond also negates the shift.

## Use the same crystal twice

Use CPython 3.12 with the pinned [GenIce3](https://github.com/genice-dev/GenIce3) dependencies for the following examples.

```sh
python -m pip install ".[genice,test]"
```

To place the water molecules for a known rank, `Molecules` prepares the six ways each oxygen can choose two of its four neighbours to receive hydrogen bonds.

```python
from iceindex import Index, Molecules

ice = Index(1)
water = Molecules(ice, "tip3p")
with open("rank101.gro", "x", encoding="ascii", newline="") as out:
    out.write(water.gro(ice.unrank(101)))
```

To reuse seeds from a collaborator, keep the hydrogen order as well. There are **twelve ordered pairs** of donor directions. `GenIceBatch` asks the installed exporter for each local template, then reconstructs which pair each seeded run uses. The command below writes a new file for seeds 1200 through 1231.

```sh
ice-gro ensemble.gro --ice 1h --rep 2 --count 32 --seed 1200 --compare
```

The command checks the first and last frames against the stock exporter. It uses stock GenIce3 directly for fewer than eight frames. It requires a new output path on a filesystem supporting hard links. Each frame is an initialization without velocities or physical time.

For a full byte comparison, use the
[paired benchmark](experiments/bench_stream.py). It checks every frame,
including their order.

## How much work does a batch save?

On the 128-water cell we timed the full file write, including the cost of
preparing the templates. Stock GenIce3 reused one object. Both paths used the same inputs. We alternated which implementation
ran first across trials. [All 20 file pairs matched](evidence/paired.csv).

For 256 TIP3P frames, stock took **33.78 times as long** at the median
of four pairs on one CPU. The ratios ranged from 32.67 to 35.72. At eight
frames the median ratio was 2.21. For a single frame, stock won every
trial. These numbers describe file preparation. The [test conditions and
individual times](evidence/README.md) let you decide what to repeat on
your host.

## How many ranks are there?

| GenIce 1h replication | Waters | Labelled arrangements | Zero winding |
|---|---:|---:|---:|
| 1 × 1 × 1 | 16 | 2,970 | 380 |
| 2 × 2 × 2 | 128 | 389,065,475,394,799,574,428,002 | 17,346,906,224,742,550,961,524 |

`population(2)` reads the [128-water winding counts](src/iceindex/data/population2.csv) without constructing the index. `Index(2)` builds the larger index. An optional `cache="ih2.bin"` saves a checked snapshot for reuse on filesystems with hard links.

The 128-water population takes 79 bits to address. A first sample from a
64-bit seed has at most $2^{64}$ possible results, even if every seed
gives a different result. For a draw over the [entire range](APPLICATIONS.md#cover-the-full-rank-range),
use `ice.unrank(secrets.randbelow(ice.size))` after `import secrets`.

[Morrison et al.](https://doi.org/10.1021/jp963277n) reported the
16-water counts in 1997. The [small-box tests](tests/test_index.py)
compare every rank and winding against the independent counter.
For 128 waters we check the count tables, selected round trips and
[all 256 states](tests/test_extreme.py) with both horizontal windings
equal to −16. We have not enumerated every large-box state.

## What the model leaves out

The numbers depend on the GenIce 1h cells, oxygen labels and periodic
boundaries. Rotations and translations can have different ranks. Equal
weight on allowed diagrams ignores energy differences. A thermal
simulation still needs a physical model.

The rank sampler draws with replacement. With `zero=True` it starts
with zero vertical winding and rejects nonzero horizontal components.
Exhausting `max_tries` raises an error. The seed exporter follows GenIce3’s
own distribution. Its polarization target can leave a residual.
Use the [sector check](APPLICATIONS.md#choose-a-winding-sector)
if zero winding is required.

## Reproduce or change the experiment

Change 101 to 2,969 and check the round trip. At 2,970, `unrank` must
raise `IndexError`. The [integration guide](AGENTS.md) covers input
validation, dependencies, building both tables, a different water model
and a fresh seed range. Recheck the output after changing library
versions, as graph iteration order and floating-point ties can vary.

## Credits and terms

Nick Oak · OpenAI Codex assisted with engineering, experiments, verification and writing. This research software has not been peer reviewed. [Citation](CITATION.cff) · [Credits and upstream terms](NOTICE.md) · [Build and reproduce](AGENTS.md)

Original software and code snippets are source-available under [PolyForm Noncommercial 1.0.0](LICENSE). Original writing is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). For [commercial software licensing](https://github.com/btw-research/iceindex/issues), post only a non-confidential request to connect.
