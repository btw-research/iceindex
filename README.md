# Iceindex · Give an ice crystal a number

A periodic box of 16 water molecules has **2,970** ways to arrange its protons on the ice Ih lattice used here. Pick any integer from 0 to 2,969. Iceindex returns the corresponding arrangement. Feed it back and you get your integer again.

You can also start with a list of **GenIce3 seeds**. The batch exporter prepares the water geometry once, then replays each seed and writes a GROMACS frame. It preserves the distinction between the first and second hydrogen in the file.

A rank identifies one allowed arrangement. A seed specifies a run of the generator. Different seeds can give the same arrangement. Choose the input that your experiment needs.

## Check the small box in a minute

Run the independent [Python oracle](oracle.py) from this repository with Python 3.10 or later. It uses only the standard library.

```sh
python oracle.py
```

The first line should read `States 2970 sectors 85 zero 380`. Each oxygen donates two bonds and accepts two. The oracle visits the oxygens in label order, tries the remaining choices at each site and rejects any branch that would force a third incoming bond. It also checks every solution against the arrangement with all arrows reversed.

The 85 sectors group arrangements by winding. Follow the arrows and count each crossing of a periodic face with its sign. The three signed totals give the winding vector. **380** arrangements have zero winding on all three axes. [Morrison et al.](https://doi.org/10.1021/jp963277n) reported the small-box totals in 1997.

## Select an arrangement

From a fresh environment with a C++17 compiler and Python development headers, run `python -m pip install .`. The build backend uses CMake 3.18+ and pybind11. Compilers without native 128-bit integers also need Boost headers. OpenMP is optional.

```python
from iceindex import Index, population

ice = Index(1)
state = ice.unrank(101)
assert ice.rank(state) == 101
assert ice.size == 2970
assert population(1)[0, 0, 0] == 380

starts = ice.sample(32, zero=True, seed=42)
assert not ice.winding(starts).any()
```

Each bit corresponds to a row of `ice.bonds`. A true bit points from the lower oxygen label to the higher one. The remaining three columns give the image shift in that direction. Reversing a bond negates the shift. Site labels and periodic boundaries matter. Rotated or translated configurations can have distinct ranks.

| GenIce 1h replication | Waters | Labelled arrangements | Zero winding |
|---|---:|---:|---:|
| 1 × 1 × 1 | 16 | 2,970 | 380 |
| 2 × 2 × 2 | 128 | 389,065,475,394,799,574,428,002 | 17,346,906,224,742,550,961,524 |

`population(2)` reads the [128-water winding counts](src/iceindex/data/population2.csv) without constructing the index. `Index(2)` builds the larger index. An optional `cache="ih2.bin"` saves a checked snapshot for reuse on filesystems with hard links.

**How the ranks work.** Cut the periodic lattice into layers. The arrows between adjacent layers form a boundary word. The number of ways to fill the layer between two words tells us how many consecutive ranks to reserve for that choice. Decoding follows the interval that contains the requested rank. Encoding adds up the intervals skipped. The [layer counter](layer.hpp) and [index](index.hpp) work with these counts even when the list of arrangements would be far too large to store.

Sampling draws with replacement. The default rank decoder gives equal probabilities under independent uniform bits. With `zero=True`, it starts in the slice with zero vertical winding and rejects draws with nonzero horizontal components. Exhausting `max_tries` raises an error. The model assigns equal weight to allowed states and includes no energy model.

**A seed limits the first draw.** Even with `seed=None`, `sample` starts a pseudorandom stream from 64 bits. The 128-water box needs 79 bits to address its ranks. Varying the seed alone can reach less than 0.005% of those ranks on the first draw. For a draw over the entire range, use `import secrets` and `ice.unrank(secrets.randbelow(ice.size))`. For the small box, a simple alternative is to draw from the [oracle's](oracle.py) full list.

The [index tests](tests/test_index.py) compare every small rank and winding against the oracle. For the larger box the [boundary test](tests/test_extreme.py) checks the 256 arrangements with both horizontal windings equal to −16. The rest of the large index has exact counting checks and selected round trips.

## Write coordinates or replay seeds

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

## Does a batch pay off?

For a single frame the template setup can cost more than the export itself. The [paired comparison](bench_stream.py) forces both paths even for one frame. It writes both files in full and checks every byte. Use a new output directory for each run.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python bench_stream.py --out runs/tip3p --base 2950100000 --count 1 8 256 --rounds 4
python bench_stream.py --out runs/spce --base 2950200000 --model spce --count 1 8 --rounds 4
```

The default box has 128 waters. Each pair uses the same consecutive seeds, lattice, model and optimization budgets. Stock GenIce3 reuses one object and sets its seed for each frame. The batch pays for its templates. Separate processes alternate order across trials. Timing starts after imports and includes constructing the cell, writing, flushing, syncing and closing the file. Fresh objects check both endpoints outside the timer.

Read `median_paired_ratio` as stock time divided by batch time within each pair, then take the median. Values below one favour stock. Each result directory contains `environment.json`, `pairs.jsonl` and a pair of `.gro` files per trial. The second command changes the water model and seed interval. See [verification](AGENTS.md) for a shorter run and input checks.

Native replay targets CPython 3.12, GenIce3 3.1.3, genice-core 1.6.1, NetworkX 3.7 and NumPy 2.5.5. Graph iteration order and floating-point ties can vary. The benchmark stops on a fallback or a mismatch. Use the comparison on your actual installation before relying on seed compatibility.

The batch path supports pure water with four neighbours per oxygen, unambiguous periodic images, a zero polarization target and no fixed bonds, defects, ions or guests. The target can leave residual polarization. The second optimization stage needs a connected cell and populated target bins. The limit is 99,999 atoms per frame and one million attempts per stage. GenIce3 supplies the sampling distribution. These timings cover file preparation only.

## Credits and terms

Nick Oak · OpenAI Codex assisted with engineering, experiments, verification and writing. This research software has not been peer reviewed. [Citation](CITATION.cff) · [Credits and upstream terms](NOTICE.md) · [Build and reproduce](AGENTS.md)

Original software and code snippets are source-available under [PolyForm Noncommercial 1.0.0](LICENSE). Original writing is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). For [commercial software licensing](https://github.com/btw-research/iceindex/issues), post only a non-confidential request to connect.
