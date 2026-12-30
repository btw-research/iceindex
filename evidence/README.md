# When does preparing the cell once pay off?

For each trial, we wrote the full GROMACS trajectory twice. The stock path
reused one GenIce3 object and set the seed for each frame. The batch path
prepared the water templates and replayed those same seeds. Both paid for
constructing the cell, writing, flushing, syncing and closing the file.

[All 20 pairs](paired.csv) matched byte for byte. The [driver](../experiments/bench_stream.py)
also checked the first and last frames with fresh generator objects. For
multi-frame runs it rejected a constant sequence. These timings cover file
preparation only.

| Water model | Frames | Pairs | Median stock time divided by batch time | Smallest to largest ratio |
| --- | ---: | ---: | ---: | ---: |
| TIP3P | 1 | 4 | 0.42 | 0.40 to 0.48 |
| TIP3P | 8 | 4 | 2.21 | 2.07 to 2.23 |
| TIP3P | 256 | 4 | 33.78 | 32.67 to 35.72 |
| SPC/E | 1 | 4 | 0.42 | 0.38 to 0.44 |
| SPC/E | 8 | 4 | 2.07 | 1.25 to 2.33 |

The first TIP3P pair took 0.039 seconds with the stock exporter and 0.081
with the batch exporter. A ratio below one favors stock. The driver forces
both methods even for one frame. The command uses stock directly below
eight frames.

## Check the table

Each row gives the first of `frames` consecutive seeds, which method ran
first, elapsed seconds, byte count per file and the common SHA-256. Trials
start at zero for each setting. Recover the medians from the repository root.

```sh
python3 - <<'PY'
import csv
from collections import defaultdict
from statistics import median

ratios = defaultdict(list)
with open("evidence/paired.csv", newline="") as f:
    for row in csv.DictReader(f):
        key = row["model"], int(row["frames"])
        ratios[key].append(float(row["stock_seconds"]) / float(row["batch_seconds"]))
for key, group in ratios.items():
    print(*key, len(group), round(median(group), 2))
PY
```

Each division comes before the median. The ranges describe four trials
each. They leave open the variation across systems and the exact frame
count at which the faster method changes.

## Reproduce the comparison

We used Linux x86-64 with one CPU in the process affinity mask,
CPython 3.12.3, Iceindex 0.1.0, GenIce3 3.1.3, genice-core 1.6.1,
NetworkX 3.7 and NumPy 2.5.5. The cell held 128 waters on the `1h`
lattice replicated twice along each axis. Optimization budgets were
1,000 and 0. Separate processes alternated order across trials. Interpreter
startup, imports and checks after each write were outside the timers.

After [installing the wheel and the optional dependencies](../AGENTS.md#build-a-wheel-from-the-source-distribution),
choose a CPU allowed on your Linux host and new output directories.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cpu=$(awk '/Cpus_allowed_list/ {split($2,c,/[-,]/); print c[1]}' /proc/self/status)
taskset -c "$cpu" python experiments/bench_stream.py --out runs/tip3p --base 2950100000 --count 1 8 256 --rounds 4
taskset -c "$cpu" python experiments/bench_stream.py --out runs/spce --base 2950200000 --model spce --count 1 8 --rounds 4
```

Each directory holds `environment.json`, `pairs.jsonl` and the output
files. Compare each pair on your own installation. Floating-point ties
and graph iteration order can change across builds. A fallback or a
mismatch invalidates the comparison.

[Which input to use](../APPLICATIONS.md) · [Credits and terms](../NOTICE.md)
