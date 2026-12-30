# Which input should I save?

## Return to one arrangement

**I want to share an exact starting state.** Fix the GenIce 1h replication,
oxygen labels, bond order and Iceindex version. Give [`Index`](src/iceindex/__init__.py)
a replication of 1 or 2. Use `unrank(i)` to get the arrows and `rank(state)` to
get the number back. Keep the bond table with arrays passed to other code.
[Every small-box rank](tests/test_index.py) agrees with an independent
enumeration of the set of states.

Two states related by a rotation may have different numbers. If you change
the cell or relabel oxygens, reconstruct the state in that convention before
asking for its rank. To reproduce atom coordinates as well, save your water
model and conversion settings.

## Choose a winding sector

**I need starting configurations with no net flow through the box.**
[`population(1)`](src/iceindex/data/population1.csv) gives the count for
each signed crossing total. The small cell has 380 zero-winding arrangements
out of 2,970. Conditioning on zero therefore excludes 2,590 legal states.
Use `sample(n, zero=True, seed=...)` and check every result with `winding`.
See the [independent enumeration](tests/oracle.py) and [sampling checks](tests/test_index.py).

The sampler draws with replacement and can exhaust its rejection budget.
A zero target in a generator does not by itself guarantee zero winding.
If you need thermal probabilities, specify an energy model separately.

## Cover the full rank range

**Can every arrangement be the first draw?** Compare the [number of
states](src/iceindex/data/population2.csv) with the number of possible
seeds. In the 128-water box even all 64-bit seeds give fewer possible
first draws than there are states. Use `secrets.randbelow(ice.size)`
and `ice.unrank` for a draw that can reach every rank. Save the resulting
number to repeat it. The [boundary test](tests/test_extreme.py) checks all
256 arrangements in a particular extreme slice of this box.

A full-range draw can still repeat an earlier one. If you need distinct
states, check the ranks you already selected.

## Replay a GenIce3 seed batch

**My collaborator has a list of seeds and wants GROMACS frames.** Match
the cell, water model, optimization budgets and [dependency versions](AGENTS.md).
For consecutive seeds, use [`ice-gro`](src/iceindex/cli.py) with a new path.
`--compare` checks the first and last frames against the stock exporter.
For one frame, use stock directly. [All 20 measured pairs](evidence/README.md)
matched in full, including hydrogen order. The batch path paid off on the
eight-frame and 256-frame trials.

A seed identifies a generator run. Different seeds can produce the same
arrow diagram. The files supply initial coordinates without velocities or
physical time. Decline cells with defects or fixed bonds and repeat the
[comparison](experiments/bench_stream.py) after any generator change.

[Overview](README.md) · [Integration and checks](AGENTS.md) · [Credits and terms](NOTICE.md)
