# Minimum Spanning Tree Blitz — Fastest Solver

[![make.fun](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)
[![rank](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/kongfuchongerhao/entry-mst-blitz-20261215/rank.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)
[![reward](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/kongfuchongerhao/entry-mst-blitz-20261215/reward.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)

Entry for the [make.fun bounty](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa):
compute the total weight of a minimum spanning tree as fast as possible.

## What it does

- Reads the first file in `$MAKEFUN_INPUT_DIR` (default `/input`).
- Input format: `n m` followed by `m` edges `u v w`, nodes 0-indexed.
- Writes the MST total weight to `$MAKEFUN_OUTPUT_DIR` (default
  `/output`) in a file with the same stem and a `.out` extension
  (e.g. `case1.txt` → `case1.out`).
- Outputs `-1` when the graph is disconnected, and `0` when `n == 1`.

Example input:

```text
4 5
0 1 1
1 2 2
2 3 3
0 3 10
0 2 5
```

Example output:

```text
6
```

## How it is fast

- **Packed integer keys.** With `k` bits per node id, each edge becomes
  one integer `(w << 2k) | (u << k) | v`. A single integer sort orders
  all edges by weight — no tuples, no per-edge objects — and the scan
  recovers endpoints and weight with shifts and a mask.
- **Kruskal + union-find** with path halving and union by size, stopping
  the moment `n - 1` edges are taken.
- **Exact dense-graph pruning.** On dense inputs a strided sample of the
  weights picks a cutoff `T` so only roughly `O(n log n)` edges weigh at
  most `T`; just those are sorted and scanned first. If they connect the
  graph, Kruskal would never touch a heavier edge, so the result is the
  true MST. If they do not, the remaining edges are sorted and the scan
  continues from the same union-find state — a full Kruskal run split in
  two, never an approximation.
- **Vectorised I/O when numpy is present**: parsing, packing and sorting
  run in C loops, with weights offset by the minimum weight so keys fit
  in signed 64 bits (an argsort fallback covers wider weight ranges).
  Without numpy, the identical packed-key algorithm runs in pure Python.
- Negative weights, self-loops and parallel edges are handled.

## Run

```bash
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Both environment variables are optional and default to `/input` and
`/output`. No arguments are needed; the only dependency is Python 3
(numpy is used opportunistically if installed).
