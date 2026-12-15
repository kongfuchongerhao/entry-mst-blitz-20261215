# entry-mst-blitz-20261215

[![make.fun · u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)
[![rank](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/kongfuchongerhao/entry-mst-blitz-20261215/rank.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)
[![reward](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/kongfuchongerhao/entry-mst-blitz-20261215/reward.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)

Exact MST total weight (or -1) for up to 50,000 vertices / 100,000 edges,
weights to 2^62-1. Packed-integer Kruskal: each edge becomes one int
`(w<<32)|(u<<16)|v`, sorted once in C; union-find with path halving and
union by size, early exit at n-1 edges. Dense graphs (m > 8n) first pass a
sample-estimated weight cutoff keeping roughly the lightest 2.5n edges,
with a full-sort fallback if that subgraph is disconnected.

## Run it

```sh
python3 main.py
```

Reads the single graph in `/input/<id>.in`, writes the answer to
`/output/<id>.out` (override with `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`).
