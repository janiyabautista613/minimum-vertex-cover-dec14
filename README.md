# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/janiyabautista613/minimum-vertex-cover-dec14/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/janiyabautista613/minimum-vertex-cover-dec14/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

[![Python 3.13](https://img.shields.io/badge/python-3.13-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)
[![make.fun bounty](https://img.shields.io/badge/make.fun-bounty-orange.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the [make.fun](https://make.fun) bounty
**Minimum Vertex Cover: Fast Exact Graph Kernel**
(`u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd`):
given a batch of up to 64 undirected graphs of up to 40 vertices,
write the exact minimum vertex cover size of each graph, one integer
per line. Least CPU time wins; every answer must be exactly optimal.

## How it works

`main.py` is a hybrid exact solver, choosing per connected component:

- **Components first** — the graph is split into connected components
  with bitmask flood fill; isolated vertices are never in a cover.
  This alone avoids the blow-up a whole-graph search suffers on
  disjoint unions (odd cycles, clique unions, forests).
- **Trees** by a two-state DP from the leaves up; **cycles** directly;
  **sparse bipartite** components by König's theorem (greedy matching
  plus augmenting paths).
- **Leaf batch reduction** — all leaves can be taken into a maximum
  independent set at once (disjoint edges handled separately), so
  leaves and their neighbours are removed in bulk and the remainder
  is re-split. Gated to when leaves are numerous or the graph is
  sparse, where it measurably pays.
- **Everything else** is a maximum independent set, i.e. a maximum
  clique in the complement graph, solved by a Tomita-style
  branch-and-bound over Python-int bitmasks. A greedy colouring of
  the complement (its colour classes are cliques of the original
  graph) bounds every branch. The colour sort picks the highest set
  bit first and records only colour-class end positions; a
  degree-ordered greedy independent set seeds the incumbent. Both
  choices were picked by benchmarking against the alternatives
  (lowest-bit-first colouring, per-vertex colour bounds, dynamic
  greedy, degree relabelling, branch-and-reduce with folding).

Input is read from `$MAKEFUN_INPUT_DIR` (default `/input`), output
written to `$MAKEFUN_OUTPUT_DIR` (default `/output`), matching the
grader. Standard library only, no network.

## Run

```sh
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3 -P -s main.py
```

## Test / benchmark

```sh
python3 benchmark.py            # correctness vs brute force + timings
```

`benchmark.py` checks the solver against brute force on hundreds of
small random graphs and times it on synthetic batches shaped like
the hidden tests (random regular, dense, medium, sparse, bipartite,
trees, planted covers, circulant, disjoint odd cycles).

## License

MIT — see [LICENSE](LICENSE).
