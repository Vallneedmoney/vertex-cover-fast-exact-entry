# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Vallneedmoney/vertex-cover-fast-exact-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Vallneedmoney/vertex-cover-fast-exact-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
"Minimum Vertex Cover: Fast Exact Graph Kernel": given a batch of graphs
(N <= 40, duplicate edges allowed), output the exact minimum vertex cover
size of each graph, as fast as possible.

## Approach

`main.py` (Python 3.13, standard library only) reads the batch from
`/input/<id>.in` and writes answers to `/output/<id>.out`. Adjacency is held
in Python-int bitmasks, so duplicate edges collapse through the OR used to
build it. Vertices are relabelled by descending degree and each connected
component is solved by structure:

- **Bipartite** components: Koenig's theorem, tau = maximum matching size.
- **Dense** components: Tomita max-clique branch and bound with greedy
  colouring on the complement graph (alpha = omega of the complement).
- **Sparse / medium** components: maximum independent set branch and bound
  with isolated/leaf reductions, a greedy clique-cover bound, a matching
  bound, memoisation on the candidate mask, and branching on a
  maximum-degree vertex. Tau = n - alpha.

Incumbents come from deterministic greedy independent-set heuristics
(degree orderings plus seeded shuffles), so output is byte-identical
between runs.
