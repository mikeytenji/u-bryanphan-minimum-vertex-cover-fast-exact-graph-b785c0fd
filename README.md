# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun competition](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/mikeytenji/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/mikeytenji/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for a batch of undirected graphs
(N up to 40), computed as N minus the independence number. The program
reads the single `<id>.in` file in `MAKEFUN_INPUT_DIR` (fallback
`/input`) and writes one answer per graph to `<id>.out` in
`MAKEFUN_OUTPUT_DIR` (fallback `/output`). Standard library only,
run as `python3 -P -s main.py`.

## Algorithm

Adjacency is stored as Python integer bitmasks, so duplicate or
reversed edge lines collapse for free. Isolated vertices are dropped
and each connected component is solved separately, dispatched by its
average and minimum degree:

- **Bipartite components** (average degree 2 to 14 are tested by
  bitmask frontier expansion) are answered by Koenig's theorem: the
  size of a maximum matching, found with Hopcroft-Karp.
- **Sparse or low-minimum-degree components** use a branch-and-bound
  maximum independent set search with degree-0/1 reductions and a
  degree-2 rule (a degree-2 vertex with adjacent neighbours is always
  taken; otherwise some optimum takes it or both of its neighbours),
  branching on a maximum-degree vertex.
- **Everything else** is solved as a maximum clique of the complement
  graph, MCS style: a greedy colouring bound with vertices packed as
  `v | colour << 6`, branching from the highest colour downwards,
  seeded by a greedy independent set in increasing-degree order. The
  colouring loop tracks each colour class as a mask, removes a vertex
  and its complement-neighbours through closed adjacency in one
  operation, and writes into a preallocated order array.

The dispatch keeps each family on the graphs where it wins:
planted/reducible and sparse graphs cascade through the degree-2
reductions, bipartite graphs and forests avoid exponential search,
and dense or regular graphs get the colouring bound.
