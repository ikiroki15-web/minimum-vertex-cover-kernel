# Minimum Vertex Cover: Fast Exact Graph Kernel

![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/ikiroki15-web/minimum-vertex-cover-kernel/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/ikiroki15-web/minimum-vertex-cover-kernel/reward.svg)

Exact minimum vertex cover for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python 3.13 (standard library only).

`main.py` reads the batch from the single file in the input directory
(`MAKEFUN_INPUT_DIR`, default `/input`) and writes one integer per
graph -- the size of a minimum vertex cover -- to the matching file
in the output directory (`MAKEFUN_OUTPUT_DIR`, default `/output`).

## How it works

Each graph is split into connected components with bitmask frontiers,
which also two-colours them:

- a bipartite component is settled by Koenig's theorem (minimum
  vertex cover = maximum matching, augmenting-path search);
- a sparse component with leaves is solved by branching on a vertex
  of most neighbours, always taking vertices with at most one
  neighbour left, memoised on the remaining vertex set;
- any other component is solved as a maximum clique in the
  complement graph (the independence number), with a Tomita-style
  branch and bound whose greedy colouring is done with bitmask
  operations, seeded by a greedy independent set. Irregular sparse
  components are first renumbered by degree so the colouring bound
  comes out tighter.

Duplicate edges and isolated vertices are handled naturally by the
bitmask adjacency representation. The output is deterministic.
