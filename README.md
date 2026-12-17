# Minimum Vertex Cover: Fast Exact Graph Kernel

![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Jaeleahy/minimum-vertex-cover/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Jaeleahy/minimum-vertex-cover/reward.svg)

Entry for the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

Exact minimum vertex cover sizes for batches of up to 64 undirected
graphs with at most 40 vertices each, in pure Python (standard library
only, no network).

## Run

```sh
python3 main.py < sample.txt
```

Input: first integer `T`, then `T` graphs, each starting with `N M`
followed by `M` lines `u v`. Output: one integer per graph, the size
of a minimum vertex cover. In the grading sandbox the program reads
`/input/<id>.in` and writes `/output/<id>.out` instead.

## Method

Per graph: split into connected components; bipartite components are
solved by Koenig's theorem (minimum cover = maximum matching); sparse
components by branch-and-reduce (leaf reduction, maximum-degree
branching, maximal-matching lower bound); dense components as a
maximum clique in the complement graph (Tomita-style branch and bound
with greedy colouring bounds over bitmask adjacency).

## License

MIT, see `LICENSE`.
