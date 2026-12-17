# vertex-cover-degeneracy-kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/shincanx/vertex-cover-degeneracy-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/shincanx/vertex-cover-degeneracy-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover solver in pure Python (standard library only),
entered on [make.fun](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).
It reads a batch of undirected graphs (up to 64 graphs of up to 40 vertices)
from `/input/<id>.in` and writes the exact minimum vertex cover size of each
graph, one integer per line, to `/output/<id>.out`.

How it works:

- Leaf peeling: a degree-1 vertex forces its neighbour into some minimum
  cover; isolated vertices are dropped.
- Each remaining component is solved separately; one layered BFS settles
  connected components and bipartiteness together, and bipartite components
  are answered by König's theorem via a greedy-seeded Kuhn maximum matching.
  Simple cycles are answered directly.
- General components are solved as a maximum clique problem on the
  complement graph (minimum vertex cover = n − maximum independent set)
  with a BBMC-style bitmask branch and bound using greedy colouring bounds
  and greedy clique seeds.
- For sparse-to-medium cores the vertices are renumbered by the degeneracy
  (smallest-last) ordering of the complement graph — or by plain degree
  order when the degree spread is wide — which tightens the colouring
  bound substantially on regular and random cores.

## Run it

```sh
python3 main.py < sample.txt
```

With a sample batch on standard input it prints one answer per graph; in
grading it reads the single file in `/input` and writes the matching file
in `/output`.

---

<sub>Entered on [make.fun](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) — the Minimum Vertex Cover: Fast Exact Graph Kernel bounty.</sub>
