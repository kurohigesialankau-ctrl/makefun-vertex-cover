# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/kurohigesialankau-ctrl/makefun-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/kurohigesialankau-ctrl/makefun-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the make.fun bounty **"Minimum Vertex Cover: Fast Exact Graph Kernel"** — an exact minimum vertex cover solver in pure Python 3.13 standard library, built for speed.

## How it works

`main.py` reads the batch from the single file in `/input/<id>.in` and writes one answer per graph to `/output/<id>.out`. The answer is `N - alpha`, where `alpha` is the maximum independent set size, computed per connected component with a hybrid exact solver over integer bitmasks:

- **Mid-density components**: maximum clique on the complement graph with a greedy-colouring bound (Tomita-style branch and bound), vertices relabelled by ascending degree, seeded with a minimum-degree greedy independent set.
- **Very sparse or very dense components**: branch on a maximum-degree vertex (take it into the independent set, or exclude it), with degree <= 1 reductions and memoisation over candidate masks.

Isolated vertices and repeated edges are handled by construction (adjacency is a bitmask per vertex).

## Measured

- All 3 public examples pass, including the practice test (38 random regular graphs of 40 vertices).
- 3,000 random small graphs (n <= 14, densities 0-100%) cross-checked against brute force: 0 mismatches.

## Run it

```bash
python3 main.py
```

## Competition

[https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
