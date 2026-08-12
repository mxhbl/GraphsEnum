# GraphsEnum.jl

[![CI](https://github.com/mxhbl/GraphsEnum.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/mxhbl/GraphsEnum.jl/actions/workflows/CI.yml)
[![Coverage](https://codecov.io/gh/mxhbl/GraphsEnum.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/mxhbl/GraphsEnum.jl)

Enumeration of subgraph families, built on [ReverseSearch.jl](https://github.com/mxhbl/ReverseSearch.jl).

The enumerations make use of the [reverse search](https://en.wikipedia.org/wiki/Reverse-search_algorithm) algorithm, which arranges the subgraphs into a tree by defining a parent function that maps each subgraph to a unique predecessor. Enumeration is then a depth-first traversal of that tree, holding only the current branch, so each subgraph is reached along exactly one path and is produced exactly once by construction.

This gives memory use independent of how many subgraphs are produced, a bound on the delay between successive results that does not degrade as the enumeration goes on, and the freedom to stop at any point having paid only for what you consumed.

## Usage

```julia
using Graphs, GraphsEnum

g = Graphs.grid([4, 4])

for (h, vmap) in connected_subgraphs(g)
    # `h` is a connected induced subgraph. `vmap` are the vertices of `g` inducing it
end
```

Subgraphs are yielded as `(h, vmap)` pairs, following the convention of `Graphs.induced_subgraph`. The iterators are lazy and unbounded, so combine them with `Iterators.take`, `Iterators.filter`, or an early `break`. See the docstring of `connected_subgraphs` for details.

## Performance

Throughput in subgraphs per second, on an Apple M3 Pro with Julia 1.12, single-threaded. Enumerations that do not terminate in reasonable time were measured over their first 200000 subgraphs. The rest were measured over the full enumeration. 

| graph | n/m | subgraphs | `connected_vertex_sets` | `connected_subgraphs` |
| --- | --- | --- | --- | --- |
| `path_graph(20)` | 20/19 | 211 | 3.2M/s | 1.2M/s |
| `smallgraph(:petersen)` | 10/15 | 569 | 3.0M/s | 1.2M/s |
| `complete_graph(12)` | 12/66 | 4096 | 1.5M/s | 517k/s |
| `grid([4,4])` | 16/24 | 11507 | 2.3M/s | 717k/s |
| `grid([6,6])` | 36/60 | >2×10⁵ | 987k/s | 419k/s |
| `grid([10,10])` | 100/180 | >2×10⁵ | 509k/s | 278k/s |
| `erdos_renyi(30, 0.2)` | 30/92 | >2×10⁵ | 315k/s | 215k/s |
| `erdos_renyi(50, 0.2)` | 50/236 | >2×10⁵ | 168k/s | 130k/s |
| `complete_graph(50)` | 50/1225 | >2×10⁵ | 177k/s | 105k/s |
| `erdos_renyi(100, 0.5)` | 100/2449 | >2×10⁵ | 39k/s | 33k/s |

The cost per subgraph is governed by the size and density of the host graph. Building an induced subgraph for each result roughly halves the rate on sparse graphs.

## References

  - Avis, D. & Fukuda, K. Reverse search for enumeration.
    *Discrete Applied Mathematics*, **65**, 21-46 (1996).
    [doi:10.1016/0166-218x(95)00026-n](https://doi.org/10.1016/0166-218x(95)00026-n)
