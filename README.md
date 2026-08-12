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

## References

  - Avis, D. & Fukuda, K. Reverse search for enumeration.
    *Discrete Applied Mathematics*, **65**, 21-46 (1996).
    [doi:10.1016/0166-218x(95)00026-n](https://doi.org/10.1016/0166-218x(95)00026-n)
