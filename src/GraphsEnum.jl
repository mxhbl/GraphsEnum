module GraphsEnum

using Graphs, ReverseSearch

export connected_subgraphs, connected_vertex_sets

# Wraps a reverse search whose vertices are index sets over `g` (vertices for the subgraph enumerations, edges
# for the spanning tree enumeration), yielding `transform(g, idx)` for each generated index list `idx`.
# The element type `T` is carried as a type parameter, since it depends on what `transform` returns.
struct SubgraphIter{T,G<:AbstractGraph,F,RITER<:RSIterator}
    g::G
    transform::F
    rsiter::RITER
end
function SubgraphIter{T}(g::G, transform::F, rsiter::RITER) where {T,G<:AbstractGraph,F,RITER<:RSIterator}
    return SubgraphIter{T,G,F,RITER}(g, transform, rsiter)
end

# Build the subgraph of `g` spanning every vertex, containing the edges at the (sorted) indices `eidx`.
# Edge orientation is preserved, so for a directed `g` the result is a directed graph.
function as_tree(g::G, eidx) where {G<:AbstractGraph}
    h = G(nv(g))
    k = 1
    for (i, e) in enumerate(edges(g))
        k > length(eidx) && break
        if i == eidx[k]
            add_edge!(h, src(e), dst(e))
            k += 1
        end
    end
    return h
end

function Base.iterate(iter::SubgraphIter, state=nothing)
    x = isnothing(state) ? iterate(iter.rsiter) : iterate(iter.rsiter, state)
    isnothing(x) && return nothing

    (indices, _), rsstate = x
    return iter.transform(iter.g, findall(indices)), rsstate
end

Base.IteratorSize(::Type{<:SubgraphIter}) = Base.SizeUnknown()
Base.eltype(::Type{<:SubgraphIter{T}}) where {T} = T

"""
    connected_subgraphs(g::AbstractGraph; maxsize=nv(g))

Iterate over all connected induced subgraphs of `g` with at most `maxsize` vertices, without duplication.
For directed graphs, connectivity is understood in the weak sense.

Each subgraph is yielded as a `(h, vmap)` pair, following the convention of `Graphs.induced_subgraph`.
The empty subgraph is included, and is always generated first.
If the subgraphs themselves are not needed, [`connected_vertex_sets`](@ref) enumerates the same vertex sets
without building a graph for each one.

```jldoctest
julia> using Graphs, GraphsEnum

julia> length(collect(connected_subgraphs(path_graph(4))))
11

julia> length(collect(connected_subgraphs(path_graph(4); maxsize=2)))
8

julia> [(nv(h), vmap) for (h, vmap) in connected_subgraphs(path_graph(3))]
7-element Vector{Tuple{Int64, Vector{Int64}}}:
 (0, [])
 (1, [1])
 (1, [2])
 (2, [1, 2])
 (1, [3])
 (2, [2, 3])
 (3, [1, 2, 3])
```

See also [`connected_vertex_sets`](@ref).

## References

  - Avis, D. & Fukuda, K. Reverse search for enumeration.
    *Discrete Applied Mathematics*, **65**, 21-46 (1996).
    [doi:10.1016/0166-218x(95)00026-n](https://doi.org/10.1016/0166-218x(95)00026-n)
"""
function connected_subgraphs(g::AbstractGraph; maxsize=nv(g))
    return connected_subgraph_iter(Tuple{typeof(g),Vector{Int}}, induced_subgraph, g, maxsize)
end

"""
    connected_vertex_sets(g::AbstractGraph; maxsize=nv(g))

Iterate over the vertex sets of `g` that induce a connected subgraph with at most `maxsize` vertices, without
duplication. For directed graphs, connectivity is understood in the weak sense.

Each vertex set is returned as a sorted `Vector{Int}` of vertices of `g`, starting with the empty set.
This is the same enumeration as [`connected_subgraphs`](@ref), and yields exactly the `vmap` of each pair that
`connected_subgraphs` produces, but without constructing the induced subgraphs.

```jldoctest
julia> using Graphs, GraphsEnum

julia> collect(connected_vertex_sets(path_graph(3)))
7-element Vector{Vector{Int64}}:
 []
 [1]
 [2]
 [1, 2]
 [3]
 [2, 3]
 [1, 2, 3]
```

See also [`connected_subgraphs`](@ref).

## References

  - Avis, D. & Fukuda, K. Reverse search for enumeration.
    *Discrete Applied Mathematics*, **65**, 21-46 (1996).
    [doi:10.1016/0166-218x(95)00026-n](https://doi.org/10.1016/0166-218x(95)00026-n)
"""
function connected_vertex_sets(g::AbstractGraph; maxsize=nv(g))
    return connected_subgraph_iter(Vector{Int}, (_, idx) -> idx, g, maxsize)
end

function connected_subgraph_iter(::Type{T}, transform, g::AbstractGraph, maxsize) where {T}
    maxsize >= 0 || throw(ArgumentError("maxsize must be non-negative, got $maxsize."))

    N = nv(g)
    explored = zeros(Bool, N)
    queue = zeros(eltype(g), N)

    function ls!(V, U)
        n = 0
        # copy U to V and compute the number of vertices
        @inbounds for v in eachindex(U, V)
            n += U[v]
            V[v] = U[v]
        end

        if iszero(n)
            # empty graph maps onto itself
            return V
        elseif isone(n)
            # 1-vertex graphs map onto empty graph
            V[findfirst(V)] = false
            return V
        end

        # Remove the first vertex whose removal does not 
        # lead to disconnect (such a vertex must always exist)
        for v in eachindex(U, V)
            U[v] || continue

            V[v] = false
            if are_connected(g, allneighbors(g, v); allowed=V, explored, queue)
                return V
            else
                V[v] = true
                continue
            end
        end
        throw(ErrorException("No connected subgraph was identified. This should never happen, you ran into a bug."))
    end
    function adj!(V, U, v, aux)
        # Add vertex v, if v is connected
        v in eachindex(U, V) || return nothing
        U[v] && return missing

        # U is already connected, so U ∪ {v} is connected iff U is empty or v has a neighbour in U.
        if !any(u -> U[u], allneighbors(g, v)) && any(U)
            return missing
        end

        copyto!(V, U)
        V[v] = true
        return V
    end

    V0 = zeros(Bool, N)
    rsys = RSSystem(ls!, adj!, V0)
    rsiter = RSIterator(rsys; maxdepth=maxsize, copy_output=false, cache=CacheNothing())
    return SubgraphIter{T}(g, transform, rsiter)
end

"""
    are_connected(g::AbstractGraph, vertices;
    allowed::AbstractVector{<:Bool},
    explored::AbstractVector{<:Bool}, 
    queue::AbstractVector{<:eltype(g)})

Determine whether all `vertices` can be reached from one another in the graph `g`, disregarding directedness of edges.
`vertices` may be specified either as a list of indices, or as a bitvector.
This function should be considered internal.

- `allowed` is bitvector of length `nv(g)`, indicating which vertices may be visited during the search. Any target
vertex `v` ∈ `vertices`, for which `allowed[v] == false` is ignored (i.e. it is counted as being connected to the others).
- `explored` is a buffer array of length `nv(g)`. It does not need to be initialized and its value will be overwritten.
- `queue` is a buffer array of length `nv(g)`. It does not need to be initialized and its value will be overwritten.
"""
function are_connected(g::G, vertices; allowed::AbstractVector{<:Bool}, explored::AbstractVector{<:Bool}, queue::AbstractVector{<:eltype(G)}) where {G<:AbstractGraph}
    v0 = 0
    ntargets = 0
    for v in vertex_iter(vertices)
        allowed[v] || continue
        ntargets += 1
        iszero(v0) && (v0 = Int(v)) # set the starting vertex to an allowed vertex
    end

    # zero or one reachable target vertices are trivially connected
    ntargets <= 1 && return true

    explored .= false
    explored[v0] = true

    queue[1] = v0
    q_start = 1
    q_end = 2
    # Stop as soon as every target has been reached, rather than exhausting the component: the targets are
    # typically few and close to the root, so the search usually ends long before the frontier does.
    remaining = ntargets - 1
    while q_end > q_start
        v = queue[q_start]
        q_start += 1

        for neigh in allneighbors(g, v)
            (explored[neigh] || !allowed[neigh]) && continue
            explored[neigh] = true
            if istarget(vertices, neigh)
                remaining -= 1
                iszero(remaining) && return true
            end
            queue[q_end] = neigh
            q_end += 1
        end
    end

    for v in vertex_iter(vertices)
        allowed[v] && !explored[v] && return false
    end
    return true
end

# All vertices adjacent to `v`, disregarding directedness of edges.
# May repeat vertices joined to `v` by edges in both directions, which is harmless for reachability.
@inline function allneighbors(g::G, v) where {G<:AbstractGraph}
    return is_directed(G) ? Iterators.flatten((outneighbors(g, v), inneighbors(g, v))) : neighbors(g, v)
end

# Iterate the vertices, given either as a bitvector, or as any iterable of vertex indices
@inline vertex_iter(vertices::AbstractVector{<:Bool}) = Iterators.filter(v -> vertices[v], eachindex(vertices))
@inline vertex_iter(vertices) = vertices

@inline istarget(targets::AbstractVector{<:Bool}, v) = targets[v]
@inline istarget(targets, v) = v in targets

end # module GraphsEnum
