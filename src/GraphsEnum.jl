module GraphsEnum

using Graphs, ReverseSearch

export connected_subgraphs, spanning_trees

struct SubgraphIter{G<:AbstractGraph,RITER<:RSIterator}
    g::G
    rsiter::RITER
end
function Base.iterate(iter::SubgraphIter, state::ReverseSearch.RSState)
    x = iterate(iter.rsiter, state)
    isnothing(x) && return x

    (vertices, _), state = x
    return induced_subgraph(iter.g, findall(vertices))[1], state
end
function Base.iterate(iter::SubgraphIter)
    (vertices, _), state = iterate(iter.rsiter)
    return induced_subgraph(iter.g, findall(vertices))[1], state
end

Base.IteratorSize(::SubgraphIter) = Base.SizeUnknown()
Base.eltype(::SubgraphIter{G}) where {G} = G

function connected_subgraphs(g::AbstractGraph; maxsize=nv(g))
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
            if are_connected(g, neighbors(g, v); allowed=V, explored, queue)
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

        copyto!(V, U)
        V[v] = true
        if are_connected(g, V; allowed=V, explored, queue)
            return V
        else
            return missing
        end
    end

    V0 = zeros(Bool, N)
    rsys = RSSystem(ls!, adj!, V0)
    rsiter = RSIterator(rsys; maxdepth=maxsize, copy_output=false, cache=CacheNothing())
    return SubgraphIter(g, rsiter)
end

function spanning_trees(g::AbstractGraph; cache=:all)
    N = nv(g)

    explored = zeros(Bool, N)
    queue = zeros(eltype(g), N)

    function ls!(V, U)
    
    end
    function adj!(V, U, v, aux)
       
    end

    V0 = zeros(Bool, N)
    rsys = RSSystem(ls!, adj!, V0)
    rsiter = RSIterator(rsys; maxdepth=maxsize, transform=identity, cache)
    return SubgraphIter(g, rsiter)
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
    onlyone(vertices) || onlyone(allowed) && return true

    explored .= false
    queue .= false

    # target vertices which are not allowed are counted as reachable
    for v in vertex_iter(vertices)
        if !allowed[v]
            explored[v] = true
        end
    end

    v0 = firstvertex(vertices)
    explored[v0] = true
    queue[1] = v0
    q_start = 1
    q_end = 2
    while q_end > q_start
        v = queue[q_start]
        q_start += 1

        vneighs = is_directed(G) ? Iterators.flatten((outneighbors(g, v), inneighbors(g, v))) : neighbors(g, v)
        for neigh in vneighs
            (explored[neigh] || !allowed[neigh]) && continue
            explored[neigh] = true
            queue[q_end] = neigh
            q_end += 1
        end
        all(explored[v] for v in vertex_iter(vertices)) && return true
    end
    return false
end

# Define methods for vertices as bitvector, or list of integers
@inline onlyone(vertices::AbstractVector{<:Bool}) = isone(sum(vertices)) 
@inline onlyone(vertices::AbstractVector{<:Integer}) = isone(length(vertices))
@inline vertex_iter(vertices::AbstractVector{<:Bool}) = Iterators.filter(v->vertices[v], eachindex(vertices))
@inline vertex_iter(vertices::AbstractVector{<:Integer}) = vertices
@inline firstvertex(vertices::AbstractVector{<:Bool}) = findfirst(vertices)
@inline firstvertex(vertices::AbstractVector{<:Integer}) = vertices[1]

end # module GraphsEnum
