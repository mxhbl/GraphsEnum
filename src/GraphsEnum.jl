module GraphsEnum

using Graphs, ReverseSearch

export connected_subgraphs, spanning_trees

function connected_subgraphs(g::AbstractGraph; maxsize=nv(g), cache=:all)
    N = nv(g)

    explored = zeros(Bool, N)
    queue = zeros(Int, N)

    function ls!(V, U)
        n = 0
        v1 = -1
        # copy U to V and compute the number of vertices
        @inbounds for v in eachindex(U, V)
            n += U[v]
            V[v] = U[v]
            if U[v]
                # record an active vertex in case it is the only one
                v1 = v
            end
        end

        if iszero(n)
            # empty graphs maps onto itself
            return V
        elseif isone(n)
            # 1-vertex graphs map onto empty graph
            V[v1] = false
            return V
        end

        for v in eachindex(U, V)
            U[v] || continue

            V[v] = false
            if vertices_connected(g, neighbors(g, v); allowed=V, explored, queue)
                return V
            else
                V[v] = true
                continue
            end
        end
        throw(ErrorException("No connected subgraph was identified. This should never happen."))
    end
    function adj!(V, U, v, aux)
        v > N && return nothing
        U[v] && return missing

        copyto!(V, U)
        V[v] = true
        if vertices_connected(g, V; allowed=V, explored, queue)
            return V
        else
            return missing
        end
    end

    V0 = Int[]
    rsys = RSSystem(ls, adj, V0)
    rsiter = RSIterator(rsys; maxdepth=maxsize, transform=identity, cache)
    return SubgraphIterator(g, rsiter)
end

struct SubgraphIterator{G<:AbstractGraph,RITER<:RSIterator}
    g::G
    rsiter::RITER
end
function Base.iterate(iter::SubgraphIterator, state::ReverseSearch.RSState)
    x = iterate(iter.rsiter, state)
    isnothing(x) && return x

    (vertices, _), state = x
    return induced_subgraph(iter.g, findall(vertices))[1], state
end
function Base.iterate(iter::SubgraphIterator)
    (vertices, _), state = iterate(iter.rsiter)
    return induced_subgraph(iter.g, findall(vertices))[1], state
end

Base.IteratorSize(::SubgraphIterator) = Base.SizeUnknown()
Base.eltype(::SubgraphIterator{G}) where {G} = G

function vertices_connected(g::AbstractGraph, vertices::AbstractVector{<:Integer};
    allowed::AbstractVector{<:Bool},
    explored::AbstractVector{<:Bool}, 
    queue::AbstractVector{<:Integer})

    (isone(length(vertices)) || isone(sum(allowed))) && return true

    explored .= false
    queue .= false

    # target vertices that are not allowed are counted as reachable
    for v in vertices
        if !allowed[v]
            explored[v] = true
        end
    end

    v0 = vertices[1]
    explored[v0] = true
    queue[1] = v0
    q_start = 1
    q_end = 2
    while q_end > q_start
        v = queue[q_start]
        q_start += 1

        vneighs = is_directed(g) ? Iterators.flatten((outneighbors(g, v), inneighbors(g, v))) : neighbors(g, v)
        for neigh in vneighs
            (!allowed[neigh] || explored[neigh]) && continue
            explored[neigh] = true
            queue[q_end] = neigh
            q_end += 1
        end
        all(@view explored[vertices]) && return true
    end
    return false
end

function vertices_connected(g::AbstractGraph, vertices::AbstractVector{<:Bool};
    allowed::AbstractVector{<:Bool},
    explored::AbstractVector{<:Bool}, 
    queue::AbstractVector{<:Integer})

    (isone(sum(vertices)) || isone(sum(allowed))) && return true

    explored .= false
    queue .= false

    # target vertices that are not allowed are counted as reachable
    for v in 1:nv(g)
        vertices[v] || continue
        if !allowed[v]
            explored[v] = true
        end
    end

    v0 = findfirst(vertices)
    explored[v0] = true
    queue[1] = v0
    q_start = 1
    q_end = 2
    while q_end > q_start
        v = queue[q_start]
        q_start += 1

        vneighs = is_directed(g) ? Iterators.flatten((outneighbors(g, v), inneighbors(g, v))) : neighbors(g, v)
        for neigh in vneighs
            (!allowed[neigh] || explored[neigh]) && continue
            explored[neigh] = true
            queue[q_end] = neigh
            q_end += 1
        end
        all(explored[v] for v in eachindex(explored) if vertices[v]) && return true
    end
    return false
end

end # module GraphsEnum
