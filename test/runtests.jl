using GraphsEnum
using Graphs
using Random
using Test

using GraphsEnum: are_connected, vertex_iter

function brute_force_subgraphs(g::AbstractGraph; maxsize=nv(g))
    out = Set{Vector{Int}}()
    for mask in 0:(2^nv(g) - 1)
        vs = [v for v in 1:nv(g) if !iszero((mask >> (v - 1)) & 1)]
        length(vs) <= maxsize || continue
        if isempty(vs) || is_connected(induced_subgraph(g, vs)[1])
            push!(out, vs)
        end
    end
    return out
end

function brute_force_are_connected(g::AbstractGraph, targets, allowed)
    reachable = [v for v in targets if allowed[v]]
    length(reachable) <= 1 && return true

    h, vmap = induced_subgraph(g, findall(allowed))
    component = Dict{Int,Int}()
    for (i, c) in enumerate(connected_components(h)), x in c
        component[vmap[x]] = i
    end
    return all(component[v] == component[reachable[1]] for v in reachable)
end

subgraph_vertexsets(g; kwargs...) = collect(connected_vertex_sets(g; kwargs...))

buffers(g) = (explored=zeros(Bool, nv(g)), queue=zeros(eltype(g), nv(g)))

@testset "GraphsEnum" begin
    g = path_graph(4)
    b = buffers(g)

    @test are_connected(g, [1, 2]; allowed=Bool[1, 1, 1, 1], b...)
    @test are_connected(g, [1, 4]; allowed=Bool[1, 1, 1, 1], b...)
    @test !are_connected(g, [1, 4]; allowed=Bool[1, 1, 0, 1], b...)

    # a target outside `allowed` counts as reachable and must not seed the search
    @test are_connected(g, [1, 3]; allowed=Bool[0, 0, 1, 1], b...)
    @test are_connected(g, [1, 2]; allowed=Bool[1, 0, 0, 0], b...)

    # degenerate target sets
    @test are_connected(g, Int[]; allowed=Bool[1, 1, 1, 1], b...)
    @test are_connected(g, [2]; allowed=Bool[1, 1, 1, 1], b...)
    @test are_connected(g, [1, 2, 3, 4]; allowed=Bool[0, 0, 0, 0], b...)

    # bitvector and index-list forms agree
    @test are_connected(g, Bool[1, 0, 0, 1]; allowed=Bool[1, 1, 0, 1], b...) ==
          are_connected(g, [1, 4]; allowed=Bool[1, 1, 0, 1], b...)

    Random.seed!(1)
    for _ in 1:2000
        n = rand(2:7)
        g = erdos_renyi(n, rand() * 0.8 + 0.1)
        allowed = rand(Bool, n)
        targets = sort(randperm(n)[1:rand(1:n)])
        @test are_connected(g, targets; allowed, buffers(g)...) ==
              brute_force_are_connected(g, targets, allowed)
    end

    # vertex_iter
    @test collect(vertex_iter(Bool[1, 0, 1, 1])) == [1, 3, 4]
    @test collect(vertex_iter([1, 3, 4])) == [1, 3, 4]
    @test isempty(collect(vertex_iter(Bool[0, 0])))

    # connected_subgraphs
    for g in [
        SimpleGraph(0),
        SimpleGraph(1),
        SimpleGraph(3),
        path_graph(5),
        cycle_graph(6),
        complete_graph(6),
        star_graph(6),
        Graphs.grid([3, 3]),
        binary_tree(3),
        blockdiag(path_graph(3), cycle_graph(3)),
    ]
        @test Set(subgraph_vertexsets(g)) == brute_force_subgraphs(g)
    end

    # regressions 
    # triangle 4-5-6, each vertex carrying one neighbour outside the subgraph.
    g = SimpleGraph(6)
    for (u, v) in [(4, 5), (5, 6), (4, 6), (1, 4), (2, 5), (3, 6)]
        add_edge!(g, u, v)
    end
    @test Set(subgraph_vertexsets(g)) == brute_force_subgraphs(g)

    # 4x4 grid; 11506 non-empty connected induced subgraphs, plus the empty one
    @test length(subgraph_vertexsets(Graphs.grid([4, 4]))) == 11507

    # random graphs
    Random.seed!(2)
    for _ in 1:300
        g = erdos_renyi(rand(1:8), rand() * 0.9)
        vsets = subgraph_vertexsets(g)
        @test Set(vsets) == brute_force_subgraphs(g)
        @test length(vsets) == length(Set(vsets)) # no duplicates
        @test all(((h, _),) -> nv(h) == 0 || is_connected(h), connected_subgraphs(g))

        # the vmap must name the vertices of `g` that induced the subgraph
        @test all(connected_subgraphs(g)) do (h, vmap)
            nv(h) == length(vmap) && induced_subgraph(g, vmap)[1] == h
        end
        # both entry points enumerate the same sets, in the same order
        @test [vmap for (_, vmap) in connected_subgraphs(g)] == vsets
    end

    Random.seed!(3)
    for _ in 1:200
        g = erdos_renyi(rand(1:7), rand() * 0.9; is_directed=true)
        @test Set(subgraph_vertexsets(g)) == brute_force_subgraphs(g)
    end

    # maxsize
    g = Graphs.grid([3, 3])
    for maxsize in 0:nv(g)
        @test Set(subgraph_vertexsets(g; maxsize)) == brute_force_subgraphs(g; maxsize)
    end

    Random.seed!(4)
    for _ in 1:100
        g = erdos_renyi(rand(1:8), rand() * 0.9)
        maxsize = rand(0:nv(g))
        @test Set(subgraph_vertexsets(g; maxsize)) == brute_force_subgraphs(g; maxsize)
    end

    # maxsize must be non-negative
    @test_throws ArgumentError connected_subgraphs(path_graph(4); maxsize=-1)
    @test_throws ArgumentError connected_vertex_sets(path_graph(4); maxsize=-1)

    # graph eltype is preserved
    g = SimpleGraph{Int32}(path_graph(4))
    @test eltype(connected_subgraphs(g)) == Tuple{SimpleGraph{Int32},Vector{Int}}
    @test all(((h, _),) -> h isa SimpleGraph{Int32}, connected_subgraphs(g))
    @test Set(subgraph_vertexsets(g)) == brute_force_subgraphs(g)

    # iteration protocol
    for iter in (connected_subgraphs(path_graph(4)), connected_vertex_sets(path_graph(4)))
        # the traits are defined on the type
        @test Base.IteratorSize(typeof(iter)) == Base.SizeUnknown()
        @test length(collect(iter)) == 11                      # 10 non-empty + the empty subgraph
        @test length(collect(Iterators.take(iter, 3))) == 3    # needs SizeUnknown on the type
        @test length(collect(zip(iter, 1:3))) == 3             # same
        @test length(collect(iter)) == length(collect(iter))   # restartable
        # nested iteration of a single iterator object must not corrupt the shared scratch buffers
        @test length([(a, b) for a in iter for b in iter]) == 121
    end

    iter = connected_subgraphs(path_graph(4))
    @test Base.eltype(typeof(iter)) == Tuple{SimpleGraph{Int},Vector{Int}}
    @test count(((h, _),) -> nv(h) == 2, collect(iter)) == 3   # the 3 edges of the path
    @test Base.eltype(typeof(connected_vertex_sets(path_graph(4)))) == Vector{Int}
end
