using GeneralGraphs
using LinearAlgebra, SparseArrays
using Random, Base.Threads
using ProgressMeter

"""
Estimate delta value for given unweighted graph.

# Arguments
- `g::NormalUnweightedGraph`: Input unweighted graph
- `c::Int`: Constant for determining start node count
- `walk_num::Int`: Random walks per start node
- `walk_len::Int`: Length of each random walk

# Returns
Estimated delta value
"""
function sample_delta(g::NormalUnweightedGraph; c::Int, walk_num::Int, walk_len::Int)
    # Get total nodes
    n = num_nodes(g)
    # Select start nodes via random sampling
    walk_nodes_enum = randsubseq(1:n, min(c * sqrt(inv(n)), 1.0)) |> enumerate |> collect

    # Calculate walk capacity
    walk_cap = length(walk_nodes_enum)
    # Initialize π values storage
    vec_pi = Vector{Float64}(undef, walk_cap)
    # Calculate total degree
    d_sum = g.m << 1
    # Parallel compute π values
    @threads for (i, src) in (walk_nodes_enum)
        vec_pi[i] = length(g.adjs[src]) / d_sum
    end

    # Atomic delta for thread-safe updates
    delta_val = Atomic{Float64}(0)

    @warn "Details of sample_delta" c walk_cap walk_num walk_len

    # Init progress bar
    pm = Progress(walk_cap; dt=0.5, desc="Simulating truncated walk:")
    # Parallel random walks
    @threads for (i, src) in (walk_nodes_enum)
        ret_num = 0
        for _ in 1:walk_num
            u = src
            for _ in 1:walk_len
                u == src && (ret_num += 1)
                # Perform single step walk
                u = rand(g.adjs[rand(g.adjs[u])])
            end
        end
        # Calculate node contribution
        node_ans = vec_pi[i] * (ret_num / walk_num - walk_len * vec_pi[i])
        atomic_add!(delta_val, node_ans)
        next!(pm)
    end
    finish!(pm)
    # Final delta estimation
    delta_val[] * n / walk_cap
end

"""
Approximate Kemeny's constant for given graph.

# Arguments
- `g::NormalUnweightedGraph`: Input unweighted graph
- `c::Int`: Constant for determining start node count
- `walk_num::Int`: Random walks per start node
- `walk_len::Int`: Length of each random walk

# Returns
Approximated Kemeny's constant
"""
function sample_kemeny(g::NormalUnweightedGraph; c::Int, walk_num::Int, walk_len::Int)
    n = num_nodes(g)
    walk_nodes_enum = randsubseq(1:n, min(c * sqrt(inv(n)), 1.0)) |> enumerate |> collect

    walk_cap = length(walk_nodes_enum)
    kemeny_partial_val = Atomic{Float64}(0)

    @warn "Details of sample_kemeny" c walk_cap walk_num walk_len

    pm = Progress(walk_cap; dt=0.5, desc="Simulating truncated walk:")
    @threads for (i, src) in (walk_nodes_enum)
        ret_num = 0
        for _ in 1:walk_num
            u = src
            for _ in 1:walk_len
                u == src && (ret_num += 1)
                u = rand(g.adjs[rand(g.adjs[u])])
            end
        end
        atomic_add!(kemeny_partial_val, ret_num / walk_num)
        next!(pm)
    end
    finish!(pm)
    kemeny_partial_val[] * n / walk_cap - walk_len
end