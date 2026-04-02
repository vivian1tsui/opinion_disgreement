using LinearAlgebra, SparseArrays
using Base.Threads, Base.Iterators
using GeneralGraphs
using KrylovKit, ProgressMeter

"""
Simulate Delta value for an unweighted graph.

# Arguments
- `g::NormalUnweightedGraph`: Input unweighted graph
- `walk_num::Int`: Number of random walks to perform
- `tasks_per_thread::Int=2`: Tasks per thread (default: 2)

# Returns
Graph's Delta value
"""
function simulate_delta(g::NormalUnweightedGraph; walk_num::Int, tasks_per_thread::Int=2)
    # Get number of nodes
    n = num_nodes(g)
    # Calculate stationary distribution
    vec_pi = Vector{Float64}(undef, n)
    d_sum = g.m << 1
    # Calculate probabilities using multi-threading
    @threads for src in 1:n
        vec_pi[src] = length(g.adjs[src]) / d_sum
    end

    # Initialize progress bar
    pm = Progress(n * walk_num; dt=0.5)
    # Calculate chunk size for task distribution
    chunk_size = max(1, (n * walk_num) ÷ (tasks_per_thread * nthreads()))
    # Create and distribute tasks
    tasks = map(partition(product(1:n, 1:walk_num), chunk_size)) do chunk
        @spawn begin
            delta_val = zero(Float64)
            vis = Vector{Bool}(undef, n)
            # Perform random walk simulation for each chunk
            for (src, _) in chunk
                u = src
                cnt = 0
                vis_num = 0
                fill!(vis, false)
                hit_sum = zero(Float64)
                # Walk until all nodes visited
                while vis_num < n
                    if !vis[u]
                        vis[u] = true
                        vis_num += 1
                        hit_sum += vec_pi[u] * vec_pi[u] * cnt
                    end
                    cnt += 1
                    u = rand(g.adjs[rand(g.adjs[u])])
                end
                delta_val += vec_pi[src] * hit_sum
                next!(pm)
            end
            delta_val
        end
    end
    # Aggregate results and calculate average
    ans = mapreduce(fetch, +, tasks) / walk_num
    finish!(pm)
    ans
end

"""
Simulate Kemeny value using random walks

# Arguments
- `g::NormalUnweightedGraph`: Input unweighted graph
- `walk_num::Int`: Number of random walks per node
- `tasks_per_thread::Int=2`: Tasks per thread (default: 2)

# Returns
Estimated Kemeny value
"""
function simulate_kemeny(g::NormalUnweightedGraph; walk_num::Int, tasks_per_thread::Int=2)
    # Get number of nodes
    n = num_nodes(g)
    # Calculate stationary distribution
    vec_pi = Vector{Float64}(undef, n)
    d_sum = g.m << 1
    @threads for src in 1:n
        vec_pi[src] = length(g.adjs[src]) / d_sum
    end

    # Initialize progress bar
    pm = Progress(n * walk_num; dt=0.5)
    # Calculate chunk size
    chunk_size = max(1, (n * walk_num) ÷ (tasks_per_thread * nthreads()))
    # Create parallel tasks
    tasks = map(partition(product(1:n, 1:walk_num), chunk_size)) do chunk
        @spawn begin
            kemeny_val = zero(Float64)
            vis = Vector{Bool}(undef, n)
            # Process each random walk task
            for (src, _) in chunk
                u = src
                cnt = 0
                vis_num = 0
                fill!(vis, false)
                hit_sum = zero(Float64)
                # Continue walk until all nodes visited
                while vis_num < n
                    if !vis[u]
                        vis[u] = true
                        vis_num += 1
                        hit_sum += vec_pi[u] * cnt
                    end
                    cnt += 1
                    u = rand(g.adjs[rand(g.adjs[u])])
                end
                kemeny_val += vec_pi[src] * hit_sum
                next!(pm)
            end
            kemeny_val
        end
    end
    # Collect and compute final result
    ans = mapreduce(fetch, +, tasks) / walk_num
    finish!(pm)
    ans
end