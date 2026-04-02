using GeneralGraphs
using LinearAlgebra, SparseArrays
using ProgressMeter
using Random, Base.Threads, Base.Iterators
using Laplacians

"""
Performs parallel map and reduce operations.

Divides the iterator into chunks and executes operations in parallel using multiple threads.
Suitable for processing large datasets in parallel.

# Arguments
- `f`: Map function applied to each element
- `op`: Reduction operation for combining results
- `itr`: Input iterator
- `tasks_per_thread`: Number of tasks per thread (default=2)
- `kwargs...`: Additional keyword arguments

# Returns
Result of map-reduce operation
"""
function parallel_mapreduce(f, op, itr; tasks_per_thread::Int=2, kwargs...)
    # Calculate chunk size ensuring at least one task per thread
    chunk_size = max(1, length(itr) ÷ (tasks_per_thread * nthreads()))

    # Create tasks for each chunk
    tasks = map(partition(itr, chunk_size)) do chunk
        @spawn mapreduce(f, op, chunk; kwargs...)
    end

    # Combine results from all tasks
    mapreduce(fetch, op, tasks; kwargs...)
end

"""
Computes vector dot product with itself

# Arguments
- `x::Vector{Float64}`: Input vector

# Returns
Dot product of the vector with itself (squared norm)
"""
my_dot(x::Vector{Float64}) = dot(x, x)

"""
Edge sampler for efficient random edge sampling.

Fields:
- node_num: Number of nodes
- edge_num: Number of edges
- deg_sums: Cumulative sum array of node degrees for sampling

Constructor initializes from an unweighted graph and computes degree sums.
"""
struct EdgeSampler
    node_num::Int
    edge_num::Int
    deg_sums::Vector{Int}
    function EdgeSampler(g::NormalUnweightedGraph)
        cnt = 0
        deg_sums = Vector{Int}(undef, g.n)
        for i in 1:g.n
            deg_sums[i] = cnt
            cnt += length(g.adjs[i])
        end
        new(g.n, cnt, deg_sums)
    end
end

"""
Select a random edge from EdgeSampler object.

The function randomly selects an edge index, then uses binary search to locate corresponding nodes.

- sampler: EdgeSampler instance containing graph node and edge information
- Returns: Tuple of node indices representing the selected edge
"""
function random_edge(sampler::EdgeSampler)
    cnt = rand(1:sampler.edge_num)
    l, r = 1, sampler.node_num
    ans = 0
    while l <= r
        mid = (l + r) >> 1
        if sampler.deg_sums[mid] < cnt
            ans = mid
            l = mid + 1
        else
            r = mid - 1
        end
    end
    (ans, cnt - sampler.deg_sums[ans])
end

"""
Generate sparsified graph results (Laplacian and incidence matrices) using P^2 sampling.

# Arguments
- `g::NormalUnweightedGraph`: Input unweighted graph
- `edge_ratio::Int`: Sampling ratio (P^2 graph edges = original edges × edge_ratio)

# Returns
Tuple containing:
- `lap`: Laplacian matrix representing connection strengths
- `B`: Incidence matrix representing node-edge relationships
"""
function sparsify(g::NormalUnweightedGraph, edge_ratio::Int)
    # Initialize edge sampler and progress bar
    sampler = EdgeSampler(g)
    sample_num = edge_ratio * g.m
    pm1 = Progress(sample_num; dt=0.5, desc="Sampling edges:")

    chunk_size = max(1, sample_num ÷ nthreads())
    tasks = map(partition(1:sample_num, chunk_size)) do chunk
        @spawn begin
            edge_dict = Dict{Tuple{Int,Int},Int}()
            for _ in chunk
                # Random edge selection with random walk
                u, i = random_edge(sampler)
                v = g.adjs[u][i]
                rand(Bool) && (u, v=v, u)
                v = rand(g.adjs[v])

                next!(pm1)  # Update progress

                u == v && continue  # Skip self-loops
                u > v && (u, v=v, u)  # Ensure ascending order

                edge_dict[(u, v)] = get(edge_dict, (u, v), 0) + 1
            end
            edge_dict
        end
    end

    # Merge edge counts from all threads
    edges = mapreduce(fetch, mergewith(+), tasks)
    finish!(pm1)

    # Matrix initialization
    edge_len = length(edges)
    edge_size = edge_len << 1
    lap_I, lap_J, lap_V = Vector{Int}(undef, edge_size), Vector{Int}(undef, edge_size), Vector{Float64}(undef, edge_size)
    B_I, B_J, B_V = Vector{Int}(undef, edge_size), Vector{Int}(undef, edge_size), Vector{Float64}(undef, edge_size)

    unit_weight = inv(edge_ratio)  # Edge weight calculation

    # Parallel matrix construction
    edges_enum = edges |> enumerate |> collect
    pm2 = Progress(edge_len; dt=0.5, desc="Building sparse matrices:")
    @threads for (i, ((u, v), edge_num)) in edges_enum
        x, y = (i << 1) - 1, i << 1
        w = edge_num * unit_weight

        # Laplacian matrix entries
        lap_I[x], lap_J[x], lap_V[x] = u, v, w
        lap_I[y], lap_J[y], lap_V[y] = v, u, w

        # Incidence matrix entries
        val = sqrt(w)
        B_I[x], B_J[x], B_V[x] = u, i, val
        B_I[y], B_J[y], B_V[y] = v, i, -val

        next!(pm2)
    end
    finish!(pm2)

    lap = sparse(lap_I, lap_J, lap_V, g.n, g.n)
    B = sparse(B_I, B_J, B_V, g.n, edge_len)
    (lap, B)
end

function lap_decomp(adj_mat::SparseMatrixCSC{Float64,Int64})
    n = size(adj_mat, 1)
    B_I, B_J, B_V = Int[], Int[], Float64[]
    rows, vals = rowvals(adj_mat), nonzeros(adj_mat)
    edge_cnt = 0
    for j in 1:n
        for i in nzrange(adj_mat, j)
            row, val = rows[i], vals[i]
            if row >= j
                break
            end
            edge_cnt += 1
            val = sqrt(val)
            push!(B_I, row, j), push!(B_J, edge_cnt, edge_cnt), push!(B_V, val, -val)
        end
    end
    sparse(B_I, B_J, B_V, n, edge_cnt)
end

"""
Computes intermediate matrix results using Laplacian solver.

# Arguments
- `g::NormalUnweightedGraph`: An unweighted graph object
- `c::Int`: Sparsification control parameter

# Returns
Float64 matrix representing intermediate results
"""
function approx_solver(g::NormalUnweightedGraph, c::Int)::Matrix{Float64}
    # Get number of nodes in the graph
    n = num_nodes(g)
    # Sparsify graph to get Laplacian and incidence matrices
    lap, B = sparsify(g, c << 1)
    # Initialize Laplacian solver
    sol = approxchol_lap(lap)
    m = size(B, 2)
    # Calculate column sample count
    k = min(n, ceil(Int, c * log(n)))
    # Compute per-column sample value
    val = sqrt(1 / k)
    # Initialize sample matrix Z
    Z = Matrix{Float64}(undef, k, n)
    # Initialize progress bar
    pm = Progress(k; dt=0.5, desc="Solving Laplacian equations:")
    # Compute Z matrix rows via random sampling and solver
    chunk_size = max(1, k ÷ nthreads())
    tasks = map(partition(1:k, chunk_size)) do chunk
        @spawn begin
            mapvec = Vector{Float64}(undef, m)
            for i in chunk
                for j in 1:m
                    mapvec[j] = rand(Bool) ? val : -val
                end
                Z[i, :] = sol(B * mapvec)
                next!(pm)
            end
        end
    end
    wait.(tasks)
    finish!(pm)
    Z
end

"""
Computes approximate Delta value for graph using Laplacian solver.

# Arguments
- `g::NormalUnweightedGraph`: Input unweighted graph
- `c::Int`: Approximation accuracy parameter

# Returns
Approximated Delta value of the graph
"""
function approx_delta(g::NormalUnweightedGraph; c::Int)
    n = num_nodes(g)
    Z = approx_solver(g, c)

    # Calculate node degrees and stationary distribution
    d = Vector{Int}(undef, n)
    vec_pi = Vector{Float64}(undef, n)
    d_sum = num_edges(g) << 1
    @threads for u in 1:n
        d[u] = length(g.adjs[u])
        vec_pi[u] = d[u] / d_sum
    end

    # Compute Z-vec_pi product
    z_mul_pi = Z * vec_pi

    # Calculate Delta value
    parallel_mapreduce(u -> d[u] * vec_pi[u] * my_dot(Z[:, u] - z_mul_pi), +, 1:n)
end

"""
Computes approximate Kemeny's constant for graph using Laplacian solver.

# Arguments
- `g::NormalUnweightedGraph`: Input unweighted graph
- `c::Int`: Approximation accuracy parameter

# Returns
Approximated Kemeny's constant of the graph
"""
function approx_kemeny(g::NormalUnweightedGraph; c::Int)
    n = num_nodes(g)
    Z = approx_solver(g, c)

    # Calculate node degrees and stationary distribution
    d = Vector{Int}(undef, n)
    vec_pi = Vector{Float64}(undef, n)
    d_sum = num_edges(g) << 1
    @threads for u in 1:n
        d[u] = length(g.adjs[u])
        vec_pi[u] = d[u] / d_sum
    end

    # Compute Z-vec_pi product
    z_mul_pi = Z * vec_pi

    # Calculate Kemeny's constant approximation
    parallel_mapreduce(u -> d[u] * my_dot(Z[:, u] - z_mul_pi), +, 1:n)
end