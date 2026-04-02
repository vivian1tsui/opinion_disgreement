using GeneralGraphs
using CairoMakie

"""
Convert a floating-point number to string representation with specified significant digits.

# Arguments
- `x::Float64`: The floating-point number to convert.
- `digits::Int`: Number of significant digits.

# Returns
- `String`: String representation of the number.

Determines appropriate rounding base to maintain specified significant digits.
Rounds and converts to string if below current base, otherwise increases base.
Falls back to integer conversion if no suitable float representation found.
Pads with zeros if digit count is insufficient.
"""
function stringify(x::Float64; digits::Int)
    # Initialize base and significant digit count
    base, digit_num = 10, digits - 1
    ans = ""
    # Find appropriate rounding base
    while digit_num > 0
        if x < base
            # Round and convert when base is suitable
            ans = round(x; digits=digit_num) |> string
            break
        else
            # Adjust base and digit count
            base *= 10
            digit_num -= 1
        end
    end
    # Fallback to integer conversion
    if isempty(ans)
        ans = round(Int, x) |> string
    end
    # Count existing digits
    cnt = count(isdigit, ans)
    # Pad with zeros if needed
    if cnt < digits
        ans *= repeat('0', digits - cnt)
    end
    ans
end

stringify(x::Float64) = stringify(x; digits=4)
stringify(x::String) = x

"""
Generate small-world graph using Watts-Strogatz model.

Parameters:
- num_nodes::Int: Number of nodes (≥3)
- p::Float64: Edge retention probability (0-1)

Returns:
- NormalUnweightedGraph: Generated graph instance
"""
function small_world_graph(num_nodes::Int; p::Float64)
    # Ensure minimum node count of 3
    @assert num_nodes >= 3

    # Initialize boundary edges with triangle
    boundary_edges = Set{Tuple{Int,Int}}([(1, 2), (2, 3), (1, 3)])
    interior_edges = Set{Tuple{Int,Int}}()

    # Initialize degree array
    degs = fill(2, num_nodes)

    # Add new nodes starting from 4th
    for i in 4:num_nodes
        # Randomly select and update boundary edges
        (u, v) = rand(boundary_edges)
        delete!(boundary_edges, (u, v))
        push!(boundary_edges, (u, i), (v, i))

        # Randomly retain edge based on probability p
        if rand(Float64) > p
            push!(interior_edges, (u, v))
            degs[u] += 1
            degs[v] += 1
        end
    end

    # Calculate total edges
    num_edges = length(boundary_edges) + length(interior_edges)

    # Initialize adjacency lists with pre-allocation
    adjs = [Int[] for _ in 1:num_nodes]
    foreach(u -> sizehint!(adjs[u], degs[u]), 1:num_nodes)

    # Add boundary edges
    for (u, v) in boundary_edges
        push!(adjs[u], v)
        push!(adjs[v], u)
    end

    # Add interior edges
    for (u, v) in interior_edges
        push!(adjs[u], v)
        push!(adjs[v], u)
    end

    # Sort adjacency lists
    foreach(sort!, adjs)

    # Generate graph name
    p_str = stringify(p; digits=3)[3:end]

    NormalUnweightedGraph(num_nodes, num_edges, "small_world_p$(p_str)_n$(num_nodes÷1000)k", adjs)
end

function generate_small_world(p_list::Vector{Float64})
    node_nums = range(2000; step=2000, stop=50000)
    for p in p_list
        p_str = stringify(p; digits=3)[3:end]
        p_dir = "data/input/small_world/p$(p_str)"
        if !isdir(p_dir)
            mkdir(p_dir)
        end
        for num_nodes in node_nums
            g = small_world_graph(num_nodes; p=p)
            println("Writing $(g.name)...")
            write(joinpath(p_dir, "$(g.name).txt"), g)
        end
    end
end