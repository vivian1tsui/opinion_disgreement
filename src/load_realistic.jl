using GeneralGraphs, GraphDatasets
using TOML

"""
Download and process realistic graph datasets

This function downloads and processes graph datasets based on provided dictionary parameters,
returning a standardized unweighted graph object.

Key features:
- Determines data source from the `source` field
- Downloads data using appropriate methods based on source
- Processes data (extracts largest connected component)
- Returns standardized unweighted graph

# Arguments
- `d::AbstractDict`: Dictionary containing graph dataset info (source, filename, graph name, etc.)

# Returns
- `NormalUnweightedGraph`: Processed standardized unweighted graph
"""
function download_realistic_graph(d::AbstractDict)::NormalUnweightedGraph
    # Extract necessary information from the dictionary
    source, file_name = d["source"], d["file_name"]
    # Validate data source
    @assert source in ["NetworkRepo", "KONECT"]
    # Log graph details
    @info "Details of graph $(d["name"])" source file_name n = d["total_n"] m = d["total_m"] LCC_n = d["LCC_n"] LCC_m = d["LCC_m"]

    # Download and process based on source
    if source == "NetworkRepo"
        loadUndiNetworkRepo(d["prefix"], d["internal_name"], d["name"]) |> LCC |> NormalUnweightedGraph
    else
        loadUndiKONECT(d["internal_name"], d["name"]) |> LCC |> NormalUnweightedGraph
    end
end

"""
Load realistic graph from local directory or download if missing

If the graph exists in the specified directory, load and return it directly.
Otherwise download from source, save to directory, then load.

# Arguments
- `d::AbstractDict`: Graph metadata dictionary (source, filename, node/edge counts, etc.)
- `dir_path::AbstractString`: Directory path (default: "data/input/realistic")

# Returns
- `NormalUnweightedGraph`: Loaded unweighted graph
"""
function load_realistic_graph(d::AbstractDict, dir_path::AbstractString="data/input/realistic")::NormalUnweightedGraph
    source, file_name = d["source"], d["file_name"]
    file_path = joinpath(dir_path, "$file_name.txt")

    if !isfile(file_path)
        # Download and save graph if missing
        g = download_realistic_graph(d)
        write(file_path, g)
        g
    else
        # Load existing graph with logging
        @info "Details of graph $(d["name"])" source file_name n = d["total_n"] m = d["total_m"] LCC_n = d["LCC_n"] LCC_m = d["LCC_m"]
        NormalUnweightedGraph(d["name"], file_path)
    end
end

"""
Download realistic dataset and save as text file

# Arguments
- `d::AbstractDict`: Dataset info dictionary (source, filename, etc.)
- `dir_path::AbstractString`: Output directory (default: "data/input/realistic")
"""
function download_realistic_data(d::AbstractDict, dir_path::AbstractString="data/input/realistic")
    source, file_name = d["source"], d["file_name"]
    file_path = joinpath(dir_path, "$file_name.txt")

    @assert source in ["NetworkRepo", "KONECT", "FILE"]
    if !isfile(file_path)
        write(file_path, download_realistic_graph(d))
    else
        @info "File of graph $(d["name"]) already exists"
    end
end