# Import Pkg module for package management
using Pkg

# Define constant array containing Git repository URLs to add
const urls = [
    "https://gitee.com/xhs7700/GeneralGraphs.jl#main",
    "https://gitee.com/xhs7700/GraphDatasets.jl#main",
    "https://gitee.com/xhs7700/LinearAlgebraUtils.jl#main",
]

# Iterate through urls array and call Pkg.add for each URL
foreach(url -> Pkg.add(url=url), urls)

# Add common packages: progress bars, graph algorithms, linear algebra utilities, etc.
Pkg.add([
    "ProgressMeter",
    "Laplacians",
    "LoggingExtras",
    "KrylovKit",
    "JLD2",
    "HDF5",
    "CairoMakie",
    "Makie",
])