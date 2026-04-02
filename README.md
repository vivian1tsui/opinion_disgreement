# Overview

This is the source code for the paper titled "Behavior and Sublinear Algorithm for Opinion Disagreement on Noisy Social Networks".

The repository is organized as follows:

- `data/graphs.toml`: meta data of used datasets.
- `src/load_realistic.jl`: script code for downloading the datasets and reading realistic graphs.
- `src/load_model.jl`: script code for generating model networks.
- `src/install_deps.jl`: script code for installing dependency libraries.
- `src/approx_impl.jl`: Parallel implementation of the method `ApproxDelta`.
- `src/baseline_impl.jl`: Parallel implementation of the baseline method `SimulateMC`.
- `src/sample_impl.jl`: Parallel implementation of the method `SampleDelta`.

# Requirements

```bash
$ julia src/install_deps.jl
```

# Environment

- System: Ubuntu 24.04
- Julia: 1.11.3