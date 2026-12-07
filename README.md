# GRN

[![Build Status](https://github.com/BgroveP/GRN/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/BgroveP/GRN/actions/workflows/CI.yml?query=branch%3Amain)

## Overview

GRN.jl estimates gene regulatory networks from gene expression data, optionally jointly with genotype (marker) data, using a Bayesian linear model and Gibbs sampling. The model links each gene's expression to the expression of the other genes (gene-gene effects) and, when marker data are supplied, to marker genotypes (marker-gene effects).

The prior for each effect group is selectable per relation type:

- `SpikeSlab(; includeprob, var, vardf)` — spike-and-slab prior with sampled inclusion probabilities (default)
- `Ridge(; var, vardf)` — Gaussian prior on all effects with a sampled per-gene prior variance
- `Laplace(; lambda2, a, b)` — Bayesian lasso prior with per-effect local variances and a sampled per-gene penalty.

Sampled parameters are written to tab-separated output files, one row per retained MCMC iteration.

## Requirements

- Julia 1.10 or newer
- The `DelimitedFiles` standard library to load CSV input in the example below

## How to run

Install the package from this repository, for example from a Julia session:

```julia
using Pkg
Pkg.add(url = "https://github.com/BgroveP/GRN")
```

or, for development, clone the repository and activate the package in the project folder with `Pkg.develop(path = "...")`.

The analysis is run with the `grn` function, which takes a matrix `Y` of gene expressions (observations by genes) and, optionally, a matrix `M` of genotypes (observations by markers):

```julia
using DelimitedFiles
using GRN

# Load the input
Y = readdlm("data/Y.csv", ',')   # n × m gene expressions
M = readdlm("data/M.csv", ',')   # n × u genotypes

# Run the MCMC: iterations 1:9999 are burn-in, and parameters are written to file for iterations 10000, 10050, ..., 100000
grn(Y, M, 10000:50:100000, outpath = "grn_example")
```

The `chain` argument (an increasing range of iteration numbers) controls both the number of MCMC iterations run and which of them are written to the output files: iterations before `first(chain)` are treated as burn-in, and every iteration in `chain` is saved. A convenience method `grn(Y, chain; ...)` runs an analysis without genotype data.

### Priors

The priors for gene-gene (`G`) and marker-gene (`Q`) effects are selected with the `Gprior` and `Qprior` keys, and hyperparameters are set with the remaining keys of the `priors` NamedTuple:

```julia
# Spike-and-slab priors with custom hyperparameter priors
grn(Y, M, 10000:50:100000, outpath = "grn_example2", priors = (Gpi = 0.01, Qpi = 0.01, Rvar = 0.01))

# Bayesian lasso prior for gene-gene effects, ridge prior for marker-gene effects
grn(Y, M, 10000:50:100000, outpath = "grn_example3", priors = (Gprior = Laplace(), Qprior = Ridge()))
```

A complete list of prior keys is in the docstring of `grn`.

### Continuing an analysis

`grn(path, Y, M, chain)` continues an analysis from the last iteration stored in its
output folder, for example to collect more samples or to resume a run that
was stopped. The output files hold the sampled parameters but not the input
data or the fixed prior settings, so give the same `Y`, `M`, `X`, and
`priors` as in the call to `grn`. The prior types, output format, and
compression are read from the files.

```julia
grn(Y, M, 10000:50:100000, outpath = "grn_example")

# 50000 more iterations, every 50th appended to the files in grn_example
grn("grn_example", Y, M, 50:50:50000)
```

The `chain` is counted from the restart, and no burn-in is needed, since the
chain continues from a sample of the earlier run. If the earlier run was
interrupted (for example by a time limit), its files can end with a partial
row or an unfinished gzip stream. The run is then continued from the last
iteration that is complete in all files, and the new iterations must go to a
new folder:

```julia
grn("grn_example", Y, M, 50:50:50000; outpath = "grn_example_part2")
```

Text output stores 10 significant digits, so a run continued from `.tsv`
files starts from a rounded state; binary output (`format = :bin`) is
restored exactly.

### Output

The analysis writes one tab-separated file (`.tsv`) per output parameter to the
`outpath` folder, one row per retained iteration. When genotype data are
supplied, files are prefixed with `G_` for gene-gene effects and `Q_` for
marker-gene effects (for example `G_effects.tsv` and `Q_effects.tsv`); without
genotype data only the `G_` and base files are created.

### The inferred network

`summarize` reads an output folder and returns the regulatory network as a
list of edges, without effect sizes: every regulator (gene or marker) →
target gene edge whose posterior inclusion probability (PIP) is above
`threshold` (default 0.5, the median probability model). The PIP is the
share of stored iterations in which the effect is non-zero, so it needs the
spike-and-slab prior; effect groups with `Ridge` or `Laplace` priors are
skipped with a warning.

```julia
net = summarize("grn_example")                 # (regulator, target, type, pip), strongest first
net = summarize("grn_example"; threshold = 0.9, genes = genenames, markers = snpnames,
                outfile = "network.tsv")       # also write the edges to a file
```

Genes and markers are named `G1`, `G2`, … and `M1`, `M2`, … unless names are
given. The files are streamed, so this also works on a running analysis.

#### Plotting the network

The edge list can be drawn with [Graphs.jl](https://github.com/JuliaGraphs/Graphs.jl)
and [GraphMakie.jl](https://github.com/MakieOrg/GraphMakie.jl). These are not
dependencies of GRN.jl; install them in your own environment
(`] add Graphs GraphMakie CairoMakie`).

```julia
using GRN, Graphs, GraphMakie, CairoMakie

net = summarize("grn_example"; threshold = 0.9)

# Nodes: every gene or marker in an edge, numbered 1, 2, ...
nodes = unique(vcat(net.regulator, net.target))
id = Dict(name => i for (i, name) in enumerate(nodes))

g = SimpleDiGraph(length(nodes))
for (r, t) in zip(net.regulator, net.target)
    add_edge!(g, id[r], id[t])
end

# Markers in orange, genes in blue
markerset = Set(net.regulator[net.type .=== :marker])
colors = [n in markerset ? :orange : :steelblue for n in nodes]

fig, ax, p = graphplot(g; nlabels = nodes, node_color = colors, arrow_show = true)
hidedecorations!(ax); hidespines!(ax)
save("network.png", fig)
```

A network of thousands of genes is unreadable as one picture. Plot part of
it, for example the regulators and targets of one gene:

```julia
v = id["G3"]
sub, vmap = induced_subgraph(g, neighborhood(g, v, 1; dir = :both))
fig, ax, p = graphplot(sub; nlabels = nodes[vmap], node_color = colors[vmap], arrow_show = true)
hidedecorations!(ax); hidespines!(ax)
```

To browse the whole network interactively, write it with
`summarize(...; outfile = "network.tsv")` and import the file into
[Cytoscape](https://cytoscape.org) (File → Import → Network from File) or
[Gephi](https://gephi.org).

### Preliminary results

`preliminary_posterior` summarizes an output file while the analysis is still
running, or after it was stopped. It uses only complete iterations and
ignores a last row that was cut off mid-write:

```julia
res = preliminary_posterior("grn_example/G_effects.tsv.gz")
res.iterations   # complete iterations on disk so far
res.mean         # posterior mean of each effect
res.pip          # posterior inclusion probability of each effect
```

`preliminary_column` extracts the trace of one or more columns, for example
for trace plots. The effect of predictor `q` on gene `c` is in column
`(c - 1) * p + q`, with `p` the number of genes (`G_effects`) or marker loci
(`Q_effects`):

```julia
rv3 = preliminary_column("grn_example/base_residual_variance.tsv.gz", 3)
tr = preliminary_column("grn_example/G_effects.tsv.gz", [(7 - 1) * m + 2, (7 - 1) * m + 5])
```

`read_output` reads all iterations of a (small) output file into a matrix
with one row per iteration:

```julia
Rvar = read_output("grn_example/base_residual_variance.tsv.gz")   # iterations × genes
B = read_output("grn_example/base_fixedeffects.tsv.gz")           # iterations × (p * genes)
```

Output is buffered, so the files on disk lag somewhat behind the sampler.

### Convergence diagnostics

`ess` computes the effective sample size (bulk, tail, or basic; Vehtari et
al. 2021) from a trace, a matrix of chains, or directly from output files:

```julia
ess("grn_example/G_pi.tsv.gz", 1:m)              # bulk ESS of every gene's pi
ess(["run1/G_pi.bin", "run2/G_pi.bin"], 4)        # two independent chains
ess(preliminary_column("grn_example/G_effects.tsv.gz", 12) .!= 0; kind=:basic)  # inclusion indicator
```

By default the autocorrelations are summed until they die out, as in Stan.
`ess(...; maxlag = 250)` stops at lag 250 and reproduces `MCMCChains.ess`,
which gives a higher, over-optimistic ESS for very slowly mixing chains.

`rhat` computes the split R-hat, by default the rank-normalized version of
Vehtari et al. (2021), the same as `MCMCChains.rhat`. Values below 1.01
indicate convergence. R-hat is most informative across independent chains
(runs with different seeds):

```julia
rhat(["run1/G_pi.tsv.gz", "run2/G_pi.tsv.gz"], 1:m)   # every gene's pi
rhat("grn_example/base_residual_variance.tsv.gz", 3)   # one chain, split in half
```

`MCMCDiagnosticTools` and `MCMCChains` also export `ess` and `rhat`; if both
packages are loaded, call `GRN.ess` and `GRN.rhat`.
