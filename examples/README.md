# Examples

The examples have their own environment, `examples/Project.toml`, which develops the
package from the parent directory, pins BallArithmetic and CertifiedPseudospectra to commits,
and adds the plotting and I/O packages the scripts load. From the repository root:

```
julia --project=examples -e 'using Pkg; Pkg.instantiate()'
GKSwstype=100 julia --project=examples examples/<file>.jl
```

The scripts in this directory are written for Literate.jl: `docs/make.jl` turns each into a
page of the documentation. By default, and on CI, the pages show the code without running it;
with `RIM_DOCS_RUN_EXAMPLES=true` in the environment the build runs all but
`4x_perturbed_Fourier_coarse_fine_resolvent.jl`, and the pages carry their output and figures.

`GMNP/` holds the scripts of the numerical experiments of Galatolo, Monge, Nisoli, Poloni,
Chaos, Solitons & Fractals 170 (2023) 113329, at the paper's sizes; see `GMNP/README.md`.
