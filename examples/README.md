# Examples

The examples have their own environment, `examples/Project.toml`, which develops the
package from the parent directory, pins BallArithmetic and CertifiedPseudospectra to commits,
and adds the plotting and I/O packages the scripts load. From the repository root:

```
julia --project=examples -e 'using Pkg; Pkg.instantiate()'
GKSwstype=100 julia --project=examples examples/<file>.jl
```

The scripts in this directory are written for Literate.jl. `docs/render_examples.jl` runs
each of them and writes its page, with output and figures, to `docs/src/examples/`; the pages
are committed, and the documentation build uses them without running anything. Each page
records the SHA-256 of its source, and `docs/check_examples.jl`, run on CI, fails when a source
has changed since its page was rendered. To render again:

```
GKSwstype=100 julia --project=examples docs/render_examples.jl              # all examples
GKSwstype=100 julia --project=examples docs/render_examples.jl two_grid     # one
```

`GMNP/` holds the scripts of the numerical experiments of Galatolo, Monge, Nisoli, Poloni,
Chaos, Solitons & Fractals 170 (2023) 113329, at the paper's sizes; see `GMNP/README.md`.
