# The resolvent at 1: Galerkin matrix in L², lifted to the transfer operator

<!-- source: examples/resolvent_lift.jl sha256: b3db54cf0125c11446af10cb4fdf0707f40015063df3add184887de8e0a74680 -->
!!! info "Rendered output"
    Run on nighthawk on 2026-12-08 12:54 UTC, in 166.1 s, with Julia 1.13.3, 16 Julia threads and 64 BLAS threads, at commit 94336d5 of the repository. Source: [`examples/resolvent_lift.jl`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/blob/main/examples/resolvent_lift.jl), SHA-256 `b3db54cf0125c11446af10cb4fdf0707f40015063df3add184887de8e0a74680`.


For a transfer operator ``L`` we bound ``R_s \ge \|(I - L)^{-1}\|_{\mathcal B_s}`` on the
functions of mean zero, where ``\mathcal B_s`` is a space of analytic functions, from two
computations: the ``L^2`` resolvent of a Galerkin matrix ``Q_N``, by a verified singular
value bound, and a Lasota-Yorke inequality of ``L`` from ``\mathcal B_s`` to ``L^1``. The
step from the first to the second is the lift inequality, Proposition B.1 of
[LirioEtAl2026](@cite), which is the proof of [Nisoli2026; Proposition A.7](@cite) at
``z = 1`` on the functions of mean zero.

It is done twice, with the two schemes of that paper:

1. the **Fourier** basis on the circle, ``\mathcal B_s = \mathcal A_η``, for the perturbed
   doubling map ``T(y) = 2y + \tfrac1{10}\sin 2πy``;
2. the **Legendre** basis on ``[0,1]``, ``\mathcal B_s = E_{ρ,2}``, for Lanford's map
   ``T(x) = 2x + \tfrac12x(1 - x) \bmod 1``, with the Galerkin matrix computed from
   Chebyshev interpolation.

The weak norm is ``L^2(dx)`` in both, and both bases are orthonormal in it, so the
Euclidean norm of a coefficient vector is the ``L^2`` norm of the function. At the end, the
``L^2`` resolvent norm of the two matrices on the complex plane, from the verified block
diagonalisation of CertifiedPseudospectra.

    julia --project=examples -t 16 examples/resolvent_lift.jl

> **Experimental**
>
> The lift inequality in the form used here (Proposition B.1), the Lasota-Yorke
> inequalities with the ``L^1`` norm in the second term (Corollaries A.6 and
> A.14) and the bounds on ``δ_N`` are from [LirioEtAl2026](@cite), on arXiv
> and not refereed. The resolvent bound of the last section is from I.
> Nisoli, *A certified resolvent bound via verified block diagonalization*, an
> unpublished draft. [Nisoli2026; Proposition A.7](@cite), of which Proposition B.1 is the
> case ``z = 1``, is published.

````julia
using RigorousInvariantMeasures
using IntervalArithmetic
using BallArithmetic: BallMatrix, miyajima2014a_schurnewton
using CertifiedPseudospectra: block_resolvent_floor, resolvent_bound
import ArbNumerics          # loads doubling_bessel_matrix (the ArbNumerics extension of RIM)
using FFTW                  # loads the Chebyshev assembly behind galerkin_matrix_from_chebyshev
using LinearAlgebra: BLAS, eigvals
using Plots

println("host ", gethostname(), ", Julia threads ", Threads.nthreads(), ", BLAS threads ",
        BLAS.get_num_threads())
````

````
┌ Info: Switching to OpenBLAS with ConsistentFPCSR = 1 flag enabled, guarantees
└         correct floating point rounding mode over all threads.
[ Info: OpenBLAS is giving correct rounding on a (1024,1024) test matrix on 64 threads
[ Info: Julia's matrix sums under a rounding mode agree with the directed operations on the test matrices
WARNING: Imported binding IntervalArithmetic.@biginterval was undeclared at import time during import to RigorousInvariantMeasures.
Generating forwards to /home/isaia/.julia/artifacts/497c61a1c5c3d838edfd8d4b4cf847a31dabf1d0/lib/libopenblas64_.so (clear: 0, verbose: 1, suffix_hint: '(null)')
 -> Autodetected symbol suffix "64_"
 -> Autodetected interface ILP64 (64-bit)
 -> Autodetected normal complex return style
 -> Autodetected gfortran calling convention
 -> CBLAS detected
Processed 5146 symbols; forwarded 5067 symbols with 64-bit interface and mangling to a suffix of "64_"

  1 dependency had output during precompilation:
┌ RigorousInvariantMeasures
│  [Output was shown above]
└  
┌ Info: Switching to OpenBLAS with ConsistentFPCSR = 1 flag enabled, guarantees
└         correct floating point rounding mode over all threads.
[ Info: OpenBLAS is giving correct rounding on a (1024,1024) test matrix on 64 threads
[ Info: Julia's matrix sums under a rounding mode agree with the directed operations on the test matrices
┌ Info: Switching to OpenBLAS with ConsistentFPCSR = 1 flag enabled, guarantees
└         correct floating point rounding mode over all threads.
[ Info: OpenBLAS is giving correct rounding on a (1024,1024) test matrix on 64 threads
[ Info: Julia's matrix sums under a rounding mode agree with the directed operations on the test matrices
Generating forwards to /home/isaia/.julia/artifacts/497c61a1c5c3d838edfd8d4b4cf847a31dabf1d0/lib/libopenblas64_.so (clear: 0, verbose: 1, suffix_hint: '(null)')
 -> Autodetected symbol suffix "64_"
 -> Autodetected interface ILP64 (64-bit)
 -> Autodetected normal complex return style
 -> Autodetected gfortran calling convention
 -> CBLAS detected
Processed 5146 symbols; forwarded 5067 symbols with 64-bit interface and mangling to a suffix of "64_"

  1 dependency had output during precompilation:
┌ RigorousInvariantMeasures → PlotsExt
│  [Output was shown above]
└  
┌ Info: Switching to OpenBLAS with ConsistentFPCSR = 1 flag enabled, guarantees
└         correct floating point rounding mode over all threads.
[ Info: OpenBLAS is giving correct rounding on a (1024,1024) test matrix on 64 threads
[ Info: Julia's matrix sums under a rounding mode agree with the directed operations on the test matrices
Generating forwards to /home/isaia/.julia/artifacts/497c61a1c5c3d838edfd8d4b4cf847a31dabf1d0/lib/libopenblas64_.so (clear: 0, verbose: 1, suffix_hint: '(null)')
 -> Autodetected symbol suffix "64_"
 -> Autodetected interface ILP64 (64-bit)
 -> Autodetected normal complex return style
 -> Autodetected gfortran calling convention
 -> CBLAS detected
Processed 5146 symbols; forwarded 5067 symbols with 64-bit interface and mangling to a suffix of "64_"

  1 dependency had output during precompilation:
┌ RigorousInvariantMeasures → ArbNumericsExt
│  [Output was shown above]
└  
┌ Info: Switching to OpenBLAS with ConsistentFPCSR = 1 flag enabled, guarantees
└         correct floating point rounding mode over all threads.
[ Info: OpenBLAS is giving correct rounding on a (1024,1024) test matrix on 64 threads
[ Info: Julia's matrix sums under a rounding mode agree with the directed operations on the test matrices
Generating forwards to /home/isaia/.julia/artifacts/497c61a1c5c3d838edfd8d4b4cf847a31dabf1d0/lib/libopenblas64_.so (clear: 0, verbose: 1, suffix_hint: '(null)')
 -> Autodetected symbol suffix "64_"
 -> Autodetected interface ILP64 (64-bit)
 -> Autodetected normal complex return style
 -> Autodetected gfortran calling convention
 -> CBLAS detected
Processed 5146 symbols; forwarded 5067 symbols with 64-bit interface and mangling to a suffix of "64_"

  1 dependency had output during precompilation:
┌ RigorousInvariantMeasures → FFTWExt
│  [Output was shown above]
└  
host nighthawk, Julia threads 16, BLAS threads 64

````

Every bound below is an interval or a `Float64` rounded upward; `up` prints the upper end
with all its digits, so the printed number is the bound itself.

````julia
up(x::Interval) = repr(sup(x))
up(x::Real) = repr(x)
````

````
up (generic function with 2 methods)
````

## The lift inequality

Let ``\|f\|_s = \|f\|_{L^1} + V(f)``, with ``V`` a seminorm, and
``\|f\|_{L^2} \le E_{s\to w}\|f\|_s``. The inputs are

- the Lasota-Yorke inequality ``V(Lf) \le AV(f) + B\|f\|_{L^1}``, ``0 \le A < 1``;
- ``δ_N \ge \|L - Q_N\|_{\mathcal B_s \to L^2}``, ``Q_N = Π_NLΠ_N``;
- ``\bar R = \max\{1, R_N\}``, with ``R_N \ge \|(I - Q_N)^{-1}\|_{L^2}`` on the
  functions of mean zero.

If ``D_N := (1 - A)(1 - \bar Rδ_N) - B\bar Rδ_N > 0``, then ``I - L`` is invertible on
the functions of mean zero in ``\mathcal B_s`` and

```math
R_s \le \frac{1}{1 - A}\Bigl(\frac{(1 - A + B)\,\bar R\,\bigl((1 - A)E_{s\to w} + δ_N\bigr)}{D_N} + 1\Bigr).
```

This is `two_norm_resolvent_lift(A, B, Rbar, δ; E_sw)`, whose docstring carries the proof.
Only the inequality for ``L`` enters, none for ``Q_N``. The Lasota-Yorke inequalities below
hold for every ``M``, the index at which the coefficient series is split, with ``A = A_M``
decreasing and ``B = A_M + B'_M`` increasing in ``M``; `best_lift` tries each ``M`` with
``A_M < 1`` and keeps the smallest ``R_s``.

````julia
function best_lift(constants, Ms, Rbar, δ; E_sw)
    best = nothing
    for M in Ms
        c = constants(M)
        sup(c.A_M) < 1 || continue
        A, B = c.A_M, c.A_M + c.Bp_M
        lift = two_norm_resolvent_lift(A, B, Rbar, δ; E_sw)
        lift.R === nothing && continue
        if best === nothing || sup(lift.R) < sup(best.R_s)
            best = (; M, A, B, D_N = lift.D, R_s = lift.R)
        end
    end
    best === nothing && error("D_N > 0 is not certified for any M in $Ms")
    return best
end

function show_lift(name, N, R_N, Rbar, δ, b)
    println(name, ", N = ", N)
    println("  R_N <= ", up(R_N), ",  Rbar = ", up(Rbar), ",  delta_N <= ", up(δ))
    println("  M = ", b.M, ":  A <= ", up(b.A), ",  B <= ", up(b.B))
    println("  D_N >= ", repr(inf(b.D_N)), ",  R_s <= ", up(b.R_s))
end
````

````
show_lift (generic function with 1 method)
````

## 1. Fourier, ``\mathcal A_η``

On the circle, ``e_j(y) = e^{2πijy}``, ``|j| \le N``, and
``V(f) = \sum_{j \ne 0}e^{2πη|j|}|\hat f_j|`` [LirioEtAl2026; Definition A.2](@cite).
Then ``\|f\|_{L^2} \le \sum_j|\hat f_j| \le \|f\|_s``, so ``E_{s\to w} = 1``.
In the code the strip half-width ``η`` is the field `ρ` of `AnnulusGeometry(r, ρ, R)`.

**Geometry.** The Lasota-Yorke inequality comes from the gain of domain of ``L``: for
``r < η < R``, `certify_compatibility` proves that the inverse branches map the strip
``S_R = \{|\operatorname{Im} y| < R\}`` into ``S_r``, by the checks listed in its
docstring, for the lift ``T`` evaluated on `Complex{Interval}` and on `Taylor1` of them.
`search_annulus_geometry` gives, for the ``r`` passed, the certified lower bound `R_image`
on ``|\operatorname{Im} T|`` on ``\partial S_r``; every ``R`` below it passes, and we take
``R`` just below it. ``η = 0.21`` is the value the paper's runs use at ``N = 64``.

````julia
lift_T(x) = 2x + sin(2 * interval(π) * x) / 10

const η = 0.21
const r_F = η - 1e-4
t_geom_F = @elapsed begin
    R_image = search_annulus_geometry(lift_T, [r_F]; degree = 2).R_image
    C_F = certify_compatibility(AnnulusGeometry(r_F, η, R_image - 1e-9), lift_T; degree = 2)
end
println("geometry (r, η, R) = ", (C_F.G.r, C_F.G.ρ, C_F.G.R), ", W <= ", C_F.W,
        "  (", round(t_geom_F; digits = 2), " s)")
````

````
geometry (r, η, R) = (0.2099, 0.21, 0.24621807124261144), W <= 2.697920066126185  (1.14 s)

````

**Lasota-Yorke inequality** [LirioEtAl2026; Corollary A.6](@cite),
`annulus_dfly_l1(C_F, M)`: with ``q = e^{-2π(R - η)}``,

```math
V(Lf) \le A_MV(f) + (A_M + B'_M)\|f\|_{L^1},\qquad
A_M = \frac{2q^{M+1}}{1 - q},\quad B'_M = 2\sum_{j=1}^Me^{2πηj}.
```

**Discretisation error**, the same corollary, `annulus_galerkin_defect(C_F, N)`, with
``M_w = W^{1/2} \ge \|L\|_{L^2\to L^2}``:

```math
δ_N \le \frac{2e^{-2πR(N+1)}}{1 - e^{-2πR}} + M_we^{-2πη(N+1)} .
```

**Galerkin matrix.** For this map the entries are Bessel functions,
``(Q_N)_{jk} = J_{k-2j}(πj/5)``, enclosed by Arb: `doubling_bessel_matrix(N)`, indexed
``j + N + 1``. There is no sampling, so there is no aliasing to bound. For another map
the matrix has to be enclosed together with its aliasing error, as in Lemma A.7
of [LirioEtAl2026](@cite); the FFT assembly of `assemble(::Fourier, D)` encloses the
discrete Fourier coefficients of the samples, not the integrals.

**Resolvent of the matrix.** `l2_resolvent_bound_average_zero(A)` drops the first row and
column and bounds ``\|(I - A_0)^{-1}\|_2`` by the verified SVD of BallArithmetic on the
ball matrix, so we move ``j = 0`` to the front. The span of the ``e_j``, ``j \ne 0``, is
invariant: ``\langle Le_j, e_0\rangle = \int e_j = 0``.

````julia
const N_F = 64
t_mat_F = @elapsed Q = doubling_bessel_matrix(N_F; T = Float64)
perm = [N_F + 1; 1:N_F; N_F+2:2N_F+1]           # j = 0 first, then -N:-1, 1:N
Q_F = BallMatrix(Q[perm, perm])
t_res_F = @elapsed res_F = l2_resolvent_bound_average_zero(Q_F)
δ_F = annulus_galerkin_defect(C_F, N_F)
b_F = best_lift(M -> annulus_dfly_l1(C_F, M), 0:60, res_F.Rbar, δ_F; E_sw = 1)
show_lift("Fourier, perturbed doubling map", N_F, res_F.bound, res_F.Rbar, δ_F, b_F)
println("  matrix ", round(t_mat_F; digits = 2), " s, SVD ", round(t_res_F; digits = 2), " s")
````

````
Fourier, perturbed doubling map, N = 64
  R_N <= 4.448211405940573,  Rbar = 4.448211405940573,  delta_N <= 9.290526626650741e-38
  M = 10:  A <= 0.8040284910260669,  B <= 1.4671361322660816e6
  D_N >= 0.19597150897393306,  R_s <= 3.330144051809311e7
  matrix 0.23 s, SVD 9.01 s

````

## 2. Legendre from Chebyshev, ``E_{ρ,2}``

On ``[0,1]``, ``e_k(x) = (2k+1)^{1/2}P_k(2x - 1)``, orthonormal in ``L^2(dx)``. With
``f = \sum_kc_kT_k(2x - 1)`` in Chebyshev polynomials,
``\|f\|_ρ = (\sum_k|c_k|^2ρ^{2k})^{1/2}`` and ``V(f) = \|f - \ell(f)\|_ρ``, ``\ell(f) = \int f``,
for which ``E_{s\to w} = (1 - ρ^{-2})^{-1/2}`` [LirioEtAl2026; Lemma A.13](@cite).
The Chebyshev basis is orthonormal for the arcsine measure, not for ``dx``; the matrix is
therefore taken in the Legendre basis.

**Geometry.** For ``1 < r < ρ < R``, `certify_compatibility(EllipseGeometry(r, ρ, R), D)`
proves that each inverse branch maps the Bernstein ellipse ``E_R`` into ``E_r``, and
returns ``W \ge \sup_{E_R}\sum_j|τ_j'|``. ``(r, ρ, R) = (3.5, 3.75, 4)`` are the values of
the paper's runs.

**Lasota-Yorke inequality** [LirioEtAl2026; Corollary A.14](@cite),
`legendre_dfly_l1(B, C, M)`: ``A_M = τ_MC_2``, ``B'_M = \sum_{j=1}^M(2j+1)ρ^j``, with
``C_2 = 2W(1 - (r/ρ)^2)^{-1/2}`` and ``τ_M`` of Lemma A.12.

**Discretisation error**, the same corollary, `legendre_galerkin_defect(B, C, N)`:

```math
δ_N \le C_2\frac{R^{-(N+1)}}{(1 - R^{-2})^{1/2}} + W^{1/2}\frac{ρ^{-(N+1)}}{(1 - ρ^{-2})^{1/2}} .
```

**Galerkin matrix.** `galerkin_matrix_from_chebyshev(B, D, C; Nprime)` interpolates each
``Le_k`` at ``N' + 1`` Chebyshev points, encloses the aliasing and the tail of the
interpolant through the geometry (Lemma A.17), and changes basis to
Legendre in exact rational arithmetic. Here ``\ell(e_0) = 1`` and ``\ell(e_k) = 0`` for
``k \ge 1``, so the functions of mean zero are the span of ``e_k``, ``k \ge 1``, and no
permutation is needed.

````julia
f_L(x) = 2x + x * (1 - x) / 2
D_L = mod1_dynamic(f_L; full_branch = true)

const ρ = 3.75
t_geom_L = @elapsed C_L = certify_compatibility(EllipseGeometry(3.5, ρ, 4.0), D_L)
println("geometry (r, ρ, R) = ", (C_L.G.r, C_L.G.ρ, C_L.G.R), ", W <= ", C_L.W,
        "  (", round(t_geom_L; digits = 2), " s)")

const N_L = 128
B_L = Legendre(N_L, C_L.G)
t_mat_L = @elapsed Q_L = galerkin_matrix_from_chebyshev(B_L, D_L, C_L; Nprime = 2N_L)
t_res_L = @elapsed res_L = l2_resolvent_bound_average_zero(Q_L)
δ_L = legendre_galerkin_defect(B_L, C_L, N_L)
E_sw_L = 1 / sqrt(1 - interval(ρ)^-2)
M0, _ = legendre_dfly_l1_smallest_M(B_L, C_L)           # the smallest M with A_M < 1
b_L = best_lift(M -> legendre_dfly_l1(B_L, C_L, M), M0:M0+60, res_L.Rbar, δ_L; E_sw = E_sw_L)
show_lift("Legendre, Lanford's map", N_L, res_L.bound, res_L.Rbar, δ_L, b_L)
println("  matrix ", round(t_mat_L; digits = 2), " s, SVD ", round(t_res_L; digits = 2), " s")
````

````
geometry (r, ρ, R) = (3.5, 3.75, 4.0), W <= 1.8983050847457636  (0.34 s)
Legendre, Lanford's map, N = 128
  R_N <= 5.588347318960622,  Rbar = 5.588347318960622,  delta_N <= 1.276352700826554e-74
  M = 62:  A <= 0.9339793325665278,  B <= 6.591936306731743e37
  D_N >= 0.06602066743347221,  R_s <= 5.789413878080421e39
  matrix 3.7 s, SVD 0.14 s

````

## What is certified

For each map: ``I - L`` is invertible on the functions of mean zero in ``\mathcal B_s``,
and ``\|(I - L)^{-1}f\|_s \le R_s\|f\|_s`` there, with ``R_s`` the number printed. Every
input is an interval or a ball: the geometry and ``W`` from `certify_compatibility`, the
constants ``A``, ``B``, ``δ_N`` from closed forms evaluated in interval arithmetic, ``R_N``
from the verified SVD of BallArithmetic applied to the enclosure of ``Q_N``.

This excludes ``1`` from the spectrum of ``L`` on the functions of mean zero, and nothing
else. For ``|z| \ne 1``, [Nisoli2026; Proposition A.7](@cite) is `strong_resolvent_lift`;
its docstring lists which of its defaults are not yet the bounds the statement asks for,
so its ``δ`` and ``E_{s\to w}`` have to be passed explicitly.

## The resolvent of the matrix on the complex plane

`miyajima2014a_schurnewton` (BallArithmetic) computes a verified block diagonalisation
``W^{-1}A_0W`` of the mean-zero block ``A_0``, valid for every matrix of the ball, and
`block_resolvent_floor` (CertifiedPseudospectra) prepares from it a lower bound of
``σ_{\min}(A_0 - zI)``; `resolvent_bound(f, z)` is its reciprocal, an upper bound on
``\|(zI - A_0)^{-1}\|_2``. With `near = false` each ``z`` costs a number of operations
proportional to the number of blocks; with `near = true` a verified smallest singular value
of each block of size larger than one is computed as well. The number of blocks is printed;
with one block, `near = false` returns `Inf` and `near = true` is one verified SVD of
``A_0 - zI`` per point.

````julia
mean_zero(A) = BallMatrix(A.c[2:end, 2:end], A.r[2:end, 2:end])

function resolvent_map(A0, xs, ys)
    t_vbd = @elapsed f = block_resolvent_floor(miyajima2014a_schurnewton(A0))
    println("  ", length(f.centres), " block(s), κ₂(W) <= ", f.kappa, "  (VBD ", round(t_vbd; digits = 2), " s)")
    R = fill(NaN, length(ys), length(xs))
    t = @elapsed Threads.@threads for i in eachindex(xs)
        for (j, y) in enumerate(ys)
            b = resolvent_bound(f, complex(xs[i], y); near = true)
            R[j, i] = isfinite(b) ? log10(b) : NaN
        end
    end
    println("  ", length(xs) * length(ys), " points in ", round(t; digits = 1), " s")
    println("  at z = 1: ", resolvent_bound(f, 1.0; near = false), " (near = false), ",
            resolvent_bound(f, 1.0; near = true), " (near = true)")
    return R
end

xs = range(-1.2, 1.2; length = 97)
ys = range(-1.2, 1.2; length = 97)
println("Fourier, mean-zero block of size ", size(Q_F, 1) - 1)
R_F = resolvent_map(mean_zero(Q_F), xs, ys)
println("Legendre, mean-zero block of size ", size(Q_L, 1) - 1)
R_L = resolvent_map(mean_zero(Q_L), xs, ys)
````

````
Fourier, mean-zero block of size 128
  1 block(s), κ₂(W) <= 1.0000000000005487  (VBD 2.21 s)
  9409 points in 60.7 s
  at z = 1: Inf (near = false), 4.448211405958324 (near = true)
Legendre, mean-zero block of size 128
  1 block(s), κ₂(W) <= 1.0000000000005567  (VBD 0.52 s)
  9409 points in 61.0 s
  at z = 1: Inf (near = false), 5.58835720836231 (near = true)

````

The heat maps show ``\log_{10}`` of the certified upper bound on ``\|(zI - A_0)^{-1}\|_2``;
a blank pixel is a point where no bound was certified. The dots are the eigenvalues of the
midpoint matrix in floating point, for orientation only, and the unit circle is drawn.

````julia
function panel(R, A0, title)
    p = heatmap(xs, ys, R; aspect_ratio = 1, xlims = extrema(xs), ylims = extrema(ys),
                color = :viridis, colorbar_title = "log₁₀ bound", title = title)
    ev = eigvals(A0.c)
    scatter!(p, real(ev), imag(ev); ms = 2, mc = :white, msw = 0, label = "")
    θ = range(0, 2π; length = 200)
    plot!(p, cos.(θ), sin.(θ); lc = :white, ls = :dash, label = "")
    return p
end

plot(panel(R_F, mean_zero(Q_F), "Fourier, doubling map, N = $N_F"),
     panel(R_L, mean_zero(Q_L), "Legendre, Lanford, N = $N_L");
     layout = (1, 2), size = (1100, 480))
````
![](resolvent_lift-16.svg)

