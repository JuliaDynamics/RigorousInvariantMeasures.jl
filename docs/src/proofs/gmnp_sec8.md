# Proof: computing the norms of powers

Sections 8.3 and 8.4 of [GalatoloEtAl2023](@cite), as in the paper, followed by how
`norms_of_powers` follows them.

## Lemma 8.5

[GalatoloEtAl2023; Lemma 8.5](@cite). Let

```math
U = \begin{bmatrix} 1 & 1 & \cdots & 1\\ -1 & 0 & \cdots & 0\\ 0 & -1 & \ddots & \vdots\\
\vdots & \ddots & \ddots & 0\\ 0 & \cdots & 0 & -1\end{bmatrix}
= \begin{bmatrix} e^* \\ -I\end{bmatrix} \in \mathbb R^{n\times(n-1)},
```

and ``\mathcal U_h^0 = \ker([1, 1, \dots, 1]^*) = \operatorname{Im}U``. Then, for each
``M \in \mathbb R^{n\times n}`` and each ``\ell^p`` norm, ``\|M|_{\mathcal U_h^0}\| \le \|MU\|``.

*Proof.* For each ``z \in \mathbb R^{n-1}``,
``\|Uz\| = \|(z_1 + \dots + z_{n-1}, -z_1, \dots, -z_{n-1})\| \ge \|z\|``. Moreover,

```math
\|M|_{\mathcal U_h^0}\| = \sup_{x\in\mathcal U_h^0\setminus\{0\}}\frac{\|Mx\|}{\|x\|}
= \sup_{z\in\mathbb R^{n-1}\setminus\{0\}}\frac{\|MUz\|}{\|Uz\|}
\le \sup_{z\in\mathbb R^{n-1}\setminus\{0\}}\frac{\|MUz\|}{\|z\|} = \|MU\| . \qquad\square
```

[GalatoloEtAl2023; Remark 8.6](@cite): ``\|Uz\|_{\ell^1} \le 2\|z\|_{\ell^1}`` and
``\|Uz\|_{\ell^\infty} \le (n-1)\|z\|_{\ell^\infty}``, so the bound is off by at most a factor
``2`` in ``\ell^1`` and ``n - 1`` in ``\ell^\infty``.

## Lemma 8.10

[GalatoloEtAl2023; Lemma 8.10](@cite). Given ``M \in \mathbb R^{n\times n}`` and ``v \in \mathbb R^n``,
let ``\tilde w = \mathrm{fl}(Mv)`` be the product ``w = Mv`` evaluated in floating point with
machine precision ``\mathsf u``. Then, in ``\ell^1`` and in ``\ell^\infty``,

```math
\|\tilde w - w\| \le \gamma_z\|M\|\,\|v\|, \qquad \gamma_z := \frac{z\mathsf u}{1 - z\mathsf u},
```

with ``z`` the largest number of nonzero entries in a row of ``M``.

*Proof.* The paper refers to [Higham1996; Section 3.5](@cite), noting that for a sparse matrix
``\gamma_n`` can be replaced by ``\gamma_z``, since each sum has at most ``z`` terms. ``\square``

## Lemma 8.11

[GalatoloEtAl2023; Lemma 8.11](@cite). Let ``\tilde v_0 = v_0 \in \mathbb R^n``, and
``M \in \mathbb R^{n\times n}`` with ``\|L_h - M\| \le \delta``. For ``k = 1, 2, \dots`` let
``\tilde v_{k+1} := \mathrm{fl}(M\tilde v_k)``, and let

```math
\epsilon_0 = 0, \qquad
\epsilon_{k+1} = \gamma_z\|M\|\,\|\tilde v_k\| + \delta\|\tilde v_k\| + \|L_h\|\,\epsilon_k . \tag{32}
```

Then ``\|\tilde v_k - L_h^kv_0\|_{\ell^1} \le \epsilon_k`` for ``k = 0, 1, 2, \dots``.

*Proof.* By induction,

```math
\|\tilde v_{k+1} - L_h^{k+1}v_0\| \le \|\tilde v_{k+1} - M\tilde v_k\| + \|M\tilde v_k - L_h\tilde v_k\|
+ \|L_h(\tilde v_k - L_h^kv_0)\| \le \gamma_z\|M\|\,\|\tilde v_k\| + \delta\|\tilde v_k\| + \|L_h\|\epsilon_k . \qquad\square
```

## Lemma 8.12

For a projection that is not ``i``-preserving, ``Q_h = L_h + ei^*(I - L_h)``; with
``N = I - ei^*``, ``Q_hv = NL_hv + ei^*v``, and the second term vanishes for
``v \in \mathcal U_h^0``.

[GalatoloEtAl2023; Lemma 8.12](@cite). Let ``\tilde v_0 = v_0 \in \mathcal U_h^0`` and
``M \in \mathbb R^{n\times n}`` with ``\|L_h - M\| \le \delta``. For ``k = 1, 2, \dots`` let
``\tilde w_{k+1} = \mathrm{fl}(M\tilde v_k)`` and

```math
\tilde v_{k+1} = \mathrm{fl}(N\tilde w_{k+1})
= \mathrm{fl}\Big(\tilde w_{k+1} - e\Big(\sum_{i=1}^nf_i(\tilde w_{k+1})_i\Big)\Big), \tag{33}
```

and let

```math
\epsilon_0 = 0, \qquad
\epsilon_{k+1} = \gamma_{n+2}\big\|[I\ \ {-ei^*}]\big\|\big(\|w_{k+1}\| + \|ei^*\|\,\|\tilde w_k\|\big)
+ \|N\|(\gamma_z\|M\| + \delta)\|\tilde v_k\| + \|Q_h\|\,\epsilon_k . \tag{34}
```

Then ``\|\tilde v_k - Q_h^kv_0\|_{\ell^\infty} \le \epsilon_k`` for ``k = 0, 1, 2, \dots``.

*Proof* (as in the paper). Standard forward error analysis of (33) gives

```math
\|\tilde v_{k+1} - N\tilde w_{k+1}\| \le \big\|[I\ \ {-ei^*}]\big\|\,\gamma_{n+2}\,\|\tilde w_{k+1}\| ;
```

this is Lemma 8.10 applied to the product ``\tilde v_{k+1} = [I\ \ {-ei^*}]\tilde w_k``, with
``\gamma_{n+2}`` instead of ``\gamma_{n+1}`` because forming the products in ``ei^*`` may introduce
another relative error of the order of the machine precision (the term can be omitted for the
piecewise linear discretization, where ``e`` is the vector of all ones). Moreover,

```math
\|(NL_h - Q_h)\tilde v_k\| = \|ei^*\tilde v_k\| = \|ei^*(\tilde v_k - N\tilde w_k)\|
\le \|ei^*\|\,\|\tilde v_k - N\tilde w_k\| \le \|ei^*\|\,\big\|[I\ \ {-ei^*}]\big\|\,\gamma_{n+2}\|\tilde w_k\| .
```

By the triangle inequality,

```math
\begin{aligned}
\|\tilde v_{k+1} - Q_h^{k+1}v_0\| &\le \|\tilde v_{k+1} - N\tilde w_{k+1}\| + \|N(\tilde w_{k+1} - M\tilde v_k)\|
+ \|N(M - L_h)\tilde v_k\| + \|(NL_h - Q_h)\tilde v_k\| + \|Q_h(\tilde v_k - Q_h^kv_0)\|\\
&\le \big\|[I\ \ {-ei^*}]\big\|\gamma_{n+2}\|w_{k+1}\| + \|N\|\gamma_z\|M\|\,\|v_k\| + \|N\|\delta\|v_k\|
+ \|ei^*\|\,\big\|[I\ \ {-ei^*}]\big\|\gamma_{n+2}\|w_k\| + \|Q_h\|\epsilon_k . \qquad\square
\end{aligned}
```

For the piecewise linear projection, ``\|ei^*\|_{\ell^\infty} = 1`` and
``\|[I\ \ {-ei^*}]\|_{\ell^\infty} = \|N\|_{\ell^\infty} = 2``. A bound for ``\|Q_h\|`` is

```math
\|Q_h\| = \|M + (L_h - M) + e(i^* - i^*L_h)\| \le \|M\| + \delta + \|e\|\,\|i^* - i^*L_h\| .
```

!!! note "To check"
    - In (34) and in the last display the paper writes ``\|w_{k+1}\|``, ``\|w_k\|`` and
      ``\|v_k\|`` without tildes, while the forward error bound is stated for
      ``\|\tilde w_{k+1}\|``; the code uses the computed vectors.
    - The middle step writes the product as ``[I\ \ {-ei^*}]\tilde w_k``; (33) has
      ``\tilde w_{k+1}``.

## Algorithm 2 and `norms_of_powers`

[GalatoloEtAl2023; Section 8.4](@cite), Algorithm 2: with ``M = \operatorname{mid}(\mathbf L)``
and ``\delta = \|\operatorname{rad}(\mathbf L)\|``, for each ``j = 1, \dots, n-1`` start from
``v = e_1 - e_{j+1}``, and for ``k = 1, \dots, k_{\max}`` set ``v \leftarrow Mv`` (rounding to
nearest), ``v \leftarrow v - ei^*v`` (skipped if ``i``-preserving), and update
``C_k \leftarrow \max(C_k, \|v\|_{\ell^1} + \epsilon_k)`` with upward rounding, ``\epsilon_k`` as in
(32) or (34); in ``\ell^\infty`` the entries ``|v_i| + \epsilon_k`` are summed row by row and
``C_k`` is the largest row sum.

`norms_of_powers(B, N, m, Q, f)` in `src/NormsOfPowers.jl`:

| paper | code |
|---|---|
| ``M = \operatorname{mid}(\mathbf L)``, ``\delta = \Vert \operatorname{rad}(\mathbf L)\Vert `` | `M = mid.(Q.L)`, `δ = opnormbound(B, N, radius.(Q.L))` |
| ``\gamma_z`` (Lemma 8.10) | `gamma(T, max_nonzeros_per_row(Q.L))` |
| ``\gamma_{n+2}`` (Lemma 8.12) | `gamma(T, n + 3)`; the comment says the extra term allows for `f` being the result of rounding |
| columns ``e_1 - e_{j+1}`` of ``U`` (Lemma 8.5) | `for v in AverageZero(B)` |
| (32), ``\Vert L_h\Vert  \le \Vert M\Vert  + \delta`` | `ϵ = (γz ⊗₊ nrmM ⊕₊ δ) ⊗₊ nrmv ⊕₊ normQ ⊗₊ ϵ`, `normQ = nrmM ⊕₊ δ` |
| (34) | `ϵ = γn ⊗₊ normIEF ⊗₊ (new_nrmw ⊕₊ normEF ⊗₊ nrmw) ⊕₊ normN ⊗₊ (γz ⊗₊ nrmM ⊕₊ δ) ⊗₊ nrmv ⊕₊ normQ ⊗₊ ϵ` |
| ``\Vert Q_h\Vert  \le \Vert M\Vert  + \delta + \Vert e\Vert \,\Vert i^* - i^*L_h\Vert `` | `normQ = nrmM ⊕₊ δ ⊕₊ normE ⊗₊ opnormbound(B, N, Q.w)` |
| line 10, ``C_k \leftarrow \max(C_k, \Vert v\Vert _{\ell^1} + \epsilon_k)`` | `add_column!(::NormCacherL1, v, ϵ)` |
| line 24, ``S_{ik} \leftarrow S_{ik} + \lvert v_i\rvert + \epsilon_k`` | `add_column!(::NormCacherLinf, v, ϵ)` |

!!! note "To check"
    - Algorithm 2 initialises ``C_k \leftarrow 1`` (line 3), which would make every ``C_k`` at
      least ``1``; `NormCacherL1` starts from ``0``.
    - `gamma(T, n)` takes ``\mathsf u`` = `eps(T)`, which is twice the unit roundoff of `T`.
    - The non ``i``-preserving branch forms ``ei^*w`` with `mid.(f)` in place of ``i^*``; the
      code's comment says it assumes that `f` is not too large. Whether ``\gamma_{n+3}`` covers
      the difference between ``i^*`` and its midpoint is not stated in the code or in the paper.
    - Lemma 8.12 is stated in ``\ell^\infty``; `norms_of_powers` uses (34) in the norm `N` of the
      call, which is ``\ell^1`` or ``\ell^\infty`` for `NormCacherL1` and `NormCacherLinf` and
      ``C^1`` for `NormCacherC1` (`Chebyshev`); Lemmas 8.10 to 8.12 are stated for ``\ell^1`` and
      ``\ell^\infty``.

Back to [Norms of powers and the coarse-fine scheme](../theory_norms_of_powers.md).
