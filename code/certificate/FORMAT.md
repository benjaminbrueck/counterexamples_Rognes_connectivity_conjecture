# Certificate files and star files

A *certificate* is the file from which the checker (`README.md`) verifies a nonzero class in $H_k(V^\chi_\bullet)$: it contains the chain $z$, the map $\varphi$ and the set $\mathcal R$ of [BMP, Proposition 5.1 (certificates)], together with the auxiliary data that [BMP, Section 5.5 (The checker)] uses in each step. The star data for the completeness of $\mathcal R$ are in separate *star files*. This file says how the entries are written and what they mean; the mathematics and the notation are those of [BMP, Section 4 and Sections 5.1, 5.2]. The certificate is read in `src/read_certificate.jl`, the star files in `src/star_files.jl`; anything that does not have the form described here is rejected.

Format names: certificate `gl-voronoi-cert/pub1`, star files `gl-voronoi-stars/pub1`.

## 1. Encoding

$\mathcal O=\mathbb Z[w]$ with $w^2=tw-s$; the certificate stores only $d$, and $w$, $t$, $s$ are fixed by the checker:

| $d$ | $w$ | $(t,s)$ |
|---|---|---|
| $-2$ | $\sqrt{-2}$ | $(0,2)$ |
| $-7$ | $(1+\sqrt{-7})/2$ | $(1,2)$ |
| $-11$ | $(1+\sqrt{-11})/2$ | $(1,3)$ |

In all three cases the only units of $\mathcal O$ are $\pm1$.

| Name | Object | Encoding |
|---|---|---|
| `INT` | integer | a JSON integer (floating-point numbers are rejected) |
| `RAT` | rational number | a JSON integer, or a string `"p/q"` with $q>0$ (e.g. `"-1/2"`) |
| element of $\mathcal O$ or $K$ | $x+yw$ | the pair `[x, y]` (integers for $\mathcal O$, `RAT` for $K$) |
| `VEC` | vector $v\in\mathcal O^n$, $v_i=x_i+y_iw$ | the $2n$ integers `[x_1, y_1, ..., x_n, y_n]` |
| `MAT` | matrix $g$ over $\mathcal O$, acting on column vectors $v\mapsto gv$ | $n$ rows of $n$ pairs of integers |
| `HERM` | Hermitian form $B$ | $n$ rows of $n$ pairs of `RAT` (all $n^2$ entries) |
| `ID` | a cell of the certificate | a string; it only names the cell |
| position | an entry of a list | counted from $0$ |

Sets of minimal vectors are closed under $v\mapsto-v$, so the files store one vector of each pair $\pm v$: the one whose first nonzero integer is positive. For example ($n=2$, $d=-7$), the vector $(-1+w,\,2)$ is stored as `[1, -1, -2, 0]`, i.e. as its negative. Equalities of sets of vectors, such as $g\,\mathrm{Min}(\tau_0)=\mathrm{Min}(\tau)$, are meant up to sign.

Files are gzip-compressed if and only if their name ends in `.gz`. No JSON object may contain a key twice, and every object has exactly the keys listed below, except the free-form `producer`.

## 2. The certificate file

```text
{ "format": "gl-voronoi-cert/pub1",
  "n": 4,                  # rank, 1 <= n <= 8
  "ring": {"d": -7},       # d in {-2, -7, -11}
  "chi": "det",            # χ: "trivial" or "det"
  "k": 5,                  # dimension of the cells of z
  "cells": { ID: CELL, ... },   # the cells of the certificate
  "z":   { ID: RAT, ... },      # z = Σ a_σ σ: coefficient a_σ of each k-cell, in its stored orientation
  "phi": { ID: RAT, ... },      # φ: the value f_i = φ(σ_i) of each σ_i, in its stored orientation
  "R":   [ ID, ... ],           # the set R of (k+1)-cells, without repetitions
  "perfect_forms": [ {"form": HERM, "min_vectors": [VEC, ...]}, ... ],   # entries 0, 1, ...: the forms A_1, A_2, ... (Section 3)
  "star_shards":   [ {"path": PATH, "sha256": HEX}, ... ],                # the star files (Section 3)
  "producer": { ... } }    # optional, not read

CELL = { "dim": INT,                  # dim σ
         "min_vectors": [VEC, ...],   # Min(σ), one vector of each pair ±v, no repetitions
         "orientation": [INT, ...],   # positions in min_vectors of v_0, ..., v_dim (paper, 4.2)
         "form": HERM,                # a form B with m(B) = 1 and Min(B) = Min(σ) (paper, Prop. 4.5)
         "vanishing_witness": MAT,    # g in Γ_σ with ε_σ(g) ≠ χ(g), so [σ] = 0 (paper, Lemma 4.8)
         "stabiliser_order": INT,     # |Γ_σ|
         "facet_pairs": [ {"tau0": ID, "g": MAT}, ... ] }   # pairs (τ0, g) with g τ0 = τ a facet of σ
```

Entries with value $0$ in `z` or `phi` are ignored. A facet pair names the cell $\tau_0$ and the matrix $g$, not the facet: the checker finds the facet $\tau$ of $\sigma$ with $g\,\mathrm{Min}(\tau_0)=\mathrm{Min}(\tau)$ [BMP, Section 5.5.3 (Boundaries)].

Which cells carry which keys:

- `dim`, `min_vectors`, `orientation`, `form`: every cell.
- `stabiliser_order`: exactly the cells $\sigma_i$ (nonzero value in `phi`).
- `facet_pairs`: exactly the cells of $z$ and of $\mathcal R$ that have no `vanishing_witness` (the list may be empty). A cell of $z$ needs a pair for every well-rounded facet; a cell of $\mathcal R$ needs one for every well-rounded facet in the orbit of some $\sigma_i$, with that $\sigma_i$ as $\tau_0$.
- `vanishing_witness`: any cell except the $\sigma_i$. Cells of $z$ and of $\mathcal R$ that carry one are skipped, as their class is zero.
- Every cell is referenced, in `z`, `phi`, `R` or as a `tau0`.
- `perfect_forms` and `star_shards` are both present (non-empty) or both absent; they are absent if $k=n^2-1$.

## 3. Star files

Condition (C3) is verified with [BMP, Corollary 5.3] for each $\sigma=\sigma_i$ [BMP, Section 5.5.7 (Completeness of $\mathcal R$)]. The data for one $\sigma$ are its *star*: the set $\mathcal S_0$, for each $P\in\mathcal S_0$ and each facet $F$ of $P$ containing $\sigma$ a pair $(P',g)$, and for each $(k+1)$-face $\tau$ of $P$ containing $\sigma$ a pair $(\rho,h)$. Every $\sigma_i$ has exactly one star, in one of the star files; several files allow parallel checking.

A top-dimensional cell is written as $(j,g)$: the cell $P=g\,P_j$, where $P_j$ is the perfect cone of the form in entry $j$ of `perfect_forms` (counted from 0; this is the form $A_{j+1}$), so $\mathrm{Min}(P)=g\,\mathrm{Min}(A_{j+1})$. If `perfect_forms[j].min_vectors` is $(m_0,m_1,\dots)$, *position* $l$ of $P$ is the vector $g\,m_l$; facets and faces of $P$ are written as lists of positions.

A star file has one JSON value per line:

```text
{"format": "gl-voronoi-stars/pub1"} # line 1
{"sigma": ID, "S0_size": V}         # header of a star: σ = σ_i and |S_0| = V >= 1
[i, j, g]                           # V lines, i = 0, ..., V-1: P_i = g P_j
[i, FACETS, FACES]                  # V lines, i = 0, ..., V-1
...                                 # further stars

FACETS = [ [F, i', g], ... ]        # every facet F of P_i containing σ, with P' = P_i', g in Γ_σ,
                                    #   F ⊆ g P' and g P' ≠ P_i
FACES  = [ [tau, rho, h], ... ]     # every (k+1)-face τ of P_i containing σ, with ρ in R, h ρ = τ
```

The `path` of a star file is relative to the directory of the certificate file, and the paths are distinct; its `sha256` is the digest of the bytes as stored, so the certificate file fixes its star files. No star occurs twice.

## 4. Worked example in rank 2

Two entries of `cells` of a certificate with $n=2$, $d=-7$, $\chi=\det$, checkable by hand. With $e_1=(1,0)$, $e_2=(0,1)$, the vectors $e_1$, $e_2$, $e_1+e_2$ are stored as `[1,0,0,0]`, `[0,0,1,0]`, `[1,0,1,0]`.

```text
"t0": {"dim": 1, "min_vectors": [[1,0,0,0],[0,0,1,0]], "orientation": [0,1],
       "vanishing_witness": [[[1,0],[0,0]],[[0,0],[-1,0]]],
       "form": [[["1","0"],["0","0"]],[["0","0"],["1","0"]]]},
"r0": {"dim": 2, "min_vectors": [[1,0,0,0],[0,0,1,0],[1,0,1,0]], "orientation": [0,1,2],
       "form": [[["1","0"],["-1/2","0"]],[["-1/2","0"],["1","0"]]],
       "facet_pairs": [ {"tau0": "t0", "g": [[[1,0],[0,0]],[[0,0],[1,0]]]},
                        {"tau0": "t0", "g": [[[1,0],[1,0]],[[0,0],[1,0]]]},
                        {"tau0": "t0", "g": [[[0,0],[1,0]],[[1,0],[1,0]]]} ]}
```

*The cells.* The nonzero norms in $\mathcal O(-7)$ are $1,2,4,\dots$, and only $\pm1$ have norm $1$. Hence the identity form of $\tau_0$ = `t0` has minimum $1$ and minimal vectors $\pm e_1,\pm e_2$. For the form $B=\begin{pmatrix}1&-1/2\\-1/2&1\end{pmatrix}$ of $\rho$ = `r0`, $B[v]=\lvert v_1-\tfrac12v_2\rvert^2+\tfrac34\lvert v_2\rvert^2$ has minimum $1$, attained exactly at $\pm e_1,\pm e_2,\pm(e_1+e_2)$. Both sets span $K^2$. Writing $q(v)=vv^\ast$ in the coordinates $(X_{11},X_{22},a,b)$ with $X_{12}=a+bw$ (those of `q_vector` in `src/arithmetic.jl`): $q(e_1)=(1,0,0,0)$, $q(e_2)=(0,1,0,0)$, $q(e_1+e_2)=(1,1,1,0)$, which are linearly independent; so $\tau_0$ is a well-rounded $1$-cell and $\rho$ a well-rounded $2$-cell, with the stored orientations.

*The facet pairs of $\rho$.* For each pair $(\tau_0,g)$: the transported orientation $(ge_1,ge_2)$ of $\tau=g\tau_0$, its positions in `min_vectors` of $\rho$, the vector $v$ of $\rho$ outside $\tau$, the sign $s$ of the permutation taking $(q(e_1),q(e_2),q(e_1+e_2))$ to $(q(v),q(ge_1),q(ge_2))$ (transported versus induced orientation, [BMP, Section 4.2]), $\det g$, and the coefficient $c=\chi(g)\,s$ with $[\tau]=c\,[\tau_0]$.

| $g$ | $(ge_1,ge_2)$ | positions | $v$ | $s$ | $\det g$ | $c$ |
|---|---|---|---|---|---|---|
| $\begin{pmatrix}1&0\\0&1\end{pmatrix}$ | $(e_1,e_2)$ | $\{0,1\}$ | $e_1+e_2$ | $+1$ | $1$ | $+1$ |
| $\begin{pmatrix}1&1\\0&1\end{pmatrix}$ | $(e_1,e_1+e_2)$ | $\{0,2\}$ | $e_2$ | $-1$ | $1$ | $-1$ |
| $\begin{pmatrix}0&1\\1&1\end{pmatrix}$ | $(e_2,e_1+e_2)$ | $\{1,2\}$ | $e_1$ | $+1$ | $-1$ | $-1$ |

So $[\partial\rho]=(1-1-1)[\tau_0]=-[\tau_0]$ in $V^{\det}_1$ (for the trivial character the coefficients would be $+1,-1,+1$). Moreover $[\tau_0]=0$: the vanishing witness $\mathrm{diag}(1,-1)$ lies in $\Gamma_{\tau_0}$ and preserves the orientation ($q(-e_2)=q(e_2)$), so $\varepsilon_{\tau_0}=+1$, but its determinant is $-1$. Hence $[\partial\rho]=0$ in $V^{\det}_1$.

## References

- [BMP] B. Brück, J. Miller, K. I. Piterman, *Counterexamples to Rognes' connectivity conjecture*, [arXiv:2612.16744](https://arxiv.org/abs/2612.16744). Statements are cited by number and title, numbered as in arXiv version 1.
