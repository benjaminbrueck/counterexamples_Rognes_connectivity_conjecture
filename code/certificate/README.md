# The certificate checker `VoronoiCert`

## 1. What the checker does

The checker reads a *certificate* for a nonzero class in the homology of the twisted Voronoi complex $V^\chi_\bullet$ of $\Gamma=\mathrm{GL}_n(\mathcal O)$, $\mathcal O=\mathcal O(d)$, and verifies that it satisfies the hypotheses (C1)–(C4) of [BMP, Proposition 5.1 (certificates)]: a chain $z\in V_k$, a $\chi$-equivariant linear map $\varphi\colon V_k\to\mathbb Q$ supported on oriented well-rounded $k$-cells $\sigma_1,\dots,\sigma_r$ with values $f_1,\dots,f_r$, and a set $\mathcal R$ of oriented well-rounded $(k+1)$-cells, such that (C1) $[\partial z]=0$ in $V^\chi_{k-1}$, (C2) $\varphi(\partial\rho)=0$ for all $\rho\in\mathcal R$, (C3) every $(k+1)$-cell that has one of the $\sigma_i$ as a facet is in the $\Gamma$-orbit of an element of $\mathcal R$, and (C4) $\varphi(z)\ne0$. It does so in the steps of [BMP, Section 5.5 (The checker)], using the auxiliary data that the certificate provides for each step.

If the checker prints `PASS`, then by [BMP, Proposition 5.1 (certificates)] $[z]$ is a nonzero class in $H_k(V^\chi_\bullet)$, and by the isomorphism of [BMP, Section 4.2] a nonzero class in Steinberg homology. Everything a `PASS` relies on is listed in §4.

Where things are: `FORMAT.md` describes the certificate file and the star files; `src/` is the checker (Julia); `test/` the tests (§5); `Project.toml` and `Manifest.toml` pin the Julia environment.

## 2. Reading guide

| Step of [BMP, Section 5.5] | File | Failure tag |
|---|---|---|
| form of the input | `read_certificate.jl` | `[input]` |
| conventions of 4.1, 4.2: $\mathcal O$, $\Gamma$, $q(v)$, well-rounded | `arithmetic.jl` | – |
| 5.5.1 Cells | `read_certificate.jl` (`read_cell`), `cells.jl`, `external.jl` | `[cells]` |
| 5.5.2 Equivalence of cells | `equivalence.jl` | – (used by `[phi]`, `[cocycle]`, `[pairing]`) |
| 5.5.3 Boundaries | `boundaries.jl`, `external.jl` | `[boundaries]` |
| 5.5.4 The cycle condition (C1) | `conditions.jl` | `[cycle]` |
| 5.5.5 The map $\varphi$ | `conditions.jl` | `[phi]` |
| 5.5.6 The cocycle condition (C2) | `conditions.jl` | `[cocycle]` |
| 5.5.7 Completeness of $\mathcal R$ (C3) | `stars.jl`, `star_files.jl`, `external.jl` | `[complete]` |
| 5.5.8 The pairing (C4) | `conditions.jl` | `[pairing]` |
| main program, verdict, report | `VoronoiCert.jl` | – |

The steps run in this order, except that 5.5.7, the most expensive one, runs last; a step runs only if no failure has been recorded before it.

Suggested reading order: `arithmetic.jl`; in `read_certificate.jl`, `read_group_element` (part (a)) and `read_cell` (part (c)); `cells.jl` and `external.jl`; `equivalence.jl`; `boundaries.jl`; `conditions.jl`; `stars.jl`; `VoronoiCert.jl`.

These files carry the mathematics and are meant to be read line by line. The remaining code decides no mathematics, but must guarantee the following.

- `read_certificate.jl`: every value used later has the type and shape described in `FORMAT.md`; every reference is to an existing cell; a malformed input is a failure, never a pass.
- `VoronoiCert.jl`: every check of [BMP, Section 5.5] is run (5.5.7 is skipped only with `--no-stars` or for $k=n^2-1$); `PASS` is printed only if no failure was recorded; an unexpected error inside a check is a failure; with `--expect`, a certificate for other $n$, $d$, $\chi$, $k$ is a failure. The functions to read are `run_steps`, `run_check!`, `check_expected` and the verdict in `check`.
- `star_files.jl`: every star of a cell $\sigma_i$ is checked exactly once; the bytes of a star file that are checked are those whose digest was compared with the certificate; a child process receives only data already verified by the main process, and a child process that fails or writes no valid result is a failure.

## 3. How to run

```
julia --project=<this directory> src/VoronoiCert.jl CERT.json[.gz] [--jobs J] [--work DIR] [--no-stars] [--summary OUT.json] [--expect n,d,chi,k]
```

The star files must lie where the certificate says, relative to the directory of the certificate file.

| Option | Meaning |
|---|---|
| `--jobs J` | check the star files in $J$ child processes, at most $J$ at a time (default $0$: everything in one process) |
| `--work DIR` | with $J\ge1$: directory for the results of the child processes (default: the certificate path followed by `.work`); results of an earlier run with the same certificate and checker are reused, so re-running the same command resumes an interrupted run |
| `--no-stars` | do not check the completeness of $\mathcal R$ (5.5.7) |
| `--summary OUT.json` | also write the report as JSON, with the $n$, $d$, $\chi$, $k$ and the sha256 of the certificate |
| `--expect n,d,chi,k` | for example `4,-7,det,5`: the verdict is `FAIL` unless the certificate has these $n$, $d$, $\chi$, $k$ |

The first line of the output is the verdict: `PASS`; `PASS (partial: ...)` if 5.5.7 was not run because of `--no-stars`, so that the completeness of $\mathcal R$ is trusted; or `FAIL`, followed by the failures as `[tag] message`. Then come the sizes of the certificate, $\varphi(z)$, a few counts, the trusted items (§4), the versions of the libraries and the wall time of each step. Exit codes: $0$ for `PASS`, $2$ for `PASS (partial: ...)`, $1$ for `FAIL`, $3$ for a malformed command line (no certificate path or a second one, an unknown or repeated option, a missing or empty value, a value of `--jobs` that is not a decimal integer or too large for an `Int`, a malformed `--expect`). The option `--shard`, if it comes first, is the internal command line of a child process and checks no certificate; a malformed one also gives exit code $3$.

## 4. What is trusted

A `PASS` proves that $[z]\ne0$ in $H_k(V^\chi_\bullet)$, and hence a nonzero class in $H_{k-n+1}\big(\Gamma;\mathrm{St}_n(\mathcal O)\otimes\mathbb Q_\chi\big)$, provided the following hold.

1. The mathematical inputs of [BMP, Sections 4.1, 4.2, 5.1 and 5.2]: the Voronoi decomposition [DGGHSY; Koecher]; [BMP, Proposition 4.5 (criterion for cells)], whose "if" direction rests on [Koecher, Satz 1]; [BMP, Lemma 4.3 (separation of perfect cones)]; [BMP, Theorem 4.7 (Voronoi homology and Steinberg homology)]; [BMP, Lemma 4.8 (basis of $V^\chi_k$)]; [BMP, Proposition 5.1 (certificates)]; [BMP, Lemma 5.2 (star lemma) and Corollary 5.3]; the orientation and boundary conventions of [BMP, Section 4.2].
2. Completeness of polymake's facet lists (5.5.3, 5.5.7; exact backend `ppl.convex_hull`): no facet of the cone is missing. Every facet that polymake returns is verified to be a facet.
3. Completeness of Hecke's short-vector lists (5.5.1, and the perfect forms in 5.5.7): no nonzero $v$ with $B[v]\le1$ is missing. Every vector that the checker uses is evaluated by the checker itself.
4. Correctness of Julia, of the exact arithmetic of FLINT, Nemo and AbstractAlgebra (integers, rationals, elements of $K$, and determinant, rank and inverse of matrices over them), of the libraries for reading files (JSON, CodecZlib, SHA), and of the checker's own code.
5. With `--jobs J`, $J\ge1$: the contents of the work directory, whose results for the same certificate, checker and star file are reused. A run that is to count as a proof starts with an empty work directory, or uses `--jobs 0`.

With `--no-stars` (and $k<n^2-1$), condition (C3) is trusted as well.

## 5. Installation and tests

Install Julia 1.12.2, for example on x86_64 Linux from `https://julialang-s3.julialang.org/bin/linux/x64/1.12/julia-1.12.2-linux-x86_64.tar.gz` (sha256 `a6d0c39ea57303ebcffa7a8d453429b86eb271e150c7cb0f5958fe65909b493a`), or through an environment module providing this version. Then, in this directory:

```
export JULIA_DEPOT_PATH=<path>/julia_depot
# behind a TLS-intercepting proxy: export JULIA_SSL_CA_ROOTS_PATH=<ca-bundle.crt>
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl
```

`Pkg.instantiate()` needs the Julia package server (`pkg.julialang.org`, which redirects to `storage.julialang.net`). All package versions are pinned in `Manifest.toml`; the checker loads Nemo, Hecke, Polymake, JSON, CodecZlib and SHA. The test suite takes about 20 minutes on 4 cores.

The tests are a regression and calibration tool for the checker and are not meant to be read line by line.

- Certificates in `test/fixtures/` for $n=2,3$, $d=-2,-7,-11$ and several $k$ must pass, those with star files also with 2 child processes; they were made by a script whose name the field `producer.program` carries.
- Negative controls in `test/fixtures/negative/`: each is one mutation of a passing certificate that violates one check, with the expected failure tags declared in `expected.json` together with the mutation; the checker must fail with exactly these tags. They are regenerated by `python3 test/make_negative_controls.py`.
- Unit tests of single functions against hand-checkable examples or independent computations (for instance the worked example of `FORMAT.md`).

## 6. Scope

$d\in\{-2,-7,-11\}$, so that the only units of $\mathcal O$ are $\pm1$ (storing one vector of each pair $\pm v$ relies on this); $1\le n\le8$; $\chi$ trivial or $\det$; any $k\ge0$. For $n$ odd and $\chi=\det$ no certificate passes: $-I$ lies in every stabiliser, preserves every orientation and has determinant $-1$, so no cell is $\det$-orientable.

## 7. References

- [BMP] B. Brück, J. Miller, K. I. Piterman, *Counterexamples to Rognes' connectivity conjecture*, [arXiv:2612.16744](https://arxiv.org/abs/2612.16744). Statements are cited by number and title, numbered as in arXiv version 1.
- [DGGHSY] M. Dutour Sikirić, H. Gangl, P. E. Gunnells, J. Hanke, A. Schürmann, D. Yasaki, *On the cohomology of linear groups over imaginary quadratic fields*, J. Pure Appl. Algebra 220 (2016), 2564–2589; arXiv:1307.1165v2.
- [Koecher] M. Koecher, *Beiträge zu einer Reduktionstheorie in Positivitätsbereichen. I*, Math. Ann. 141 (1960), 384–432.
