# Voronoi complex and rational homology of GL_2(O_F), F = Q(sqrt d) real quadratic

Computes, for the 18 real quadratic rings $\mathcal O_F$, $F=\mathbb Q(\sqrt d)$, $d=2,3,5,6,7,11,13,14,17,19,21,29,33,37,41,57,69,73$,
the well-rounded Voronoi (perfect-form) complex of $\mathrm{GL}_2(\mathcal O_F)$ modulo $\mathrm{GL}_2(\mathcal O_F)$, the number of
cell orbits in each dimension and the rational Betti numbers $b_1,\dots,b_5$ of the quotient complex with trivial coefficients.
The quantity used in the paper is $b_2$.

Everything is done by one program of polyhedral_common, `PERF_SerialPerfectComputation`, at the commit pinned in
`external/polyhedral_common/COMMIT` (built by `external/build.sh`). This folder writes its input files, runs it and collects its output.

## Input and conventions
- Ring: $\mathcal O_F=\mathbb Z[w]$, $w^2=Sw-P$, with $S=1$, $P=(1-d)/4$ for $d\equiv1\pmod 4$ and $S=0$, $P=-d$ otherwise
  (discriminant $D=S^2-4P$, asserted). `gen_namelist.py d OUTDIR` writes the program's input file `OUTDIR/d<d>.nml`.
- Main settings of the input file (all in `params.json`): exact arithmetic (`arithmetic = "gmp"`); only well-rounded cells;
  `TypeTspace = "RealQuad"`, group = matrices commuting with multiplication by $w$ (`ListComm = "Use_realimag"`), point group $\{\pm1\}$,
  no Galois conjugation; homology over $\mathbb Q$ (`HeckeHomologyPrime = 0`). The program computes homology inside its framework
  for Hecke operators; the $4\times4$ identity is passed as the Hecke matrix only to reach that step.
- Degrees: the program's level index $i$ (0 = perfect forms) is the Voronoi degree $n=5-i$; $b_n$ is `dim_homology` at level $5-n$.
- Trivial coefficients: cells whose stabiliser reverses the orientation are dropped by the program ("contributing" orbits below).
- Rank arithmetic: the program computes the harmonic space, the kernel of $[d_i\mid d_{i-1}^T]$, by an exact nullspace over GMP
  rationals (`src_perfect/hecke_homology.h`, `get_harmonic_basis`); no computation modulo a prime.

## Regenerate

    bash run.sh REPO_ROOT WORKDIR [d ...]          # default: all 18 rings, longest first
    JOBS=3 bash run.sh REPO_ROOT WORKDIR 3 2 5 13  # a list of rings, three program runs at a time

`REPO_ROOT` is a checkout of the repository; `WORKDIR` receives the build (`pc_build/`) and the raw outputs (`raw/d<d>.*`).
`JOBS` (default 1) is the number of program runs in parallel: with the default the rings run one after the other.
`CAP` (default 86400 s) limits each program run; `PERF_BIN` points to an existing program binary (the build is then skipped).
Prerequisites: the system packages of `external/install_deps.sh`, network access to github.com and gitlab.com for the build,
Python 3, and GNU time (`/usr/bin/time`, or `TIME_BIN`) for wall time and peak memory.
The script is restartable (finished rings are skipped), ends `progress` with a `FINAL` line and exits non-zero if the build, any
ring of the list or the summary fails.

Two machines: run disjoint lists of rings, e.g. `bash run.sh REPO_ROOT WORKDIR 73` on one machine and
`JOBS=3 bash run.sh REPO_ROOT WORKDIR <the other 17 rings>` on another, then collect the two `summary.json` files in one place and run

    python3 merge_summaries.py summary_all.json summary_A.json summary_B.json

which writes the combined summary and fails (exit status 1, nothing written) if a ring occurs in both inputs, a ring of the full
list of 18 is missing, or an input does not have verdict PASS.

## Outputs
In this folder: `progress`, `env.txt` (commit and tag of the repository that was run, its remote URL, program sha256, versions,
machine, cores, memory, `JOBS`), `build_env.txt` (record of the build), `build.log`, `summary.json`, `summarize.log`; in the recorded run the second invocation ($d=73$) wrote its own copies in `logs/` (`*_d73.*`). Paths in these files are replaced by `<HOME>` (home directory), `<PATH>` (other absolute paths), `<REPO_ROOT>`, `<RUN_DIR>` (this folder) and `<WORKDIR>`. In the recorded run the operating-system kernel version written by the scripts was replaced by `<not recorded>` in `env.txt`, `build_env.txt` and their copies; nothing else was changed.
Raw outputs stay in `WORKDIR/raw`; `summary.json` records their sha256 and size.

### summary.json
`{"environment", "rings", "results", "problems", "verdict"}`. `environment` is the content of `env.txt`; `verdict` is PASS only if
every ring has exit code 0, normal termination, no warnings, the $d\circ d=0$ test passed and equal Euler characteristics
(`problems` lists the failures). `results` is keyed by $d$: `D, S, P`, `orbits_by_n` (cell orbits of Voronoi degree $n=1..5$),
`perfect_form_classes`, `contributing_orbits_by_n`, `betti_b1_to_b5`, `euler_contributing_orbits`, `euler_betti`, `euler_ok`,
`d_squared_test`, `normal_termination`, `warnings_or_errors_in_err`, `exit_code`, `wall_s` and `peak_rss_MB` (GNU time, per ring),
`rank_arithmetic`, sha256 and size of `d<d>.homology`, `d<d>.norb` (orbit counts) and `d<d>.cells` (cell list). The merged file
has `environments` (one per invocation) and `invocation` in every ring entry.

## Runtime and memory of the recorded run

One core per ring (`JOBS=1`), on a 4-core machine with 16473404 kB memory (Intel Xeon, `env.txt`). Numbers are from `summary.json`, `results[d].wall_s` and `peak_rss_MB` (GNU time, maximum resident set size in kB divided by 1024, i.e. MiB). The run had two invocations: the 17 rings other than $d=73$ in one (`invocation` 0; the 17 rings run one after the other), $d=73$ alone in the other (`invocation` 1, separate `env.txt` record, Intel Xeon at 2.10 GHz).
- Every ring except the three below: under 2 min (longest: $d=69$, 98.7 s) and under 201 MiB.
- $d=19$: 1595.6 s (26 min 36 s), 1124 MiB; $d=57$: 2622.0 s (43 min 42 s), 1540 MiB.
- $d=73$: 50468 s (14 h 01 min 08 s), 12810.5 MiB (about 12.5 GiB).

## Results (orbit counts and Betti numbers per ring)
| d | D | orbits n=1..5 | perfect form classes | $b_1,\dots,b_5$ |
|---|---|---|---|---|
| 2 | 8 | 1, 5, 6, 4, 2 | 2 | 0,1,1,0,0 |
| 3 | 12 | 2, 9, 13, 9, 3 | 3 | 0,1,1,1,1 |
| 5 | 5 | 1, 4, 5, 4, 2 | 2 | 0,1,1,0,0 |
| 6 | 24 | 9, 47, 88, 71, 22 | 22 | 0,2,2,1,1 |
| 7 | 28 | 10, 65, 129, 104, 30 | 30 | 0,2,2,1,1 |
| 11 | 44 | 23, 143, 301, 237, 66 | 66 | 0,3,3,1,1 |
| 13 | 13 | 4, 17, 29, 23, 9 | 9 | 0,1,1,0,0 |
| 14 | 56 | 33, 234, 532, 463, 144 | 144 | 0,4,4,1,1 |
| 17 | 17 | 12, 64, 124, 104, 34 | 34 | 0,1,1,0,0 |
| 19 | 76 | 87, 679, 1520, 1323, 404 | 404 | 0,5,5,1,1 |
| 21 | 21 | 5, 26, 55, 45, 16 | 16 | 0,1,1,1,1 |
| 29 | 29 | 10, 59, 128, 113, 39 | 39 | 0,2,2,0,0 |
| 33 | 33 | 34, 229, 493, 446, 149 | 149 | 0,2,2,1,1 |
| 37 | 37 | 18, 145, 308, 277, 97 | 97 | 0,2,2,0,0 |
| 41 | 41 | 39, 248, 548, 478, 144 | 144 | 0,2,2,0,0 |
| 57 | 57 | 100, 760, 1728, 1574, 515 | 515 | 0,3,3,1,1 |
| 69 | 69 | 37, 291, 674, 622, 207 | 207 | 0,4,4,1,1 |
| 73 | 73 | 195, 1486, 3384, 3068, 990 | 990 | 0,3,3,0,0 |
