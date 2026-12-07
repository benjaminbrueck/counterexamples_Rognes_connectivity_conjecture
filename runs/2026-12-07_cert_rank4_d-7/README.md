# Certificate for GL_4(O_K), K = Q(sqrt(-7)): regeneration from the start and full check (rank 4, Voronoi degree 5, det character)

## What this folder does

`run.sh` regenerates, from nothing but the repository, a certificate of a nonzero class in the Voronoi homology of $\mathrm{GL}_4(\mathcal O_K)$ with coefficients twisted by the determinant in Voronoi degree 5 (Voronoi degree 5 corresponds to $H_2(\mathrm{GL}_4(\mathcal O_K);\mathrm{St}\otimes\mathbb Q_{\det})$), and checks it with the independent Julia checker. Steps:

1. `build`: builds the pinned polyhedral_common (`external/build.sh`) and the perfect-form driver (`code/bottomup/pc_driver/build.sh`).
2. `library`: the perfect-form library (`code/bottomup/perfect_library.py`).
3. `enum`: the Voronoi complex, cells of dimension 3 to 6 (`code/bottomup/vor_pipeline.py`).
4. `select`: an exact sparse selection of an integer cycle $z$ and cocycle $\varphi$ with $\varphi(z)\ne0$ (`code/bottomup/sparse_cert.py`), see below.
5. `cells`: the certificate (cells, facets, transport elements) for the selection (`code/bottomup/export_cells.py --restricted --cert det 5 --cert-select`).
6. `stars`: the star data of the cells of the support of $\varphi$, in shard files (`code/bottomup/export_stars.py`).
7. `check`: `code/certificate/src/VoronoiCert.jl` on the certificate with its star shards, with `--expect 4,-7,det,5`, in a fresh work directory.

**Notation.** The checker uses $d=-7$ (the field is $\mathbb Q(\sqrt d)$); the producer programs use the discriminant $D=-7$ (arguments of `vor_pipeline.py`, `perfect_library.py`, `sparse_cert.py`; file names carry $|D|=7$). Here $d=-7$ and $D=-7$.

## The selection step

The cycle and cocycle are found from the enumeration output by exact elimination over $\mathbb Q$ (Python integers and python-flint). The commands, in this order (`select` in `run.sh`):

```
python3 sparse_cert.py VOR_JSON -7 5 --plane-ranks sel/plane_ranks.json
python3 sparse_cert.py VOR_JSON det 5 --out sel/sel_N4_D7_det5.json --summary sel/sel_summary.json \
        --restrict sel/plane_ranks.json 3 --bias 1000 --time-reduce 600
python3 sparse_cert.py --verify-selection VOR_JSON sel/sel_N4_D7_det5.json --summary sel/verify_summary.json
```

The first command computes, for every contributing 5-cell, its plane rank (a heuristic for where to search). The second searches the cocycle among the 5-cells of plane rank at least 3 (cells outside get weight multiplied by 1000), then reduces the supports by local moves (exact coboundaries), bounded in time by `--time-reduce 600` (seconds; the optional floating-point linear programs only suggest supports and every result is verified exactly). Because the reduction is time-bounded the selection is not deterministic: a new run may give different supports of $z$ and $\varphi$ and a different value $\varphi(z)$, hence different cell counts in the certificate. The third command re-reads the enumeration output and verifies exactly, without elimination data, $d_5z=0$, $\varphi\circ d_6=0$ on every contributing 6-cell, $\varphi(z)\ne0$ and $d_5\circ d_6=0$. The selection file is stored in this folder (`sel_N4_D7_det5.json`, with `sel_summary.json` and `verify_summary.json`) if it is smaller than 1 MB; its sha256 and size are in `summary.json` in any case.

## Regenerate

```
bash run.sh REPO_ROOT WORKDIR            # all steps; restart = same command
bash run.sh REPO_ROOT WORKDIR STEP       # one step (always re-run): build | library | enum | select | cells | stars | check
```

`REPO_ROOT` is a checkout of the repository; `WORKDIR` holds all large files (`pc_build/`, `lib/`, `pipe/`, `sel/`, `cert/`, `check.work/`). Steps that finished with exit status 0 are skipped on a restart (`FORCE=1` re-runs everything); when a step runs, the recorded results of all later steps are discarded. The script stops at the first failing step and exits with its exit status; a full run exits 0 only if every step and the summary succeeded and the verdict is PASS. The check step **stops with an error if `WORKDIR/check.work` exists and is not empty**; nothing is deleted by the script, so remove that directory yourself before a fresh check. Environment variables: `JULIA`, `JOBS` and the per-step `ENUM_JOBS`, `CELLS_JOBS`, `STARS_JOBS`, `CHECK_JOBS` (defaults: enumeration 2, library 1, cells 2, stars 2, check 2), `ENUM_EXTRA`, `SHARDS` (default 16), `STARS_EXTRA`, `DRIVER` (an existing driver binary; the build step is then skipped).

Prerequisites: a Linux machine with the system packages of `external/install_deps.sh` and network access to github.com and gitlab.com for the build; Python 3 with `code/bottomup/requirements.txt` (python-flint, numpy, scipy); awk; Julia 1.12 with the packages of `code/certificate` installed (`julia --project=code/certificate -e 'using Pkg; Pkg.instantiate()'`).

## Outputs

In this folder: `progress` (time-stamped; last line `FINAL: ...` with the exit status and wall time of each step), `env.txt` (commit and tag of the repository that was run, its remote URL, versions of compiler, Julia and Python packages, machine, cores, memory, jobs), `build_env.txt` (the build's own record), `logs/<step>.{log,time,mem.json}` (output; wall seconds and exit status; peak memory of the process tree), `check_summary.json` (the checker's summary), the selection files, and `summary.json`. Paths in these files are replaced by `<WORKDIR>` and `<REPO_ROOT>`.

`summary.json` (written by `summarize.py`): `verdict` (PASS only if every step exited 0 and the checker verdict is PASS; otherwise FAIL with the reasons in `overall.problems`), `exit_codes`, $\varphi(z)$ and all counts from the checker's summary, per step the measured wall time and peak memory (`memwatch.py` samples `/proc`; shortest steps may be recorded as 0), cores and jobs, commit and tag, the selection summaries, and the size and sha256 of every large output (enumeration output, library, selection, certificate, star shards; for the two certificate files also the sha256 of the uncompressed content). Large files stay in `WORKDIR`.

## Expected runtime and memory (measured in earlier runs of the same steps)

Machine of the measurements: 4 cores, 15-16 GB RAM, container. Dates are those of the measurements.

| step | expected wall time | measured | peak memory |
|---|---|---|---|
| build | about 6-9 min | 376 s (2026-11-28; 455 s earlier) | not recorded |
| library | about 1.5 min | 84 s (2026-11-28) | not recorded |
| enum | about 70-85 min | 4325 s (2026-11-28, 2 workers); 4071 s (2026-11-20) | main process 0.89 GB, sum over processes about 1.7 GB (2026-11-20) |
| select | under 1 min | "under 1 min" (2026-11-19), of which the selection proper 0.5 s | not recorded (small) |
| cells | under 1 min | 40 s (2026-11-28, 2 jobs); 38 s (2026-11-20) | process-tree sum about 0.3 GB (2026-11-20) |
| stars | about 20-23 min | 1185 s (2026-11-28, 2 jobs); 1361 s (2026-11-20) | process-tree sum about 0.6 GB (2026-11-20) |
| check | about 26-30 min | 1578 s (2026-11-28, 2 jobs) | parent 3.14 GB, largest child 1.88 GB, process-tree sum 5.18 GB (2026-11-28) |

Total: about 2.5 h (2026-11-28). 

In the run of 2026-11-28 (a different selection): 3095 cells, support of z 2 cells, support of phi 199 cells, 1976 cells in R, phi(z) = -16. The counts of the new run will differ with the selection; the exact verification and the checker's verdict decide.
