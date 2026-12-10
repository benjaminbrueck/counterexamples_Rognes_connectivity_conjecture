# Certificate for GL_4(O_K), K = Q(sqrt(-11)): regeneration from the start and full check (rank 4, Voronoi degree 5, det character)

## What this folder does

`run.sh` regenerates, from nothing but the repository, a certificate of a nonzero class in the Voronoi homology of $\mathrm{GL}_4(\mathcal O_K)$ with coefficients twisted by the determinant in Voronoi degree 5 (Voronoi degree 5 corresponds to $H_2(\mathrm{GL}_4(\mathcal O_K);\mathrm{St}\otimes\mathbb Q_{\det})$), and checks it with the independent Julia checker. Steps:

1. `build`: builds the pinned polyhedral_common (`external/build.sh`) and the perfect-form driver (`code/bottomup/pc_driver/build.sh`).
2. `library`: the perfect-form library (`code/bottomup/perfect_library.py`).
3. `enum`: the Voronoi complex, cells of dimension 3 to 6 (`code/bottomup/vor_pipeline.py`).
4. `select`: an exact sparse selection of an integer cycle $z$ and cocycle $\varphi$ with $\varphi(z)\ne0$ (`code/bottomup/sparse_cert.py`), see below.
5. `cells`: the certificate (cells, facets, transport elements) for the selection (`code/bottomup/export_cells.py --restricted --cert det 5 --cert-select`).
6. `stars`: the star data of the cells of the support of $\varphi$, in shard files (`code/bottomup/export_stars.py`).
7. `check`: `code/certificate/src/VoronoiCert.jl` on the certificate with its star shards, with `--expect 4,-11,det,5`, in a fresh work directory.

**Notation.** The checker uses $d=-11$ (the field is $\mathbb Q(\sqrt d)$); the producer programs use the discriminant $D=-11$ (arguments of `vor_pipeline.py`, `perfect_library.py`, `sparse_cert.py`; file names carry $|D|=11$). Here $d=-11$ and $D=-11$.

## The selection step

The cycle and cocycle are found from the enumeration output by exact elimination over $\mathbb Q$ (Python integers and python-flint). The commands, in this order (`select` in `run.sh`):

```
python3 sparse_cert.py VOR_JSON -11 5 --plane-ranks sel/plane_ranks.json
python3 sparse_cert.py VOR_JSON det 5 --out sel/sel_N4_D11_det5.json --summary sel/sel_summary.json \
        --restrict sel/plane_ranks.json 3 --bias 1000 --time-reduce 600
python3 sparse_cert.py --verify-selection VOR_JSON sel/sel_N4_D11_det5.json --summary sel/verify_summary.json
```

The first command computes, for every contributing 5-cell, its plane rank (a heuristic for where to search). The second searches the cocycle among the 5-cells of plane rank at least 3 (cells outside get weight multiplied by 1000), then reduces the supports by local moves (exact coboundaries), bounded in time by `--time-reduce 600` (seconds; the optional floating-point linear programs only suggest supports and every result is verified exactly). Because the reduction is time-bounded the selection is not deterministic: a new run may give different supports of $z$ and $\varphi$ and a different value $\varphi(z)$, hence different cell counts in the certificate. The third command re-reads the enumeration output and verifies exactly, without elimination data, $d_5z=0$, $\varphi\circ d_6=0$ on every contributing 6-cell, $\varphi(z)\ne0$ and $d_5\circ d_6=0$. The selection file is stored in this folder (`sel_N4_D11_det5.json`, with `sel_summary.json` and `verify_summary.json`) if it is smaller than 1 MB; its sha256 and size are in `summary.json` in any case.

## Regenerate

Prerequisites: a Linux machine with the system packages of `external/install_deps.sh` and network access to github.com and gitlab.com for the build; Python 3 with `code/bottomup/requirements.txt` (python-flint, numpy, scipy); awk; Julia 1.12.2 with the packages of `code/certificate`, installed as in Section 5 of `code/certificate/README.md`; if `JULIA_DEPOT_PATH` is set there, it must also be set when `run.sh` runs.

**This folder is in the state after our recorded run.** Besides the scripts (`run.sh`, `memwatch.py`, `summarize.py`, `params.json`) and this README, it contains the outputs of that run: `logs/`, `progress`, `env.txt`, `check_summary.json`, `summary.json` and the selection files. `run.sh` takes the records in `logs/` as finished steps. Started as it is, it skips every step and only repeats the recorded result.

To restore the state before the recorded run and redo it, delete these outputs in this folder:

```
rm -rf logs progress env.txt build_env.txt check_summary.json summary.json sel_N4_D11_det5.json sel_summary.json verify_summary.json
```

Then run `bash run.sh REPO_ROOT WORKDIR` with a new, empty `WORKDIR` (created by the script if it does not exist).

```
bash run.sh REPO_ROOT WORKDIR            # all steps; restart = same command
bash run.sh REPO_ROOT WORKDIR STEP       # one step (always re-run): build | library | enum | select | cells | stars | check
```

`REPO_ROOT` is a checkout of the repository; `WORKDIR` holds all large files (`pc_build/`, `lib/`, `pipe/`, `sel/`, `cert/`, `check.work/`). Steps that finished with exit status 0 are skipped on a restart (`FORCE=1` re-runs everything); when a step runs, the recorded results of all later steps are discarded. The script stops at the first failing step and exits with its exit status; a full run exits 0 only if every step and the summary succeeded and the verdict is PASS. The check step **stops with an error if `WORKDIR/check.work` exists and is not empty**; nothing is deleted by the script, so remove that directory yourself before a fresh check. Environment variables: `JULIA`, `JOBS` and the per-step `ENUM_JOBS`, `LIB_JOBS`, `CELLS_JOBS`, `STARS_JOBS`, `CHECK_JOBS` (defaults: enumeration 2, library 2, cells 2, stars 2, check 2 (a full run of d = -11 needs many more workers, see below)), `ENUM_EXTRA`, `SHARDS` (default 256), `STARS_EXTRA`, `DRIVER` (an existing driver binary; the build step is then skipped).

## Outputs

In this folder: `progress` (time-stamped; last line `FINAL: ...` with the exit status and wall time of each step), `env.txt` (commit and tag of the repository that was run, its remote URL, versions of compiler, Julia and Python packages, machine, cores, memory, jobs), `build_env.txt` (the build's own record), `logs/<step>.{log,time,mem.json}` (output; wall seconds and exit status; peak memory of the process tree), `check_summary.json` (the checker's summary), the selection files, and `summary.json`. Paths in these files are replaced by `<HOME>` (home directory), `<PATH>` (other absolute paths), `<REPO_ROOT>`, `<RUN_DIR>` (this folder) and `<WORKDIR>`. Command lines in `logs/*.mem.json` are cut at 120 characters by the memory monitor; a path cut off at the end is replaced by `<PATH>`. In the recorded run the steps ran on 64 cores of a cluster node (the scheduler's allocation); `env.txt` and `summary.json` say `cores: 1` because `nproc` honours `OMP_NUM_THREADS=1`, which the job set for the worker processes, and `env.txt` describes the node of the last job (the check step; the earlier steps ran in a separate job on another node of the same cluster partition). In the recorded run the operating-system kernel version written by the scripts was replaced by `<not recorded>` in `env.txt`, `build_env.txt` and their copies; nothing else was changed.

`summary.json` (written by `summarize.py`): `verdict` (PASS only if every step exited 0 and the checker verdict is PASS; otherwise FAIL with the reasons in `overall.problems`), `exit_codes`, $\varphi(z)$ and all counts from the checker's summary, per step the measured wall time and peak memory (`memwatch.py` samples `/proc`; shortest steps may be recorded as 0), cores and jobs, commit and tag, the selection summaries, and the size and sha256 of every large output (enumeration output, library, selection, certificate, star shards; for the two certificate files also the sha256 of the uncompressed content). Large files stay in `WORKDIR`. Between runs, the sha256 values in `outputs` change for files that store running times (library, selection, star statistics `*.stats.json`) and for the two compressed certificate files (compare `sha256_uncompressed`), even when their content is the same; the enumeration output and the star files store no running times.

## Runtime and memory of the recorded run

Machine: cluster node(s) with AMD EPYC 9654 96-Core Processor; total memory of the node 1584807488 kB (about 1.5 TiB); `env.txt` and `summary.json` say `cores: 1` (see Outputs: 64 cores were allocated). Workers per step (`jobs`): enum=20 library=16 cells=64 stars=64 check=62 shards=256.

Numbers are from `summary.json` (wall seconds and peak memory per step, measured by `memwatch.py`, which divides kB by 1048576: the values are GiB). Peak memory is given as parent process / largest single child process / maximum over time of the summed resident memory of the process tree. The values per process are the peaks recorded by the kernel; the process-tree sum is sampled every 2 s and can miss a short peak, so it can be smaller than the largest single process.

| step | wall time | peak memory in GiB (parent / largest child / process-tree sum) |
|---|---|---|
| build | built beforehand; not timed | not recorded |
| library | 7 h 03 min (25430.6 s) | 0.003 / 13.81 / 13.813 |
| enum | 17 h 30 min (63058.3 s) | 0.004 / 44.802 / 76.459 |
| select | 27 min (1649 s) | 0.003 / 1.486 / 1.476 |
| cells | 5 min 16 s (316.4 s) | 3.168 / 3.142 / 204.207 |
| stars | 4 h 59 min (17940.2 s) | 14.892 / 2.213 / 122.172 |
| check | 3 h 06 min (11190.1 s) | 34.875 / 15.875 / 370.547 |

Total wall time: 33 h 13 min (119584.6 s), the sum of the steps above; the run consisted of two scheduler jobs, so the sum excludes time in the queue.

The `select` step took plane ranks 931 s, selection 667 s, verification 51 s; the `library` step: driver 23949 s, verify 802 s, assemble check 679 s (`summary.json`, `substeps_s`).
