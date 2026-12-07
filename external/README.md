# external/: pinned external code

## polyhedral_common (M. Dutour Sikirić)

- Upstream: https://github.com/MathieuDutSik/polyhedral_common
- Pin: `4f505fd4034db6abb9e1bd0c7a88fbe0c7ea3b04` (commit date 2026-11-11, parent `7d14daa`); the full hash is
  in `polyhedral_common/COMMIT`. Submodules (checked out recursively at the commits recorded by the pin):
  `basic_common_cpp` `2bf62eb1050663739bb43b1aa2bb541f0240ca51`, `permutalib`
  `ffb9eb45d418e48dd64de6f304e2d7bacb45d337` (plus the hash-map submodules of `basic_common_cpp`; all listed in
  the `env.txt` that `build.sh` writes).
- Upstream code is never edited; `patches/` is empty (no patch needed so far).

### Dependencies (versions used for the build on Ubuntu 24.04.5)

| Component | Version | Source |
|---|---|---|
| g++ | 13.3.0 (`-std=c++20 -O3`) | apt |
| GNU make | 4.3 | apt |
| cmake | 3.28.3 (only used to build bliss) | apt |
| GMP (`libgmp-dev`, gmpxx) | 6.3.0 | apt |
| Boost (`libboost-dev`, serialization, mpi) | 1.83.0 | apt |
| OpenMPI (`libopenmpi-dev`) | 4.1.6 | apt |
| Eigen | 3.3.9 (`0fd6b4f7...`, header only; upstream pins 3.3.9 because 3.4 regresses on exact scalars) | gitlab.com/libeigen/eigen, tag 3.3.9 |
| bliss | `7243a3b68eae6e2e1c43cbec0db4fdd865726695` | github.com/MathieuDutSik/bliss |
| nauty/Traces | branch `traces-grpsize-factors`, `cb9dc822f9d1aa3a02b1dcb7a18dd9609d838b1e` (nauty 2.9.3 base) | github.com/MathieuDutSik/nauty |

`install_deps.sh` lists the apt packages (also `libflint-dev` 3.0.1; the build does not use flint, it is only
optional in upstream). No GAP is needed to run the program; upstream's regression tests (`CI_tests/*.g`) are GAP
scripts and were not run, their cases were reproduced by hand (see below).

### Build

```
external/install_deps.sh          # apt packages (root)
external/build.sh [BUILD_DIR]     # default: <repo>/.scratch/pc_build ; about 5 min on 4 cores
```

`build.sh` clones the pinned dependencies and upstream into `BUILD_DIR`, checks out the pin, builds, and writes
`BUILD_DIR/env.txt` (commits, submodule hashes, compiler/library versions, binary sha256). Re-running reuses
finished steps. The upstream top-level `CMakeLists.txt` requires cmake >= 3.30, so the build uses upstream's
per-directory Makefile `src_perfect/Makefile` with the environment variables of upstream's
`docker_files/docker_complete/Dockerfile` (`GMP_*`, `BOOST_*`, `EIGEN_PATH`, `LIBBLISS_*`, `NAUTY_*`).
Without overriding `PROGRAM`, that Makefile compiles all seven programs of `src_perfect/` (about 14 min serial);
`build.sh` builds only the target below.

### Targets built

- `src_perfect/PERF_SerialPerfectComputation`: perfect-form enumeration, full or well-rounded Voronoi cell complex
  (orbit representatives, stabilisers, boundary maps) and the homology/Hecke machinery, for T-spaces
  including Hermitian forms over imaginary quadratic rings (`TypeTspace = "ImagQuad"`).
- Not built (to build: `cd src_perfect && make <name>` with the same environment as in `build.sh`):
  `PERF_MPI_EnumeratePerfectCones`, `IsEutactic`, `IsStronglySemiEutactic`, `PERF_IsBoundedFace`,
  `PERF_FiniteGroup{Normalizer,Conjugacy}`, `PERF_FiniteElementConjugacy`.

### Running (input format)

`PERF_SerialPerfectComputation FILE.nml`; the namelist file has blocks `&DATA` (e.g. `arithmetic = "gmp"`,
`ComputeComplex`, `OnlyWellRounded`, `ComputeBoundary`, `ComputePartialContractingHomotopy`), `&QUERIES` (output
file names; unused queries default to `"null"`; e.g. `FileCells` + `IndexCell` for the cell representatives of one
level, `FileListNumberOrbit` for the number of orbits per level) and `&TSPACE` (for the Hermitian case:
`TypeTspace = "ImagQuad"`, `RealImagDim = n`, and `RealImagSum`, `RealImagProd` = sum and product of the
generator $\omega$ of $\mathcal O_K = \mathbb Z[\omega]$: for $D \equiv 0 \pmod 4$ sum 0 and product $-D/4$,
for $D \equiv 1 \pmod 4$ sum 1 and product $(1-D)/4$; also `ListComm = "Use_realimag"`,
`PtGroupMethod` = `Trivial` or `Compute`, `FileLinSpa = "unset.linspa"`, `SuperMatMethod = "NotNeeded"`,
`FileListSubspaces = "unset"`). The format is read from upstream's `CI_tests/30_PerfectFormTspace/TestSequence.g`
and `CI_tests/access_points.g`.

### Notes

- A rank-4 run with `OnlyWellRounded = F` (full complex) for $D=-3$ used more than 12 GB and was killed by the
  out-of-memory handler after ~24 min on a 15 GB machine; plan such runs for a larger machine.
- Bumping the pin requires re-running the calibration runs.
