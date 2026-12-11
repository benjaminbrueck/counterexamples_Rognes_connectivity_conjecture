# Code for the computations in "Counterexamples to Rognes' connectivity conjecture"

Code accompanying the paper "Counterexamples to Rognes' connectivity conjecture" by Benjamin Brück, Jeremy Miller and Kevin Ivan Piterman, [arXiv:2612.16744](https://arxiv.org/abs/2612.16744): nonvanishing results for $\mathrm{GL}_4$ over imaginary quadratic rings (certificates checked by a standalone checker) and for $\mathrm{GL}_2$ over real quadratic rings. The checker uses $d$; the producer (`code/bottomup/`) uses the discriminant $D=-8,-7,-11$ for $d=-2,-7,-11$. Licences: code MIT (`LICENSE`), data CC-BY 4.0 (see Data).

| Folder | Content |
|---|---|
| `code/certificate/` | the checker (Julia): the only part the proof relies on; start with its `README.md` |
| `code/bottomup/` | enumeration of the bottom of the Voronoi complex and the producer of certificates (Python) |
| `code/gates/` | calibration of the enumeration against published tables |
| `external/` | pinned version and build script of polyhedral_common |
| `runs/` | one folder per final run: `2026-12-07_cert_rank4_d-7`, `2026-12-07_cert_rank4_d-2`, `2026-12-07_cert_rank4_d-11` (certificates for $\mathrm{GL}_4$), `2026-12-07_gl2_real_quadratic` ($\mathrm{GL}_2$, real quadratic rings); table of orbit counts |

**Testing the checker.** Install as in `code/certificate/README.md`; the test suite runs on small certificates in about 20 minutes on 4 cores.

**Generating and checking a certificate** from scratch (build, perfect-form library, enumeration, selection, certificate, star data, check): `runs/2026-12-07_cert_rank4_d-7/run.sh`; usage, prerequisites, expected time and memory per step in the folder's `README.md`. For $d=-7$ about 2 h on 4 cores and 16 GB. The run folders are in the state after our recorded runs; to redo a run, first restore the state before it as described under "Regenerate" in the folder's README.

**Real quadratic rings.** `runs/2026-12-07_gl2_real_quadratic/` computes, with one program of polyhedral_common (`PERF_SerialPerfectComputation`, same pinned commit as `external/`), the Voronoi complex of $\mathrm{GL}_2(\mathcal O_F)$ and its rational Betti numbers (trivial coefficients, exact arithmetic) for 18 real quadratic rings $F=\mathbb Q(\sqrt d)$; the paper uses $b_2$. No certificate and no checker here: the result rests on the program.

**Results.** The run folders contain the scripts and the records of the runs from which the paper's numbers are taken: summaries (verdicts, the value $\varphi(z)$, cell counts, measured resources, checksums of the large outputs), logs, and the selection files. The large outputs (certificates, star data, enumeration output) are in the data record below.

## Data

The large outputs of the final runs are in the Zenodo record [doi:10.5281/zenodo.25034133](https://doi.org/10.5281/zenodo.25034133), licence CC-BY 4.0. Each archive unpacks into one folder of its own name, laid out like the work directory of the run script (`lib/`, `pipe/`, `sel/`, `cert/`), with a file `SHA256SUMS` of all its files (`sha256sum -c SHA256SUMS`). The sha256 of every library, enumeration, selection, certificate and star file is also recorded under `outputs` in the `summary.json` of the run folder. File names carry the producer's $|D|$ (`D8` for $d=-2$). `SHA256SUMS.txt` in the record lists the sha256 of the archives.

| Archive | Bytes | Content |
|---|---|---|
| `d-7.tar.gz` | 23301294 | $d=-7$: perfect-form library, enumeration output (cells of dimensions 3–6), selection, certificate and its 16 star files |
| `d-2.tar.gz` | 67106964 | the same for $d=-2$ |
| `d-11_certificate.tar.gz` | 9282382808 | $d=-11$: certificate and its 256 star files, selection: all that is needed to check the certificate |
| `d-11_enumeration.tar.gz` | 1390275656 | $d=-11$: perfect-form library, enumeration output, and the intermediate per-class files of the enumeration (`pipe/stage1/`, `pipe/stage2/`, about 300000 files) |
| `real_quadratic.tar.gz` | 4006964 | raw files of `PERF_SerialPerfectComputation` for the 18 real quadratic rings (`d<d>.nml`, `.out`, `.err`, `.time`, `.exit`, `.homology`, `.norb`, `.cells`) and its input `id4.txt`; the work directory is written `<WORKDIR>` |

sha256:

```
3f081cc5877e6da930ca55123b106552460cb9c387ecf622503ff09b110eaa4d  d-7.tar.gz
644274230d19a9409ded4b88e2f702b26905ff2e490e1326ec7a5f894234ec77  d-2.tar.gz
ccce69e47d4b926032d74e0c114cfd831746d4d09e9da2e4a92fac3b909e0382  d-11_certificate.tar.gz
cfacf80755e509501a8346c7c40df430339047ce7e5bf3f5c4eb797b6aaf68c4  d-11_enumeration.tar.gz
fb44c2cad7b1a8b2743e260db656119cf44f5d4bfe635a411c111ca5e8968add  real_quadratic.tar.gz
```

**Checking a certificate from the record** (no regeneration). Install the checker as in `code/certificate/README.md`, then, for $d=-7$ (from the repository root, with the archive in it):

```
sha256sum d-7.tar.gz          # compare with the list above
tar -xzf d-7.tar.gz
(cd d-7 && sha256sum -c SHA256SUMS)
julia --project=code/certificate code/certificate/src/VoronoiCert.jl d-7/cert/cert_N4_D7_det5_stars.json.gz \
  --expect 4,-7,det,5 --jobs 2 --work check.work
```

The first line of the output is the verdict, `PASS`; the value $\varphi(z)$ follows ($-16$ for $d=-7$, $-2$ for $d=-2$, $-10$ for $d=-11$). The work directory must be empty or absent at the start. For $d=-2$ use `d-2/cert/cert_N4_D8_det5_stars.json.gz` and `--expect 4,-2,det,5`; for $d=-11$, `d-11_certificate/cert/cert_N4_D11_det5_stars.json.gz` and `--expect 4,-11,det,5`. Time and peak memory of the check in the final runs (memory in GiB: main process / sum over the process tree): $d=-7$, 2 workers, 27 min, 3.3 / 5.5; $d=-2$, 2 workers, 33 min, 3.8 / 7.7; $d=-11$, 62 workers, 3 h 6 min, 35 / 371 (a cluster node).
