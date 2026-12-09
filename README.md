# Code for the computations in "Counterexamples to Rognes' connectivity conjecture"

Code accompanying the paper "Counterexamples to Rognes' connectivity conjecture" by Benjamin Brück, Jeremy Miller and Kevin Ivan Piterman: nonvanishing results for $\mathrm{GL}_4$ over imaginary quadratic rings (certificates checked by a standalone checker) and for $\mathrm{GL}_2$ over real quadratic rings. The checker uses $d$; the producer (`code/bottomup/`) uses the discriminant $D=-8,-7,-11$ for $d=-2,-7,-11$. Licence: MIT (`LICENSE`).

| Folder | Content |
|---|---|
| `code/certificate/` | the checker (Julia): the only part the proof relies on; start with its `README.md` |
| `code/bottomup/` | enumeration of the bottom of the Voronoi complex and the producer of certificates (Python) |
| `code/gates/` | calibration of the enumeration against published tables |
| `external/` | pinned version and build script of polyhedral_common |
| `runs/` | one folder per final run: `2026-12-07_cert_rank4_d-7`, `2026-12-07_cert_rank4_d-2`, `2026-12-07_cert_rank4_d-11` (certificates for $\mathrm{GL}_4$), `2026-12-07_gl2_real_quadratic` ($\mathrm{GL}_2$, real quadratic rings); table of orbit counts |

**Testing the checker.** Install as in `code/certificate/README.md`; the test suite runs on small certificates in about fifteen minutes.

**Generating and checking a certificate** from scratch (build, perfect-form library, enumeration, selection, certificate, star data, check): `runs/2026-12-07_cert_rank4_d-7/run.sh`; usage, prerequisites, expected time and memory per step in the folder's `README.md`. For $d=-7$ about 2 h on 4 cores and 16 GB.

**Real quadratic rings.** `runs/2026-12-07_gl2_real_quadratic/` computes, with one program of polyhedral_common (`PERF_SerialPerfectComputation`, same pinned commit as `external/`), the Voronoi complex of $\mathrm{GL}_2(\mathcal O_F)$ and its rational Betti numbers (trivial coefficients, exact arithmetic) for 18 real quadratic rings $F=\mathbb Q(\sqrt d)$; the paper uses $b_2$. No certificate and no checker here: the result rests on the program.

**Results.** The run folders contain the scripts and the records of the runs from which the paper's numbers are taken: summaries (verdicts, the value $\varphi(z)$, cell counts, measured resources, checksums of the large outputs), logs, and the selection files. The large outputs (certificates, star data, enumeration output) will be published in a separate data record.
