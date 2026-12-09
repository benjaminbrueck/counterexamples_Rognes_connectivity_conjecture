# Tests of the bottom-up code

Overview of the checks that have been run on the code in this folder, with pointers to the code that performs them. Only what is listed here has been done.

**What these tests do and do not show.**
- Rank 2 and 3 (ring discriminants $D=-3,-4,-7,-8,-11$) and rank 4 for $D=-3,-4$ are compared with published tables (Gangl–Gunnells–Hanke–Schürmann–Dutour Sikirić–Yasaki, arXiv:1307.1165v2, Tables 1–3, 11, 12; Bianchi-group values for rank 2 are marked "[please verify]" in `code/gates/README.md`) and, for ranks 2 and 3, with the perfect-form enumeration of `polyhedral_common` cell by cell.
- For rank 4 and $D=-8,-7,-11$ (paper: $d=-2,-7,-11$) no published table, no mass formula and no independent enumeration is available: the enumerated complex is truncated (cell dimensions $3,\dots,6$), so the mass formula does not apply, and the `polyhedral_common` boundary computation at rank 4 did not finish. The rank-4 outputs for these rings are therefore checked only by internal consistency (rows below) and by regression runs.
- The rank-4, $D=-7$ comparison and the stage-2 comparison for $D=-11$ are regression tests of the same algorithm (reproducibility); they are not independent evidence.

| Test | What is checked / result | Code |
|---|---|---|
| $\partial\circ\partial=0$ | exact check on the sparse product in every homology computation (assertion); `sparse_cert.py --verify-selection` re-checks $d_n d_{n+1}=0$ | `vor_complex.py` (`homology`); `sparse_cert.py` (`verify_file`) |
| spanning facets are listed cells | every spanning facet of every cone is a listed cell (assertion "incomplete enumeration") | `vor_complex.py` (`cell_faces`) |
| exact minimum of interior forms | `export_cells.py --check-min`: $\min A=1$ and $\mathrm{Min}(A)=$ lines, exactly; always done for exported certificate cells | `export_cells.py` |
| independent facet recomputation | a separate recomputation of the facets of the per-cell export; $D=-8$: 0 mismatches (facets per dimension 172, 3321, 36228, 224800) | `export_cells.py` (the export); recomputation script not included in this repository |
| export self-checks, $D=-7$ | all per-facet coefficients recomputed with own exact arithmetic equal the producer's (60680 coefficients) | `export_cells.py` (self-checks of the export) |
| rank 2 ($G1$), $D=-7,-8,-11$ (also $-3,-4$) | complete complexes: trivial part $(1,0,0)$, $\det$ part $(0,1,0)$; mass formula | `run_gates.py`; expected values `code/gates/README.md` |
| rank 3 ($G2$), $D=-3,-4,-7$ | counts, orientable counts, stabiliser multisets, homology equal to DGGHSY Tables 1–3; mass formula | `run_gates.py`; `code/gates/README.md` |
| rank 3, $D=-8,-11$ | compared with the DGGHSY tables for these rings (transcribed) | `code/gates/rank3_D8_D11.md`; `run_gates.py` |
| rank 4 ($G3$), $D=-3,-4$, cell dims 3..6 | counts $2,5,12,34$ ($D=-3$) and $4,10,33,98$ ($D=-4$), stabiliser orders, vanishing of $H_3,H_4,H_5$; equal to DGGHSY Tables 11, 12; no mass formula (truncated) | `run_gates.py` (header); `code/gates/README.md` |
| versus `polyhedral_common`, ranks 2, 3 | $D=-3,-4,-7,-8,-11$ (10 cases): orbit counts, stabiliser multisets, exact orbit bijection, homology | comparison run not included in this repository |
| versus `polyhedral_common`, rank 4 | only orbit counts for $D=-3$; no cell-by-cell comparison, boundary maps did not finish | comparison run not included in this repository |
| rank 4, $D=-7$: regression | 6272 of 6272 cells matched, stabilisers and orientations equal, boundary maps equal up to signs, homology equal; comparison of two runs of the same algorithm | `vor_pipeline.py`, `vor_complex.py`; comparison run not included in this repository |
| $D=-11$, stage 2: regression | per-class comparison of two independent runs of stage 2: all 347 classes decided by both agree | `vor_pipeline.py` (stage 2); comparison run not included in this repository |
| exact integer range of the short-vector search | `_int_range` against brute force and for centres up to $2^{200}$; minimal vectors of $B[x,y]=|x-My|^2+|y|^2$ over $\mathbb Z[\sqrt{-2}]$, $M=2^{55}+3$ (and $2^{80}+1$, $D=-7,-11$) found by `min_vectors`, its LLL path and `perfect_library.min_vectors_red`; `short_vectors` against brute force on random Gram matrices (direct and LLL path) | `test_vor_lib.py` |
| cocycle/cycle selection | tests T1–T5: elimination ranks, random complexes with $H_n=\mathbb Q$, restricted mode, star cap | `test_sparse_cert.py` |
| star data | rank 2 ($D=-7,-8,-11$) and rank 3 ($D=-7,-8$): stars versus the complete complexes; walls equal an exact double description at every visited perfect cone | `test_export_stars.py` |
| restricted versus default export | certificate files byte-identical: $D=-7$ (3123 cells), $D=-8$ (11560 cells) | `export_cells.py` (`--restricted` and default mode) |
| determinism | JSON output byte-identical for any number of workers | `README.md` (usage), `vor_pipeline.py` |
| orbit table | `make_orbit_table.py --selftest`; on the rank-3 $d=-7$ complex (`run_gates.py run:3:-7`) the derived $H_k$ equal the known values; for $n=4$ every number of `runs/orbit_counts.md` equals the enumeration logs of the final runs | `make_orbit_table.py`; `runs/orbit_counts.md` |

Not verified: that the facet recomputation was run on all 6272 cells for $D=-7$ (not listed above); the number of mismatches of other facet checks.
