# Orbit counts and boundary ranks of the Voronoi complexes of GL_n(O_D)

Every number is taken from the enumeration logs of the final runs: `runs/2026-12-07_cert_rank4_d-11/logs/enum.log.gz`, `runs/2026-12-07_cert_rank4_d-7/logs/enum.log`, `runs/2026-12-07_cert_rank4_d-2/logs/enum.log` (lines `dim k: ... cells; ... contributing {...}`, `rank d_k (chi): ...` and `chi=...: H_n(Vor) = ...`).

Columns: `d` = the imaginary quadratic field Q(sqrt d) of the ring O(d) (code discriminant D: D=-8 is d=-2); `n` = rank; `k` = dimension of the well-rounded cells; `chi` = character of GL_n(O) (`triv`: orientable orbits, `det`: det-orientable orbits). Rows: `orbits` = all GL_n(O)-orbits of well-rounded k-cells; `dim V_k^chi` = orbits contributing to the complex of chi; `rank d_k` = rank of the boundary map V_k^chi -> V_(k-1)^chi (exact, over Q); `H_k` = dim H_k(V^chi), for n = 4 equal to dim H_(k-3)(GL_4(O); St tensor Q_chi) (k = 3..5; H_6 not computed: the window stops at k=6). `--` = not available from the given sources (rank d_k at the lowest k: the target lies outside the window, not computed). A value marked `*` is derived from counts and H_k (rank d_k = c_(k-1) - H_(k-1) - rank d_(k-1)); here the only such value is rank d_4 = 0 for d = -7 and the trivial character, a map from a zero space (no trivial-orientable 3-cells), for which the log has no line.

| d | n | chi | quantity | k=3 | k=4 | k=5 | k=6 |
|---|---|---|---|---|---|---|---|
| -11 | 4 | all | orbits | 351 | 10987 | 140553 | 932254 |
| -11 | 4 | triv | dim V_k^chi | 236 | 9803 | 134732 | 917718 |
| -11 | 4 | triv | rank d_k | -- | 236 | 9567 | 125165 |
| -11 | 4 | triv | H_k | 0 | 0 | 0 | -- |
| -11 | 4 | det | dim V_k^chi | 266 | 10497 | 138926 | 927189 |
| -11 | 4 | det | rank d_k | -- | 266 | 10231 | 128694 |
| -11 | 4 | det | H_k | 0 | 0 | 1 | -- |
| -7 | 4 | all | orbits | 24 | 192 | 1160 | 4896 |
| -7 | 4 | triv | dim V_k^chi | 0 | 61 | 790 | 4307 |
| -7 | 4 | triv | rank d_k | -- | 0* | 61 | 729 |
| -7 | 4 | triv | H_k | 0 | 0 | 0 | -- |
| -7 | 4 | det | dim V_k^chi | 12 | 160 | 1039 | 4457 |
| -7 | 4 | det | rank d_k | -- | 12 | 148 | 890 |
| -7 | 4 | det | H_k | 0 | 0 | 1 | -- |
| -2 | 4 | all | orbits | 43 | 661 | 5984 | 31537 |
| -2 | 4 | triv | dim V_k^chi | 7 | 368 | 4852 | 29227 |
| -2 | 4 | triv | rank d_k | -- | 7 | 361 | 4491 |
| -2 | 4 | triv | H_k | 0 | 0 | 0 | -- |
| -2 | 4 | det | dim V_k^chi | 18 | 561 | 5686 | 30577 |
| -2 | 4 | det | rank d_k | -- | 18 | 543 | 5142 |
| -2 | 4 | det | H_k | 0 | 0 | 1 | -- |
