# Calibration gates: expected values

Reference values for checking a Voronoi-complex pipeline for $\mathrm{GL}_N(\mathcal O_D)$ on cases with known answers.
A pipeline is run on a new $(N,D)$ only after it reproduces the values below.

Primary source for G2, G3: H. Gangl, P. Gunnells, J. Hanke, A. Schürmann, M. Dutour Sikirić, D. Yasaki,
*On the cohomology of linear groups over imaginary quadratic fields*, arXiv:1307.1165v2 (25 Nov 2013);
J. Pure Appl. Algebra 220 (2016). Abbreviated **DGGHSY** below. Table values were transcribed from the TeX source of
arXiv v2 (files `gl.table.<N>.<D>.tex`); page numbers are those printed in the v2 PDF.

## Conventions (DGGHSY)

- $\mathcal O=\mathcal O_D$, $D<0$ fundamental discriminant; $\Gamma=\mathrm{GL}_N(\mathcal O)$; trivial coefficients.
- $n$ = dimension of a cell in the (partially compactified) symmetric space $X_N^*$, i.e. of the **projectivised**
  cone: perfect-form cones have $n=N^2-1$ ($8$ for $N=3$, $15$ for $N=4$); the smallest $n$ is $N-1$.
  So a cone of real dimension $d$ has $n=d-1$.
- $|\Sigma_n^*|$ = number of $\Gamma$-orbits of cells of dimension $n$ meeting $X_N$; $|\Sigma_n|$ = number of those whose
  stabiliser preserves the orientation ("orientable"); only these enter the Voronoi complex $\mathrm{Vor}_{N,D}$.
- Stab column: entry `a^e b^f (k)` means $k$ orbits whose stabiliser has order $a^e b^f$ (stabilisers in $\Gamma$, so
  they contain $\pm I$).
- $\Omega$ = number of nonzero entries of the differential $d_n\colon V_n\to V_{n-1}$; rank = rank of $d_n$;
  elem. div. = elementary divisors of $d_n$ (notation $d(k)$: divisor $d$ with multiplicity $k$).
- $H_n=\mathbb Z^r\oplus\bigoplus(\mathbb Z/d)^k$, $r=|\Sigma_n|-\mathrm{rank}\,d_n-\mathrm{rank}\,d_{n+1}$.
- Degree convention (DGGHSY Thm 3.7, p. 8, `\label{theorem:groupcoh}`): let $b$ be an upper bound on the torsion primes
  of $\mathrm{GL}_N(\mathcal O)$; modulo the Serre class $\mathcal S_b$ (finite abelian groups whose orders are divisible
  only by primes $\le b$),
  $$H_n(\mathrm{Vor}_{N,D})\simeq H^{N^2-1-n}(\mathrm{GL}_N(\mathcal O)).$$
  For $N=4$: $H^{q}$ with $q=10,11,12$ corresponds to $n=5,4,3$; for $N=3$: $q=8-n$.
- Mass formula (DGGHSY Thm 4.6, p. 11): $\sum_{\sigma\in\Sigma^*}(-1)^{\dim\sigma}/|\mathrm{Stab}(\sigma)|=0$
  (sum over orbit representatives, all $n$ of the table; checked in the paper for all its examples, explicit sum for
  $N=4$, $D=-4$ on p. 11).
- Top-dimensional check (DGGHSY Thm 5.1, p. 12): the chain $\sum_\sigma [\sigma]/|\mathrm{Stab}(\sigma)|$ over
  $\Sigma_{N^2-1}$ is a cycle. For $N=4$, $D=-4$: the two top cells have stabiliser orders $46080$ and $6144$ and
  $d_{15}=\begin{pmatrix}0&0\\1920&-256\end{pmatrix}$ (p. 12).

## G1: rank 2, $D=-3,-7,-8,-11$

Purpose: first end-to-end test, including the determinant twist. DGGHSY has **no rank 2 tables**; the values below are
the target for the pipeline and are cross-checkable against the literature on Bianchi groups.

Voronoi complex of $\mathrm{GL}_2(\mathcal O_D)$: cells of $n=1,2,3$ (projective dimension; top $n=N^2-1=3$).
Cell orbit counts per dimension: to be fixed by the first reference run (not given in DGGHSY).

Expected rational cohomology (degrees $0,1,2$ of $\mathrm{GL}_2(\mathcal O_D)$):

| $D$ | trivial coefficients | $\det$-twisted (units $\pm1$) |
|---|---|---|
| $-7,-8,-11$ | $(1,0,0)$ | $(0,1,0)$ |
| $-3$ | $(1,0,0)$ | $\det^{3}$-type twist: $(0,0,0)$ [no literature value] |

Relation to Bianchi groups: for $D=-7,-8,-11$ (units $\pm1$), $\mathrm{SL}_2(\mathcal O)=\ker(\det)$ has index 2 in
$\mathrm{GL}_2(\mathcal O)$, so $H^q(\mathrm{SL}_2(\mathcal O);\mathbb Q)=H^q(\mathrm{GL}_2;\mathbb Q)\oplus H^q(\mathrm{GL}_2;\mathbb Q_{\det})$,
and $H^q(\mathrm{PSL}_2(\mathcal O);\mathbb Q)=H^q(\mathrm{SL}_2(\mathcal O);\mathbb Q)$. Hence the table predicts
$\dim H^1(\mathrm{PSL}_2(\mathcal O_{-d});\mathbb Q)=1$ for $d=2,7,11$ and $0$ for $d=3$.
Literature for these Betti numbers: J. Schwermer and K. Vogtmann, *The integral homology of $\mathrm{SL}_2$ and $\mathrm{PSL}_2$ of
euclidean imaginary quadratic integers*, Comment. Math. Helv. 58 (1983), 573-598, Thm 6.3 ($d=2$) and Thms 6.5, 6.6
(homology with Steinberg coefficients, whose free ranks give $b_1(\mathrm{SL}_2(\mathcal O_{-d}))=1,0,1,1$ for $d=2,3,7,11$ and
$b_2=0$); $\beta_1=1$ for $d=11$ also in Berkove-Rahm, arXiv:1507.06144 (computer values). These give the sum of the
trivial and the $\det$-twisted $H^1$ of $\mathrm{GL}_2$. The split of that class into the trivial and the $\det$-twisted part
(table above) is not stated in these sources [please verify]. Also related: R. G. Swan, *Generators and relations for
certain special linear groups*, Adv. Math. 6 (1971), 1-77, doi:10.1016/0001-8708(71)90027-2; K. Vogtmann, *Rational homology of
Bianchi groups*, Math. Ann. 272 (1985), 399-419, doi:10.1007/BF01455567 (values not checked).

## G2: rank 3, $D=-3,-4,-7$ (DGGHSY Tables 1, 2, 3, p. 14)

Cohomology of $\mathrm{GL}_3(\mathcal O_D)$ with trivial coefficients, via $q=8-n$ (rational ranks, DGGHSY Thm 6.1(3), p. 12,
and Tables 1–3): $D=-3$: $H^0,H^3,H^4$ rank 1; $D=-4$: $H^0,H^3,H^4$ rank 1; $D=-7$: $H^0$ rank 1, $H^3$ rank 2, $H^4$ rank 1;
all other rational $H^q$ vanish.
Number of perfect forms (top cells, $n=8$): $D=-3$: 2, $D=-4$: 1, $D=-7$: 2 (Thm 6.1, p. 12).

The determinant twist is not a test in rank 3: $-I$ has determinant $-1$ for odd $N$, so the twisted rational
cohomology of $\mathrm{GL}_3(\mathcal O)$ vanishes for units $\pm1$.

Table 1, $D=-3$ (p. 14):

| $n$ | $\|\Sigma_n^*\|$ | Stab orders | $\|\Sigma_n\|$ | $\Omega$ | rank | elem. div. | $H_n$ |
|---|---|---|---|---|---|---|---|
| 2 | 1 | 2^4 3^4 (1) | 0 | 0 | 0 | | 0 |
| 3 | 2 | 2^4 3^2 (1), 2^3 3^3 (1) | 0 | 0 | 0 | | 0 |
| 4 | 3 | 2^2 3^2 (1), 2^4 3^3 (1), 2^4 3^1 (1) | 1 | 0 | 0 | | $\mathbb Z$ |
| 5 | 4 | 2^4 3^2 (1), 2^2 3^2 (1), 2^1 3^2 (1), 2^2 3^3 (1) | 2 | 0 | 0 | | $\mathbb Z$ |
| 6 | 3 | 2^2 3^2 (1), 2^1 3^2 (1), 2^2 3^3 (1) | 1 | 2 | 1 | 1(1) | 0 |
| 7 | 2 | 2^4 3^2 (1), 2^2 3^2 (1) | 1 | 0 | 0 | | $\mathbb Z_9$ |
| 8 | 2 | 2^4 3^4 (2) | 2 | 2 | 1 | 9(1) | $\mathbb Z$ |

Table 2, $D=-4$ (p. 14):

| $n$ | $\|\Sigma_n^*\|$ | Stab orders | $\|\Sigma_n\|$ | $\Omega$ | rank | elem. div. | $H_n$ |
|---|---|---|---|---|---|---|---|
| 2 | 2 | 2^7 3^1 (2) | 0 | 0 | 0 | | 0 |
| 3 | 3 | 2^3 3^1 (1), 2^5 3^1 (2) | 0 | 0 | 0 | | 0 |
| 4 | 4 | 2^4 (1), 2^3 (1), 2^5 (1), 2^7 3^1 (1) | 1 | 0 | 0 | | $\mathbb Z$ |
| 5 | 5 | 2^2 3^1 (2), 2^3 (1), 2^5 3^1 (1), 2^5 (1) | 4 | 0 | 0 | | $\mathbb Z\oplus\mathbb Z_2$ |
| 6 | 3 | 2^2 3^1 (2), 2^4 (1) | 3 | 10 | 3 | 1(2), 2(1) | 0 |
| 7 | 1 | 2^4 (1) | 0 | 0 | 0 | | 0 |
| 8 | 1 | 2^7 3^1 (1) | 1 | 0 | 0 | | $\mathbb Z$ |

Table 3, $D=-7$ (p. 14):

| $n$ | $\|\Sigma_n^*\|$ | Stab orders | $\|\Sigma_n\|$ | $\Omega$ | rank | elem. div. | $H_n$ |
|---|---|---|---|---|---|---|---|
| 2 | 3 | 2^4 3^1 (3) | 0 | 0 | 0 | | 0 |
| 3 | 6 | 2^2 3^1 (2), 2^3 3^1 (1), 2^2 (1), 2^4 3^1 (1), 2^4 (1) | 0 | 0 | 0 | | 0 |
| 4 | 9 | 2^2 3^1 (1), 2^1 (1), 2^3 3^1 (1), 2^2 (2), 2^4 (1), 2^3 (3) | 3 | 0 | 0 | | $\mathbb Z$ |
| 5 | 11 | 2^2 3^1 (1), 2^1 (2), 2^2 (1), 2^4 3^1 (3), 2^1 3^1 (3), 2^3 (1) | 10 | 8 | 2 | 1(2) | $\mathbb Z^2\oplus\mathbb Z_7$ |
| 6 | 8 | 2^2 (2), 2^1 3^1 (2), 2^3 (3), 2^1 3^1 7^1 (1) | 6 | 19 | 6 | 1(5), 7(1) | 0 |
| 7 | 2 | 2^1 7^1 (1), 2^2 (1) | 1 | 0 | 0 | | $\mathbb Z_3$ |
| 8 | 2 | 2^4 3^1 7^1 (1), 2^1 3^1 7^1 (1) | 2 | 2 | 1 | 3(1) | $\mathbb Z$ |

Mass-formula check for Table 3 (recomputed from the stabiliser column): with common denominator 336, the cells of
even $n$ contribute $21+525+414+9=969$ and those of odd $n$ contribute $182+679+108=969$, so
$\sum(-1)^n/|\mathrm{Stab}|=0$ (per-$n$ sums $\sum 1/|\mathrm{Stab}|$: $1/16,\ 13/24,\ 25/16,\ 97/48,\ 69/56,\ 9/28,\ 3/112$ for $n=2,\dots,8$).

## G3: rank 4, $D=-3$ (Table 11, p. 19) and $D=-4$ (Table 12, p. 20)

Rational cohomology of $\mathrm{GL}_4(\mathcal O_D)$, $q=15-n$ (DGGHSY Thm 6.2, 6.3, p. 13, and Tables 11, 12):
$H_n(\mathrm{Vor})$ has nonzero rank only for $n=6,7,9,10,12,15$, with rank $1$ for $n=3k$ ($k=2,3,4,5$),
rank $2$ for $n=7$, rank $1$ for $n=10$. Thm 6.3 (stated for $D=-3$): $H^q(\mathrm{GL}_4(\mathcal O_D);\mathbb Q)$ has rank 1 for
$q=0,3,6,9$, rank 1 for $q=5$, rank 2 for $q=8$, and vanishes otherwise. In particular $H_3=H_4=H_5=0$ in both tables
(so $H^{12}=H^{11}=H^{10}=0$ with trivial coefficients). Only the primes $2,3,5$ occur as torsion primes.
Cells of $n=3,\dots,6$ are the relevant ones for the cohomological degrees $q=12,\dots,9$.

Table 11, $D=-3$ (p. 19); column sum $\sum|\Sigma_n^*|=1371$. Stab orders listed as `a^e b^f (k)`:

| $n$ | $\|\Sigma_n^*\|$ | $\|\Sigma_n\|$ | $\Omega$ | rank | elem. div. | $H_n$ |
|---|---|---|---|---|---|---|
| 3 | 2 | 0 | 0 | 0 | | 0 |
| 4 | 5 | 0 | 0 | 0 | | 0 |
| 5 | 12 | 0 | 0 | 0 | | 0 |
| 6 | 34 | 8 | 0 | 0 | | $\mathbb Z$ |
| 7 | 82 | 50 | 58 | 7 | 1(7) | $\mathbb Z^2\oplus\mathbb Z_2$ |
| 8 | 166 | 129 | 604 | 41 | 1(40), 2(1) | $\mathbb Z_9$ |
| 9 | 277 | 228 | 1616 | 88 | 1(87), 9(1) | $\mathbb Z\oplus\mathbb Z_{24}$ |
| 10 | 324 | 286 | 2531 | 139 | 1(138), 24(1) | $\mathbb Z\oplus\mathbb Z_2^4$ |
| 11 | 259 | 237 | 2283 | 146 | 1(142), 2(4) | $\mathbb Z_2^2\oplus\mathbb Z_6$ |
| 12 | 142 | 122 | 1252 | 91 | 1(88), 2(2), 6(1) | $\mathbb Z\oplus\mathbb Z_3\oplus\mathbb Z_{12}$ |
| 13 | 48 | 36 | 369 | 30 | 1(28), 3(1), 12(1) | $\mathbb Z_{15}$ |
| 14 | 15 | 10 | 51 | 6 | 1(5), 15(1) | $\mathbb Z_{12}\oplus\mathbb Z_{288}$ |
| 15 | 5 | 5 | 16 | 4 | 1(2), 12(1), 288(1) | $\mathbb Z$ |

Stabiliser orders, Table 11:

- $n=3$: 2^4 3^5 (1), 2^7 3^5 (1)
- $n=4$: 2^4 3^2 (1), 2^4 3^2 5^1 (1), 2^5 3^3 (1), 2^5 3^4 (1), 2^3 3^4 (1)
- $n=5$: 2^2 3^2 (2), 2^3 3^2 (1), 2^2 3^3 (1), 2^3 3^1 (1), 2^5 3^4 (1), 2^3 3^3 (1), 2^4 3^1 (2), 2^5 3^2 (2), 2^6 3^4 (1)
- $n=6$: 2^5 3^4 (1), 2^1 3^1 (1), 2^4 3^1 (2), 2^2 3^1 (8), 2^5 3^3 (1), 2^1 3^2 (2), 2^3 3^4 (1), 2^3 3^1 (4), 2^5 3^2 (1), 2^3 3^3 (1), 2^4 3^2 (2), 2^2 3^3 (4), 2^2 3^2 (6)
- $n=7$: 2^1 3^1 (21), 2^5 3^1 (1), 2^2 3^1 (23), 2^1 3^2 (7), 2^2 3^3 (3), 2^3 3^1 (5), 2^3 3^4 (1), 2^2 3^2 (8), 2^3 3^3 (2), 2^7 3^4 (1), 2^4 3^1 (4), 2^1 3^3 (2), 2^4 3^2 (1), 2^3 3^2 (3)
- $n=8$: 2^3 3^3 (2), 2^1 3^1 (88), 2^4 3^3 (1), 2^2 3^1 (36), 2^1 3^2 (13), 2^5 3^3 (1), 2^3 3^1 (5), 2^2 3^2 (7), 2^4 3^1 (2), 2^1 3^3 (2), 2^3 3^2 (5), 2^2 3^3 (3), 2^2 3^5 (1)
- $n=9$: 2^1 3^1 (191), 2^5 3^2 (1), 2^2 3^1 (34), 2^1 3^2 (17), 2^5 3^5 (2), 2^3 3^1 (6), 2^1 3^1 5^1 (1), 2^2 3^2 (9), 2^1 3^3 (2), 2^3 3^2 (3), 2^5 3^1 (1), 2^2 3^3 (7), 2^7 3^3 (1), 2^2 3^5 (1), 2^4 3^2 5^1 (1)
- $n=10$: 2^1 3^1 (246), 2^2 3^1 (35), 2^1 3^2 (16), 2^3 3^1 (7), 2^2 3^2 (9), 2^1 3^3 (2), 2^4 3^3 (1), 2^2 3^3 (5), 2^3 3^3 (2), 2^5 3^2 (1)
- $n=11$: 2^1 3^1 (200), 2^2 3^1 (24), 2^1 3^2 (11), 2^3 3^1 (6), 2^2 3^2 (9), 2^2 3^4 (1), 2^4 3^1 (1), 2^1 3^3 (1), 2^2 3^3 (2), 2^4 3^2 (2), 2^4 3^3 (2)
- $n=12$: 2^1 3^1 (91), 2^2 3^1 (20), 2^1 3^2 (9), 2^3 3^1 (5), 2^2 3^2 (11), 2^1 3^3 (4), 2^2 3^3 (1), 2^4 3^2 (1)
- $n=13$: 2^1 3^3 (1), 2^3 3^3 (1), 2^1 3^1 (22), 2^2 3^1 (6), 2^1 3^2 (7), 2^3 3^1 (2), 2^2 3^2 (8), 2^4 3^1 (1)
- $n=14$: 2^1 3^2 (2), 2^2 3^2 (2), 2^1 3^3 (1), 2^2 3^3 (3), 2^1 3^1 (1), 2^4 3^2 5^1 (1), 2^3 3^1 (1), 2^2 3^1 (2), 2^1 3^1 5^1 (1), 2^6 3^2 (1)
- $n=15$: 2^6 3^3 (1), 2^7 3^5 5^1 (1), 2^4 3^5 (1), 2^2 3^3 (2)

Table 12, $D=-4$ (p. 20); column sum $\sum|\Sigma_n^*|=2775$:

| $n$ | $\|\Sigma_n^*\|$ | $\|\Sigma_n\|$ | $\Omega$ | rank | elem. div. | $H_n$ |
|---|---|---|---|---|---|---|
| 3 | 4 | 0 | 0 | 0 | | 0 |
| 4 | 10 | 0 | 0 | 0 | | 0 |
| 5 | 33 | 5 | 0 | 0 | | 0 |
| 6 | 98 | 48 | 35 | 5 | 1(5) | $\mathbb Z\oplus\mathbb Z_2^4$ |
| 7 | 258 | 189 | 682 | 42 | 1(38), 2(4) | $\mathbb Z^2\oplus\mathbb Z_2^3$ |
| 8 | 501 | 435 | 2972 | 145 | 1(142), 2(3) | $\mathbb Z_2^2\oplus\mathbb Z_4$ |
| 9 | 704 | 639 | 5928 | 290 | 1(287), 2(2), 4(1) | $\mathbb Z\oplus\mathbb Z_2^4\oplus\mathbb Z_4$ |
| 10 | 628 | 597 | 6701 | 348 | 1(343), 2(4), 4(1) | $\mathbb Z\oplus\mathbb Z_2^7\oplus\mathbb Z_4^2\oplus\mathbb Z_8\oplus\mathbb Z_{24}$ |
| 11 | 369 | 346 | 4544 | 248 | 1(237), 2(7), 4(2), 8(1), 24(1) | 0 |
| 12 | 130 | 120 | 1787 | 98 | 1(98) | $\mathbb Z\oplus\mathbb Z_2\oplus\mathbb Z_8$ |
| 13 | 31 | 22 | 337 | 21 | 1(19), 2(1), 8(1) | $\mathbb Z_5$ |
| 14 | 7 | 2 | 3 | 1 | 5(1) | $\mathbb Z_{128}$ |
| 15 | 2 | 2 | 2 | 1 | 128(1) | $\mathbb Z$ |

Stabiliser orders, Table 12:

- $n=3$: 2^11 3^1 (2), 2^9 3^1 (1), 2^7 3^1 (1)
- $n=4$: 2^3 3^1 (1), 2^8 (1), 2^4 3^1 (1), 2^5 3^1 5^1 (1), 2^7 (1), 2^5 3^1 (2), 2^8 3^1 (1), 2^7 3^1 (1), 2^5 (1)
- $n=5$: 2^10 3^1 (1), 2^2 (1), 2^7 3^2 (1), 2^6 3^1 (1), 2^3 (6), 2^4 3^1 (2), 2^4 (7), 2^7 (1), 2^5 3^1 (2), 2^3 3^1 (2), 2^10 (1), 2^6 (2), 2^5 (6)
- $n=6$: 2^7 (1), 2^7 3^1 (2), 2^2 (26), 2^3 (37), 2^2 3^1 (1), 2^4 (10), 2^8 3^2 (1), 2^3 3^1 (1), 2^5 (9), 2^4 3^1 (4), 2^6 (1), 2^6 3^1 (1), 2^5 3^1 (4)
- $n=7$: 2^2 (147), 2^3 (69), 2^2 3^1 (1), 2^4 (18), 2^3 3^1 (2), 2^5 (10), 2^4 3^1 (3), 2^6 (2), 2^5 3^1 (2), 2^7 (3), 2^11 3^2 (1)
- $n=8$: 2^2 (397), 2^3 (67), 2^2 3^1 (4), 2^4 (18), 2^3 3^1 (4), 2^5 (5), 2^4 3^1 (1), 2^6 (3), 2^7 (1), 2^5 3^2 (1)
- $n=9$: 2^2 (603), 2^3 (58), 2^2 3^1 (6), 2^4 (15), 2^2 5^1 (1), 2^3 3^1 (7), 2^5 (6), 2^4 3^1 (2), 2^6 (1), 2^3 3^2 (1), 2^7 (1), 2^5 3^1 5^1 (1), 2^8 3^2 (1), 2^9 3^1 (1)
- $n=10$: 2^2 (571), 2^3 (31), 2^2 3^1 (4), 2^4 (13), 2^3 3^1 (3), 2^5 (1), 2^6 (2), 2^3 3^2 (1), 2^7 (1), 2^8 (1)
- $n=11$: 2^2 (320), 2^3 (25), 2^2 3^1 (4), 2^4 (12), 2^3 3^1 (4), 2^5 (3), 2^6 3^2 (1)
- $n=12$: 2^2 (103), 2^3 (9), 2^2 3^1 (8), 2^4 (3), 2^3 3^1 (1), 2^5 (2), 2^2 3^2 (1), 2^4 3^1 (1), 2^6 (1), 2^5 3^1 (1)
- $n=13$: 2^2 (13), 2^6 3^1 (1), 2^3 (7), 2^2 3^1 (4), 2^4 (1), 2^3 3^1 (2), 2^6 (1), 2^5 3^2 (1), 2^9 (1)
- $n=14$: 2^3 3^1 (2), 2^4 (2), 2^5 3^1 5^1 (1), 2^2 5^1 (1), 2^7 3^1 (1)
- $n=15$: 2^10 3^2 5^1 (1), 2^11 3^1 (1)

Pipeline outcomes: see the run folders under ../../runs/.
