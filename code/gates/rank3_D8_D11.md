# Rank 3, $D=-8$ and $D=-11$: reference tables

Values for $\mathrm{GL}_3(\mathcal O_D)$, trivial coefficients, $D=-8,-11$. Conventions (columns, $n$, stabiliser notation
`a^e b^f (k)`, degree $q=8-n$) are those of `README.md` in this folder.

## Source

- H. Gangl, P. Gunnells, J. Hanke, A. Schürmann, M. Dutour Sikirić, D. Yasaki, *On the cohomology of linear groups over
  imaginary quadratic fields*, arXiv:1307.1165v2 (source archive `https://arxiv.org/e-print/1307.1165v2`, files dated 25 Nov 2013).
- Table files: `gl.table.3.-8.tex` (label `tab:diff3-8`), `gl.table.3.-11.tex` (label `tab:diff3-11`).
- Both are `\input` in the main file `HomolArith.tex` (lines 1271 and 1272), i.e. they are part of the compiled paper.
  Not checked: the page numbers in a printed PDF.
- No unclear macros: `\ZZ`, `\ZZ_{k}` = $\mathbb Z$, $\mathbb Z/k$; `x{2in}` is a paragraph column type. All entries legible.

## Files in the source archive

| File | $N$ | $D$ | `\input` in `HomolArith.tex` |
|---|---|---|---|
| `gl.table.3.-3.tex` | 3 | -3 | yes (line 1268) |
| `gl.table.3.-4.tex` | 3 | -4 | yes (1269) |
| `gl.table.3.-7.tex` | 3 | -7 | yes (1270) |
| `gl.table.3.-8.tex` | 3 | -8 | yes (1271) |
| `gl.table.3.-11.tex` | 3 | -11 | yes (1272) |
| `gl.table.3.-15.tex` | 3 | -15 | yes (1273) |
| `gl.table.3.-19.tex` | 3 | -19 | yes (1274) |
| `gl.table.3.-20.tex` | 3 | -20 | yes (1275) |
| `gl.table.3.-23.tex` | 3 | -23 | yes (1276) |
| `gl.table.3.-24.tex` | 3 | -24 | yes (1277) |
| `gl.table.4.-3.tex` | 4 | -3 | yes (1278) |
| `gl.table.4.-4.tex` | 4 | -4 | yes (1279) |
| `sl.table.4.-4` | 4 | -4 | commented out (`%\input{sl.table.4.-4}`, line 1280); file not in archive |

There are no rank-4 table files for $D=-7,-8,-11$. Other files in the archive: `HomolArith.tex`, `HomolArith.bbl`, `tess-spine.eps` (no further tables).

## Table: $\mathrm{GL}_3(\mathcal O_{-8})$ (`gl.table.3.-8.tex`, lines 7-26)

| $n$ | $\|\Sigma_n^*\|$ | Stab orders | $\|\Sigma_n\|$ | $\Omega$ | rank | elem. div. | $H_n$ |
|---|---|---|---|---|---|---|---|
| 2 | 5 | 2^2 3^1 (2), 2^4 3^1 (2), 2^4 (1) | 0 | 0 | 0 | | 0 |
| 3 | 16 | 2^1 (2), 2^2 (5), 2^3 3^1 (1), 2^2 3^1 (5), 2^4 3^1 (1), 2^5 (2) | 2 | 0 | 0 | | 0 |
| 4 | 26 | 2^1 (14), 2^2 (9), 2^3 (1), 2^5 3^1 (1), 2^4 (1) | 16 | 12 | 2 | 1(2) | $\mathbb Z\oplus\mathbb Z_2$ |
| 5 | 37 | 2^1 (25), 2^2 (4), 2^1 3^1 (4), 2^3 (2), 2^4 3^1 (2) | 36 | 104 | 13 | 1(12), 2(1) | $\mathbb Z^2\oplus\mathbb Z_2$ |
| 6 | 28 | 2^1 (18), 2^2 (2), 2^1 3^1 (4), 2^3 (2), 2^2 3^1 (2) | 26 | 166 | 21 | 1(20), 2(1) | 0 |
| 7 | 7 | 2^1 (6), 2^2 (1) | 6 | 45 | 5 | 1(5) | 0 |
| 8 | 2 | 2^1 3^1 (1), 2^5 (1) | 2 | 6 | 1 | 1(1) | $\mathbb Z$ |

## Table: $\mathrm{GL}_3(\mathcal O_{-11})$ (`gl.table.3.-11.tex`, lines 7-26)

| $n$ | $\|\Sigma_n^*\|$ | Stab orders | $\|\Sigma_n\|$ | $\Omega$ | rank | elem. div. | $H_n$ |
|---|---|---|---|---|---|---|---|
| 2 | 8 | 2^2 3^1 (2), 2^3 3^1 (1), 2^2 (2), 2^4 3^1 (1), 2^4 (2) | 1 | 0 | 0 | | 0 |
| 3 | 34 | 2^1 (13), 2^2 (11), 2^3 (2), 2^4 3^1 (1), 2^2 3^1 (4), 2^3 3^1 (3) | 15 | 6 | 1 | 1(1) | 0 |
| 4 | 91 | 2^1 (67), 2^2 (15), 2^1 3^1 (1), 2^3 (5), 2^2 3^1 (1), 2^4 (1), 2^4 3^1 (1) | 75 | 193 | 14 | 1(14) | $\mathbb Z$ |
| 5 | 150 | 2^1 (124), 2^2 (13), 2^1 3^1 (7), 2^3 (2), 2^2 3^1 (3), 2^4 3^1 (1) | 147 | 700 | 60 | 1(60) | $\mathbb Z^2\oplus\mathbb Z_4$ |
| 6 | 125 | 2^1 (110), 2^2 (6), 2^1 3^1 (6), 2^3 (3) | 122 | 859 | 85 | 1(84), 4(1) | 0 |
| 7 | 51 | 2^1 (44), 2^2 (2), 2^1 3^1 (3), 2^2 3^1 (1), 2^4 (1) | 48 | 404 | 37 | 1(37) | $\mathbb Z_3^2$ |
| 8 | 12 | 2^1 (4), 2^1 3^1 (6), 2^4 (2) | 12 | 88 | 11 | 1(9), 3(2) | $\mathbb Z$ |

In both tables the multiplicities in the Stab column sum to $|\Sigma_n^*|$ for every $n$ (checked).

## Mass-formula check, $\sum_n(-1)^n\sum 1/|\mathrm{Stab}|$ (exact fractions from the Stab column)

Per-$n$ sums $\sum 1/|\mathrm{Stab}|$:

| $n$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|
| $D=-8$ | 13/48 | 67/24 | 907/96 | 347/24 | 127/12 | 13/4 | 19/96 |
| $D=-11$ | 41/48 | 479/48 | 917/24 | 1071/16 | 463/8 | 1111/48 | 25/8 |

Alternating sums: $D=-8$: $0$; $D=-11$: $0$. Both vanish exactly (DGGHSY Thm 4.6).
