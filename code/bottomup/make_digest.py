"""make_digest.py -- verify and digest a full complex JSON (vor_complex.dump_json) into a small gzipped JSON.
Notation: D discriminant (paper: d = -2,-7,-11 for D = -8,-7,-11), rank N (paper n), cell dimension n (paper k); see paper's notation table.

Usage: python3 make_digest.py FULL_JSON OUT_JSON_GZ
Independent re-parse (Python fractions + numpy only, no vor_lib) of the data format documented in README.md:
for every cell checks exactly that A[v] = 1 for every listed line v, numerically that A is positive definite,
and that the lines span K^N (numerical rank).  Writes per cell orbit: dim, lines, interior_form, stab_order,
contributes.  Faces/incidences stay in the full file only.
"""
import sys, json, gzip
from fractions import Fraction as Fr
import numpy as np

HEADER = {
    'format': 'digest of vor_complex.dump_json; per cell orbit: dim, lines, interior_form, stab_order, contributes',
    'field': 'K = Q(sqrt m), m = D if D = 1 mod 4 else D/4 (D=-4: m=-1, i.e. Z[i]); O = Z[w], '
             'w = (1+sqrt m)/2 if D = 1 mod 4 else sqrt m',
    'lines': 'each line = int list (x_1,y_1,...,x_N,y_N): vector v in O^N with v_k = x_k + y_k w (one rep per unit class)',
    'interior_form': 'list of N^2 rationals "p/q" in the order [A_11..A_NN (real diagonal), then s_ij for i<j '
                     'lexicographic (0,1),(0,2),...,(N-2,N-1), then t_ij in the same order], where the Hermitian matrix '
                     'is A_ij = s_ij + t_ij sqrt(m) for i<j, A_ji = conj(A_ij) (sqrt(m) = i sqrt|m|).  A[v] = v^* A v; '
                     'A is positive definite with Min(A) = the listed lines, min = 1 (original coordinates, not B-coordinates).',
    'cell dim': 'n = rank_R span{v v^*} - 1; Voronoi degree n <-> H_n(V^chi) = H_{n-N+1}(GL_N(O); St_N(O) tensor Q_chi) (Steinberg homology)',
    'stab_order': 'order of the stabiliser in GL_N(O) (scalars included)',
    'contributes': 'chi -> bool: or_sigma(g) chi(g) = 1 for all g in Stab (orbit gives a generator of the chi-twisted complex)',
}


def main(src, dst):
    D = json.load(open(src))
    Dd, N = D['D'], D['N']
    m = Dd if Dd % 4 == 1 else Dd // 4
    w = complex(0.5, 0.5 * abs(m) ** 0.5) if Dd % 4 == 1 else complex(0, abs(m) ** 0.5)
    pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
    out = {'header': HEADER, 'D': Dd, 'N': N, 'cells': {}}
    bad = 0
    for d, lst in D['cells'].items():
        out['cells'][d] = []
        for c in lst:
            a = [Fr(x) for x in c['interior_form']]
            # exact value A[v] = sum A_kk N(v_k) + 2 sum_{k<l} Re(conj(v_k) A_kl v_l), in the (1, sqrt m) basis
            def kel(x, y):  # x + y w as (a, b) = a + b sqrt m, exact
                return (Fr(x) + Fr(y, 2), Fr(y, 2)) if Dd % 4 == 1 else (Fr(x), Fr(y))
            for v in c['lines']:
                vk = [kel(v[2 * k], v[2 * k + 1]) for k in range(N)]
                val = sum(a[k] * (vk[k][0] ** 2 - m * vk[k][1] ** 2) for k in range(N))
                for t, (k, l) in enumerate(pairs):
                    s_, t_ = a[N + t], a[N + len(pairs) + t]
                    # conj(v_k) A_kl v_l, real part; conj(p + q r) = p - q r, r = sqrt m, r^2 = m
                    p1, q1 = vk[k][0], -vk[k][1]
                    p2, q2 = p1 * s_ + m * q1 * t_, p1 * t_ + q1 * s_
                    re = p2 * vk[l][0] + m * q2 * vk[l][1]
                    val += 2 * re
                if val != 1:
                    bad += 1
            A = np.zeros((N, N), dtype=complex)
            for k in range(N):
                A[k, k] = float(a[k])
            for t, (k, l) in enumerate(pairs):
                z = float(a[N + t]) + float(a[N + len(pairs) + t]) * complex(0, abs(m) ** 0.5)
                A[k, l], A[l, k] = z, np.conj(z)
            if np.linalg.eigvalsh(A).min() <= 0:
                bad += 1
            V = np.array([[v[2 * k] + v[2 * k + 1] * w for k in range(N)] for v in c['lines']])
            if np.linalg.matrix_rank(V) != N:
                bad += 1
            out['cells'][d].append({'lines': c['lines'], 'interior_form': c['interior_form'],
                                    'stab_order': c['stab_order'], 'contributes': c['contributes']})
    with gzip.open(dst, 'wt') as fh:
        json.dump(out, fh, separators=(',', ':'))
    print(f'{src}: {sum(len(v) for v in out["cells"].values())} cells, check failures {bad}; wrote {dst}')
    assert bad == 0


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
