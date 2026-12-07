"""h5_certificate.py -- exact certificate for a nonzero class in H_n(Vor; chi) from a full complex JSON.
Notation: D discriminant (paper: d = -2,-7,-11 for D = -8,-7,-11), rank N (paper n), cell dimension n (paper k); see paper's notation table.

Usage: python3 h5_certificate.py FULL_JSON CHI N_DEGREE   e.g.  ... vor_N4_D7_dim3-6.full.json det 5
Reads the full JSON written by vor_complex.dump_json (cells per dim with 'contributes' and 'faces').
Builds the integer boundary matrices d_n: C_n -> C_{n-1}, d_{n+1}: C_{n+1} -> C_n of the chi-twisted complex
(contributing orbits only), then exactly (python-flint, integers):
  z   in ker d_n (a cycle; basis vector of the integer nullspace with the smallest support pairing nonzero),
  phi in ker d_{n+1}^T (a cocycle on C_n vanishing on all boundaries) with phi(z) != 0.
Verifies d_n z = 0, phi^T d_{n+1} = 0 and phi(z) != 0 by exact integer arithmetic.  Then z is not a boundary
(if z = d_{n+1} w then phi(z) = (phi^T d_{n+1}) w = 0).  Prints the support of z (cell dims, stabiliser orders).
Also re-checks d_n d_{n+1} = 0 exactly.
"""
import sys, json, time
from flint import fmpz_mat


def main(path, chi, n):
    t0 = time.time()
    D = json.load(open(path))
    cells = {int(k): v for k, v in D['cells'].items()}
    C = {d: [i for i, c in enumerate(cells[d]) if c['contributes'][chi]] for d in cells}

    def bmat(d):
        rows, cols = C[d - 1], C[d]
        ri = {j: a for a, j in enumerate(rows)}
        M = fmpz_mat(len(rows), len(cols))
        for b, i in enumerate(cols):
            for j, coef in cells[d][i]['faces'].items():
                if int(j) in ri and coef[chi]:
                    M[ri[int(j)], b] = coef[chi]
        return M

    dn, dn1 = bmat(n), bmat(n + 1)
    P = dn * dn1
    assert P.is_zero(), 'd o d != 0'
    print(f'C_{n-1},C_{n},C_{n+1} = {len(C[n-1])},{len(C[n])},{len(C[n+1])}; d o d = 0 exactly [{time.time()-t0:.0f}s]',
          flush=True)
    K, k = dn.nullspace()
    print(f'dim ker d_{n} = {k} [{time.time()-t0:.0f}s]', flush=True)
    Phi, f = dn1.transpose().nullspace()
    print(f'dim ker d_{n+1}^T = {f} [{time.time()-t0:.0f}s]', flush=True)
    # pairing matrix Phi^T K; H_n = rank of pairing (= dim ker d_n - rank d_{n+1})
    Kc = fmpz_mat(K.nrows(), k, [K[i, j] for i in range(K.nrows()) for j in range(k)])
    Pc = fmpz_mat(Phi.nrows(), f, [Phi[i, j] for i in range(Phi.nrows()) for j in range(f)])
    G = Pc.transpose() * Kc
    print(f'rank of pairing (= dim H_{n}) = {G.rank()} [{time.time()-t0:.0f}s]', flush=True)
    best = None
    for b in range(k):
        for a in range(f):
            if G[a, b] != 0:
                supp = sum(1 for i in range(Kc.nrows()) if Kc[i, b] != 0)
                if best is None or supp < best[0]:
                    best = (supp, a, b)
                break
    assert best is not None, 'no nonzero pairing: H_n = 0'
    supp, a, b = best
    z = fmpz_mat(Kc.nrows(), 1, [Kc[i, b] for i in range(Kc.nrows())])
    phi = fmpz_mat(1, Pc.nrows(), [Pc[i, a] for i in range(Pc.nrows())])
    assert (dn * z).is_zero() and (phi * dn1).is_zero()
    val = (phi * z)[0, 0]
    assert val != 0
    print(f'certificate: d z = 0, phi d_{n+1} = 0, phi(z) = {val} != 0 (exact) => [z] != 0 in H_{n}')
    sup = [C[n][i] for i in range(Kc.nrows()) if z[i, 0] != 0]
    orders = {}
    for i in sup:
        o = cells[n][i]['stab_order']
        orders[o] = orders.get(o, 0) + 1
    print(f'cycle z: support {len(sup)} cells of dim {n} (orbit indices {sup[:40]}{"..." if len(sup) > 40 else ""}); '
          f'coefficients in {sorted(set(int(z[i,0]) for i in range(Kc.nrows()) if z[i,0] != 0))[:10]}; '
          f'stabiliser orders {sorted(orders.items())}; |supp phi| = {sum(1 for i in range(Pc.nrows()) if phi[0,i] != 0)}')
    print(f'total {time.time()-t0:.0f}s')


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]))
