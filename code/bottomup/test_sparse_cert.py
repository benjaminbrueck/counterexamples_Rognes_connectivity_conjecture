"""test_sparse_cert.py -- tests of sparse_cert.py (exact sparse selection of cycle and cocycle).
Notation: D discriminant (paper: d = -2,-7,-11 for D = -8,-7,-11), rank N (paper n), cell dimension n (paper k); see paper's notation table.

T1  Elimination: rank, left and right kernel vectors of random sparse integer matrices (entries in -3..3, so
    non-unit pivots and a rational core occur) against flint (fmpq_mat rank / nullspace dimension); every kernel
    vector is checked exactly (y M = 0, M x = 0) and the kernel vectors from all zero rows / free columns are
    checked to be independent of the right count (rank + nullity = size).
T2  Extra row: for random M and phi, the reduced extra row phi_B equals phi - psi M for some psi (checked by
    solving with flint) and vanishes on the pivot columns.
T3  Selection on hand-checkable complexes: the torus T^2 = S^1 x S^1 (minimal Delta-complex: 1 vertex, 3 edges,
    2 triangles; H_1 = Q^2), RP^2 with chi-free Q coefficients (H_1 = 0: selection must fail), and a random
    "suspension-like" complex built as C = A (+) cone so that H_n = Q (random basis change mixing in boundaries).
    For each: d o d = 0, d_n z = 0, phi o d_{n+1} = 0, phi(z) != 0, and support reduction keeps phi(z).
T4  Star weights from a file: a torus written as a small vor_complex JSON (gzip) with stabiliser orders and one
    non-contributing 2-cell; Complex.wstar equals the hand-computed sum of |Stab sigma| / |Stab rho| (all orbits),
    default weights are unchanged by apply_weights; the command line (--restrict with a gzipped plane file,
    --star-cap, --kernel-order cost, --kernel-moves) runs end to end, verifies, and reports the forbidden cell that
    no representative of the class can avoid.
T5  Star cap on random complexes with H_n = Q (full and restricted mode, cost order, kernel moves): selections are
    valid, and the result avoids the forbidden cells iff some cocycle of the class does (decided independently
    with flint: phi|_F in the row space of d_n[:, F]).
Usage: python3 test_sparse_cert.py
"""
import random, sys
from fractions import Fraction
from flint import fmpq_mat, fmpq
import sparse_cert as S


def Q(x):
    x = Fraction(x)
    return fmpq(x.numerator, x.denominator)


def dense(cols, nrows):
    M = fmpq_mat(nrows, len(cols))
    for b, col in enumerate(cols):
        for a, v in col:
            M[a, b] = v
    return M


def rand_cols(nr, nc, dens, rng, vals=(-3, -2, -1, 1, 1, 1, -1, -1, 2, 3)):
    cols = []
    for _ in range(nc):
        col = {}
        for a in range(nr):
            if rng.random() < dens:
                col[a] = rng.choice(vals)
        cols.append(sorted(col.items()))
    return cols


def t1(rng):
    for it in range(60):
        nr, nc = rng.randint(1, 25), rng.randint(1, 25)
        cols = rand_cols(nr, nc, rng.choice([0.1, 0.2, 0.4]), rng)
        # make some dependencies
        if nc > 3 and rng.random() < 0.5:
            c = {}
            for a, v in cols[0] + cols[1]:
                c[a] = c.get(a, 0) + v
            cols[2] = sorted((a, v) for a, v in c.items() if v)
        M = dense(cols, nr)
        rk = M.rank()
        for lim in (0, 10 ** 9):
            EL = S.Elimination(cols, nr, record='left', core_limit=lim)
            ER = S.Elimination(cols, nr, record='right', core_limit=lim)
            assert EL.rank == rk == ER.rank, (EL.rank, rk)
            if lim:
                assert EL.core_resolved and len(EL.zero_rows()) == nr - rk and len(ER.free_cols()) == nc - rk
            Y = []
            for r in EL.zero_rows():
                y = EL.left_vector({r: 1})
                yM = {}
                for b, col in enumerate(cols):
                    s = sum(y.get(a, 0) * v for a, v in col)
                    assert s == 0
                Y.append(y)
            X = []
            for f in ER.free_cols():
                x = ER.right_vector({f: 1})
                assert not S.apply_cols(cols, x)
                X.append(x)
            if lim:
                if Y:
                    YM = fmpq_mat(len(Y), nr, [Q(Y[i].get(a, 0)) for i in range(len(Y)) for a in range(nr)])
                    assert YM.rank() == nr - rk
                if X:
                    XM = fmpq_mat(len(X), nc, [Q(X[i].get(a, 0)) for i in range(len(X)) for a in range(nc)])
                    assert XM.rank() == nc - rk
    print('T1 elimination ranks and kernels: ok')


def t2(rng):
    for it in range(40):
        nr, nc = rng.randint(1, 15), rng.randint(1, 20)
        cols = rand_cols(nr, nc, 0.3, rng)
        phi = {b: rng.randint(-3, 3) for b in range(nc) if rng.random() < 0.6}
        E = S.Elimination(cols, nr, record='right', extra=phi, core_limit=10 ** 9)
        pb = E.extra
        assert not any(pb.get(c) for c in E.pivcol)
        # phi - pb in the row space of M
        M = dense(cols, nr)
        diff = [Fraction(phi.get(b, 0)) - Fraction(pb.get(b, 0)) for b in range(nc)]
        A = fmpq_mat(nr + 1, nc, [M[i, j] for i in range(nr) for j in range(nc)] + [Q(x) for x in diff])
        assert A.rank() == M.rank()
        # phi(z_f) = phi_B[f]
        for f in E.free_cols():
            z = E.right_vector({f: 1})
            assert S.pair(phi, z) == pb.get(f, 0)
    print('T2 extra row reduction: ok')


def torus():
    # Delta-complex: vertex v; edges a, b, c (c = diagonal); triangles U = [a, b, c] with d U = b - c + a,
    # L with d L = a - c + b (standard: U = (a, b; c), L = (b, a; c)).  d_1 = 0.  Degree n = 1.
    d1 = [[], [], []]                       # edges -> vertex: v - v = 0
    d2 = [[(0, 1), (1, 1), (2, -1)], [(0, 1), (1, 1), (2, -1)]]
    return S.Complex.from_matrices(1, (1, 3, 2), d1, d2)


def rp2():
    # RP^2: vertices p, q; edges a (p->q), b (q->p)... use the standard 2-vertex Delta-complex:
    # edges a, b, c with d a = q - p, d b = q - p, d c = 0? Simpler CW: 1 vertex, 1 edge e (d e = 0), 1 face, d f = 2e
    return S.Complex.from_matrices(1, (1, 1, 1), [[]], [[(0, 2)]])


def random_class(rng, n0=20, n1=30, n2=60):
    """C_{n-1} (n0), C_n (n1), C_{n+1} (n2) with H_n = Q: d_{n+1} = random of rank r2, d_n chosen with
    d_n d_{n+1} = 0 and rank n1 - r2 - 1, all through random unimodular-ish base changes."""
    while True:
        r2 = rng.randint(n1 // 3, n1 // 2)
        r1 = n1 - r2 - 1
        if r1 <= n0:
            break
    # standard form: basis e_0..e_{n1-1}; im d_{n+1} = span(e_0..e_{r2-1}); ker d_n = span(e_0..e_{r2}).
    # d_n e_{r2+1+i} = f_i (i < r1), d_n e_k = 0 for k <= r2.  Then change basis of C_n by a random sparse
    # unimodular P (product of elementary operations): new d_{n+1} = P^{-1} D2, new d_n = D1 P.
    D2 = []
    for j in range(n2):
        col = {}
        for i in range(r2):
            if rng.random() < 0.2:
                col[i] = rng.choice([-1, 1, 2])
        if j < r2:
            col[j] = 1                      # ensure rank r2
        D2.append(col)
    D1 = [{} for _ in range(n1)]
    for i in range(r1):
        D1[r2 + 1 + i] = {i: 1}
        for k in range(n0):
            if rng.random() < 0.2 and k != i:
                D1[r2 + 1 + i][k] = rng.choice([-1, 1])
    # elementary operations on C_n: e_a <- e_a + t e_b  (columns of D1: D1[a] += t D1[b]; rows of D2: row_b -= t row_a)
    for _ in range(4 * n1):
        a, b = rng.sample(range(n1), 2)
        t = rng.choice([-1, 1])
        for k, v in D1[b].items():
            D1[a][k] = D1[a].get(k, 0) + t * v
        D1[a] = {k: v for k, v in D1[a].items() if v}
        for col in D2:
            if a in col:
                col[b] = col.get(b, 0) - t * col[a]
                if not col[b]:
                    del col[b]
    cols1 = [sorted(c.items()) for c in D1]
    cols2 = [sorted(c.items()) for c in D2]
    return S.Complex.from_matrices(1, (n0, n1, n2), cols1, cols2,
                                   w=[rng.choice([1.0, 2.0, 5.0]) for _ in range(n1)])


def run_select(cx, **kw):
    keep = cx.cols[cx.n + 1]          # select() releases d_{n+1} after step 1 (memory); keep it for the checks
    out = S.select(cx, **kw)
    cx.cols[cx.n + 1] = keep
    return out


def check_sel(cx, sel):
    n = cx.n
    z = {int(k.split('_')[1]): int(v) for k, v in sel['z'].items()}
    phi = {int(k.split('_')[1]): int(v) for k, v in sel['phi'].items()}
    assert not S.apply_cols(cx.cols[n], z)
    for col in cx.cols[n + 1]:
        assert sum(phi.get(a, 0) * v for a, v in col) == 0
    assert S.pair(phi, z) != 0 and str(S.pair(phi, z)) == sel['phi(z)']


def t3(rng):
    quiet = lambda m: None
    cx = torus()
    sel, st = run_select(cx, time_reduce=5, logf=quiet)
    check_sel(cx, sel)
    try:
        S.select(rp2(), time_reduce=5, logf=quiet)
        raise RuntimeError('RP^2 must have no class')
    except AssertionError:
        pass
    for it in range(30):
        cx = random_class(rng)
        # d o d = 0
        for col in cx.cols[2]:
            acc = {}
            for a, v in col:
                for k, u in cx.cols[1][a]:
                    acc[k] = acc.get(k, 0) + v * u
            assert not any(acc.values())
        sel, st = run_select(cx, time_reduce=5, logf=quiet)
        check_sel(cx, sel)
        assert st['step3']['cost_phi'] <= st['step2']['cost_phi_raw'] + 1e-9
        # restricted mode with H = all n-cells (must find a class)
        sel2, st2 = run_select(cx, time_reduce=5, restrict=set(range(cx.dim[1])), logf=quiet)
        check_sel(cx, sel2)
    print('T3 selection (torus, RP^2, 30 random complexes with H_n = Q; full and restricted mode): ok')


def torus_json(path):
    """torus as vor_complex JSON: vertex v; edges a, b, c (stab 2, 2, 1); triangles U (stab 1), L (stab 2) with
    d = a + b - c, and a non-contributing triangle X (stab 4) with face a (coefficient 0)."""
    import gzip, json
    cells = {'0': [{'index': 0, 'contributes': {'det': True}, 'stab_order': 1, 'faces': {}}],
             '1': [{'index': i, 'contributes': {'det': True}, 'stab_order': st, 'faces': {'0': {'det': 0}}}
                   for i, st in enumerate((2, 2, 1))],
             '2': [{'index': i, 'contributes': {'det': True}, 'stab_order': st,
                    'faces': {'0': {'det': 1}, '1': {'det': 1}, '2': {'det': -1}}} for i, st in enumerate((1, 2))]
             + [{'index': 2, 'contributes': {'det': False}, 'stab_order': 4, 'faces': {'0': {'det': 0}}}]}
    with gzip.open(path, 'wt') as fh:
        json.dump({'N': 2, 'cells': cells}, fh, separators=(',', ':'))


def t4(tmp):
    import os, json, gzip, subprocess
    quiet = lambda m: None
    path = os.path.join(tmp, 'torus.json.gz')
    torus_json(path)
    cx = S.Complex(path, 'det', 1)
    assert cx.wstar == [2 / 1 + 2 / 2 + 2 / 4, 2 / 1 + 2 / 2, 1 / 1 + 1 / 2], cx.wstar
    w0 = list(cx.w)
    S.apply_weights(cx)
    assert cx.w == w0 and not cx.forbidden
    S.apply_weights(cx, H={0, 2}, bias=10.0, cap=3.2, power=2.0)
    assert cx.forbidden == {0} and cx.w[0] == float('inf') and cx.w[1] == 3.0 ** 2 * 10 and cx.w[2] == 1.5 ** 2
    S.apply_weights(cx)
    sel, st = S.select(cx, time_reduce=5, logf=quiet)
    sel['source'] = {}
    out = S.verify_file(path, sel, logf=quiet)
    assert out['rho_all'] >= 2
    # command line: plane file (gzip) with c = 3 on a, c -> H = {a, c}; the only cocycle on H is a + c (no
    # coboundaries: d_1 = 0), so a (wstar 3.5 > cap) cannot be avoided: fallback to H, forbidden_in_supp = 1.
    pf = os.path.join(tmp, 'planes.json.gz')
    with gzip.open(pf, 'wt') as fh:
        json.dump({'0': [3, 3], '1': [2, 2], '2': [3, 3]}, fh)
    so, sm = os.path.join(tmp, 'sel.json'), os.path.join(tmp, 'sum.json')
    here = os.path.dirname(os.path.abspath(S.__file__))
    r = subprocess.run([sys.executable, os.path.join(here, 'sparse_cert.py'), path, 'det', '1', '--out', so,
                        '--summary', sm, '--restrict', pf, '3', '--star-cap', '3.2', '--kernel-order', 'cost',
                        '--kernel-moves', '--lp-rounds', '1', '--time-reduce', '5'], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    summ = json.load(open(sm))
    res = summ['select']['result']
    assert summ['verify']['phi(z)'] == res['phi(z)']
    assert res['star'] == {'supp': 2, 'wstar_total': 5.0, 'wstar_max': 3.5, 'n_wstar_ge_100': 0,
                           'forbidden_in_supp': 1}, res['star']
    assert summ['select']['restricted']['H_minus_forbidden'] is False
    assert summ['select']['weights']['forbidden'] == 1
    print('T4 star weights from file, apply_weights, command line with cap / cost order / kernel moves: ok')


def avoidable(cx, phi, F):
    """exists psi with (phi - psi d_n)|_F = 0  iff  rank [d_n[:, F]; phi|_F] = rank d_n[:, F] (flint, exact)."""
    F = sorted(F)
    if not F:
        return True
    n0 = cx.dim[cx.n - 1]
    M = fmpq_mat(n0 + 1, len(F))
    for b, k in enumerate(F):
        for a, v in cx.cols[cx.n][k]:
            M[a, b] = v
    A = fmpq_mat(n0, len(F), [M[i, j] for i in range(n0) for j in range(len(F))]) if n0 else None
    for b, k in enumerate(F):
        M[n0, b] = Q(phi.get(k, 0))
    return M.rank() == (A.rank() if A is not None else 0)


def t5(rng):
    quiet = lambda m: None
    count = {True: 0, False: 0}
    for it in range(40):
        cx = random_class(rng)
        cx.wstar = [rng.choice([1.0, 2.0, 5.0, 50.0, 300.0]) for _ in range(cx.dim[1])]
        restricted = it % 2 == 1
        H = set(range(cx.dim[1])) if restricted else None
        S.apply_weights(cx, H=H, bias=3.0, cap=100.0, power=rng.choice([1.0, 2.0]))
        F = cx.forbidden
        kw = dict(restrict=H, kernel_order=rng.choice(['support', 'cost']), kernel_moves=rng.random() < 0.5) \
            if restricted else {}
        sel, st = run_select(cx, time_reduce=5, lp_rounds=rng.choice([0, 1]), logf=quiet, **kw)
        check_sel(cx, sel)
        phi = {int(k.split('_')[1]): int(v) for k, v in sel['phi'].items()}
        av = avoidable(cx, phi, F)
        count[av] += 1
        nf = st['result']['star']['forbidden_in_supp']
        assert nf == sum(1 for k in phi if k in F)
        assert (nf == 0) == av, (it, nf, av, len(F))
    assert count[True] and count[False], count
    print(f'T5 star cap on 40 random complexes (avoidable {count[True]}, not avoidable {count[False]}): ok')


if __name__ == '__main__':
    rng = random.Random(20261118)
    t1(rng)
    t2(rng)
    t3(rng)
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        t4(tmp)
    t5(rng)
    print('all tests passed')
