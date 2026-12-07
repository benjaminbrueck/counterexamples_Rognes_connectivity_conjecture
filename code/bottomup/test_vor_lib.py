"""test_vor_lib.py -- tests of the exact short-vector enumeration of vor_lib.py.
Notation: D discriminant (paper: d = -2,-7,-11 for D = -8,-7,-11), rank N (paper n); see the notation table in README.md.

T1  _int_range(c, T, qi) (exact integer range of {x : qi (x-c)^2 <= T}) against brute force on random rationals
    (including T < 0, T = 0, integral and half-integral centres).
T2  Huge coordinates: _int_range for centres of 2^60..2^200 with intervals containing exactly one integer, checked by the
    defining inequality at lo-1, lo, hi, hi+1 in exact arithmetic (a float window cannot be correct here).
T3  Over Z[sqrt(-2)] (D=-8): B[x,y] = |x - M y|^2 + |y|^2, M = 2^55+3. The minimal vectors up to sign are exactly
    (1,0) and (M,1) (value 1): vor_lib.min_vectors, vor_lib.min_vectors with budget=1 (forced LLL path
    _short_vectors_lll), and perfect_library.min_vectors_red all return both.  Also M = 2^80+1, and D=-7, -11.
T4  short_vectors on random positive definite rational Gram matrices (n = 2..4) against brute force over an exact box,
    both the direct enumeration and the LLL path (budget=1): same set, same order, same values.
Usage: python3 test_vor_lib.py
"""
import random, math, sys
from fractions import Fraction
from flint import fmpq
import vor_lib as V
import perfect_library as PL


def Q(x):
    x = Fraction(x)
    return fmpq(x.numerator, x.denominator)


def brute_range(c, T, qi):
    c, T, qi = Fraction(int(c.p), int(c.q)), Fraction(int(T.p), int(T.q)), Fraction(int(qi.p), int(qi.q))
    xs = [x for x in range(math.floor(c) - 300, math.ceil(c) + 301) if qi * (x - c) ** 2 <= T]
    return xs


def t1():
    rnd = random.Random(1)
    for _ in range(20000):
        c = Q(Fraction(rnd.randint(-300, 300), rnd.randint(1, 12)))
        T = Q(Fraction(rnd.randint(-5, 4000), rnd.randint(1, 12)))
        qi = Q(Fraction(rnd.randint(1, 50), rnd.randint(1, 12)))
        lo, hi = V._int_range(c, T, qi)
        xs = brute_range(c, T, qi)
        if xs:
            assert (lo, hi) == (xs[0], xs[-1]) and len(xs) == hi - lo + 1, (c, T, qi, lo, hi, xs)
        else:
            assert lo > hi, (c, T, qi, lo, hi)
    print('T1 ok')


def ok(x, c, T, qi):
    return qi * (x - c) ** 2 <= T


def t2():
    rnd = random.Random(2)
    for _ in range(2000):
        e = rnd.randint(60, 200)
        c = Q(Fraction(rnd.randint(-2 ** e, 2 ** e), rnd.randint(1, 2 ** rnd.randint(0, 10))))
        qi = Q(Fraction(rnd.randint(1, 2 ** 70), rnd.randint(1, 2 ** 70)))
        T = Q(Fraction(rnd.randint(0, 2 ** rnd.choice([0, 20, 90])), rnd.randint(1, 2 ** 20)))
        lo, hi = V._int_range(c, T, qi)
        assert not ok(lo - 1, c, T, qi) and not ok(hi + 1, c, T, qi)
        if lo <= hi:
            assert ok(lo, c, T, qi) and ok(hi, c, T, qi)
        else:   # empty: the neighbours of the centre fail too
            fl = int(c.p) // int(c.q)
            assert not ok(fl, c, T, qi) and not ok(fl + 1, c, T, qi)
    print('T2 ok')


def form_xy(F, M):
    """coordinates a of B[x,y] = |x - M y|^2 + |y|^2 (N = 2): A11 = 1, A22 = M^2 + 1, A12 = -M (real part), t12 = 0."""
    return [Q(1), Q(M * M + 1), Q(-M), Q(0)]


def t3():
    for D, e in [(-8, 55), (-8, 80), (-7, 55), (-11, 60), (-8, 3)]:
        F = V.Field(D)
        M = 2 ** e + 3 if e == 55 or e == 3 else 2 ** e + 1
        a = form_xy(F, M)
        want = {V.normalize(F, (1, 0, 0, 0)), V.normalize(F, (M, 0, 1, 0))}
        r1 = V.min_vectors(F, 2, a)
        assert not isinstance(r1, tuple) and set(r1) == want and all(v == 1 for v in r1.values()), (D, e, r1)
        G = V.gram_Z(F, V.form_matrix(F, 2, a))
        r2 = V.short_vectors(G, Q(1), budget=1)          # budget exceeded at once: LLL path
        assert not isinstance(r2, tuple)
        assert {V.normalize(F, x) for x, v in r2} == want
        assert r2 == V.short_vectors(G, Q(1))
        r3 = PL.min_vectors_red(F, 2, a)
        assert not isinstance(r3, tuple) and set(r3) == want and all(v == 1 for v in r3.values()), (D, e, r3)
    print('T3 ok')


def rand_pd(rnd, n):
    while True:
        L = [[Fraction(rnd.randint(-3, 3), rnd.randint(1, 3)) for _ in range(n)] for _ in range(n)]
        G = [[sum(L[k][i] * L[k][j] for k in range(n)) + (Fraction(1, rnd.randint(1, 4)) if i == j else 0)
              for j in range(n)] for i in range(n)]
        return G


def t4():
    rnd = random.Random(4)
    from flint import fmpq_mat
    for _ in range(300):
        n = rnd.randint(2, 4)
        Gf = rand_pd(rnd, n)
        Gq = [[Q(x) for x in r] for r in Gf]
        C = Q(Fraction(rnd.randint(1, 12), rnd.randint(1, 3)))
        Gi = fmpq_mat(n, n, [x for r in Gq for x in r]).inv()
        # |x_i| <= sqrt(C (G^-1)_ii) (Cauchy-Schwarz); exact integer box
        bnd = []
        for i in range(n):
            v = C * Gi[i, i]
            bnd.append(math.isqrt(int(v.p) // int(v.q)) + 1)
        import itertools
        want = {}
        for x in itertools.product(*[range(-b, b + 1) for b in bnd]):
            if any(x):
                val = sum((Gq[i][j] * x[i] * x[j] for i in range(n) for j in range(n)), Q(0))
                if val <= C:
                    want[x] = val
        for bud in (None, 1):
            res = V.short_vectors(Gq, C, budget=bud)
            assert not isinstance(res, tuple)
            assert {x: v for x, v in res} == want and len(res) == len(want), (Gf, C, bud)
            assert [x[::-1] for x, v in res] == sorted(x[::-1] for x, v in res)
    print('T4 ok')


if __name__ == '__main__':
    t1(); t2(); t3(); t4()
    print('ALL OK')
