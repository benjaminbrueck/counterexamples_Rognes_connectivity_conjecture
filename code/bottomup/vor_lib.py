"""vor_lib.py -- Voronoi complex of Hermitian forms over imaginary quadratic O, with twisted coefficients.
Notation: D discriminant (paper: d = -2,-7,-11 for D = -8,-7,-11), rank N (paper n), cell dimension n (paper k); see paper's notation table.

Purpose: enumerate (all or the low-dimensional) cells of the Voronoi complex Vor_{N,D} of GL_N(O_D)
(DGGHSY arXiv:1307.1165v2 Sec. 2-3) by a bottom-up, exact enumeration of the well-rounded retract W,
compute stabilisers, orientation characters and boundary maps, and the rational homology of the
complex twisted by a character chi: GL_N(O) -> {+-1}.  Library; driver: run_gates.py.
Dependencies: python3, numpy, scipy (HiGHS LP, used only as a float filter), python-flint
(exact fmpq/fmpz matrices).  If missing: `pip install numpy scipy python-flint`.

CONVENTIONS (fixed here, used everywhere)
 * D = discriminant (-3,-4,-7,-8,-11). K = Q(sqrt m), m = D (D=1 mod 4) or D/4.  O = Z[w],
   w = (1+sqrt m)/2 (D=1 mod 4) or sqrt m.  w^2 = t w - n.  O-element = int pair (x,y) = x + y w;
   K-element = fmpq pair (a,b) = a + b sqrt m.  Vectors of O^N = int tuples (x1,y1,...,xN,yN).
 * Hermitian A, A[x] = x^* A x.  Real coordinates of a Hermitian matrix X (dim N^2):
   (X_ii)_i, then for i<j: s_ij, t_ij with X_ij = s_ij + t_ij sqrt m.  q(v) = v v^*, q(v)_ij = v_i conj(v_j).
   A[w] = <A, q(w)> = a . ell(w), ell(w) = (N(w_i); 2 s_ij; -2 m t_ij) of q(w)  (integral for w in O^N).
 * Gamma = GL_N(O) acts by g.X = g X g^*, so g.q(v) = q(gv).  A cell = finite set M of lines (vectors
   mod units, canonical representative = lexicographically largest unit multiple) with sigma(M) =
   {A : Min(A) = M, min A = 1} non-empty and M spanning K^N.  Cone C_M = cone{q(v): v in M};
   cell dimension n = rank_R span q(M) - 1 (DGGHSY: n in N-1..N^2-1); the cell sigma(M) = {A : Min(A) = M, min A = 1}
   of forms with Min = M has dim N^2 - rank = N^2 - 1 - n.
 * Orientation of a cell = an ordered basis of span q(M) (basis 'bas' = first independent q(v), v in M).
   or_sigma(g) = sign det of g on span q(M), g in Stab(M).  Boundary: for a facet tau of C_sigma with
   spanning vector set (non-spanning facets lie in the boundary dX^* and are dropped), tau = gamma.tau_j
   (tau_j representative), coefficient of tau_j in d(sigma) += sign det_{bas_sigma}(q(p), gamma.bas_{tau_j})
   * chi(gamma), p in M_sigma \\ M_tau (inward vector first).  Twisted complex: orbit [sigma] contributes iff
   or_sigma(g) chi(g) = 1 for all g in Stab(sigma) (else its class is 2-torsion, 0 over Q).
 * H_n(V^chi) = H_n^Gamma(X^*, dX^*; Q_chi) = H_{n-N+1}(GL_N(O); St (x) Q_chi) (= H^{N^2-1-n}(GL_N(O); Q_chi) by Borel-Serre duality): DGGHSY Thm 3.7 for chi=1;
   for chi != 1 the analogous isomorphism (same argument (Brown's spectral sequence with coefficients Q_chi, Borel-Serre duality,
   Steinberg, coefficients Q_chi) is used; it is not proved in this code.

COMPLETENESS OF THE CELL ENUMERATION (argument underlying the enumeration; standalone text in COMPLETENESS.md)
 (C1) Let M be a cell, A in sigma(M).  Choose a K-basis B = (b_1..b_N) of M of MAXIMAL |det| (max-vol).
   Write g = (b_1..b_N), L = g^{-1} O^N (a superlattice of O^N; B-coordinates), A' = g^* A g (diag 1).
   (a) Hadamard: det A' <= 1; Hermite for the real lattice O^N (rank 2N, Gram det = det(A)^2 (|D|/4)^N):
       det A >= gamma_{2N}^{-N} (4/|D|)^{N/2}.  Hence [L:O^N] = N(det g) = det A'/det A <= Delta_N :=
       gamma_{2N}^N (|D|/4)^{N/2}  (gamma_4^2=2, gamma_6^3=8/sqrt3, gamma_8^4=16: Delta_2=|D|/2,
       Delta_3=(8/sqrt3)(|D|/4)^{3/2}, Delta_4=|D|^2).  The same bound with N->k holds for L cap K^I, |I|=k
       (restrict A' to the coordinates I), in particular for the flags of the Hermite normal form.
   (b) Max-vol: for v in M, Cramer gives v's B-coordinates c_i = det(B with b_i->v)/det B, so |c_i| <= 1.
   (c) O has class number 1, so Gamma-classes of B correspond to superlattices L (up to monomial unit
       matrices = reordering/rescaling the b_i).  We enumerate all L by upper triangular HNF with
       [L:O^N] <= Delta_N, flag indices <= Delta_k, up to monomial matrices (exact: orbits of L/O^N).
 (C2) For fixed B: S_B = {w in O^N \\ lines(B): |c_i(w)| <= 1 all i} (finite, by Fincke-Pohst).  Every
   cell M with max-vol basis B satisfies B <= M <= B u S_B.
 (C3) P_B = {A : A[b_i]=1, A[w]>=1 for all w in O^N\\0} is a polytope (bounded: A' is psd with diag 1);
   W-cells sigma(M) with M >= B are exactly the relative interiors of the faces of P_B (tight set of a
   face = Min of its relative interior points).  We traverse the face lattice of P_B from the top by
   facet chains (faces of a polytope form a graded lattice), only through faces with tight set in S_B
   (every face containing such a face also has tight set in S_B).  A facet of a face F (tight set T) is
   F cap {A[w_j]=1}, j in S_B \\ T.  It is computed in a relaxation Q = {A[b_i]=1, A[w]>=1 (w in S),
   part(u A'_ij) <= 1 (u unit, part = Re or sqrt(m)-coefficient)} with S >= S_B (box constraints are valid
   on P_B and never tight at a pd A): Q >= P_B, so a rejection in Q (exact Motzkin certificate y>=0,
   sum y a_k = 0, sum y beta_k <= 0: face empty / of lower dimension / box or non-S_B constraint tight)
   is a rejection in P_B.  An acceptance in Q (exact rational point A* strictly satisfying all other
   constraints) is CERTIFIED: exact Min(A*) (Fincke-Pohst over Z^{2N}) = B u T'.  Then A* in sigma(B u T'),
   a true cell of the expected dimension.  If not, every w with A*[w] <= 1 outside B u T' lies outside S;
   these are added to S and the same step is redone.  If there are more than CERT_CAP of them (almost
   degenerate A*), the enumeration stops there and only the CERT_CUT of smallest A*-value among those found
   are added: any set of lattice vectors gives a relaxation Q >= P_B, so the argument is unchanged; a face is
   accepted only after a complete enumeration with Min(A*) = B u T'.  Hence every accepted face is a true
   cell and every true cell with max-vol basis B is reached (if the loop terminates; it did in all runs).
 (C4) Window and symmetry.  (a) With a lower bound dim_min on the W-dimension, the chains to a face of
   dim >= dim_min pass only through faces of larger dimension, so stopping the descent at dim_min loses
   nothing; the certification is per step, so the cutting-plane argument is unaffected.  (b) Stab(B) =
   {gamma in GL_N(O): gamma permutes the lines of B} = {h^{-1} mu h : mu monomial unit matrix, mu L = L}
   acts on P_B (A -> gamma^{-*} A gamma^{-1}) by face-lattice automorphisms preserving S_B (|c_i| up to
   order).  We keep one representative per Stab(B)-orbit of faces (exact canonical key: lexicographic
   minimum of the sorted integer codes of the images of the tight set) and, for a representative F, one
   candidate j per Stab(F)-orbit.  By induction on codimension every face is Stab(B)-equivalent to a
   facet F cap H_j of a representative F with j an orbit representative.  Q need not be invariant: each
   step is decided in P_B as in (C3).  Complex conjugation is NOT used (it is not in GL_N(O)).
 (C5) Pruning of basis configurations.  If (L, B) carries a pd A' with diag 1 and min_L A' >= 1, then for
   every I its restriction carries such a form for (L cap K^I, (e_i)_{i in I}).  So if the relaxation Q of
   a prefix L_k = L cap K^k (2 <= k < N) is empty or lies in the box boundary (exact certificate), no
   extension of the prefix has cells and the HNF branch is cut.  The same test (P_B proven empty) skips
   full configurations.  Sub-configuration filter (vor_pipeline): every feasible rank-(N-1) lattice with
   flag bounds has its HNF among the non-pruned prefixes, so if some L cap K^I, |I| = N-1, is not
   monomially equivalent to a non-pruned prefix (exact canonical keys), L is infeasible and is skipped.
 (C6) Last-column reduction.  For a fixed prefix L' = L cap K^{N-1} = h' O^{N-1} and ideal a^{-1}O (last
   coordinate), the lattices L are in bijection with y in (O/a)^{N-1} (last HNF column (h'y + e_N)/a).  A
   monomial diag(mu, u) with mu L' = L' maps such an L to another one, with y -> M y mod a,
   M = h'^{-1} u^{-1} mu h' (u^{-1} mu again preserves L').  So one y per orbit of the group {M} reaches every
   monomial class of basis configurations, hence every Gamma-class (C1(c)).  Tested: same class counts as
   the unreduced enumeration (rank 2: D=-7,-8,-11; rank 3: D=-7,-3,-4; rank 4: D=-4 (250), D=-3 (30)).
 (C7) Low-dim skip (vor_pipeline): P_B <= Q for every relaxation Q, so if the top face of Q has dimension
   < dim_min, P_B has no face of dimension >= dim_min.  Float LP robustness: nullspace bases are LLL-reduced;
   if the rounded LP point fails the exact check, the float-active constraints are solved exactly and the
   LP point is projected exactly onto them; if no exact point or exact Motzkin certificate results, the
   next HiGHS setting is tried (LP_ATTEMPTS); after the last one an equilibrated float LP (lp_scaled) and
   finally an exact rational simplex (exact_simplex, fmpq, Bland's rule) decide; only if that hits its
   iteration cap is the class recorded as undecided (never silently decided).  A Motzkin certificate on a
   float support of more than cert_support_max(m) rows is sought by exact_simplex restricted to the support
   (cert_on_support), else by exact affine algebra on the support; either way it is verified exactly.
 Independent checks used by the drivers: facets of every cone that span K^N must be listed cells
 (rank r-1), d o d = 0 exactly, mass formula (DGGHSY Thm 4.6) for complete complexes, published tables.

Hermite constants gamma_4^4=4, gamma_6^6=64/3, gamma_8=2 (Korkine-Zolotarev, Blichfeldt) recalled [please verify].
"""
import itertools, math, os, time, pickle, hashlib
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from flint import fmpq, fmpz_mat, fmpq_mat

Q0, Q1 = fmpq(0), fmpq(1)

# Float LP filter (BasisPolytope.lp_decide): HiGHS attempts via scipy.optimize.linprog, tried in this order.
# An attempt counts only if its float result yields an EXACT decision (exact rational interior point or exact
# Motzkin certificate, both verified in fmpq); otherwise (status != 0: iteration/time limit, numerical trouble,
# reported infeasible/unbounded; or no exact decision) the next attempt runs; after the last one the face is
# Undecided (exception, never a silent rejection).  Settings change speed, the stored rational point and which
# lattice vectors are added to S, never a decision.  First attempt: dual simplex without presolve (about 1.7x
# faster per LP on rank-4 relint LPs, same optimal values); then the previous chain highs/highs-ipm/highs-ds
# with HiGHS defaults, so every LP decided before is still decided.  Tolerances: HiGHS defaults (1e-7).
# Only if all of them fail: BasisPolytope.lp_scaled (column/row equilibration, t-coefficient 1; the formulation
# here divides the t-coefficient by the row maximum, which HiGHS drops below 1e-9 for rows with entries > 1e9),
# then BasisPolytope.exact_simplex (exact rational LP; always decides unless its iteration cap is hit).
# Every HiGHS call carries the iteration limit LP_MAXITER (simplex and IPM iterations; deterministic, unlike a time
# limit): without it an interior-point attempt was seen to iterate without end on a rank-4 D=-11 LP; a call that
# reaches it returns status 1 and passes to the next attempt.  Measured maxima on decided LPs: < 100 (D=-7), < 200
# (D=-11), so the limit is never reached where the former calls returned.
LP_MAXITER = 10000
LP_ATTEMPTS = (('highs-ds', {'presolve': False, 'maxiter': LP_MAXITER}),
               ('highs', {'maxiter': LP_MAXITER}), ('highs-ipm', {'maxiter': LP_MAXITER}),
               ('highs-ds', {'maxiter': LP_MAXITER}))

# Exact Motzkin certificates from a float support (BasisPolytope.exact_cert): supports of at most
# cert_support_max(m) rows (m = number of LP variables) are solved by exact affine algebra on the support (nullspace
# of an (m+1) x |support| matrix, LLL, float projection); larger ones by the exact rational LP restricted to the
# support (BasisPolytope.cert_on_support), whose basis matrices are (m+1) x (m+1).  A certificate needs at most m+1
# rows (Caratheodory).  Both routes return only certificates verified exactly; the threshold changes cost, never
# a decision.
CERT_SUPPORT_FACTOR = 4

# Cutting vectors (BasisPolytope.certify): at most CERT_CAP new lines per enumeration, else only the CERT_CUT deepest
# found are added.  SV_NODE_BUDGET: recursive calls of the plain Fincke-Pohst enumeration in certify before it is
# redone in an LLL-reduced basis (same result).  CERT_CAP exceeds the total number of added lines of every class of
# the complete rank-4 runs for D=-7 and D=-8, so these never capped a certification there.
CERT_CAP = 2000
CERT_CUT = 100
SV_NODE_BUDGET = 100000
CKPT_FORMAT = 1          # BasisPolytope.cells checkpoint format
import scipy
with open(__file__, 'rb') as _fh:
    CODE_VERSION = hashlib.sha256(_fh.read()).hexdigest()    # sha256 of this source file (in the checkpoint fingerprint)


def cert_support_max(m):
    return CERT_SUPPORT_FACTOR * (m + 1)


# ------------------------------------------------------------------ field
class Field:
    def __init__(self, D):
        self.D = D
        if D % 4 == 1:
            self.m, self.t, self.n, self.om = D, 1, (1 - D) // 4, (fmpq(1, 2), fmpq(1, 2))
        else:
            self.m, self.t, self.n, self.om = D // 4, 0, -(D // 4), (Q0, Q1)
        self.units = [(x, y) for x in range(-2, 3) for y in range(-2, 3) if self.onorm((x, y)) == 1]
        self.nu = len(self.units)

    # O-elements (ints)
    def omul(self, p, q):
        return (p[0] * q[0] - self.n * p[1] * q[1], p[0] * q[1] + p[1] * q[0] + self.t * p[1] * q[1])

    def oconj(self, p):
        return (p[0] + self.t * p[1], -p[1])

    def onorm(self, p):
        return p[0] * p[0] + self.t * p[0] * p[1] + self.n * p[1] * p[1]

    def toK(self, p):
        return (p[0] + p[1] * self.om[0], p[1] * self.om[1])

    def fromK(self, k):
        """K -> O as int pair, or None if not integral."""
        y = k[1] / self.om[1]
        x = k[0] - y * self.om[0]
        if x.q != 1 or y.q != 1:
            return None
        return (int(x), int(y))

    def Kcoords(self, k):  # rational coordinates in the Z-basis (1, w)
        y = k[1] / self.om[1]
        return (k[0] - y * self.om[0], y)

    # K-elements (fmpq pairs)
    def kmul(self, a, b):
        return (a[0] * b[0] + self.m * a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    @staticmethod
    def kadd(a, b):
        return (a[0] + b[0], a[1] + b[1])

    @staticmethod
    def ksub(a, b):
        return (a[0] - b[0], a[1] - b[1])

    @staticmethod
    def kconj(a):
        return (a[0], -a[1])

    def knorm(self, a):
        return a[0] * a[0] - self.m * a[1] * a[1]

    def kinv(self, a):
        n = self.knorm(a)
        return (a[0] / n, -a[1] / n)

    def unit_pow_sign(self, u, k):
        """u^k for a unit u (O pair) as +-1; raises if not real."""
        r = (1, 0)
        for _ in range(k):
            r = self.omul(r, u)
        assert r in ((1, 0), (-1, 0)), (u, k, r)
        return r[0]

    def elements_up_to_norm(self, X):
        out, den = [], self.n - self.t * self.t / 4.0
        Y = int(math.isqrt(int(X / den)) + 2)
        for y in range(-Y, Y + 1):
            for x in range(-2 * Y - 2 * int(math.isqrt(X)) - 2, 2 * Y + 2 * int(math.isqrt(X)) + 3):
                if 0 < self.onorm((x, y)) <= X:
                    out.append((x, y))
        return out

    def res_data(self, a):
        """(p, q, r): aO = Z(p,q) + Z(0,r) in (1,w)-coordinates; residues x in [0,p), y in [0,r)."""
        aw = self.omul(a, (0, 1))
        H = fmpz_mat(2, 2, [a[0], a[1], aw[0], aw[1]]).hnf()
        p, q, r = int(H[0, 0]), int(H[0, 1]), int(H[1, 1])
        assert p > 0 and r > 0 and H[1, 0] == 0 and p * r == self.onorm(a)
        return p, q, r

    def residues(self, a):
        """Representatives of O/aO (a = O pair, nonzero)."""
        aw = self.omul(a, (0, 1))
        H = fmpz_mat(2, 2, [a[0], a[1], aw[0], aw[1]]).hnf()
        p, r = abs(int(H[0, 0])), abs(int(H[1, 1]))
        assert p * r == self.onorm(a)
        return [(x, y) for x in range(p) for y in range(r)]


K0, K1 = (Q0, Q0), (Q1, Q0)


# ------------------------------------------------------------------ vectors / matrices over O and K
def vecK(F, v):  # int tuple (len 2N) -> list of K elements
    return [F.toK((v[2 * i], v[2 * i + 1])) for i in range(len(v) // 2)]


def vecO(F, vk):  # list of K -> int tuple or None
    out = []
    for k in vk:
        p = F.fromK(k)
        if p is None:
            return None
        out += p
    return tuple(out)


def normalize(F, v):
    """canonical representative of the line O^x v."""
    best = None
    for u in F.units:
        w = []
        for i in range(len(v) // 2):
            w += F.omul(u, (v[2 * i], v[2 * i + 1]))
        w = tuple(w)
        if best is None or w > best:
            best = w
    return best


def kmat_mul(F, A, B):
    n, k, m = len(A), len(B), len(B[0])
    out = [[K0] * m for _ in range(n)]
    for i in range(n):
        for j in range(m):
            s = K0
            for l in range(k):
                s = F.kadd(s, F.kmul(A[i][l], B[l][j]))
            out[i][j] = s
    return out


def kmat_inv(F, A):
    n = len(A)
    M = [list(A[i]) + [K1 if i == j else K0 for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != K0)
        M[c], M[p] = M[p], M[c]
        iv = F.kinv(M[c][c])
        M[c] = [F.kmul(iv, x) for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != K0:
                f = M[r][c]
                M[r] = [F.ksub(M[r][j], F.kmul(f, M[c][j])) for j in range(2 * n)]
    return [row[n:] for row in M]


def kmat_adj(F, A):  # conjugate transpose
    return [[F.kconj(A[j][i]) for j in range(len(A))] for i in range(len(A[0]))]


def omat_apply(F, g, v):  # g: N x N of O pairs, v: int tuple
    N = len(g)
    out = []
    for i in range(N):
        s = (0, 0)
        for j in range(N):
            p = F.omul(g[i][j], (v[2 * j], v[2 * j + 1]))
            s = (s[0] + p[0], s[1] + p[1])
        out += s
    return tuple(out)


def omat_det(F, g):
    N = len(g)
    tot = (0, 0)
    for perm in itertools.permutations(range(N)):
        sgn = 1
        for i in range(N):
            for j in range(i + 1, N):
                if perm[i] > perm[j]:
                    sgn = -sgn
        p = (sgn, 0)
        for i in range(N):
            p = F.omul(p, g[i][perm[i]])
        tot = (tot[0] + p[0], tot[1] + p[1])
    return tot


def omat_mul(F, a, b):
    N = len(a)
    out = [[(0, 0)] * N for _ in range(N)]
    for i in range(N):
        for j in range(N):
            s = (0, 0)
            for l in range(N):
                p = F.omul(a[i][l], b[l][j])
                s = (s[0] + p[0], s[1] + p[1])
            out[i][j] = s
    return tuple(tuple(r) for r in out)


# ------------------------------------------------------------------ Hermitian coordinates
def pairs(N):
    return [(i, j) for i in range(N) for j in range(i + 1, N)]


def qvec(F, vk):
    """real coordinates of q(v) = v v^*, v a K-vector."""
    N = len(vk)
    out = [F.knorm(x) for x in vk]
    ss, tt = [], []
    for i, j in pairs(N):
        z = F.kmul(vk[i], F.kconj(vk[j]))
        ss.append(z[0]); tt.append(z[1])
    return out + ss + tt


def ellvec(F, vk):
    """functional A -> A[v] in coordinates (integral for v in O^N)."""
    N = len(vk)
    q = qvec(F, vk)
    P = len(pairs(N))
    return q[:N] + [2 * x for x in q[N:N + P]] + [-2 * F.m * x for x in q[N + P:]]


def form_matrix(F, N, a):
    A = [[K0] * N for _ in range(N)]
    P = pairs(N)
    for i in range(N):
        A[i][i] = (a[i], Q0)
    for k, (i, j) in enumerate(P):
        A[i][j] = (a[N + k], a[N + len(P) + k])
        A[j][i] = F.kconj(A[i][j])
    return A


def herm_value(F, A, xk, yk=None):
    """x^* A y (K element)."""
    yk = xk if yk is None else yk
    s = K0
    for i in range(len(xk)):
        if xk[i] == K0:
            continue
        ci = F.kconj(xk[i])
        for j in range(len(yk)):
            if yk[j] != K0 and A[i][j] != K0:
                s = F.kadd(s, F.kmul(ci, F.kmul(A[i][j], yk[j])))
    return s


def gram_Z(F, A):
    """real Gram matrix of x -> A[x] on Z^{2N} (basis e_i, w e_i)."""
    N = len(A)
    basis = [K1, F.om]
    G = [[Q0] * (2 * N) for _ in range(2 * N)]
    for i in range(N):
        for al in range(2):
            for j in range(N):
                for be in range(2):
                    z = F.kmul(F.kmul(F.kconj(basis[al]), A[i][j]), basis[be])
                    G[2 * i + al][2 * j + be] = z[0]
    return G


# ------------------------------------------------------------------ exact Fincke-Pohst
def _int_range(c, T, qi):
    """Exact integer range (lo, hi) of {x in Z : qi (x - c)^2 <= T} for rationals c, T and qi > 0 (empty: lo > hi).
    No floating point.  With c = a/b (b > 0, lowest terms) and u = b x - a in Z: the condition is
    u^2 <= b^2 T / qi = P/Q, i.e. (u integral) u^2 <= M = floor(P/Q), i.e. |u| <= s = isqrt(M) (exact integer
    square root); hence ceil((a - s)/b) <= x <= floor((a + s)/b).  T < 0: empty."""
    if T < 0:
        return 1, 0
    R = T / qi
    a, b = int(c.p), int(c.q)
    s = math.isqrt((int(R.p) * b * b) // int(R.q))
    return -((s - a) // b), (a + s) // b


def short_vectors(G, C, round_notpd=False, budget=None, cap=None, info=None):
    """All x in Z^n \\ 0 with x^T G x <= C (G rational symmetric), as list of (x, value), in the order of the
    enumeration below: lexicographic in (x_{n-1}, ..., x_0).
    If G is not positive definite returns ('notpd', x) with x integral, x^T G x <= 0.  Exact.
    round_notpd=False (default): x = den * x_r, x_r = the rational vector of the LDL^T step i that finds
    d_i = Q[i][i] <= 0 (x_r[i] = 1, x_r[j] = 0 for j > i, (G x_r)_j = 0 for j < i, x_r^T G x_r = d_i), den = lcm of
    its denominators.  Its entries can have hundreds of bits; as cutting vectors (BasisPolytope.certify) they
    compound and overflow float() (int >= 2^1024) in the float LP filter.  round_notpd=True: the first
    w = k x_r + e (e = rounding of the coordinates j < i to integers, k = 1, 2, ..., integer at i) with exact
    w^T G w <= 0; since (G x_r)_j = 0 for j < i, w^T G w = k^2 d_i + e^T G e, so for d_i < 0 some
    k <= ceil(sqrt(e-bound / |d_i|)) works (bound sum_{j,l<i} |G_jl| / 4 >= e^T G e); tried up to that k or
    NOTPD_KMAX, else (d_i = 0, or larger k) the default vector.  Every returned vector is checked exactly.
    budget (default None = unlimited): if the enumeration below makes more than `budget` recursive calls (an
    ill-conditioned basis: wide ranges at outer levels with empty subtrees), it is abandoned and redone in an
    LLL-reduced basis (_short_vectors_lll; info['sv_lll'] += 1): the same set of x, returned sorted into the same
    order with the same exact values, so the result is the same list.
    cap = (bad, K) (default None): bad(x, value) -> hashable key or None.  As soon as more than K distinct keys
    occur, the enumeration stops and ('capped', [(x, value), ...]) is returned: one vector per key, all with
    x^T G x = value <= C exactly.  If the enumeration ends with at most K keys, the result is the list above."""
    n = len(G)
    Q = [list(r) for r in G]
    for i in range(n):
        if Q[i][i] <= 0:
            x = [Q0] * n
            x[i] = Q1
            for j in range(i - 1, -1, -1):
                x[j] = -sum((Q[j][k] * x[k] for k in range(j + 1, i + 1)), Q0)
            if round_notpd and Q[i][i] < 0:
                w = _rounded_notpd(G, x, i, Q[i][i])
                if w is not None:
                    return ('notpd', w)
            den = 1
            for c in x:
                den = den * c.q // math.gcd(den, c.q)
            return ('notpd', tuple(int(c * den) for c in x))
        for j in range(i + 1, n):
            Q[j][i] = Q[i][j]
            Q[i][j] = Q[i][j] / Q[i][i]
        for k in range(i + 1, n):
            for l in range(k, n):
                Q[k][l] -= Q[k][i] * Q[i][l]
    out, x = [], [0] * n
    seen, nodes = {}, [0]

    def rec(i, T):
        if budget is not None:
            nodes[0] += 1
            if nodes[0] > budget:
                raise _SVBudget()
        c = -sum((Q[i][j] * x[j] for j in range(i + 1, n)), Q0)
        qi = Q[i][i]
        lo, hi = _int_range(c, T, qi)
        for xi in range(lo, hi + 1):
            x[i] = xi
            T2 = T - qi * (xi - c) ** 2
            if i == 0:
                if any(x):
                    out.append((tuple(x), C - T2))
                    if cap is not None:
                        _cap_leaf(cap, seen, out[-1])
            else:
                rec(i - 1, T2)
        x[i] = 0

    try:
        rec(n - 1, fmpq(C))
    except _SVCapped:
        return ('capped', list(seen.values()))
    except _SVBudget:
        if info is not None:
            info['sv_lll'] = info.get('sv_lll', 0) + 1
        return _short_vectors_lll(G, C, cap)
    return out


class _SVBudget(Exception):
    pass


class _SVCapped(Exception):
    pass


def _cap_leaf(cap, seen, xv):
    bad, K = cap
    k = bad(*xv)
    if k is not None and k not in seen:
        seen[k] = xv
        if len(seen) > K:
            raise _SVCapped()


def _ldl(Q, n):
    """in-place LDL^T as in short_vectors (Q[i][i] = d_i, Q[i][j] = l_ji for i < j); Q positive definite."""
    for i in range(n):
        assert Q[i][i] > 0
        for j in range(i + 1, n):
            Q[j][i] = Q[i][j]
            Q[i][j] = Q[i][j] / Q[i][i]
        for k in range(i + 1, n):
            for l in range(k, n):
                Q[k][l] -= Q[k][i] * Q[i][l]


def _short_vectors_lll(G, C, cap=None):
    """short_vectors for a positive definite G in an LLL-reduced basis.  T = unimodular transform of flint's Gram
    LLL of den*G (den = lcm of denominators), checked exactly: integral, |det T| = 1; G' = T G T^T (exact).  The
    y with y^T G' y <= C correspond bijectively to the x = T^T y with x^T G x = y^T G' y <= C, so enumerating y
    (same exact Fincke-Pohst) gives the same set; it is returned sorted by (x_{n-1}, ..., x_0), the order of
    short_vectors, with the exact values.  With cap: as in short_vectors (the vectors found before the stop
    depend on the reduced basis)."""
    n = len(G)
    den = 1
    for row in G:
        for v in row:
            den = den * v.q // math.gcd(den, v.q)
    Gz = fmpz_mat(n, n, [int(v * den) for row in G for v in row])
    T = Gz.lll(transform=True, rep='gram', gram='exact')[1]
    assert abs(T.det()) == 1, 'LLL transform not unimodular'
    Tq = fmpq_mat(T)
    Gp = Tq * fmpq_mat(n, n, [v for row in G for v in row]) * Tq.transpose()
    Q = [[Gp[i, j] for j in range(n)] for i in range(n)]
    _ldl(Q, n)
    Tl = [[int(T[i, j]) for j in range(n)] for i in range(n)]
    out, y, seen = [], [0] * n, {}

    def rec(i, Tr):
        c = -sum((Q[i][j] * y[j] for j in range(i + 1, n)), Q0)
        qi = Q[i][i]
        lo, hi = _int_range(c, Tr, qi)
        for yi in range(lo, hi + 1):
            y[i] = yi
            T2 = Tr - qi * (yi - c) ** 2
            if i == 0:
                if any(y):
                    xv = (tuple(sum(Tl[k][j] * y[k] for k in range(n)) for j in range(n)), C - T2)
                    out.append(xv)
                    if cap is not None:
                        _cap_leaf(cap, seen, xv)
            else:
                rec(i - 1, T2)
        y[i] = 0

    try:
        rec(n - 1, fmpq(C))
    except _SVCapped:
        return ('capped', list(seen.values()))
    out.sort(key=lambda xv: xv[0][::-1])
    return out


NOTPD_KMAX = 4096


def _rounded_notpd(G, x, i, di):
    """short_vectors(round_notpd=True): first k = 1..kmax with w = (round(k x_j))_j, exact w^T G w <= 0;
    w / gcd(w) as int tuple, or None.  x_j for j > i are 0, x_i = 1 (so w_i = k != 0)."""
    n = len(G)
    half = fmpq(1, 2)
    eb = sum((abs(G[j][l]) for j in range(i) for l in range(i)), Q0) / 4
    kmax = 1
    while kmax * kmax * (-di) < eb and kmax < NOTPD_KMAX:
        kmax += 1 if kmax < 64 else kmax
    for k in range(1, min(kmax, NOTPD_KMAX) + 1):
        w = [int((k * c + half).floor()) for c in x]
        if sum((G[a][b] * (w[a] * w[b]) for a in range(n) for b in range(n) if w[a] and w[b]), Q0) <= 0:
            g = math.gcd(*w)
            return tuple(t // g for t in w)
    return None


def min_vectors(F, N, a, C=Q1, round_notpd=False):
    """Lines w with A[w] <= C for the form with coordinates a; dict line -> value, or ('notpd', w)
    (round_notpd: see short_vectors)."""
    res = short_vectors(gram_Z(F, form_matrix(F, N, a)), C, round_notpd)
    if isinstance(res, tuple):
        return res
    d = {}
    for x, val in res:
        d[normalize(F, x)] = val
    return d


def lin_indep_subset(rows):
    """indices of a maximal independent subset (greedy, in order) of rational row vectors."""
    idx, cur = [], []
    for k, r in enumerate(rows):
        test = cur + [r]
        if fmpq_mat(len(test), len(r), [x for row in test for x in row]).rank() == len(test):
            cur, idx = test, idx + [k]
    return idx


def qrank(rows):
    if not rows:
        return 0
    return fmpq_mat(len(rows), len(rows[0]), [x for row in rows for x in row]).rank()


def sign(x):
    return (x > 0) - (x < 0)


# ------------------------------------------------------------------ cells
class Cell:
    """A cell: vecs = sorted tuple of canonical line representatives; point = rational A in sigma(M)."""

    def __init__(self, F, N, vecs, point=None):
        self.F, self.N = F, N
        self.vecs = tuple(sorted(vecs))
        self.point = point
        self.Kv = [vecK(F, v) for v in self.vecs]
        self.q = [qvec(F, vk) for vk in self.Kv]
        self.bas = lin_indep_subset(self.q)
        self.rank = len(self.bas)
        self.dim = self.rank - 1
        # coordinates w.r.t. bas: pivot columns + inverse
        Bm = fmpq_mat(self.rank, N * N, [x for k in self.bas for x in self.q[k]])
        R, _ = Bm.rref()
        piv, r = [], 0
        for c in range(N * N):
            if r < self.rank and R[r, c] != 0:
                piv.append(c); r += 1
        self.piv = piv
        self.Binv = fmpq_mat(self.rank, self.rank, [Bm[i, c] for i in range(self.rank) for c in piv]).inv()
        # invariant Hermitian form R = (sum q(v))^{-1}
        S = [[K0] * N for _ in range(N)]
        for vk in self.Kv:
            for i in range(N):
                for j in range(N):
                    S[i][j] = F.kadd(S[i][j], F.kmul(vk[i], F.kconj(vk[j])))
        self.R = kmat_inv(F, S)
        self.Rval = [herm_value(F, self.R, vk)[0] for vk in self.Kv]
        self.inv = (self.rank, len(self.vecs), tuple(sorted(self.Rval)))
        self.vset = set(self.vecs)
        self.stab = None

    def coords(self, qv):
        """coordinates of a vector in span q(M) w.r.t. bas (row vector)."""
        x = fmpq_mat(1, self.rank, [qv[c] for c in self.piv]) * self.Binv
        return [x[0, k] for k in range(self.rank)]

    def spans(self):
        return spans_K(self.F, self.N, self.vecs)


def spans_K(F, N, vecs):
    """K-rank N  <=> Q-rank of the 2N-dim rational vectors {v, sqrt(m) v} is 2N."""
    rr = []
    for v in vecs:
        vk = vecK(F, v)
        rr.append([c for z in vk for c in z])
        rr.append([c for z in vk for c in (F.m * z[1], z[0])])
    return qrank(rr) == 2 * N


def find_isos(c1, c2, first_only=False, limit=None):
    """All gamma in GL_N(O) (N x N tuple of O pairs) with gamma M1 = M2 (as sets of lines)."""
    F, N = c1.F, c1.N
    if c1.inv != c2.inv:
        return []
    cnt = {}
    for r in c2.Rval:
        cnt[r] = cnt.get(r, 0) + 1
    order = sorted(range(len(c1.vecs)), key=lambda k: cnt[c1.Rval[k]])
    # greedy basis of M1 (over K) preferring rare R-values
    bidx, rows = [], []
    for k in order:
        vk = c1.Kv[k]
        test = rows + [[c for z in vk for c in z], [c for z in vk for c in (F.m * z[1], z[0])]]
        if qrank(test) == len(test):
            rows, bidx = test, bidx + [k]
        if len(bidx) == N:
            break
    Bm = [[c1.Kv[k][i] for k in bidx] for i in range(N)]
    Binv = kmat_inv(F, Bm)
    G1 = [[herm_value(F, c1.R, c1.Kv[a], c1.Kv[b]) for b in bidx] for a in bidx]
    uK = [F.toK(u) for u in F.units]
    cands = []
    for k in bidx:
        cands.append([(ui, j) for j in range(len(c2.vecs)) if c2.Rval[j] == c1.Rval[k]
                      for ui in range(F.nu)])
    P2 = {}

    def p2(a, b):
        if (a, b) not in P2:
            P2[(a, b)] = herm_value(F, c2.R, c2.Kv[a], c2.Kv[b])
        return P2[(a, b)]

    out, choice = [], []

    def rec(k):
        if k == N:
            img = [[F.kmul(uK[ui], z) for z in c2.Kv[j]] for ui, j in choice]
            Im = [[img[c][i] for c in range(N)] for i in range(N)]
            g = kmat_mul(F, Im, Binv)
            go = []
            for row in g:
                r = []
                for z in row:
                    p = F.fromK(z)
                    if p is None:
                        return False
                    r.append(p)
                go.append(tuple(r))
            go = tuple(go)
            if F.onorm(omat_det(F, go)) != 1:
                return False
            for v in c1.vecs:
                if normalize(F, omat_apply(F, go, v)) not in c2.vset:
                    return False
            out.append(go)
            return first_only or (limit is not None and len(out) >= limit)
        for ui, j in cands[k]:
            ok = True
            for l in range(k):
                ul, jl = choice[l]
                val = F.kmul(F.kmul(F.kconj(uK[ul]), uK[ui]), p2(jl, j))
                if val != G1[l][k]:
                    ok = False
                    break
            if ok:
                choice.append((ui, j))
                if rec(k + 1):
                    return True
                choice.pop()
        return False

    rec(0)
    return out


def or_sign(cell, g):
    """sign of det of g on span q(M) (g in Stab)."""
    F = cell.F
    rows = []
    for k in cell.bas:
        rows += cell.coords(qvec(F, vecK(F, omat_apply(F, g, cell.vecs[k]))))
    return sign(fmpq_mat(cell.rank, cell.rank, rows).det())


def det_unit(F, g):
    return omat_det(F, g)


def gen_set(F, elems):
    """small generating set of a finite matrix group given by its element list."""
    N = len(elems[0])
    ident = tuple(tuple((1, 0) if i == j else (0, 0) for j in range(N)) for i in range(N))
    gens, closure = [], {ident}
    for e in elems:
        if e in closure:
            continue
        gens.append(e)
        cl = {ident}
        fr = [ident]
        while fr:
            x = fr.pop()
            for s in gens:
                y = omat_mul(F, x, s)
                if y not in cl:
                    cl.add(y); fr.append(y)
        closure = cl
    assert len(closure) == len(elems)
    return gens


# ------------------------------------------------------------------ exact affine algebra helpers
def affine_param(F_rows, rhs, n):
    """solve F a = rhs exactly; return (x0: fmpq_mat n x 1, Z: fmpz_mat n x m, m) or None."""
    k = len(F_rows)
    if k == 0:
        return fmpq_mat(n, 1, [0] * n), fmpz_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)]), n
    Aug = fmpq_mat(k, n + 1, [x for i in range(k) for x in list(F_rows[i]) + [rhs[i]]])
    R, rk = Aug.rref()
    x0 = [Q0] * n
    for r in range(rk):
        c = next(c for c in range(n + 1) if R[r, c] != 0)
        if c == n:
            return None
        x0[c] = R[r, n]
    Zm, nul = fmpz_mat(k, n, [int(x) for row in F_rows for x in row]).nullspace()
    Z = None
    if nul:  # LLL-reduced integer basis of the nullspace lattice (conditioning of the float LP filter)
        Zt = fmpz_mat(nul, n, [Zm[i, j] for j in range(nul) for i in range(n)]).lll()
        Z = Zt.transpose()
    return fmpq_mat(n, 1, x0), Z, nul


def ratvec(xs, den):
    return [fmpq(Fraction(float(x)).limit_denominator(den).numerator,
                 Fraction(float(x)).limit_denominator(den).denominator) for x in xs]


class Undecided(Exception):
    """raised when neither an exact interior point nor an exact Motzkin certificate was found."""


# ------------------------------------------------------------------ polytope Q_B and its faces
class BasisPolytope:
    """Faces of P_B for one basis configuration B (header (C2)-(C4)), via the relaxation Q, exact relint points,
    exact Motzkin certificates, immediate certification of every accepted face (cutting planes), and reduction
    by Stab(B) (monomial matrices mu with mu L = L, gamma = h^{-1} mu h)."""

    def __init__(self, F, N, h, with_group=True, sbound=None, round_notpd=False):
        self.F, self.N, self.n = F, N, N * N
        self.round_notpd = round_notpd  # cutting vector for non-pd points A* (short_vectors); default = former code
        self.sbound = N if sbound is None else sbound  # S = {sum |c_i|^2 <= sbound}; must be >= N for cells()
        self.h = h
        g = kmat_inv(F, h)
        self.g = [[F.fromK(z) for z in row] for row in g]
        assert all(p is not None for row in self.g for p in row), 'g not integral'
        self.B = [tuple(c for i in range(N) for c in self.g[i][j]) for j in range(N)]
        self.Blines = [normalize(F, b) for b in self.B]
        self.base_rows = [[int(x) for x in ellvec(F, vecK(F, b))] for b in self.B]
        den = 1
        for row in h:
            for z in row:
                for x in F.Kcoords(z):
                    den = den * x.q // math.gcd(den, x.q)
        self.e = den
        self.cons, self.lines = [], {}
        self.stats = {'lp': 0, 'relint': 0, 'added': 0}
        H0 = kmat_mul(F, kmat_adj(F, h), h)  # H0[w] = sum |c_i|^2, c = h w = B-coordinates of w
        for x, val in short_vectors(gram_Z(F, H0), self.sbound):
            w = normalize(F, x)
            if w not in self.lines and w not in self.Blines:
                self.add_lat(w)
        # box constraints (valid on P_B, never tight at pd A, invariant under monomials):
        # part(u * A'_ij) <= 1 for all units u, part in {Re, sqrt(m)-coefficient}
        Bk = [vecK(F, b) for b in self.B]
        for i, j in pairs(N):
            zc = []
            for c in range(self.n):
                ev = [Q0] * self.n
                ev[c] = Q1
                zc.append(herm_value(F, form_matrix(F, N, ev), Bk[i], Bk[j]))
            for u in F.units:
                uk = F.toK(u)
                for part in (0, 1):
                    f = [-F.kmul(uk, z)[part] for z in zc]
                    dd = 1
                    for x in f:
                        dd = dd * x.q // math.gcd(dd, x.q)
                    self.cons.append({'kind': 'box', 'f': [int(x * dd) for x in f], 'beta': fmpq(-dd)})
        self.rebuild()
        self.group = None
        if with_group:
            self.build_group()

    def bcoords(self, w):
        return [r[0] for r in kmat_mul(self.F, self.h, [[z] for z in vecK(self.F, w)])]

    def add_lat(self, w):
        c = self.bcoords(w)
        inSB = all(self.F.knorm(z) <= 1 for z in c)
        cint = []
        for z in c:
            x, y = self.F.Kcoords(z)
            cint.append((int(x * self.e), int(y * self.e)))
        self.lines[w] = len(self.cons)
        self.cons.append({'kind': 'lat', 'f': [int(x) for x in ellvec(self.F, vecK(self.F, w))],
                          'beta': Q1, 'w': w, 'SB': inSB, 'cint': cint})
        return inSB

    def rebuild(self):
        self.Fall = fmpz_mat(len(self.cons), self.n, [x for c in self.cons for x in c['f']])
        self.Fq = fmpq_mat(self.Fall)

    # ---------------- exact relative interior of a forced face of Q
    def relint(self, E, sb_only=True):
        """Face of Q with forced equalities E (constraint indices).  Returns (Efinal, point, dim) with an
        exact rational point at which all constraints outside Efinal are strictly positive; None if the face
        is empty, lies in the box boundary (no pd point), or (sb_only) has a tight lattice constraint
        outside S_B."""
        self.stats['relint'] += 1
        n, cons = self.n, self.cons
        E = set(E)
        while True:
            for j in E:
                if cons[j]['kind'] == 'box' or (sb_only and not cons[j]['SB']):
                    return None
            rows = self.base_rows + [cons[j]['f'] for j in sorted(E)]
            par = affine_param(rows, [1] * len(rows), n)
            if par is None:
                return None
            x0, Z, m = par
            FX = self.Fq * x0
            others = [j for j in range(len(cons)) if j not in E]
            beta = {j: FX[j, 0] - cons[j]['beta'] for j in others}
            if m == 0:
                if any(beta[j] < 0 for j in others):
                    return None
                tight = {j for j in others if beta[j] == 0}
                if tight:
                    E |= tight
                    continue
                return (frozenset(E), [x0[i, 0] for i in range(n)], 0)
            Al = (self.Fall * Z).tolist()
            rowsnz, newE = [], set()
            for j in others:
                if not any(Al[j]):
                    if beta[j] < 0:
                        return None
                    if beta[j] == 0:
                        newE.add(j)
                else:
                    rowsnz.append(j)
            if newE:
                E |= newE
                continue
            self.stats['lp'] += 1
            z, y = self.lp_decide(Al, beta, rowsnz, m)
            if z is not None:
                a = x0 + fmpq_mat(Z) * fmpq_mat(m, 1, z)
                return (frozenset(E), [a[i, 0] for i in range(n)], m)
            if y is None:
                raise Undecided('no exact decision (LP filter unreliable)')
            if sum((y[k] * beta[k] for k in y), Q0) < 0:
                return None
            E |= {k for k in y if y[k] > 0}

    def lp_decide(self, Al, beta, rowsnz, m, attempts=None):
        """Float LP max t s.t. Al_j z + beta_j >= t (j in rowsnz), t <= 1, followed by an EXACT decision.
        Returns (z, None) with z exact rational, Al_j z + beta_j > 0 for all j in rowsnz (checked in fmpq), or
        (None, y) with y an exact Motzkin certificate (y >= 0, sum y = 1, sum y_k Al_k = 0, sum y_k beta_k <= 0;
        checked in fmpq), or (None, None) if no attempt in `attempts` (default LP_ATTEMPTS) gave an exact
        decision (caller raises Undecided).  Float results only select candidates; a non-optimal status or a
        failed exact check passes to the next attempt, never to a decision."""
        Af = np.array([Al[j] for j in rowsnz], dtype=float)
        bf = np.array([float(beta[j]) for j in rowsnz])
        sc = np.maximum(np.abs(Af).max(axis=1), 1.0)
        A_ub = np.hstack([-Af / sc[:, None], (1.0 / sc)[:, None]])
        for k, (method, opts) in enumerate(LP_ATTEMPTS if attempts is None else attempts):
            if k:
                self.stats['lp_retry'] = self.stats.get('lp_retry', 0) + 1
            res = linprog(np.r_[np.zeros(m), -1.0], A_ub=A_ub, b_ub=bf / sc,
                          bounds=[(None, None)] * m + [(None, 1.0)], method=method, options=dict(opts))
            if res.status != 0:
                continue
            if -res.fun > 1e-9:
                z = None
                for dn in (10 ** 3, 10 ** 6, 10 ** 9, 10 ** 12):
                    zz = ratvec(res.x[:m], dn)
                    if all(sum((Al[j][c] * zz[c] for c in range(m)), Q0) + beta[j] > 0 for j in rowsnz):
                        z = zz
                        break
                if z is None:  # exact fallback: float-active constraints solved exactly, exact projection
                    self.stats['fallback'] = self.stats.get('fallback', 0) + 1
                    z = self.exact_active_point(Al, beta, rowsnz, res, m)
                if z is not None:
                    return z, None
            y = self.exact_cert(Al, beta, rowsnz, -res.ineqlin.marginals, m, self.stats)
            if y is None:
                self.stats['fallback'] = self.stats.get('fallback', 0) + 1
                sl = Af @ res.x[:m] + bf - res.x[m]
                y = self.exact_cert(Al, beta, rowsnz, np.where(sl < 1e-7 * (1 + abs(res.x[m])), 1.0, 0.0), m,
                                    self.stats)
            if y is not None:
                return None, y
        if attempts is not None:          # explicit attempt list (tests): no further fallback
            return None, None
        # all LP_ATTEMPTS failed: equilibrated float LP (exact checks), then the exact rational simplex
        self.stats['lp_scaled'] = self.stats.get('lp_scaled', 0) + 1
        z, y, warm = self.lp_scaled(Al, beta, rowsnz, m)
        if z is not None or y is not None:
            return z, y
        self.stats['lp_exact'] = self.stats.get('lp_exact', 0) + 1
        return self.exact_simplex(Al, beta, rowsnz, m, warm=warm)

    @staticmethod
    def strict_ok(Al, beta, rowsnz, z, m):
        """exact test: Al_j z + beta_j > 0 for all j in rowsnz."""
        return all(sum((Al[j][c] * z[c] for c in range(m)), Q0) + beta[j] > 0 for j in rowsnz)

    @staticmethod
    def cert_ok(Al, beta, y, m):
        """exact test of a Motzkin certificate y (dict row -> fmpq): y >= 0, sum y = 1, sum y_k Al_k = 0,
        sum y_k beta_k <= 0."""
        return (all(v >= 0 for v in y.values()) and sum(y.values(), Q0) == 1
                and all(sum((v * Al[k][c] for k, v in y.items()), Q0) == 0 for c in range(m))
                and sum((v * beta[k] for k, v in y.items()), Q0) <= 0)

    def lp_scaled(self, Al, beta, rowsnz, m):
        """Equilibrated float LP: z = 2^-ce z' (column scale 2^ce >= 1 ~ column max of Al), every row divided by
        s_j = 2^k ~ max(|Al_j|/2^ce, |beta_j|, 1), and the t-coefficient 1 in every row:
            max t  s.t.  (Al_j z + beta_j)/s_j >= t,  t <= 1.
        Its optimum is > 0 iff the original one is (s_j > 0), so the same exact decisions apply.  (The
        LP_ATTEMPTS formulation divides the t-coefficient by the row maximum; for rows with maximum > 1e9, as for
        D=-11 with nearly full-rank equality systems, it falls below HiGHS's small_matrix_value 1e-9 and is
        dropped, so HiGHS reports a wrong optimum.)  Returns (z, None, warm) / (None, y, warm) with exact checks
        as in lp_decide, or (None, None, warm), warm = (float x unscaled, scaled slacks) or None."""
        Af = np.array([Al[j] for j in rowsnz], dtype=float)
        bf = np.array([float(beta[j]) for j in rowsnz])
        ce = np.round(np.log2(np.maximum(np.abs(Af).max(axis=0), 1.0))).astype(int)
        Ab = Af / (2.0 ** ce)
        s = 2.0 ** np.round(np.log2(np.maximum(np.maximum(np.abs(Ab).max(axis=1), np.abs(bf)), 1.0)))
        A_ub = np.hstack([-Ab / s[:, None], np.ones((len(s), 1))])
        res = linprog(np.r_[np.zeros(m), -1.0], A_ub=A_ub, b_ub=bf / s,
                      bounds=[(None, None)] * m + [(None, 1.0)], method='highs-ds',
                      options={'maxiter': LP_MAXITER})
        if res.status != 0:
            return None, None, None
        sl = (Ab @ res.x[:m] + bf) / s - res.x[m]
        warm = (np.r_[res.x[:m] / 2.0 ** ce, res.x[m]], sl)
        if -res.fun > 1e-9:
            for dn in (10 ** 3, 10 ** 6, 10 ** 9, 10 ** 12):
                zz = [q / fmpq(2 ** int(c)) for q, c in zip(ratvec(res.x[:m], dn), ce)]
                if self.strict_ok(Al, beta, rowsnz, zz, m):
                    return zz, None, warm
            return None, None, warm
        yv = -res.ineqlin.marginals / s          # multipliers of the unscaled rows Al_j z + beta_j >= t
        for yf in (yv / max(yv.sum(), 1e-300), np.where(sl < 1e-7, 1.0, 0.0)):
            y = self.exact_cert(Al, beta, rowsnz, yf, m, self.stats)
            if y is not None:
                return None, y, warm
        return None, None, warm

    @staticmethod
    def exact_simplex(Al, beta, rowsnz, m, warm=None, maxit=None):
        """Exact rational LP (fmpq): max t s.t. G x <= h, x = (z, t), rows (-Al_j, 1) x <= beta_j (j in rowsnz)
        and (0, 1) x <= 1.  The region has no lines (Q is bounded, so Al has full column rank), hence the optimum
        is attained at a vertex.  Start: the vertex of the float-active rows of `warm` if it is exactly feasible,
        else the feasible point (0, min(1, min beta)) moved exactly to a vertex.  Then the simplex method on
        vertices (dual simplex of min h.y, G^T y = e_t, y >= 0) with Bland's rule (smallest row index for the
        leaving and the entering row), which terminates.  At the exact optimum (z*, t*) with multipliers
        lam >= 0, e_t = sum lam_i G_i:  t* > 0 -> z* is an exact strict point (all slacks >= t* > 0);
        t* <= 0 -> y = lam is a Motzkin certificate (sum y Al = 0, sum y = 1, sum y beta = t* <= 0).  Both are
        re-verified (strict_ok / cert_ok).  Returns (z, None), (None, y), or (None, None) only if the iteration
        cap is hit or a check fails (caller raises Undecided)."""
        d, R = m + 1, len(rowsnz)
        maxit = 50 * (R + d) if maxit is None else maxit
        G = fmpq_mat(R + 1, d, [x for j in rowsnz for x in [-a for a in Al[j]] + [1]] + [0] * m + [1])
        h = fmpq_mat(R + 1, 1, [beta[j] for j in rowsnz] + [Q1])
        Gi = [[G[i, c] for c in range(d)] for i in range(R + 1)]

        def slack(x):
            v = h - G * x
            return [v[i, 0] for i in range(R + 1)]

        def ratio(x, dr, excl):
            Gd, sl = G * dr, slack(x)
            best, bi = None, None
            for i in range(R + 1):
                if i not in excl and Gd[i, 0] > 0:
                    r = sl[i] / Gd[i, 0]
                    if best is None or r < best:
                        best, bi = r, i
            return best, bi

        x, B = None, None
        if warm is not None:                    # warm start from the float LP (only a hint; checked exactly)
            xf, slf = warm
            order = list(np.argsort(slf, kind='stable')[:3 * d]) + [R]
            sel = lin_indep_subset([Gi[i] for i in order])
            if len(sel) == d:
                Bw = [int(order[k]) for k in sel]
                xw = fmpq_mat(d, d, [v for i in Bw for v in Gi[i]]).solve(fmpq_mat(d, 1, [h[i, 0] for i in Bw]))
                if all(v >= 0 for v in slack(xw)):
                    x, B = xw, Bw
        if x is None:                           # feasible point, moved exactly to a vertex
            t0 = min([Q1] + [beta[j] for j in rowsnz])
            x = fmpq_mat(d, 1, [0] * m + [t0])
            sl = slack(x)
            B = []
            for i in range(R + 1):
                if sl[i] == 0 and len(lin_indep_subset([Gi[k] for k in B + [i]])) == len(B) + 1:
                    B.append(i)
            while len(B) < d:
                if B:
                    Nm, nul = fmpz_mat(len(B), d, [int(v) for i in B for v in Gi[i]]).nullspace()
                    dr = fmpq_mat(d, 1, [Nm[c, 0] for c in range(d)])
                else:
                    dr = fmpq_mat(d, 1, [0] * m + [1])
                if dr[m, 0] < 0:
                    dr = -dr
                step, bi = ratio(x, dr, B)
                if bi is None:
                    dr = -dr
                    step, bi = ratio(x, dr, B)
                    if bi is None:
                        return None, None       # a line in the region: impossible for bounded Q
                x = x + dr * step
                B.append(bi)
        for _ in range(maxit):
            Ginv = fmpq_mat(d, d, [v for i in B for v in Gi[i]]).inv()
            lam = [Ginv[m, k] for k in range(d)]
            neg = [k for k in range(d) if lam[k] < 0]
            if not neg:
                break
            k = min(neg, key=lambda k: B[k])
            dr = fmpq_mat(d, 1, [-Ginv[c, k] for c in range(d)])
            Gd, sl = G * dr, slack(x)
            best, bi = None, None
            for i in range(R + 1):                  # Bland: smallest row index among the minimal ratios
                if i not in B and Gd[i, 0] > 0:
                    r = sl[i] / Gd[i, 0]
                    if best is None or r < best:
                        best, bi = r, i
            if bi is None:
                return None, None                   # unbounded: impossible (t <= 1)
            x = x + dr * best
            B[k] = bi
        else:
            return None, None
        tstar = x[m, 0]
        if tstar > 0:
            z = [x[c, 0] for c in range(m)]
            for dn in (10 ** 3, 10 ** 6, 10 ** 9, 10 ** 12):  # prefer a nearby point with small denominators
                zz = ratvec([float(v) for v in z], dn)
                if BasisPolytope.strict_ok(Al, beta, rowsnz, zz, m):
                    return zz, None
            if BasisPolytope.strict_ok(Al, beta, rowsnz, z, m):
                return z, None
            return None, None
        y = {}
        for k, i in enumerate(B):
            if lam[k] != 0:
                if i == R:
                    return None, None                   # t <= 1 tight although t* <= 0: impossible
                y[rowsnz[i]] = lam[k]
        if BasisPolytope.cert_ok(Al, beta, y, m):
            return None, y
        return None, None

    @staticmethod
    def exact_active_point(Al, beta, rowsnz, res, m):
        """exact z with all slacks Al_j z + beta_j > 0, from the exactly solved float-active set, or None."""
        Af = np.array([Al[j] for j in rowsnz], dtype=float)
        sl = Af @ res.x[:m] + np.array([float(beta[j]) for j in rowsnz]) - res.x[m]
        mg = -res.ineqlin.marginals
        for tol in (1e-9, 1e-7, 1e-5):
            act = [j for i, j in enumerate(rowsnz) if sl[i] < tol * (1 + abs(res.x[m])) or mg[i] > tol]
            if not act:
                continue
            par = affine_param([list(Al[j]) + [-1] for j in act], [-beta[j] for j in act], m + 1)
            if par is None:
                continue
            x0p, Zn, nul = par
            cands = [[x0p[i, 0] for i in range(m)]]
            if nul:  # project the float optimum exactly onto the affine space of the active equalities
                Zf = np.array([[float(Zn[i, j]) for j in range(nul)] for i in range(m + 1)])
                lam = np.linalg.lstsq(Zf, res.x[:m + 1] - np.array([float(x0p[i, 0]) for i in range(m + 1)]),
                                      rcond=None)[0]
                for dn in (10 ** 6, 10 ** 9, 10 ** 12):
                    lq = ratvec(lam, dn)
                    cands.append([x0p[i, 0] + sum((int(Zn[i, j]) * lq[j] for j in range(nul)), Q0)
                                  for i in range(m)])
            for z in cands:
                if all(sum((Al[j][c] * z[c] for c in range(m)), Q0) + beta[j] > 0 for j in rowsnz):
                    return z
        return None

    @staticmethod
    def exact_cert(Al, beta, rowsnz, yf, m, stats=None):
        """exact y >= 0 on a support, sum y_k Al_k = 0, sum y_k = 1, sum y_k beta_k <= 0 (Motzkin).
        Support = rows with float multiplier yf > tol.  Supports of at most cert_support_max(m) rows: exact affine
        solution on the support, projected (lstsq) towards yf.  Larger supports (stats key 'cert_lp'): the exact
        rational LP restricted to the support (cert_on_support), which returns a certificate iff one exists on that
        support; a support contained in one proven to carry none is skipped."""
        none_on = []                                  # supports proven (exactly) to carry no certificate
        for tol in (1e-9, 1e-7, 1e-5, 1e-11):
            sup = [rowsnz[i] for i in range(len(rowsnz)) if yf[i] > tol]
            if not sup:
                continue
            if len(sup) > cert_support_max(m):
                ss = set(sup)
                if any(ss <= s for s in none_on):
                    continue
                if stats is not None:
                    stats['cert_lp'] = stats.get('cert_lp', 0) + 1
                y, proven_none = BasisPolytope.cert_on_support(Al, beta, sup, m, yf, rowsnz)
                if y is not None:
                    return y
                if proven_none:
                    none_on.append(ss)
                continue
            rows = [[Al[k][c] for k in sup] for c in range(m)] + [[1] * len(sup)]
            par = affine_param(rows, [0] * m + [1], len(sup))
            if par is None:
                continue
            x0, Zn, nul = par
            cand = [x0[i, 0] for i in range(len(sup))]
            if nul:
                pos = {k: i for i, k in enumerate(rowsnz)}
                yv = np.array([yf[pos[k]] for k in sup])
                Zf = np.array([[float(Zn[i, j]) for j in range(nul)] for i in range(len(sup))])
                lam = np.linalg.lstsq(Zf, yv - np.array([float(c) for c in cand]), rcond=None)[0]
                lq = ratvec(lam, 10 ** 9)
                cand = [cand[i] + sum((int(Zn[i, j]) * lq[j] for j in range(nul)), Q0) for i in range(len(sup))]
            if all(c >= 0 for c in cand) and sum((cand[i] * beta[k] for i, k in enumerate(sup)), Q0) <= 0:
                return {k: cand[i] for i, k in enumerate(sup)}
        return None

    @staticmethod
    def cert_on_support(Al, beta, sup, m, yf=None, rowsnz=None):
        """Motzkin certificate supported on the rows sup, by the exact rational LP restricted to them:
        max t s.t. Al_j z + beta_j >= t (j in sup), t <= 1.  Only an independent set of columns of Al[sup] is kept
        (every column of Al[sup] is a rational combination of them, so sum y_k Al_k = 0 on the kept columns implies
        it on all; the restricted region then has no lines, as exact_simplex requires).  By LP duality a
        certificate on sup exists iff the optimum t* <= 0; exact_simplex returns one vertex certificate (at most
        rank + 1 nonzero entries).  Returns (y, proven_none): y re-verified by cert_ok on the full Al (else None);
        proven_none = True iff exact_simplex returned an exact strict point of the restricted system (t* > 0),
        i.e. no certificate on sup or any subset.  Warm start hint: rows ordered by decreasing float multiplier."""
        cols = lin_indep_subset([[Al[k][c] for k in sup] for c in range(m)])
        Alr = {k: [Al[k][c] for c in cols] for k in sup}
        warm = None
        if yf is not None:
            pos = {k: i for i, k in enumerate(rowsnz)}
            warm = (None, np.array([-float(yf[pos[k]]) for k in sup]))
        z, y = BasisPolytope.exact_simplex(Alr, beta, sup, len(cols), warm=warm)
        if y is not None and BasisPolytope.cert_ok(Al, beta, y, m):
            return y, False
        return None, z is not None

    def feasible(self):
        """False only if P_B is proven empty (Q empty or Q inside the box boundary)."""
        return self.relint(set(), sb_only=False) is not None

    # ---------------- certification (cutting planes)
    def certify(self, pt, M):
        """set of new lattice lines w (not in S) with A*[w] <= 1 not in M; empty set iff Min(A*) = M, min 1.
        The enumeration of {w : A*[w] <= 1} is exact and complete unless more than CERT_CAP such lines are found
        (an almost degenerate A*): then it stops and only the CERT_CUT lines of smallest A*-value among those found
        are returned (stats 'cut_capped'), all genuine lattice lines with A*[w] <= 1 outside M (valid constraints of
        P_B, header (C3)); the face is then not accepted.  Otherwise the result is that of the complete
        enumeration (min_vectors), also when it is redone in an LLL-reduced basis (short_vectors, budget)."""
        F = self.F

        def badkey(x, val):
            w = normalize(F, x)
            return w if (val < 1 or w not in M) else None

        res = short_vectors(gram_Z(F, form_matrix(F, self.N, pt)), Q1, self.round_notpd,
                            budget=SV_NODE_BUDGET, cap=(badkey, CERT_CAP), info=self.stats)
        if isinstance(res, tuple) and res[0] == 'notpd':
            return {normalize(F, res[1])}
        if isinstance(res, tuple):                    # 'capped'
            self.stats['cut_capped'] = self.stats.get('cut_capped', 0) + 1
            found = sorted((val, normalize(F, x)) for x, val in res[1])
            assert all(val <= 1 for val, _ in found)
            cut = {w for _, w in found[:CERT_CUT]}
            assert cut and all(w not in M and w not in self.lines for w in cut), 'capped cut not new'
            return cut
        mv = {}
        for x, val in res:
            mv[normalize(F, x)] = val
        bad = {w for w, val in mv.items() if val < 1 or w not in M}
        if not bad and set(mv) == M:
            return set()
        assert bad and all(w not in self.lines for w in bad), 'certification failed without new vector'
        return bad

    def relint_cert(self, E, want=None):
        while True:
            res = self.relint(E)
            if res is None or (want is not None and res[2] != want):
                return None
            M = set(self.Blines) | {self.cons[j]['w'] for j in res[0]}
            new = self.certify(res[1], M)
            if not new:
                return res
            for w in new:
                assert not self.add_lat(w), 'new vector in S_B'
            self.stats['added'] += len(new)
            self.rebuild()

    # ---------------- symmetry: Stab(B) as monomial matrices in B-coordinates
    def build_group(self):
        F, N = self.F, self.N
        uK = [F.toK(u) for u in F.units]
        P, U = [], []
        for perm in itertools.permutations(range(N)):
            for us in itertools.product(range(F.nu), repeat=N):
                mh = [None] * N
                for j in range(N):
                    mh[perm[j]] = [F.kmul(uK[us[j]], z) for z in self.h[j]]
                gam = kmat_mul(F, [[F.toK(p) for p in row] for row in self.g], mh)
                if all(F.fromK(z) is not None for row in gam for z in row):
                    P.append(perm); U.append(us)
        self.P, self.U = np.array(P), np.array(U)
        self.Umat = np.array([[[a, -F.n * b], [b, a + F.t * b]] for a, b in F.units], dtype=np.int64)
        self.off = 3 * self.e + 1
        base = 2 * self.off + 1
        # Line code = sum_k (digit_k + off) base^k, digits = e * (1,w)-coordinates of unit multiples of B-coordinates
        # c_i with |c_i| <= 1 (codes are taken of S_B lines only), so in [-off, off]: injective in either dtype.
        # int64 whenever base^(2N) < 2^62 (exactly the former code, which asserted this); otherwise (e.g. D=-11,
        # exponent e=37, base^8 ~ 6.6e18) the same integers as Python ints in object arrays.  The codes, keys,
        # stabilisers and orbit representatives are the same integers/sets, so every input that passed the
        # former assert is computed exactly as before.
        if base ** (2 * N) < 2 ** 62:
            self.pw = np.array([base ** k for k in range(2 * N)], dtype=np.int64).reshape(N, 2)
        else:
            self.pw = np.array([base ** k for k in range(2 * N)], dtype=object).reshape(N, 2)
        self.group = len(P)

    def codes(self, idx, gsel=None):
        """codes[g, k] = code of the line gamma_g(w_k) (unit-normalised), w_k = cons[idx[k]]."""
        P = self.P if gsel is None else self.P[gsel]
        U = self.U if gsel is None else self.U[gsel]
        C = np.array([self.cons[j]['cint'] for j in idx], dtype=np.int64)  # (k, N, 2)
        G, k, N = len(P), len(idx), self.N
        I = np.empty((G, k, N, 2), dtype=np.int64)
        ar_g, ar_k = np.arange(G)[:, None], np.arange(k)[None, :]
        for j in range(N):
            vals = np.einsum('gab,kb->gka', self.Umat[U[:, j]], C[:, j, :])
            I[ar_g, ar_k, P[:, j][:, None], :] = vals
        best = None
        for v in range(len(self.Umat)):
            Iv = np.einsum('ab,gkib->gkia', self.Umat[v], I)
            code = ((Iv + self.off) * self.pw).sum(axis=(2, 3))
            best = code if best is None else np.minimum(best, code)
        return best

    def canon(self, T):
        """canonical key of a face with tight lattice set T (indices) under Stab(B), and its stabiliser."""
        idx = sorted(T)
        if not idx:
            return (), np.arange(self.group)
        rows = np.sort(self.codes(idx), axis=1)
        order = np.lexsort(rows.T[::-1])
        key = tuple(int(x) for x in rows[order[0]])
        own = np.sort(self.codes(idx, gsel=np.array([self.identity_index()])), axis=1)[0]
        stab = np.where((rows == own).all(axis=1))[0]
        return key, stab

    def identity_index(self):
        if not hasattr(self, '_id'):
            ident = tuple(range(self.N))
            ui = self.F.units.index((1, 0))
            self._id = next(i for i in range(len(self.P))
                            if tuple(self.P[i]) == ident and all(x == ui for x in self.U[i]))
        return self._id

    def orbit_reps(self, cand, stab):
        """one representative per stab-orbit among candidate S_B constraint indices."""
        keys = []
        for s in range(0, len(cand), 16):
            ch = cand[s:s + 16]
            keys += [int(x) for x in self.codes(ch, gsel=stab).min(axis=0)]
        seen, reps = set(), []
        for j, kk in zip(cand, keys):
            if kk not in seen:
                seen.add(kk); reps.append(j)
        return reps

    def cells(self, dim_min, ckpt_path=None, ckpt_every=None, progress=None, tag=''):
        """orbit representatives (under Stab(B)) of the certified faces of P_B with tight set in S_B and
        dim >= dim_min; returns list of (frozenset M, rational point, W-dim).
        Optional checkpoint (default off): with ckpt_path and ckpt_every (seconds), the traversal state (reps,
        frontier, constraint list cons/lines, stats) is pickled atomically to ckpt_path (temporary file, fsync,
        os.replace) whenever ckpt_every seconds have passed, always between two frontier steps.  If ckpt_path
        exists at the start, carries the same fingerprint (state_fingerprint: inputs, parameters, constraint list
        and stats at entry, and `tag`, e.g. a class key) and loads, the traversal resumes from it; the result and
        stats are then those of an uninterrupted run (every step is a deterministic function of this state).  A
        file that does not match or does not load is ignored (and overwritten at the next save).  The caller
        deletes the file once the result is stored.  progress (callable or None): called with a dict (faces,
        frontier, cons, stats, elapsed, resumed) at the same interval (or every ckpt_every seconds without a path)."""
        assert self.sbound >= self.N, 'S must contain S_B'
        t0 = time.time()
        fp = self.state_fingerprint(dim_min, tag) if ckpt_path is not None else None
        state = self._ckpt_load(ckpt_path, fp) if ckpt_path is not None else None
        if state is not None:
            reps, frontier = state['reps'], state['frontier']
            self.cons, self.lines, self.stats = state['cons'], state['lines'], state['stats']
            self.rebuild()
        else:
            top = self.relint_cert(set())
            if top is None:
                return []
            key, st = self.canon(top[0])
            reps = {key: (top, st)}
            frontier = [key]
        last = time.time()
        while frontier:
            if ckpt_every is not None and time.time() - last >= ckpt_every:
                last = time.time()
                if ckpt_path is not None:
                    self._ckpt_save(ckpt_path, fp, reps, frontier)
                if progress is not None:
                    progress({'faces': len(reps), 'frontier': len(frontier), 'cons': len(self.cons),
                              'stats': dict(self.stats), 'elapsed': round(time.time() - t0, 1),
                              'resumed': state is not None})
            (E, pt, d), st = reps[frontier.pop()]
            if d <= dim_min:
                continue
            cand = [j for j, c in enumerate(self.cons) if c['kind'] == 'lat' and c['SB'] and j not in E]
            for j in self.orbit_reps(cand, st):
                res = self.relint_cert(E | {j}, want=d - 1)
                if res is None:
                    continue
                k2, st2 = self.canon(res[0])
                if k2 not in reps:
                    reps[k2] = (res, st2)
                    frontier.append(k2)
        return [(frozenset(set(self.Blines) | {self.cons[j]['w'] for j in E}), pt, d)
                for (E, pt, d), _ in reps.values()]

    def state_fingerprint(self, dim_min, tag=''):
        """sha256 identifying a traversal of cells(): field, rank, h, sbound, round_notpd, dim_min, the constants
        that steer the computation, the sha256 of this source file, NOTPD_KMAX, the scipy version, the group order, the constraint list and stats at entry, and tag."""
        h = hashlib.sha256()
        parts = [CKPT_FORMAT, self.F.D, self.N, [[(str(z[0]), str(z[1])) for z in row] for row in self.h],
                 self.sbound, self.round_notpd, dim_min, CERT_CAP, CERT_CUT, SV_NODE_BUDGET, CERT_SUPPORT_FACTOR,
                 LP_ATTEMPTS, self.group, sorted(self.stats.items()), tag, CODE_VERSION, NOTPD_KMAX, scipy.__version__]
        h.update(repr(parts).encode())
        for c in self.cons:
            h.update(repr((c['kind'], c['f'], str(c['beta']), c.get('w'), c.get('SB'))).encode())
        return h.hexdigest()

    def _ckpt_save(self, path, fp, reps, frontier):
        obj = {'format': CKPT_FORMAT, 'fingerprint': fp, 'reps': reps, 'frontier': frontier, 'cons': self.cons,
               'lines': self.lines, 'stats': self.stats}
        tmp = path + '.tmp'
        with open(tmp, 'wb') as fh:
            pickle.dump(obj, fh, protocol=pickle.HIGHEST_PROTOCOL)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, path)

    @staticmethod
    def _ckpt_load(path, fp):
        if not os.path.exists(path):
            return None
        try:
            with open(path, 'rb') as fh:
                obj = pickle.load(fh)
        except Exception:
            return None
        if not isinstance(obj, dict) or obj.get('format') != CKPT_FORMAT or obj.get('fingerprint') != fp:
            return None
        return obj


# ------------------------------------------------------------------ basis configurations
def delta_bound(N, D):
    """Delta_N = gamma_{2N}^N (|D|/4)^{N/2}  (header (C1a))."""
    if N == 1:
        return 1.0  # rank 1: (1/a) e_1 in L has A'-value 1/N(a) < 1 unless a is a unit
    g2N = {2: 2.0 ** 0.5, 3: (64.0 / 3.0) ** (1.0 / 6.0), 4: 2.0}[N]
    return g2N ** N * (abs(D) / 4.0) ** (N / 2.0)


def superlattices(F, N, D, prefix_ok=None, stats=None, slack=1e-9):
    """Upper triangular bases h (K matrices, columns) of all superlattices L of O^N with flag indices
    <= Delta_k (k=1..N).  a_k up to units, column k = (sum_l y_l h_l + e_k)/a_k, y in (O/a_k)^k.
    prefix_ok(h_k, k) (2 <= k < N) may prune a prefix L_k = L cap K^k (header (C5))."""
    bounds = [delta_bound(k, D) + slack for k in range(1, N + 1)]
    reps = {}
    for p in F.elements_up_to_norm(int(bounds[-1])):
        reps[max(F.omul(u, p) for u in F.units)] = F.onorm(p)
    alist = sorted(reps.items(), key=lambda t: t[1])
    out = []
    stats = {} if stats is None else stats

    def rec(k, cols, idx):
        if 2 <= k < N and prefix_ok is not None:
            hk = [[cols[c][i] for c in range(k)] for i in range(k)]
            stats['prefix_tests'] = stats.get('prefix_tests', 0) + 1
            if not prefix_ok(hk, k):
                stats['pruned'] = stats.get('pruned', 0) + 1
                return
        if k == N:
            out.append([[cols[c][i] for c in range(N)] for i in range(N)])
            return
        for a, na in alist:
            if idx * na > bounds[k]:
                break
            ainv = F.kinv(F.toK(a))
            for ys in itertools.product(F.residues(a), repeat=k):
                col = [K0] * N
                for l, y in enumerate(ys):
                    yk = F.toK(y)
                    for i in range(N):
                        col[i] = F.kadd(col[i], F.kmul(yk, cols[l][i]))
                col[k] = F.kadd(col[k], K1)
                col = [F.kmul(ainv, z) for z in col]
                rec(k + 1, cols + [col], idx * na)

    rec(0, [], 1)
    return out


def quotient_elems(F, N, h):
    """elements of L/O^N (L = h O^N) as reduced residue tuples -> representative K-vectors."""
    def red(vk):
        out = []
        for z in vk:
            x, y = F.Kcoords(z)
            out += [x - x.floor(), y - y.floor()]
        return tuple(out)

    gens = []
    for c in range(N):
        col = [h[i][c] for i in range(N)]
        gens += [col, [F.kmul(F.om, z) for z in col]]
    E = {red([K0] * N): [K0] * N}
    fr = [[K0] * N]
    while fr:
        v = fr.pop()
        for gv in gens:
            w = [F.kadd(a, b) for a, b in zip(v, gv)]
            r = red(w)
            if r not in E:
                E[r] = w
                fr.append(w)
    return E, red


def prefix_feasible(F):
    def ok(hk, k):
        return BasisPolytope(F, k, hk, with_group=False).feasible()
    return ok


def basis_classes(F, N, D, prune=True, stats=None):
    """Representatives (h, index) of superlattices L >= O^N with flag bounds, up to monomial unit matrices
    (exact: orbits of the finite sets L/O^N), with prefix feasibility pruning if prune."""
    stats = {} if stats is None else stats
    hs = superlattices(F, N, D, prefix_ok=prefix_feasible(F) if prune else None, stats=stats)
    stats['hnf'] = len(hs)
    uK = [F.toK(u) for u in F.units]
    visited, out = set(), []
    for h in hs:
        E, red = quotient_elems(F, N, h)
        key = frozenset(E)
        if key in visited:
            continue
        out.append((h, len(E)))
        vals = list(E.values())
        for perm in itertools.permutations(range(N)):
            for us in itertools.product(range(F.nu), repeat=N):
                visited.add(frozenset(red([F.kmul(uK[us[i]], v[perm[i]]) for i in range(N)]) for v in vals))
    stats['classes'] = len(out)
    return out


# ------------------------------------------------------------------ fast basis classes (last-column reduction)
def monomial_arrays(F, N):
    P = np.array([p for p in itertools.permutations(range(N)) for _ in range(F.nu ** N)])
    U = np.array([u for _ in itertools.permutations(range(N)) for u in itertools.product(range(F.nu), repeat=N)])
    Umat = np.array([[[a, -F.n * b], [b, a + F.t * b]] for a, b in F.units], dtype=np.int64)
    return P, U, Umat


def prefix_stab(F, h):
    """integer matrices M = h^{-1} mu h (mu monomial unit matrix with mu L = L, L = h O^k), as O-pair matrices."""
    k = len(h)
    hinv = kmat_inv(F, h)
    uK = [F.toK(u) for u in F.units]
    out = []
    for perm in itertools.permutations(range(k)):
        for us in itertools.product(range(F.nu), repeat=k):
            mh = [None] * k
            for j in range(k):
                mh[perm[j]] = [F.kmul(uK[us[j]], z) for z in h[j]]
            M = kmat_mul(F, hinv, mh)
            Mo = [[F.fromK(z) for z in row] for row in M]
            if all(x is not None for row in Mo for x in row):
                out.append(Mo)
    return out


def last_column_reps(F, hp, a, G):
    """(C6) orbit representatives y in (O/a)^k (k = len(hp)) under y -> M y mod a, M in G (= prefix_stab(hp)).
    Returns list of y (tuples of O pairs)."""
    k = len(hp)
    p, q, r = F.res_data(a)
    nr = p * r
    idx = np.arange(nr ** k)
    comp = []  # (x, y) arrays of each coordinate
    rem = idx.copy()
    for _ in range(k):
        c = rem % nr
        rem //= nr
        comp.append((c // r, c % r))
    comp = comp[::-1]  # coordinate 0 is the most significant digit
    keep = np.ones(len(idx), dtype=bool)
    for M in G:
        img = 0
        for i in range(k):
            sx, sy = np.zeros(len(idx), dtype=np.int64), np.zeros(len(idx), dtype=np.int64)
            for l in range(k):
                m0, m1 = M[i][l]
                x, y = comp[l]
                sx += m0 * x - F.n * m1 * y
                sy += m0 * y + m1 * x + F.t * m1 * y
            u = sx % p
            v = (sy - ((sx - u) // p) * q) % r
            img = img * nr + (u * r + v)
        keep &= img >= idx
    reps = []
    for j in np.nonzero(keep)[0]:
        reps.append(tuple((int(comp[l][0][j]), int(comp[l][1][j])) for l in range(k)))
    return reps


def append_column(F, hp, a, y):
    """full basis h from prefix hp (k x k), ideal a, residues y: last column (sum y_l h_l + e_{k+1})/a."""
    k = len(hp)
    ainv = F.kinv(F.toK(a))
    col = [K0] * (k + 1)
    for l, yl in enumerate(y):
        yk = F.toK(yl)
        for i in range(k):
            col[i] = F.kadd(col[i], F.kmul(yk, hp[i][l]))
    col[k] = K1
    col = [F.kmul(ainv, z) for z in col]
    return [list(hp[i]) + [col[i]] for i in range(k)] + [[K0] * k + [col[k]]]


def quotient_int(F, N, h):
    """L/O^N (L = h O^N) as a set of int 2N-tuples mod e ((1,w)-coordinates scaled by the exponent e)."""
    gens = []
    for c in range(N):
        col = [h[i][c] for i in range(N)]
        for v in (col, [F.kmul(F.om, z) for z in col]):
            gens.append([x for z in v for x in F.Kcoords(z)])
    e = 1
    for g in gens:
        for x in g:
            e = e * int(x.q) // math.gcd(e, int(x.q))
    gi = [tuple(int(x * e) % e for x in g) for g in gens]
    zero = tuple([0] * (2 * N))
    E, fr = {zero}, [zero]
    while fr:
        v = fr.pop()
        for g in gi:
            w = tuple((a + b) % e for a, b in zip(v, g))
            if w not in E:
                E.add(w); fr.append(w)
    return E, e


def sub_elems(E, e, I):
    """(L cap K^I)/O^I from L/O^N: elements supported on I, restricted to I, with reduced exponent."""
    S = [tuple(x for i in I for x in v[2 * i:2 * i + 2]) for v in E
         if all(v[2 * i] == 0 and v[2 * i + 1] == 0 for i in range(len(v) // 2) if i not in I)]
    g = e
    for v in S:
        for x in v:
            g = math.gcd(g, x)
    return {tuple(x // g for x in v) for v in S}, e // g


def canon_from_elems(E, e, N, mono):
    """exact canonical key under monomial unit matrices: (e, |E|, lexicographic min over the group of the
    sorted integer codes of the images of the elements)."""
    P, U, Umat = mono
    C = np.array(sorted(E), dtype=np.int64).reshape(len(E), N, 2)
    G, k = len(P), len(E)
    I = np.empty((G, k, N, 2), dtype=np.int64)
    ag, ak = np.arange(G)[:, None], np.arange(k)[None, :]
    for j in range(N):
        I[ag, ak, P[:, j][:, None], :] = np.einsum('gab,kb->gka', Umat[U[:, j]], C[:, j, :])
    I %= e
    assert e ** (2 * N) < 2 ** 62, 'code overflow'
    codes = (I.reshape(G, k, 2 * N) * np.array([e ** t for t in range(2 * N)], dtype=np.int64)).sum(axis=2)
    rows = np.sort(codes, axis=1)
    best = rows[np.lexsort(rows.T[::-1])[0]]
    return (e, k, tuple(int(x) for x in best))


def lattice_canon(F, N, h, mono):
    E, e = quotient_int(F, N, h)
    return canon_from_elems(E, e, N, mono)


def basis_classes_fast(F, N, D, stats=None, prefixes=None):
    """As basis_classes, with the last column reduced by the prefix symmetries (header (C6)).
    Returns list of (h, index, canonical key)."""
    stats = {} if stats is None else stats
    ok = prefix_feasible(F)
    if prefixes is None:
        prefixes = [hp for hp in superlattices(F, N - 1, D, prefix_ok=ok, stats=stats)
                    if N - 1 < 2 or ok(hp, N - 1)]
    bN = delta_bound(N, D) + 1e-9
    reps = {}
    for p in F.elements_up_to_norm(int(bN)):
        reps[max(F.omul(u, p) for u in F.units)] = F.onorm(p)
    alist = sorted(reps.items(), key=lambda t: t[1])
    mono = monomial_arrays(F, N)
    seen, out = {}, []
    stats['prefixes'] = len(prefixes)
    stats['candidates'] = 0
    for hp in prefixes:
        ip = 1
        for i in range(N - 1):
            ip *= int(F.knorm(F.kinv(hp[i][i])))
        G = prefix_stab(F, hp)
        for a, na in alist:
            if ip * na > bN:
                break
            for y in last_column_reps(F, hp, a, G):
                stats['candidates'] += 1
                h = append_column(F, hp, a, y)
                key = lattice_canon(F, N, h, mono)
                if key not in seen:
                    seen[key] = len(out)
                    out.append((h, ip * na, key))
    stats['classes'] = len(out)
    return out
