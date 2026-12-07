"""perfect_library.py -- exact library of perfect Hermitian forms over O_D with the facets of their perfect cones.
Notation: D discriminant (paper: d = -2,-7,-11 for D = -8,-7,-11), rank N (paper n), cell dimension n (paper k); see paper's notation table.

Purpose: input data for the star walk of export_stars.py.  For GL_N(O_D) it lists one perfect form A_i (min 1) per
GL_N(O)-class, its minimal vectors L_i = Min(A_i), its full stabiliser Stab(A_i) = {g in GL_N(O): g L_i = L_i}, and
one facet of the perfect cone C_{L_i} per Stab(A_i)-orbit, each with its Voronoi neighbour written as e . A_j
(Min(neighbour) = e . L_j).

Usage (N = rank, D = discriminant, e.g. 4 -7; WORKDIR holds everything restartable):
  python3 perfect_library.py driver N D DRIVER_BINARY WORKDIR
  python3 perfect_library.py verify N D WORKDIR [--jobs J]
  python3 perfect_library.py assemble N D WORKDIR OUT_LIB.json
  python3 perfect_library.py build N D DRIVER_BINARY OUT_LIB.json [--workdir DIR]   # driver + verify (1 job) + assemble
  python3 perfect_library.py check OUT_LIB.json            # reload and re-verify (prints a summary)
  python3 perfect_library.py distinct LIB.json [--jobs J] [--report-only] [--out REPORT.json]   # optional (V5)
DRIVER_BINARY is pc_perfect_facets (pc_driver/); it is run once on a namelist written here.

Stages and restart behaviour:
 * driver: writes WORKDIR/pf_N{N}_D{-D}.nml, runs the driver with stdout -> pf_N{N}_D{-D}.txt.part, stderr ->
   pf_N{N}_D{-D}.txt.err (streamed to disk, never held in memory), renames .part -> .txt only on exit code 0,
   parses it (parse_driver) as a sanity check, then writes WORKDIR/driver.done = JSON {seconds, sha256 of the .txt,
   nclass, driver path, driver sha256}.  If driver.done exists and the sha256 of the .txt matches, the stage is
   skipped.  The PID of the running driver is in WORKDIR/driver.pid.
 * verify: per class i, all checks (V1, V2, V3, V4 below) -> checkpoint WORKDIR/classes/c{i:06d}.json, written
   atomically (temporary file + os.replace).  A checkpoint is a JSON object with keys format ('perfect-library-class/1'),
   N, D, class, driver_sha256, rec (exactly the entry of this class in the library 'classes' list), log (the
   progress lines of the class), seconds.  Existing checkpoints that parse, have these keys and carry the sha256 of the
   current driver output (driver.done) are skipped; anything else is recomputed, so a resubmitted job continues where
   it stopped.  Workers (multiprocessing, forkserver context; --jobs 1 runs in-process) take classes largest first,
   read the driver data of their class (and of the classes of its neighbours, for the equivalence test) directly from
   the driver output; any exception in a worker stops the run with exit code 1 naming the class.  Progress lines
   (done/total, classes/s, maximal resident size of the main process) go to stderr every ~60 s.
 * assemble: requires driver.done and valid checkpoints of all classes; writes the library JSON (key order and
   json.dump call as in build, driver_seconds taken from driver.done).
 * Neighbour identification (V4): the neighbour of a facet record is tested for equivalence with the class j printed
   by polyhedral_common only (exact find_isos, first_only).  Earlier versions searched all classes if that failed;
   every result other than j was an error anyway, so the only change is that the failure message is
   'neighbour not equivalent to class j' without scanning the other classes.
 * distinct (V5, optional; needed only for a class count): pairwise GL_N(O)-inequivalence of all classes of a
   library.  Classes are bucketed by exact invariants independent of the class numbering (number of lines,
   |Stab|, number of facets, sorted facet-orbit sizes, determinant of the form); only pairs inside a bucket are
   tested with find_isos(first_only=True).  Any equivalent pair is a failure (exit code 1).

Conventions (those of vor_lib.py, whose header fixes them):
 * O = Z[w], w^2 = t w - n; O-element = int pair (x, y) = x + y w; vector of O^N = int tuple (x1,y1,...,xN,yN);
   a line = vector modulo units, canonical representative = lexicographically largest unit multiple.
 * Hermitian forms in vor_lib coordinates a = (A_11..A_NN; s_ij; t_ij), A_ij = s_ij + t_ij sqrt(m);
   A[v] = v^* A v = a . ellvec(v).
 * Gamma = GL_N(O) acts on vectors by columns, g.q(v) = q(gv), and on forms by g.A = g^{-*} A g^{-1}, so that
   Min(g.A) = g.Min(A).  A perfect form with min 1 is determined by its minimal vectors (they span the form
   space), so forms are identified by their line sets.
 * polyhedral_common's ImagQuad layout: u = x + alpha y with x = first N, y = last N coordinates of a row,
   alpha^2 - S alpha + P = 0, (S, P) = (t, n).  Its vector lists contain v and -v; they collapse to lines here.

What polyhedral_common contributes (pc_perfect_facets, library calls at the pinned commit, gmp arithmetic): the list of
perfect-form classes and, per class, one facet per orbit of its stabiliser (as subsets of the minimal vectors).
Everything else is recomputed and verified here in exact arithmetic (python-flint fmpq/fmpz, vor_lib):
 (V1) A_i solved exactly from A[v] = 1 on the given vectors; rank N^2 (perfect); exact Fincke-Pohst: min A_i = 1 and
      Min(A_i) = the given lines exactly.
 (V2) Stab(A_i) = all g with g L_i = L_i (vor_lib.find_isos, exhaustive backtracking); its order is compared with the
      group order printed by polyhedral_common (a mismatch is an error: the facet orbits would refer to a different
      group).
 (V3) each facet subset F: rk q(F) = N^2 - 1, F = {v in L_i : H[v] = 0} for the normal form H (unique up to scale)
      and H[w] > 0 (after sign choice) on L_i \\ F: F is exactly the line set of a facet of C_{L_i}.  Distinct
      facet records are pairwise Stab(A_i)-inequivalent (checked); a missing orbit is NOT detectable here (the
      star walk checks completeness locally, see export_stars.py --verify-dd and the certificate checker).
 (V4) neighbour: the exact Voronoi flip A_i + t* H (t* = sup{t : min(A_i + tH) >= 1}, by iterated exact
      Fincke-Pohst), verified min 1, Min = F + new vectors, rank N^2, Min != L_i; then its class j and e with
      e L_j = Min by find_isos.  The class index printed by polyhedral_common is compared (mismatch = error).

Enumeration of short vectors (min_vectors_red; used by every enumeration in this file: exact_min (V1, and the
re-check in load/check) and every step of flip (V4)).  Same contract as vor_lib.min_vectors: for the form A with
coordinates a, the dict {canonical line w: A[w]} over ALL lines with A[w] <= C, or ('notpd', w) with w an integer
vector of Z^{2N} (standard coordinates) with A[w] <= 0.  Method, with G = vor_lib.gram_Z(form) the rational Gram
matrix of x -> A[x] on Z^{2N} (standard basis e_i, w e_i):
 (1) positive definiteness is decided by vor_lib.short_vectors(G, 0): its exact LDL^T step returns the same
     ('notpd', w) as vor_lib.min_vectors if a pivot is <= 0; otherwise G is PD and the enumeration of x != 0
     with x^T G x <= 0 is empty (asserted).  No large enumeration happens here.
 (2) Gi = den * G (den = lcm of the denominators, Gi integral, asserted); (R, T) = Gi.lll(transform=True,
     rep='gram', gram='exact') (python-flint fmpz_mat, FLINT fmpz_lll, exact integer arithmetic).  Asserted
     exactly: T integral (fmpz_mat), det T = +-1, T Gi T^t = R.  The rows of T are the reduced basis in standard
     coordinates, so for y in Z^{2N} the vector x = T^t y has x^T G x = y^T (R/den) y.
 (3) vor_lib.short_vectors(R/den, C) (exact Fincke-Pohst) lists all y != 0 with y^T (R/den) y <= C; each is mapped
     to x = T^t y, its value is recomputed from the original form as a . ellvec(x) and asserted equal to the
     enumerated value, and x is canonicalised with vor_lib.normalize.
 Completeness: T is unimodular, so y -> T^t y is a bijection of Z^{2N} onto itself (inverse (T^t)^{-1} integral)
 preserving values; hence the x obtained are exactly all x != 0 in Z^{2N} with A[x] <= C, the same set as the
 unreduced enumeration of vor_lib.min_vectors.  LLL only changes the basis in which Fincke-Pohst runs (its speed);
 it decides nothing (a failed LLL would only be slower, and every property used is asserted exactly).
"""
import hashlib, json, math, multiprocessing, os, re, resource, subprocess, sys, time
from collections import OrderedDict
import numpy as np
from fractions import Fraction
from flint import fmpq, fmpq_mat, fmpz_mat
import vor_lib as V

Q0, Q1 = V.Q0, V.Q1


# ------------------------------------------------------------------ small exact helpers
def ell(F, v):
    return V.ellvec(F, V.vecK(F, v))


def dot(a, b):
    s = Q0
    for x, y in zip(a, b):
        if y:
            s += x * y
    return s


def nullspace_q(rows, n):
    """basis (list of fmpq lists) of {h in Q^n : r . h = 0 for all rows r}."""
    if not rows:
        return [[Q1 if i == j else Q0 for i in range(n)] for j in range(n)]
    R, rk = fmpq_mat(len(rows), n, [x for r in rows for x in r]).rref()
    piv = []
    for r in range(rk):
        piv.append(next(c for c in range(n) if R[r, c] != 0))
    out = []
    for f in range(n):
        if f in piv:
            continue
        h = [Q0] * n
        h[f] = Q1
        for r, c in enumerate(piv):
            h[c] = -R[r, f]
        out.append(h)
    return out


def solve_form(F, N, lines):
    """the unique a with a . ellvec(v) = 1 for all v in lines, or None if the system has rank < N^2."""
    n = N * N
    rows = [ell(F, v) for v in lines]
    if V.qrank(rows) < n:
        return None
    Aug = fmpq_mat(len(rows), n + 1, [x for r in rows for x in list(r) + [Q1]])
    R, rk = Aug.rref()
    a = [Q0] * n
    for r in range(rk):
        c = next(c for c in range(n + 1) if R[r, c] != 0)
        if c == n:
            return None
        a[c] = R[r, n]
    assert all(dot(a, r) == 1 for r in rows)
    return a


def min_vectors_red(F, N, a, C=Q1):
    """vor_lib.min_vectors(F, N, a, C) computed in an LLL-reduced basis (see the header): dict canonical line ->
    exact A[line] for all lines with A[line] <= C, or ('notpd', w) (w integral, standard coordinates, A[w] <= 0;
    the same witness as vor_lib.min_vectors).  Exact; LLL affects only the speed."""
    G = V.gram_Z(F, V.form_matrix(F, N, a))
    n = len(G)
    pd = V.short_vectors(G, Q0)          # exact LDL^T; ('notpd', w) iff some pivot <= 0
    if isinstance(pd, tuple):
        return pd
    assert pd == [], 'PD form with a nonzero vector of value <= 0'
    den = 1
    for r in G:
        for x in r:
            den = den * int(x.q) // math.gcd(den, int(x.q))
    ent = []
    for r in G:
        for x in r:
            y = x * den
            assert y.q == 1
            ent.append(int(y.p))
    Gi = fmpz_mat(n, n, ent)
    R, T = Gi.lll(transform=True, rep='gram', gram='exact')
    # rows of T = reduced basis vectors in standard coordinates: R = T Gi T^t, x = T^t y
    assert T.nrows() == n and T.ncols() == n and abs(T.det()) == 1, 'LLL transform not unimodular'
    assert T * Gi * T.transpose() == R, 'LLL: R != T Gi T^t'
    Gr = [[fmpq(int(R[i, j]), den) for j in range(n)] for i in range(n)]
    Tl = [[int(T[i, j]) for j in range(n)] for i in range(n)]
    res = V.short_vectors(Gr, C)
    assert not isinstance(res, tuple), 'reduced Gram not positive definite'
    d = {}
    for y, val in res:
        x = tuple(sum(Tl[i][j] * y[i] for i in range(n) if y[i]) for j in range(n))   # x = T^t y
        assert dot(a, ell(F, x)) == val, 'value changed under the LLL basis change'
        d[V.normalize(F, x)] = val
    return d


def exact_min(F, N, a):
    """(True, set of lines) if min A = 1 (attained); (False, reason) otherwise.  Exact Fincke-Pohst (min_vectors_red)."""
    res = min_vectors_red(F, N, a)
    if isinstance(res, tuple):
        return False, 'not positive definite'
    if not res:
        return False, 'min > 1'
    if any(val != 1 for val in res.values()):
        return False, 'min < 1'
    return True, set(res)


def flip(F, N, a, h, base):
    """exact Voronoi flip: t* = sup{t >= 0 : (a + t h)[w] >= 1 for all w != 0}; returns (t*, a + t* h, Min).
    Requires a[v] = 1 on 'base', h[v] = 0 on 'base', h >= 0 on the other minimal vectors, h not psd.
    Search: lo = largest t known with min(a + t h) >= 1 and no new tight vector, hi = smallest t known with
    a + t h not positive definite; t is doubled from 1/16 (or bisected towards hi); a PD form with vectors of
    value < 1 gives t := min over them of the t where they become tight (still PD, by convexity); a PD form with
    min 1 and a tight vector outside 'base' gives t = t*.  Every decision is an exact Fincke-Pohst."""
    lo, hi = Q0, None
    t = fmpq(1, 16)
    for _ in range(100000):
        b = [x + t * y for x, y in zip(a, h)]
        res = min_vectors_red(F, N, b)
        if isinstance(res, tuple):  # not positive definite
            hi = t
            t = (lo + t) / 2
            continue
        bad = [w for w, val in res.items() if val < 1]
        if bad:
            cands = []
            for w in bad:
                ew = ell(F, w)
                hv, av = dot(h, ew), dot(a, ew)
                assert hv < 0
                cands.append((av - 1) / (-hv))
            t = min(cands)
            assert t >= lo
            continue
        new = [w for w, val in res.items() if val == 1 and w not in base]
        if new:
            return t, b, set(res)
        lo = t
        t = 2 * t if hi is None else (t + hi) / 2
    raise RuntimeError('flip did not terminate')


def omat_inv(F, g):
    """inverse of g in GL_N(O) (exact, via K)."""
    N = len(g)
    Gk = [[F.toK(g[i][j]) for j in range(N)] for i in range(N)]
    Ik = V.kmat_inv(F, Gk)
    out = []
    for row in Ik:
        r = []
        for z in row:
            p = F.fromK(z)
            assert p is not None, 'inverse not integral'
            r.append(p)
        out.append(tuple(r))
    return tuple(out)


def act_form(F, N, a, ginv):
    """coordinates of g.A = g^{-*} A g^{-1}, given ginv = g^{-1} (O-matrix)."""
    A = V.form_matrix(F, N, a)
    Gi = [[F.toK(ginv[i][j]) for j in range(N)] for i in range(N)]
    B = V.kmat_mul(F, V.kmat_adj(F, Gi), V.kmat_mul(F, A, Gi))
    P = V.pairs(N)
    return [B[i][i][0] for i in range(N)] + [B[i][j][0] for i, j in P] + [B[i][j][1] for i, j in P]


def mat_key(g):
    return tuple(tuple(tuple(x) for x in row) for row in g)


# ------------------------------------------------------------------ driver output
def tspace_params(D):
    F = V.Field(D)
    return F.t, F.n


def write_namelist(path, N, D):
    S, P = tspace_params(D)
    with open(path, 'w') as fh:
        fh.write('&DATA\n arithmetic = "gmp"\n/\n\n&QUERIES\n/\n\n&HECKE\n/\n\n'
                 '&TSPACE\n TypeTspace = "ImagQuad"\n FileLinSpa = "unset.linspa"\n SuperMatMethod = "NotNeeded"\n'
                 ' ListComm = "Use_realimag"\n PtGroupMethod = "Trivial"\n FileListSubspaces = "unset"\n'
                 f' RealImagDim = {N}\n RealImagSum = {S}\n RealImagProd = {P}\n/\n')


def _parse_block(lines, i):
    """parse the text lines of one driver class block (from its 'CLASS i' line up to the next block)."""
    pos = 0

    def nxt():
        nonlocal pos
        while lines[pos].strip() == '':
            pos += 1
        s = lines[pos].split()
        pos += 1
        return s

    s = nxt(); assert s == ['CLASS', str(i)]
    s = nxt(); assert s[0] == 'GRPSIZE'; grp = int(s[1])
    s = nxt(); assert s[0] == 'MIN'
    s = nxt(); assert s[0] == 'GRAM'; d = int(s[1])
    for _ in range(d):
        nxt()
    s = nxt(); assert s[0] == 'SHV'; r, d2 = int(s[1]), int(s[2])
    shv = [tuple(int(x) for x in nxt()) for _ in range(r)]
    assert all(len(v) == d2 for v in shv)
    s = nxt(); assert s[0] == 'NADJ'
    adj = []
    for _ in range(int(s[1])):
        s = nxt(); assert s[0] == 'ADJ'
        j, k = int(s[1]), int(s[2])
        idx = [int(x) for x in s[3:]]
        assert len(idx) == k
        adj.append((j, idx))
    assert all(l.strip() == '' for l in lines[pos:]), f'class {i}: unexpected text after the class block'
    return {'grpsize': grp, 'shv': shv, 'adj': adj}


_CLASS_RE = re.compile(rb'^CLASS[ \t]+(\d+)[ \t]*$', re.M)
_END_RE = re.compile(rb'^END\b', re.M)


def scan_driver(data):
    """(ncl, offsets): byte offsets of the 'CLASS i' lines (i = 0..ncl-1) and of the final 'END' line (last entry)."""
    m = re.match(rb'\s*NCLASS[ \t]+(\d+)', data)
    assert m, 'driver output does not start with NCLASS'
    ncl = int(m.group(1))
    starts = [(int(x.group(1)), x.start()) for x in _CLASS_RE.finditer(data)]
    assert [k for k, _ in starts] == list(range(ncl)), 'CLASS lines are not 0..NCLASS-1 in order'
    e = _END_RE.search(data, starts[-1][1] if starts else 0)
    assert e, 'driver output has no END line'
    return ncl, [o for _, o in starts] + [e.start()]


def parse_driver(text):
    """parse the whole driver output (list of per-class dicts grpsize, shv, adj)."""
    data = text.encode() if isinstance(text, str) else text
    ncl, offs = scan_driver(data)
    return [_parse_block(data[offs[i]:offs[i + 1]].decode().split('\n'), i) for i in range(ncl)]


def pc_to_ours(F, row):
    N = len(row) // 2
    v = []
    for i in range(N):
        v += [row[i], row[N + i]]
    return V.normalize(F, tuple(v))


# ------------------------------------------------------------------ the library
class PerfectClass:
    def __init__(self, F, N, lines, a):
        self.F, self.N = F, N
        self.lines = list(lines)          # sorted canonical lines L_i
        self.index = {v: k for k, v in enumerate(self.lines)}
        self.a = a                        # form coordinates (fmpq), min 1, Min = lines
        self.cell = V.Cell(F, N, self.lines)
        self.stab = None                  # list of O-matrices
        self.perms = None                 # perms[h][k] = index of h.lines[k]
        self.facets = []                  # list of dicts: mask, nb_class, nb_g

    def compute_stab(self):
        F = self.F
        self.stab = V.find_isos(self.cell, self.cell)
        ident = tuple(tuple((1, 0) if i == j else (0, 0) for j in range(self.N)) for i in range(self.N))
        assert ident in self.stab
        self.perms = []
        for g in self.stab:
            self.perms.append(tuple(self.index[V.normalize(F, V.omat_apply(F, g, v))] for v in self.lines))
        self.set_inverses()

    def set_inverses(self):
        """stab_inv[k] = an index whose element inverts stab[k] on lines (up to a scalar unit, which acts trivially
        on lines and on forms); perm_reps = indices with pairwise distinct permutations (one per element of
        Stab(A_i) / units).  Checks: closed under inverses, |Stab| = |distinct perms| * |units|."""
        self._P = None
        pidx = {}
        for k, p in enumerate(self.perms):
            pidx.setdefault(p, k)
        assert len(pidx) * self.F.nu == len(self.perms), 'Stab is not (scalars) x (permutation group)'
        self.perm_reps = sorted(pidx.values())
        self.stab_inv = {}
        for k, p in enumerate(self.perms):
            inv = [0] * len(p)
            for x, y in enumerate(p):
                inv[y] = x
            self.stab_inv[k] = pidx[tuple(inv)]

    def mask(self, idxs):
        m = 0
        for k in idxs:
            m |= 1 << k
        return m

    def canon_subset(self, idxs):
        """(canonical sorted tuple, index h into stab with perms[h](idxs) = canonical): the lexicographically least
        sorted image of the index set under Stab(A_i).  Integer arrays only (numpy sort/lexsort), exact."""
        if self._P is None:
            self._P = np.array([self.perms[h] for h in self.perm_reps], dtype=np.int64)
        A = np.sort(self._P[:, list(idxs)], axis=1)
        best = np.lexsort(A.T[::-1])[0]
        return tuple(int(x) for x in A[best]), self.perm_reps[best]

    def expand_facets(self):
        """all facets of C_{L_i}: dict mask -> (orbit k, stab index h) with facet = h . facet_k; also per line
        the set of facet ids containing it."""
        self.all_facets = {}
        for k, f in enumerate(self.facets):
            idxs = [x for x in range(len(self.lines)) if f['mask'] >> x & 1]
            for h in self.perm_reps:
                p = self.perms[h]
                m = 0
                for x in idxs:
                    m |= 1 << p[x]
                if m not in self.all_facets:
                    self.all_facets[m] = (k, h)
                else:
                    assert self.all_facets[m][0] == k, 'two facet records in one Stab-orbit'
        self.facet_list = list(self.all_facets.items())
        self.by_line = [set() for _ in self.lines]
        for fid, (m, _) in enumerate(self.facet_list):
            x = m
            while x:
                b = x & -x
                self.by_line[b.bit_length() - 1].add(fid)
                x ^= b


def facet_normal(F, N, cls, idxs):
    """normal form H of the facet spanned by idxs (H[v]=0 there, H>0 on the other lines), or raise."""
    rows = [ell(F, cls.lines[k]) for k in idxs]
    ns = nullspace_q(rows, N * N)
    if len(ns) != 1:
        raise AssertionError(f'facet has rank {N*N-len(ns)}, expected {N*N-1}')
    h = ns[0]
    vals = [dot(h, ell(F, v)) for v in cls.lines]
    zero = {k for k, x in enumerate(vals) if x == 0}
    if zero != set(idxs):
        raise AssertionError('facet subset is not the full zero set of its normal')
    sg = {(x > 0) - (x < 0) for k, x in enumerate(vals) if k not in zero}
    if len(sg) != 1:
        raise AssertionError('facet normal has both signs on the cone: not a facet')
    if sg == {-1}:
        h = [-x for x in h]
    return h


# ------------------------------------------------------------------ stages: driver / verify / assemble
CLASS_FORMAT = 'perfect-library-class/1'
CLASS_KEYS = {'format', 'class', 'N', 'D', 'driver_sha256', 'rec', 'log', 'seconds'}
REC_KEYS = ['lines', 'form', 'stab_order', 'stab', 'facets', 'n_facets']


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for blk in iter(lambda: fh.read(1 << 20), b''):
            h.update(blk)
    return h.hexdigest()


def atomic_write_json(path, obj):
    tmp = f'{path}.tmp.{os.getpid()}'
    with open(tmp, 'w') as fh:
        json.dump(obj, fh)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def paths(N, D, workdir):
    raw = os.path.join(workdir, f'pf_N{N}_D{-D}.txt')
    return {'work': workdir, 'nml': os.path.join(workdir, f'pf_N{N}_D{-D}.nml'), 'raw': raw,
            'done': os.path.join(workdir, 'driver.done'), 'pid': os.path.join(workdir, 'driver.pid'),
            'classes': os.path.join(workdir, 'classes')}


def load_done(P):
    """driver.done contents if present and matching the .txt file, else None."""
    if not (os.path.exists(P['done']) and os.path.exists(P['raw'])):
        return None
    try:
        done = json.load(open(P['done']))
        if done['sha256'] == sha256_file(P['raw']):
            return done
    except (ValueError, KeyError, OSError):
        pass
    return None


def run_driver(N, D, driver, workdir, log=print):
    P = paths(N, D, workdir)
    os.makedirs(P['work'], exist_ok=True)
    done = load_done(P)
    if done is not None:
        log(f'driver: skipped, {P["raw"]} matches driver.done (sha256 {done["sha256"][:16]}..., {done["nclass"]} classes)')
        return done
    driver_exe = os.path.abspath(driver)      # the child runs with cwd=WORKDIR; the given path is what is logged/stored
    write_namelist(P['nml'], N, D)
    t0 = time.time()
    with open(P['raw'] + '.part', 'wb') as fo, open(P['raw'] + '.err', 'wb') as fe:
        pr = subprocess.Popen([driver_exe, os.path.basename(P['nml'])], stdout=fo, stderr=fe, cwd=P['work'])
        with open(P['pid'], 'w') as fh:
            fh.write(str(pr.pid) + '\n')
        rc = pr.wait()
    if os.path.exists(P['pid']):
        os.remove(P['pid'])
    if rc != 0:
        raise RuntimeError(f'driver exited with code {rc} (stdout kept in {P["raw"]}.part, stderr in {P["raw"]}.err)')
    os.replace(P['raw'] + '.part', P['raw'])
    seconds = time.time() - t0
    data = parse_driver(open(P['raw'], 'rb').read())
    done = {'seconds': seconds, 'sha256': sha256_file(P['raw']), 'nclass': len(data), 'driver': driver,
            'driver_sha256': sha256_file(driver_exe)}
    atomic_write_json(P['done'], done)
    log(f'driver: {seconds:.1f}s, {len(data)} classes')
    return done


class DriverData:
    """random access to the class blocks of the driver output (reads from the file on demand)."""

    def __init__(self, raw, offsets):
        self.raw, self.offs = raw, offsets
        self.ncl = len(offsets) - 1
        self.fh = None

    def block(self, i):
        if self.fh is None:
            self.fh = open(self.raw, 'rb')
        self.fh.seek(self.offs[i])
        txt = self.fh.read(self.offs[i + 1] - self.offs[i]).decode()
        return _parse_block(txt.split('\n'), i)

    def size_key(self, i):
        return self.offs[i + 1] - self.offs[i]


class ClassWork:
    """everything verified for one class i (what build used to do for class i); neighbour cells built on demand."""

    def __init__(self, F, N, dd, cache_size=128):
        self.F, self.N, self.dd = F, N, dd
        self.cells = OrderedDict()
        self.cache_size = cache_size

    def lines_of(self, d):
        return sorted({pc_to_ours(self.F, r) for r in d['shv']})

    def cell_of(self, j):
        """V.Cell of class j built from the driver data (the same construction as PerfectClass.cell)."""
        if j in self.cells:
            self.cells.move_to_end(j)
            return self.cells[j]
        cell = V.Cell(self.F, self.N, self.lines_of(self.dd.block(j)))
        self.cells[j] = cell
        if len(self.cells) > self.cache_size:
            self.cells.popitem(last=False)
        return cell

    def run(self, i):
        F, N = self.F, self.N
        t0 = time.time()
        logl = []
        d = self.dd.block(i)
        lines = self.lines_of(d)
        a = solve_form(F, N, lines)
        assert a is not None, f'class {i}: minimal vectors do not determine a form (not perfect)'
        ok, mn = exact_min(F, N, a)
        assert ok and mn == set(lines), f'class {i}: exact Min check failed ({mn if not ok else "set differs"})'
        c = PerfectClass(F, N, lines, a)
        t1 = time.time()
        c.compute_stab()
        assert len(c.stab) == d['grpsize'], f'class {i}: |Stab| {len(c.stab)} != polyhedral_common {d["grpsize"]}'
        logl.append(f'class {i}: {len(lines)} lines, |Stab| {len(c.stab)} [{time.time()-t1:.1f}s], {len(d["adj"])} facet orbits')
        seen = {}
        for j_pc, idx in d['adj']:
            assert 0 <= j_pc < self.dd.ncl, f'class {i}: neighbour index {j_pc} out of range'
            sub = sorted({c.index[pc_to_ours(F, d['shv'][x])] for x in idx})
            h = facet_normal(F, N, c, sub)
            key, _ = c.canon_subset(sub)
            assert key not in seen, f'class {i}: two facet records in one Stab-orbit'
            seen[key] = True
            t, b, mn = flip(F, N, c.a, h, set(c.lines[k] for k in sub))
            assert set(c.lines[k] for k in sub) <= mn and mn != set(c.lines)
            assert V.qrank([ell(F, v) for v in mn]) == N * N
            nb = V.Cell(F, N, sorted(mn))
            cj = c.cell if j_pc == i else self.cell_of(j_pc)
            g = V.find_isos(cj, nb, first_only=True)
            assert g, f'class {i}: neighbour not equivalent to class {j_pc} given by polyhedral_common'
            c.facets.append({'mask': c.mask(sub), 'subset': sub, 'nb_class': j_pc, 'nb_g': g[0]})
        c.expand_facets()
        logl.append(f'class {i}: {len(c.facets)} facet orbits, {len(c.all_facets)} facets')
        rec = {'lines': [list(v) for v in c.lines], 'form': [str(x) for x in c.a],
               'stab_order': len(c.stab), 'stab': [mat_key(g) for g in c.stab],
               'facets': [{'subset': f['subset'], 'nb_class': f['nb_class'], 'nb_g': mat_key(f['nb_g'])}
                          for f in c.facets],
               'n_facets': len(c.all_facets)}
        return rec, logl, time.time() - t0


def ckpt_path(P, i):
    return os.path.join(P['classes'], f'c{i:06d}.json')


def read_ckpt(path, N, D, i, sha):
    """the checkpoint dict if it is valid for class i and driver output sha, else None."""
    try:
        with open(path) as fh:
            ck = json.load(fh)
        if (isinstance(ck, dict) and set(ck) == CLASS_KEYS and ck['format'] == CLASS_FORMAT and ck['class'] == i
                and ck['N'] == N and ck['D'] == D and ck['driver_sha256'] == sha
                and isinstance(ck['rec'], dict) and list(ck['rec']) == REC_KEYS and isinstance(ck['log'], list)):
            return ck
    except (ValueError, OSError):
        pass
    return None


_W = {}


def _worker_init(N, D, raw, offsets, sha, workdir):
    F = V.Field(D)
    _W.update(N=N, D=D, sha=sha, P=paths(N, D, workdir), F=F,
              cw=ClassWork(F, N, DriverData(raw, offsets)))


def _worker(i):
    try:
        P, N, D, sha = _W['P'], _W['N'], _W['D'], _W['sha']
        path = ckpt_path(P, i)
        if read_ckpt(path, N, D, i, sha) is not None:
            return i, 'skip', []
        rec, logl, secs = _W['cw'].run(i)
        atomic_write_json(path, {'format': CLASS_FORMAT, 'class': i, 'N': N, 'D': D, 'driver_sha256': sha,
                                 'rec': rec, 'log': logl, 'seconds': round(secs, 1)})
        return i, 'done', logl
    except BaseException as e:
        import traceback
        raise RuntimeError(f'class {i} failed: {type(e).__name__}: {e}\n{traceback.format_exc()}') from None


def ts():
    return time.strftime('%Y-%m-%d %H:%M:%S')


def run_verify(N, D, workdir, jobs=1, log=print, progress_every=60.0):
    P = paths(N, D, workdir)
    done = load_done(P)
    if done is None:
        raise RuntimeError('driver.done missing or does not match the driver output; run the driver stage first')
    sha = done['sha256']
    data = open(P['raw'], 'rb').read()
    ncl, offs = scan_driver(data)
    assert ncl == done['nclass']
    # processing order: largest classes first (facet records times lines ~ block size)
    order = sorted(range(ncl), key=lambda i: -(offs[i + 1] - offs[i]))
    del data
    os.makedirs(P['classes'], exist_ok=True)
    args = (N, D, P['raw'], offs, sha, P['work'])
    t0 = time.time()
    ndone = nskip = 0
    nxt_report = t0 + progress_every

    def report(final=False):
        el = time.time() - t0
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
        sys.stderr.write(f'{ts()} verify {"FINAL " if final else ""}{ndone + nskip}/{ncl} classes '
                         f'({nskip} skipped), {(ndone + nskip) / max(el, 1e-9):.2f} classes/s, '
                         f'main max RSS {rss:.0f} MB, {el:.0f}s\n')
        sys.stderr.flush()

    if jobs <= 1:
        _worker_init(*args)
        it = iter(map(_worker, order))
        pool = None
    else:
        ctx = multiprocessing.get_context('forkserver')
        pool = ctx.Pool(jobs, initializer=_worker_init, initargs=args)
        it = pool.imap_unordered(_worker, order, chunksize=1)
    try:
        while True:
            try:
                i, st, logl = next(it) if pool is None else it.next(timeout=progress_every)
            except StopIteration:
                break
            except multiprocessing.TimeoutError:
                report()
                continue
            if st == 'skip':
                nskip += 1
            else:
                ndone += 1
                for l in logl:
                    log(l)
            if time.time() >= nxt_report:
                report()
                nxt_report = time.time() + progress_every
    except BaseException as e:
        if pool is not None:
            pool.terminate()
        sys.stderr.write(f'{ts()} verify FAILED: {e}\n')
        raise
    if pool is not None:
        pool.close()
        pool.join()
    report(final=True)
    sys.stderr.write(f'FINAL: verify N={N} D={D}: {ncl} classes ok ({ndone} computed, {nskip} from checkpoints)\n')
    return ncl


def run_assemble(N, D, workdir, out_path, log=print):
    P = paths(N, D, workdir)
    done = load_done(P)
    if done is None:
        raise RuntimeError('driver.done missing or does not match the driver output')
    sha = done['sha256']
    recs = []
    for i in range(done['nclass']):
        ck = read_ckpt(ckpt_path(P, i), N, D, i, sha)
        if ck is None:
            raise RuntimeError(f'class {i}: checkpoint missing or invalid; run verify')
        recs.append(ck['rec'])
    lib = {'format': 'perfect-library/1', 'N': N, 'D': D,
           'source': {'program': 'pc_perfect_facets', 'driver_seconds': round(done['seconds'], 1)},
           'classes': recs}
    with open(out_path, 'w') as fh:
        json.dump(lib, fh)
    log(f'wrote {out_path}: {len(recs)} classes')
    return lib


def build(N, D, driver, out_path, workdir, log=print):
    """driver stage, verify with one job, assemble."""
    t0 = time.time()
    run_driver(N, D, driver, workdir, log=log)
    run_verify(N, D, workdir, jobs=1, log=log)
    lib = run_assemble(N, D, workdir, out_path, log=log)
    log(f'build done [{time.time()-t0:.1f}s]')
    return lib


# ------------------------------------------------------------------ V5: distinctness of the classes (optional)
def kdet(F, M):
    """determinant of a square K-matrix (list of lists of K elements), exact Gaussian elimination."""
    n = len(M)
    M = [row[:] for row in M]
    det = (Q1, Q0)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != (Q0, Q0)), None)
        if p is None:
            return (Q0, Q0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            det = (-det[0], -det[1])
        det = F.kmul(det, M[c][c])
        inv = F.kinv(M[c][c])
        for r in range(c + 1, n):
            if M[r][c] != (Q0, Q0):
                f = F.kmul(M[r][c], inv)
                M[r] = [F.ksub(M[r][k], F.kmul(f, M[c][k])) for k in range(n)]
    return det


def class_invariants(F, N, rec, cls):
    """exact invariants of one library class under GL_N(O), independent of the class numbering.
    det of the Hermitian form is a rational number; for g in GL_N(O), det(g.A) = det(A) / (det g conj(det g))
    = det(A) because units of O have norm 1 (Euclidean imaginary quadratic rings: units +-1 etc.).  The facet-orbit
    sizes are the numbers of facets of C_{L_i} in the Stab-orbits of the facet records."""
    a = [fmpq(Fraction(x).numerator, Fraction(x).denominator) for x in rec['form']]
    dt = kdet(F, V.form_matrix(F, N, a))
    assert dt[1] == 0, 'Hermitian determinant is not rational'
    sizes = sorted(sum(1 for (k, _) in cls.all_facets.values() if k == kk) for kk in range(len(cls.facets)))
    return (len(rec['lines']), rec['stab_order'], rec['n_facets'], tuple(sizes), str(dt[0]))


_DW = {}


def _distinct_init(path):
    lib = json.load(open(path))
    _DW['F'], _DW['N'] = V.Field(lib['D']), lib['N']
    _DW['lines'] = [[tuple(v) for v in r['lines']] for r in lib['classes']]
    _DW['cells'] = OrderedDict()


def _dcell(i):
    cs = _DW['cells']
    if i in cs:
        cs.move_to_end(i)
        return cs[i]
    cs[i] = V.Cell(_DW['F'], _DW['N'], _DW['lines'][i])
    if len(cs) > 64:
        cs.popitem(last=False)
    return cs[i]


def _distinct_task(task):
    a, bs = task
    try:
        eq = []
        for b in bs:
            if V.find_isos(_dcell(a), _dcell(b), first_only=True):
                eq.append((a, b))
        return len(bs), eq
    except BaseException as e:
        raise RuntimeError(f'pair test with class {a} failed: {type(e).__name__}: {e}') from None


def run_distinct(lib_path, jobs=1, report_only=False, out=None, log=print):
    t0 = time.time()
    F, N, D, classes = load(lib_path, verify=False)
    lib = json.load(open(lib_path))
    buckets = {}
    for i, (rec, c) in enumerate(zip(lib['classes'], classes)):
        buckets.setdefault(class_invariants(F, N, rec, c), []).append(i)
    del classes
    sizes = sorted((len(b) for b in buckets.values()), reverse=True)
    npairs = sum(s * (s - 1) // 2 for s in sizes)
    rep = {'library': os.path.basename(lib_path), 'N': N, 'D': D, 'classes': len(lib['classes']),
           'buckets': len(buckets), 'largest_bucket': sizes[0] if sizes else 0, 'pairs_to_test': npairs,
           'bucket_size_histogram': {str(s): sizes.count(s) for s in sorted(set(sizes))},
           'invariants_seconds': round(time.time() - t0, 1)}
    log(f'distinct: {rep["classes"]} classes, {rep["buckets"]} buckets, largest {rep["largest_bucket"]}, '
        f'{npairs} pairs to test [{rep["invariants_seconds"]}s]')
    ok = True
    if not report_only:
        tasks = [(a, b[k + 1:]) for b in buckets.values() if len(b) > 1 for k, a in enumerate(b[:-1])]
        tasks.sort(key=lambda t: -len(t[1]))
        equiv, tested = [], 0
        if jobs <= 1:
            _distinct_init(lib_path)
            results = map(_distinct_task, tasks)
            pool = None
        else:
            pool = multiprocessing.get_context('forkserver').Pool(jobs, initializer=_distinct_init, initargs=(lib_path,))
            results = pool.imap_unordered(_distinct_task, tasks, chunksize=1)
        try:
            for n, eq in results:
                tested += n
                equiv += eq
        except BaseException:
            if pool is not None:
                pool.terminate()
            raise
        if pool is not None:
            pool.close()
            pool.join()
        ok = not equiv
        rep.update({'pairs_tested': tested, 'equivalent_pairs': equiv, 'result': 'OK' if ok else 'FAIL'})
        log(f'distinct: {tested} pairs tested, equivalent pairs: {equiv} -> {"OK" if ok else "FAIL"}')
    rep['seconds'] = round(time.time() - t0, 1)
    if out:
        atomic_write_json(out, rep)
    return ok, rep


def load(path, verify=True, log=None):
    """load a library.  verify=True re-checks (V1) for every class, det in units for every stored element of
    'stab', closure of 'stab' under inverses on lines (completeness of 'stab' is not re-proved here: it was computed
    by exhaustive find_isos in build), (V3) for every facet record, and that e L_j contains the facet and differs
    from L_i for every neighbour record."""
    lib = json.load(open(path))
    N, D = lib['N'], lib['D']
    F = V.Field(D)
    classes = []
    for i, rec in enumerate(lib['classes']):
        lines = [tuple(v) for v in rec['lines']]
        a = [fmpq(Fraction(x).numerator, Fraction(x).denominator) for x in rec['form']]
        c = PerfectClass(F, N, lines, a)
        c.stab = [tuple(tuple(tuple(x) for x in row) for row in g) for g in rec['stab']]
        c.perms = [tuple(c.index[V.normalize(F, V.omat_apply(F, g, v))] for v in c.lines) for g in c.stab]
        c.set_inverses()   # closure under inverses (KeyError otherwise)
        for f in rec['facets']:
            c.facets.append({'mask': c.mask(f['subset']), 'subset': f['subset'], 'nb_class': f['nb_class'],
                             'nb_g': tuple(tuple(tuple(x) for x in row) for row in f['nb_g'])})
        classes.append(c)
    if verify:
        for i, c in enumerate(classes):
            ok, mn = exact_min(F, N, c.a)
            assert ok and mn == set(c.lines), f'class {i}: Min check failed'
            for g in c.stab:
                assert F.onorm(V.omat_det(F, g)) == 1
            for f in c.facets:
                facet_normal(F, N, c, f['subset'])
                j, e = f['nb_class'], f['nb_g']
                img = {V.normalize(F, V.omat_apply(F, e, v)) for v in classes[j].lines}
                assert {c.lines[k] for k in f['subset']} <= img and img != set(c.lines)
                assert F.onorm(V.omat_det(F, e)) == 1
    for c in classes:
        c.expand_facets()
        c.nb_inv = [omat_inv(F, f['nb_g']) for f in c.facets]
    if log:
        log(f'library N={N} D={D}: ' + ', '.join(f'{len(c.lines)} lines/|Stab| {len(c.stab)}/{len(c.facets)} orbits/'
                                                  f'{len(c.all_facets)} facets' for c in classes))
    return F, N, D, classes


def _opt(args, name, default=None, conv=str):
    return conv(args[args.index(name) + 1]) if name in args else default


if __name__ == '__main__':
    cmd, args = sys.argv[1], sys.argv[2:]
    try:
        if cmd == 'build':
            N, D, drv, out = int(args[0]), int(args[1]), args[2], args[3]
            wd = _opt(args, '--workdir', os.path.dirname(out) or '.')
            build(N, D, drv, out, wd)
        elif cmd == 'driver':
            run_driver(int(args[0]), int(args[1]), args[2], args[3])
        elif cmd == 'verify':
            run_verify(int(args[0]), int(args[1]), args[2], jobs=_opt(args, '--jobs', 1, int))
        elif cmd == 'assemble':
            run_assemble(int(args[0]), int(args[1]), args[2], args[3])
        elif cmd == 'check':
            t0 = time.time()
            load(args[0], verify=True, log=print)
            print(f'OK [{time.time()-t0:.1f}s]')
        elif cmd == 'distinct':
            ok, _ = run_distinct(args[0], jobs=_opt(args, '--jobs', 1, int), report_only='--report-only' in args,
                                 out=_opt(args, '--out'))
            sys.exit(0 if ok else 1)
        else:
            sys.exit(f'unknown command {cmd}')
    except SystemExit:
        raise
    except BaseException as e:
        sys.stderr.write(f'{ts()} {cmd} FAILED: {e}\n')
        sys.exit(1)
