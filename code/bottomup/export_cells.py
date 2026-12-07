"""export_cells.py -- export the cells, facets, transports and orientation data of a Voronoi complex run.
Notation: D discriminant (paper: d = -2,-7,-11 for D = -8,-7,-11), rank N (paper n), cell dimension n (paper k); see paper's notation table.

Purpose: re-run stage 3 (classification up to Gamma = GL_N(O), stabilisers, cone facets, transports, boundary
coefficients; functions of vor_complex.py) and write, per cell, the data needed by an exact certificate checker:
canonical lines, the orientation basis, per character a non-orientability witness or the stabiliser generators,
every facet of the cone (line subset + representative + transport gamma, or non-WR), the interior form.
Optionally builds a cycle/cocycle certificate (same selection as h5_certificate.py) in the certificate format
'gl-voronoi-cert/pub1' (code/certificate/FORMAT.md).  Self-checks recompute everything decisive with an own exact implementation (below).

Usage:
  python3 export_cells.py SRC [--json REF_JSON] [--out OUT.json.gz] [--source stage2|json] [--D D]
                              [--iso-limit K] [--check-min] [--cert CHI DEGREE CERT_OUT.json [--cert-select SEL]]
                              [--restricted --cert-select SEL [--jobs J] [--work DIR] [--chunk K]]
  SRC = an OUTDIR of vor_pipeline.py (checkpoint folder stage2/, final JSON vor_N4_D*_dim3-6.json), or the JSON
  written by vor_complex.dump_json (e.g. run_gates.py output).  REF_JSON defaults to the unique vor_N*_D*.json in
  SRC.  OUT defaults to cells_N{N}_D{|D|}.json.gz next to REF_JSON (or in OUTDIR).
  --source stage2: classification input = all certified faces of the stage-2 checkpoints (both checkpoint
     layouts: stage2/chunk_*.json and stage2/cls/k*.json), with the representatives of REF_JSON placed first, so
     that the classification reproduces REF_JSON's representatives and indices exactly (checked: same lines at
     every index, no extra class, every representative occurs among the stage-2 faces).
  --source json (default if there is no stage2/): classification input = the representatives of REF_JSON.
  --check-min: also verify every interior form exactly (vor_lib.min_vectors: min = 1, Min = lines).
  --cert: write a certificate for the class in H_DEGREE(Vor; CHI) (CHI = character name, e.g. det).
  --cert-select SEL_JSON: with --cert, take the cycle z and cocycle phi from a selection file of sparse_cert.py
     (sparse exact selection, for complexes too large for dense nullspaces); checked exactly against the
     recomputed coefficients before use.  Without it the dense selection of h5_certificate.py is used.
  --restricted: (needs --cert and --cert-select; REF_JSON as a file or the unique JSON in SRC, plain or .gz) export
     only the cells the certificate contains (supp z, supp phi, rho = (n+1)-cells whose stored faces meet supp phi,
     facet representatives of the cells of supp z and rho), streaming the JSON, with --jobs J forked workers; the
     output file is byte-identical to the default mode's certificate (gzip if CERT_OUT ends in .gz).  No
     classification and no OUT file.  Finished chunks live in --work DIR (default CERT_OUT.work), progress.txt
     there; rerun the same command to resume.  Differences and what is trusted from REF_JSON: see the comment
     block "restricted mode" below.

CORRESPONDENCE OF CONVENTIONS (vor_lib / vor_complex  ->  certificate format gl-voronoi-cert/pub1)
 * Certificate keys (cert/pub1): top level format, n (rank), ring {d} (d squarefree: D = d if d = 1 mod 4, D = 4d
   otherwise, so D = -8 is written d = -2; the internal data keep D), chi ("trivial" / "det"), k (cell dimension), cells,
   z, phi, R (the (k+1)-cells), perfect_forms [{form, min_vectors}], star_shards, producer.
 * Ring.  vor_lib.Field: O = Z[w], w = (1+sqrt m)/2 (D = 1 mod 4, m = D) or w = sqrt m (m = D/4), w^2 = t w - n.
   Format: w^2 = t w - s with t^2 - 4s = D.  Same w, s = Field.n (asserted).  An O-element (x, y) = x + y w is
   the same integer pair in both; vectors (x1,y1,...,xN,yN) identical.
 * Lines (cert key 'min_vectors').  vor_lib.normalize = lexicographically largest unit multiple = format's canonical representative;
   Cell.vecs = sorted tuple of these.  Exported 'lines' = Cell.vecs (indices of 'subset', 'basis' refer to it).
 * Orientation basis.  Cell.bas = indices of the first linearly independent q(v) in line order (greedy,
   vor_lib.lin_indep_subset); exported as 'basis'.  All coefficients of the existing JSON ('faces') and of the
   cycle/cocycle are with respect to the orientation q(lines[basis[0]]), ..., q(lines[basis[r-1]]).
 * Transport.  In vor_complex.boundaries a facet with line set S = lines(Z) is matched by
   vor_lib.find_isos(tau_j, facet): gamma with gamma . lines(tau_j) = S, gamma acting on column vectors
   (vor_lib.omat_apply: (gamma v)_i = sum_j gamma_ij v_j), stored as N rows of O-pairs.  This is the format's MAT
   and column action: exported as is (no transpose).  The first element found (isos[0]) is exported.
 * Sign rule.  vor_complex.boundaries: coefficient of tau_j for this facet = chi(gamma) * sign det, in the
   basis bas_sigma, of (q(p), gamma . q(lines_tau[bas_tau])), p = first line of sigma not in Z (inward vector
   first).  Identical to the format's c(rho; S, tau_0, gamma).  The per-facet value of vor_complex is kept in
   the cells export OUT ('producer_coeff', per character; 0 = 'transport dependent among the tried
   isomorphisms', which happens only if sigma or tau_j is not chi-orientable; such zeros are omitted) and
   compared with the own recomputation by the self-checks; it is not part of the certificate.
 * Orientation character.  vor_lib.or_sign(c, g) = sign det of g on span q(M) in the basis bas = format's
   or_sigma(g).  'contributes'[chi] (vor_complex.stabilisers: or*chi = +1 on the generators Cell.gens of the
   full stabiliser find_isos(c, c)) = format's chi-orientable.  Witness = a generator with or*chi = -1; the
   certificate carries only the witness (of a non-chi-orientable cell), never a 'claimed' entry or generators.
 * Characters: chi = det^k, names triv (k=0), det (k=1), det3 (k=3), as in vor_pipeline/run_gates.
 * Hermitian coordinates.  vor_lib: (A_11..A_NN; s_ij; t_ij), A_ij = s_ij + t_ij sqrt m; format's HERM uses
   K-pairs [a, b] = a + b w: sqrt m = 2w - 1 (D = 1 mod 4) gives [s - t, 2t], sqrt m = w gives [s, t];
   A_ji = conj(A_ij).  Real coordinates of q(v) differ between the two (vor_lib: sqrt m basis; own checks here:
   w basis); all signs are change-of-basis signs inside one subspace, hence coordinate independent.
 * Certificate cell record (cert/pub1, cert_cell_rec): dim, min_vectors (= lines), orientation (= basis), form
   (= interior_form) on every cell; vanishing_witness (flat; = the witness) only if the cell is not chi-orientable;
   stabiliser_order only on the cells of supp phi; facet_pairs [{tau0, g}] (= facets [{rep, gamma}]; one per WR facet, no non-WR facets, no line subsets) only on cells of supp z and rho that
   have no witness.  A cell is exported only if referenced (z, phi, rho, or rep of a facet record of a cell that
   keeps its facets).  'producer' (free form, ignored by the checker) carries 'star_weights' = for every id of
   supp phi the star weight w = sum over the (n+1)-orbits rho having it as a facet representative of
   |Stab sigma| / |Stab rho| (exact fraction as a string; used by export_stars.py only to balance shards).
 * Degree: Voronoi degree n <-> Steinberg homology H_n(V^chi) = H_{n-N+1}(GL_N(O); St (x) Q_chi) (DGGHSY Thm 3.7 and Borel-Serre duality for chi = 1; assumed for chi != 1).

SELF-CHECKS (own exact integer/Fraction arithmetic in this file, independent of vor_lib's coordinates)
 lines canonical and distinct, 'basis' a basis of span q(lines), dim = rank - 1; per facet: rank q(S) = r - 1 and
 all p outside S give the same nonzero sign (S is a facet), nonWR <=> S does not span K^N, gamma in GL_N(O),
 gamma . lines(rep) = lines(S) as sets of lines, dim rep = dim - 1; necessary completeness (>= r facets, every
 line in >= r - 1 of them); coefficients recomputed with the format's rule, compared with the per-facet
 producer value and, summed per (cell, rep), with the aggregated 'faces' of REF_JSON and of this re-run on all
 pairs of chi-orientable cells; witnesses: g . L = L and or(g) chi(g) = -1; claimed: every stabiliser generator
 has or chi = +1; stabiliser orders and 'contributes' equal REF_JSON; interior form A Hermitian with A[v] = 1 on
 every line (checks the coordinate conversion).  Any failure raises (exit code != 0).
"""
import sys, os, json, gzip, glob, time, argparse
from fractions import Fraction
from flint import fmpq, fmpz_mat
import vor_lib as V
import vor_complex as VC

CHAR_POW = {'triv': 0, 'det': 1, 'det3': 3}


def chars_default(D):
    return {-3: [('triv', 0), ('det3', 3)], -4: [('triv', 0)]}.get(D, [('triv', 0), ('det', 1)])


def log(msg):
    print(time.strftime('%H:%M:%S ') + msg, flush=True)


def s2q(s):
    a, _, b = str(s).partition('/')
    return fmpq(int(a), int(b) if b else 1)


# ================================================================ own exact arithmetic (format conventions)
class Ring:
    """O = Z[w], w^2 = t w - s; elements (x, y) = x + y w (ints or Fractions)."""

    def __init__(self, D, N):
        self.D, self.N = D, N
        self.t = 1 if D % 4 == 1 else 0
        self.s = (self.t * self.t - D) // 4
        assert self.t * self.t - 4 * self.s == D
        self.units = [(x, y) for x in (-1, 0, 1) for y in (-1, 0, 1) if self.norm((x, y)) == 1]

    def mul(self, a, b):
        return (a[0] * b[0] - self.s * a[1] * b[1], a[0] * b[1] + a[1] * b[0] + self.t * a[1] * b[1])

    def conj(self, a):
        return (a[0] + self.t * a[1], -a[1])

    def norm(self, a):
        return a[0] * a[0] + self.t * a[0] * a[1] + self.s * a[1] * a[1]

    def det(self, g):
        if len(g) == 1:
            return tuple(g[0][0])
        tot = (0, 0)
        for j in range(len(g)):
            m = self.mul(tuple(g[0][j]), self.det([r[:j] + r[j + 1:] for r in g[1:]]))
            tot = (tot[0] + m[0], tot[1] + m[1]) if j % 2 == 0 else (tot[0] - m[0], tot[1] - m[1])
        return tot

    def chi(self, g, k):
        d = self.det(g)
        assert self.norm(d) == 1, ('det not a unit', g, d)
        p = (1, 0)
        for _ in range(k):
            p = self.mul(p, d)
        assert p in ((1, 0), (-1, 0)), ('chi not +-1', d, k)
        return p[0]

    def apply(self, g, v):
        out = []
        for i in range(self.N):
            a = (0, 0)
            for j in range(self.N):
                m = self.mul(tuple(g[i][j]), (v[2 * j], v[2 * j + 1]))
                a = (a[0] + m[0], a[1] + m[1])
            out += a
        return out

    def line(self, v):
        best = None
        for u in self.units:
            w = []
            for i in range(self.N):
                w += self.mul(u, (v[2 * i], v[2 * i + 1]))
            if best is None or w > best:
                best = w
        return tuple(best)

    def q(self, v):  # (N(v_i))_i, then v_i conj(v_j) = a + b w for i < j: (a, b)
        c = [(v[2 * i], v[2 * i + 1]) for i in range(self.N)]
        out = [self.norm(x) for x in c]
        for i in range(self.N):
            for j in range(i + 1, self.N):
                out += self.mul(c[i], self.conj(c[j]))
        return out

    def spans(self, lines):  # K-span of lines = K^N  <=>  Q-rank of {v, w v} = 2N
        rows = []
        for v in lines:
            rows.append(list(v))
            wv = []
            for i in range(self.N):
                wv += self.mul((0, 1), (v[2 * i], v[2 * i + 1]))
            rows.append(wv)
        return echelon(rows)[0] == 2 * self.N

    def herm_value(self, A, v):  # v^* A v for A given as N x N K-pairs (Fractions) in the w basis
        c = [(Fraction(v[2 * i]), Fraction(v[2 * i + 1])) for i in range(self.N)]
        tot = (Fraction(0), Fraction(0))
        for i in range(self.N):
            for j in range(self.N):
                m = self.mul(self.mul(self.conj(c[i]), A[i][j]), c[j])
                tot = (tot[0] + m[0], tot[1] + m[1])
        return tot


def echelon(rows):
    """(rank, pivot columns) over Q."""
    m = [[Fraction(x) for x in r] for r in rows]
    piv, r = [], 0
    for c in range(len(m[0]) if m else 0):
        p = next((i for i in range(r, len(m)) if m[i][c] != 0), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        for i in range(r + 1, len(m)):
            if m[i][c] != 0:
                f = m[i][c] / m[r][c]
                m[i] = [m[i][j] - f * m[r][j] for j in range(len(m[0]))]
        piv.append(c)
        r += 1
    return r, piv


def idet(M):
    """determinant of a square integer matrix (Bareiss, exact)."""
    M = [list(r) for r in M]
    n, sgn, prev = len(M), 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            p = next((i for i in range(k + 1, n) if M[i][k] != 0), None)
            if p is None:
                return 0
            M[k], M[p] = M[p], M[k]
            sgn = -sgn
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sgn * M[n - 1][n - 1] if n else 1


def sgn(x):
    return (x > 0) - (x < 0)


class OwnCell:
    """exported cell record re-read with own arithmetic."""

    def __init__(self, R, rec):
        self.R, self.rec = R, rec
        self.lines = [tuple(v) for v in rec['lines']]
        self.q = [R.q(v) for v in self.lines]
        self.rank = echelon(self.q)[0]
        self.bvec = [self.q[i] for i in rec['basis']]
        r, self.piv = echelon(self.bvec)
        assert r == self.rank == len(rec['basis']) == rec['dim'] + 1, 'basis / dim'
        assert all(R.line(v) == v for v in self.lines) and len(set(self.lines)) == len(self.lines), 'lines'
        self.bsign = sgn(idet([[x[c] for c in self.piv] for x in self.bvec]))
        self.lset = set(self.lines)

    def sd(self, xs):
        return sgn(idet([[x[c] for c in self.piv] for x in xs])) * self.bsign

    def image(self, g):
        return {self.R.line(self.R.apply(g, v)) for v in self.lines}

    def orient(self, g):
        return self.sd([self.R.q(self.R.apply(g, self.lines[i])) for i in self.rec['basis']])


# ================================================================ conversions
def herm_from_point(F, N, a):
    """vor_lib coordinates (A_ii; s_ij; t_ij), A_ij = s + t sqrt m  ->  N x N of [a, b] strings (a + b w)."""
    P = V.pairs(N)
    A = [[None] * N for _ in range(N)]
    for i in range(N):
        A[i][i] = (Fraction(str(a[i])), Fraction(0))
    for k, (i, j) in enumerate(P):
        s, t = Fraction(str(a[N + k])), Fraction(str(a[N + len(P) + k]))
        if F.D % 4 == 1:
            A[i][j], A[j][i] = (s - t, 2 * t), (s + t, -2 * t)
        else:
            A[i][j], A[j][i] = (s, t), (s, -t)
    return A


def herm_str(A):
    return [[[str(z[0]), str(z[1])] for z in row] for row in A]


def mat_out(g):
    return [[list(z) for z in row] for row in g]


# ================================================================ inputs
def find_ref_json(path):
    if os.path.isfile(path):
        return path
    c = sorted(glob.glob(os.path.join(path, 'vor_N*_D*.json')))
    c = [x for x in c if not x.endswith('.digest.json')]
    return c[0] if len(c) == 1 else None


def load_stage2(outdir):
    """certified faces of the stage-2 checkpoints, in class order: (frozenset lines, point, wdim) list;
    all layouts (old: chunk_*.json lists and per-class cls/c<chunk>_<pos>.json of unfinished chunks;
    new: cls/k<index>.json per class); duplicates of a class (same key) are read once."""
    s2 = os.path.join(outdir, 'stage2')
    recs = {}
    for p in sorted(glob.glob(os.path.join(s2, 'chunk_*.json'))):
        c = int(os.path.basename(p)[6:11])
        for i, r in enumerate(json.load(open(p))):
            recs[('a', c, i)] = r
    for p in sorted(glob.glob(os.path.join(s2, 'cls', 'c*_*.json'))):
        c, i = (int(x) for x in os.path.basename(p)[1:-5].split('_'))
        recs.setdefault(('a', c, i), json.load(open(p)))
    for p in sorted(glob.glob(os.path.join(s2, 'cls', 'k*.json'))):
        recs[('b', int(os.path.basename(p)[1:-5]), 0)] = json.load(open(p))
    seen, raw, und = set(), [], 0
    for k in sorted(recs):
        r = recs[k]
        if r['key'] in seen:
            continue
        seen.add(r['key'])
        und += 'undecided' in r
        for M, pt, d in r['cells']:
            raw.append((frozenset(tuple(v) for v in M), [s2q(z) for z in pt], d))
    return raw, len(seen), und


# ================================================================ main export
def run_stage3(F, N, raw, chars, iso_limit):
    t = time.time()
    bydim = VC.classify(F, N, raw)
    log(f'classify: {dict((d, len(bydim[d])) for d in sorted(bydim))} [{time.time()-t:.0f}s]')
    t = time.time()
    VC.stabilisers(F, bydim, chars)
    log(f'stabilisers [{time.time()-t:.0f}s]')
    t = time.time()
    VC.boundaries(F, N, bydim, chars, iso_limit=iso_limit, record=True)
    for d, lst in bydim.items():       # lowest dimension of the list: facets computed here, must all be non-WR
        if d - 1 in bydim:
            continue
        for c in lst:
            rays = VC.cone_facets([c.coords(q) for q in c.q])
            c.facet_records = []
            for f, Z in rays:
                sub = [c.vecs[i] for i in sorted(Z)]
                assert not V.spans_K(F, N, sub), ('spanning facet below the listed dimensions', d)
                c.facet_records.append((sorted(Z), None, None, None))
    log(f'boundaries + facet records [{time.time()-t:.0f}s]')
    return bydim


def make_record(F, N, chars, d, i, c, facet_records):
    """export record of one cell (c: Cell with stabiliser data set).  facet_records = None: no 'facets' entry."""
    orient = {}
    for name, k in chars:
        if c.contrib[name]:
            orient[name] = {'claimed': 'chi-orientable', 'stab_gens': [mat_out(g) for g in c.gens],
                            'stab_order': len(c.stab)}
        else:
            g = next(g for g in c.gens if c.or_all[g] * F.unit_pow_sign(c.det_all[g], k) == -1)
            orient[name] = {'witness': mat_out(g), 'stab_order': len(c.stab)}
    rec = {'dim': d, 'index': i, 'lines': [list(v) for v in c.vecs], 'basis': list(c.bas),
           'orientability': orient}
    if facet_records is not None:
        facets = []
        for Z, j, g, coef in facet_records:
            if j is None:
                facets.append({'subset': Z, 'nonWR': True})
            else:
                fr = {'subset': Z, 'rep': f'd{d-1}_{j}', 'gamma': mat_out(g)}
                pc = {n: v for n, v in coef.items() if v}
                if pc:
                    fr['producer_coeff'] = pc
                facets.append(fr)
        rec['facets'] = facets
    if c.point is not None:
        rec['interior_form'] = herm_str(herm_from_point(F, N, c.point))
    return rec


def build_export(F, R, N, bydim, chars, iso_limit, source):
    cells = {}
    for d in sorted(bydim):
        for i, c in enumerate(bydim[d]):
            cells[f'd{d}_{i}'] = make_record(F, N, chars, d, i, c, c.facet_records)
    return {'format': 'gl-voronoi-cells/1',
            'cell_schema': "certificate cell record; 'orientability' keyed by character name; "
                           "'producer_coeff' keyed by character name",
            'N': N, 'ring': {'D': F.D, 't': R.t, 's': R.s}, 'characters': dict(chars),
            'dims': sorted(bydim), 'iso_limit': iso_limit, 'source': source, 'cells': cells}


# ================================================================ self-checks
def check_cell(R, chars, cid, rec, c, get_own, agg_c, nfac):
    """per-cell part of self-check A (own arithmetic).  c = OwnCell of rec; get_own(rep id) = OwnCell of a facet
    representative; agg_c[name][rep] receives the recomputed coefficients; nfac counts facets by type.
    A record without 'facets' (a facet representative or a cochain cell) gets the orientability and interior
    form checks only.  Returns the number of per-facet producer coefficients compared."""
    npc = 0
    r = c.rank
    fr = rec.get('facets')
    if fr is not None:
        assert len(fr) >= r, (cid, 'fewer facets than rank')
        for idx in range(len(c.lines)):
            assert sum(idx in f['subset'] for f in fr) >= r - 1, (cid, 'line in < r-1 facets')
        assert len({tuple(f['subset']) for f in fr}) == len(fr), (cid, 'repeated facet')
    for f in (fr or ()):
        S = f['subset']
        assert S == sorted(set(S)) and 0 <= S[0] and S[-1] < len(c.lines)
        Sl = [c.lines[i] for i in S]
        out = [i for i in range(len(c.lines)) if i not in S]
        assert echelon([c.q[i] for i in S])[0] == r - 1, (cid, S, 'facet rank')
        if f.get('nonWR'):
            nfac['nonWR'] += 1
            assert not R.spans(Sl), (cid, S, 'nonWR facet spans K^N')
            BS = [c.q[S[i]] for i in _first_indep([c.q[i] for i in S])]
        else:
            nfac['rep'] += 1
            assert R.spans(Sl), (cid, S, 'WR facet does not span')
            t = get_own(f['rep'])
            g = f['gamma']
            assert t.rank == r - 1 and t.image(g) == set(Sl), (cid, S, 'gamma . lines(rep) != subset')
            BS = [R.q(R.apply(g, t.lines[i])) for i in t.rec['basis']]
        sides = {c.sd([c.q[p]] + BS) for p in out}
        assert len(sides) == 1 and 0 not in sides, (cid, S, 'not a facet (side test)')
        if f.get('nonWR'):
            continue
        side = sides.pop()
        for name, k in chars.items():
            val = R.chi(g, k) * side
            pc = f.get('producer_coeff', {}).get(name)
            if pc is not None:
                npc += 1
                assert pc == val, (cid, S, name, 'producer coefficient', pc, val)
            ac = agg_c[name]
            ac[f['rep']] = ac.get(f['rep'], 0) + val
    # orientability
    for name, k in chars.items():
        o = rec['orientability'][name]
        if 'witness' in o:
            g = o['witness']
            assert c.image(g) == c.lset and c.orient(g) * R.chi(g, k) == -1, (cid, name, 'witness')
        else:
            for g in o['stab_gens']:
                assert c.image(g) == c.lset and c.orient(g) * R.chi(g, k) == 1, (cid, name, 'stab gen')
    if 'interior_form' in rec:
        A = [[(Fraction(z[0]), Fraction(z[1])) for z in row] for row in rec['interior_form']]
        for i in range(R.N):
            for j in range(R.N):
                assert A[j][i] == R.conj(A[i][j]), (cid, 'interior form not Hermitian')
        for v in c.lines:
            assert R.herm_value(A, v) == (1, 0), (cid, 'A[v] != 1 on a line')
    return npc


def agg_check(name, src, cid, d, fa, mc, ok):
    """self-check B for one chi-orientable cell: aggregated coefficients mc = {rep id: value} (own recomputation)
    equal fa = {rep index: {name: value}} (stored/re-run) on all pairs with chi-orientable rep (ok(id) -> bool).
    Returns the number of pairs compared."""
    nchk = 0
    for rp in {f'd{d-1}_{j}' for j in fa} | set(mc):
        if not ok(rp):
            continue
        mine = mc.get(rp, 0)
        theirs = fa.get(int(rp.split('_')[1]), {}).get(name, 0)
        assert mine == theirs, (name, src, cid, rp, mine, theirs)
        nchk += 1
    return nchk


def self_check(R, exp, ref, bydim, check_min=None):
    """returns {chi: {cell id: {rep id: coefficient}}} recomputed from the facet records (own arithmetic)."""
    t0 = time.time()
    chars = exp['characters']
    cells = exp['cells']
    own = {cid: OwnCell(R, rec) for cid, rec in cells.items()}
    agg = {name: {} for name in chars}
    nfac = {'rep': 0, 'nonWR': 0}
    npc = 0
    for cid, rec in cells.items():
        agg_c = {name: {} for name in chars}
        npc += check_cell(R, chars, cid, rec, own[cid], own.__getitem__, agg_c, nfac)
        for name in chars:
            if agg_c[name]:
                agg[name][cid] = agg_c[name]
    log(f'self-check A (cells {len(cells)}, facets {nfac}, per-facet producer coefficients compared {npc}) '
        f'[{time.time()-t0:.0f}s]')
    # aggregated coefficients vs the existing JSON and the in-memory re-run, on chi-orientable pairs
    for name in chars:
        ok = {cid: 'claimed' in rec['orientability'][name] for cid, rec in cells.items()}
        for src, getfaces in (('this re-run', lambda d, i: bydim[d][i].faces or {}),
                              ('REF_JSON', (lambda d, i: {int(j): v for j, v in ref['cells'][str(d)][i]['faces'].items()})
                               if ref else None)):
            if getfaces is None:
                continue
            nchk = 0
            for cid, rec in cells.items():
                d, i = rec['dim'], rec['index']
                if not ok[cid] or d - 1 not in bydim:
                    continue
                nchk += agg_check(name, src, cid, d, getfaces(d, i), agg[name].get(cid, {}), ok.__getitem__)
            log(f'self-check B ({name}): aggregated coefficients = {src} on {nchk} (cell, rep) pairs of '
                f'chi-orientable cells')
    if check_min:
        F, N = check_min
        t = time.time()
        for d in sorted(bydim):
            for c in bydim[d]:
                mv = V.min_vectors(F, N, c.point)
                assert not isinstance(mv, tuple), 'interior form not positive definite'
                assert set(mv) == set(c.vecs) and all(x == 1 for x in mv.values()), 'Min(A) != lines'
        log(f'self-check C: every interior form has min 1 and Min = lines (exact) [{time.time()-t:.0f}s]')
    return agg


def _first_indep(rows):
    idx = []
    for i in range(len(rows)):
        if echelon([rows[j] for j in idx + [i]])[0] == len(idx) + 1:
            idx.append(i)
    return idx


# ================================================================ certificate
def _dense_selection(C, agg, chi, n):
    """the selection of h5_certificate.py: dense integer nullspaces (python-flint), smallest-support z."""
    def bmat(d):
        ri = {cid: a for a, cid in enumerate(C[d - 1])}
        M = fmpz_mat(len(C[d - 1]), len(C[d]))
        for b, cid in enumerate(C[d]):
            for rp, v in agg[chi].get(cid, {}).items():
                if rp in ri and v:
                    M[ri[rp], b] = v
        return M

    dn, dn1 = bmat(n), bmat(n + 1)
    assert (dn * dn1).is_zero(), 'd o d != 0'
    K, kk = dn.nullspace()
    Phi, ff = dn1.transpose().nullspace()
    Kc = fmpz_mat(K.nrows(), kk, [K[i, j] for i in range(K.nrows()) for j in range(kk)])
    Pc = fmpz_mat(Phi.nrows(), ff, [Phi[i, j] for i in range(Phi.nrows()) for j in range(ff)])
    G = Pc.transpose() * Kc
    log(f'cert: |C_{n-1}|,|C_{n}|,|C_{n+1}| = {len(C[n-1])},{len(C[n])},{len(C[n+1])}; dim ker d_{n} = {kk}, '
        f'dim ker d_{n+1}^T = {ff}, rank of pairing = dim H_{n} = {G.rank()}')
    best = None
    for b in range(kk):
        for a in range(ff):
            if G[a, b] != 0:
                supp = sum(1 for i in range(Kc.nrows()) if Kc[i, b] != 0)
                if best is None or supp < best[0]:
                    best = (supp, a, b)
                break
    assert best is not None, 'H_n = 0: no certificate'
    _, a, b = best
    z = {C[n][i]: int(Kc[i, b]) for i in range(Kc.nrows()) if Kc[i, b] != 0}
    phi = {C[n][i]: int(Pc[i, a]) for i in range(Pc.nrows()) if Pc[i, a] != 0}
    return z, phi


def _file_selection(path, cells, C, agg, chi, n):
    """z, phi from a sparse_cert.py selection file, checked exactly (Python integers) against the recomputed
    coefficients agg on chi-orientable cells: supports on chi-orientable n-cells, d_n z = 0, phi(d_{n+1} rho) = 0
    for every chi-orientable (n+1)-cell rho, phi(z) != 0 and equal to the value recorded in the file."""
    sel = json.load(open(path))
    assert sel.get('format') == 'gl-voronoi-selection/1' and sel['chi'] == chi and sel['degree'] == n, \
        'selection file: wrong format, character or degree'
    Cn = set(C[n])
    z = {cid: int(v) for cid, v in sel['z'].items()}
    phi = {cid: int(v) for cid, v in sel['phi'].items()}
    assert z and phi and all(z.values()) and all(phi.values()), 'selection: empty support or zero entries'
    assert set(z) <= Cn and set(phi) <= Cn, 'selection: support outside the chi-orientable n-cells'
    rows = set(C[n - 1])
    dz = {}
    for cid, v in z.items():
        for rp, c in agg[chi].get(cid, {}).items():
            if rp in rows and c:
                dz[rp] = dz.get(rp, 0) + c * v
    assert not any(dz.values()), 'selection: d_n z != 0'
    for cid in C[n + 1]:
        assert sum(c * phi.get(rp, 0) for rp, c in agg[chi].get(cid, {}).items()) == 0, \
            ('selection: phi o d_{n+1} != 0 on', cid)
    val = sum(v * phi.get(cid, 0) for cid, v in z.items())
    assert val != 0 and str(val) == sel['phi(z)'], ('selection: phi(z)', val, sel['phi(z)'])
    log(f'cert: selection {os.path.basename(path)} checked against the recomputed coefficients: d_{n} z = 0, '
        f'phi o d_{n+1} = 0 on {len(C[n + 1])} chi-orientable cells, phi(z) = {val}')
    return z, phi


def cert_cell_rec(r, chi, with_facets, in_phi):
    """certificate record (format gl-voronoi-cert/pub1 CELL) of an export record r for character chi.
    Keys: dim, min_vectors, orientation, form (always); vanishing_witness: g iff the cell is not
    chi-orientable; stabiliser_order iff in_phi (the cell is in supp phi; such a cell is chi-orientable);
    facet_pairs [{tau0, g}] iff with_facets (the cell is in supp z or rho) and it has no witness; one record per WR facet
    (the export records of non-WR facets are not written)."""
    o = r['orientability'][chi]
    assert 'interior_form' in r, 'cell without interior form'
    rec = {'dim': r['dim'], 'min_vectors': r['lines'], 'orientation': r['basis'], 'form': r['interior_form']}
    if 'witness' in o:
        assert not in_phi, 'cell of supp phi is not chi-orientable'
        rec['vanishing_witness'] = o['witness']
    elif with_facets:
        rec['facet_pairs'] = [{'tau0': f['rep'], 'g': f['gamma']} for f in r['facets'] if 'rep' in f]
    if in_phi:
        rec['stabiliser_order'] = o['stab_order']
    return rec


def facet_reps_all(r):
    """ids of all facet representatives of an export record (also of a cell with a witness)"""
    return {f['rep'] for f in r['facets'] if 'rep' in f}


def facet_reps_needed(r, chi):
    """ids of the facet representatives that the certificate record of the cell (export record r, with facets)
    refers to: none for a cell with a witness (it keeps no facets)"""
    return set() if 'witness' in r['orientability'][chi] else facet_reps_all(r)


CERT_CHI = {0: 'trivial', 1: 'det'}   # the character names of the certificate format; other powers are not expressible


def cert_ring(ring):
    """certificate 'ring' {'d': d} from the internal {'D', 't', 's'}: d squarefree, D = d (d = 1 mod 4) or 4d"""
    D = ring['D']
    d = D if D % 4 == 1 else D // 4
    assert (d if d % 4 == 1 else 4 * d) == D, ('d is not squarefree-compatible', D)
    return {'d': d}


def cert_chi(k):
    assert k in CERT_CHI, ('character det^%d has no name in gl-voronoi-cert/pub1' % k)
    return CERT_CHI[k]


def cert_head_tail(exp_meta, chi, n, z, phi, rho, weights):
    """(head, tail) strings: the certificate JSON text is head + <cells object body> + tail, with exactly the key
    order and separators of json.dump(cert, separators=(',', ':')) in build_cert."""
    k = exp_meta['characters'][chi]
    head = json.dumps({'format': 'gl-voronoi-cert/pub1', 'n': exp_meta['N'], 'ring': cert_ring(exp_meta['ring']),
                       'chi': cert_chi(k), 'k': n}, separators=(',', ':'))[:-1] + ',"cells":{'
    rest = {'z': {c: str(v) for c, v in z.items()}, 'phi': {c: str(v) for c, v in phi.items()}, 'R': rho,
            'producer': {'program': 'export_cells.py', 'source': exp_meta['source'],
                         'phi(z)': str(sum(z[c] * phi.get(c, 0) for c in z)),
                         'star_weights': {c: str(weights[c]) for c in sorted(phi)}}}
    return head, '},' + json.dumps(rest, separators=(',', ':'))[1:]


def build_cert(exp, agg, chi, n, select=None):
    """cycle z in ker d_n, cocycle phi in ker d_{n+1}^T with phi(z) != 0 (selection as in h5_certificate.py),
    on chi-orientable representatives; coefficients = own recomputation (agg).
    select: path of a selection file of sparse_cert.py (format gl-voronoi-selection/1); then z and phi are taken
    from it and checked exactly against agg (sparse, see _file_selection) instead of the dense nullspaces."""
    cells = exp['cells']
    k = exp['characters'][chi]
    ok = lambda cid: 'claimed' in cells[cid]['orientability'][chi]
    C = {d: sorted((cid for cid, r in cells.items() if r['dim'] == d and ok(cid)), key=lambda x: cells[x]['index'])
         for d in (n - 1, n, n + 1)}
    if select is None:
        z, phi = _dense_selection(C, agg, chi, n)
    else:
        z, phi = _file_selection(select, cells, C, agg, chi, n)
    rho = sorted((cid for cid, r in cells.items() if r['dim'] == n + 1
                  and any(f.get('rep') in phi for f in r['facets'])), key=lambda x: cells[x]['index'])
    need = set(z) | set(phi) | set(rho)
    for cid in set(z) | set(rho):
        need |= facet_reps_needed(cells[cid], chi)
    # star weights: sum over rho having the cell of supp phi as a facet representative of |Stab sigma| / |Stab rho|
    weights = {c: Fraction(0) for c in phi}
    for cid in rho:
        so = cells[cid]['orientability'][chi]['stab_order']
        for rp in facet_reps_all(cells[cid]) & set(phi):
            weights[rp] += Fraction(cells[rp]['orientability'][chi]['stab_order'], so)
    out = {}
    for cid in sorted(need, key=lambda x: (cells[x]['dim'], cells[x]['index'])):
        out[cid] = cert_cell_rec(cells[cid], chi, cid in z or cid in rho, cid in phi)
    cert = {'format': 'gl-voronoi-cert/pub1', 'n': exp['N'], 'ring': cert_ring(exp['ring']), 'chi': cert_chi(k), 'k': n,
            'cells': out, 'z': {c: str(v) for c, v in z.items()}, 'phi': {c: str(v) for c, v in phi.items()},
            'R': rho, 'producer': {'program': 'export_cells.py', 'source': exp['source'],
                                     'phi(z)': str(sum(z[c] * phi.get(c, 0) for c in z)),
                                     'star_weights': {c: str(weights[c]) for c in sorted(phi)}}}
    log(f'cert: |supp z| = {len(z)}, |supp phi| = {len(phi)}, |rho| = {len(rho)}, cells {len(out)}, '
        f'phi(z) = {cert["producer"]["phi(z)"]}')
    return cert


# ================================================================ restricted mode (--restricted)
# Exports only the cells the certificate contains: supp z, supp phi, rho, the facet representatives of the cells of
# supp z and rho.  Input is streamed (the JSON is never loaded as a whole); per-cell work in J forked workers;
# results of finished chunks are kept in a work directory (restart = same command).
#  Differences to the default mode (stated, since the certificate must not depend on them):
#  * no classification: the representatives, their order and indices are those of REF_JSON (position in its list
#    of that dimension); the default mode re-derives and asserts exactly this.  The lower-dimensional cells (n-1, n)
#    are built from REF_JSON (lines, interior form) and their JSON 'contributes' is used as c.contrib in the
#    facet matching (it only enters an assert there); the stabilisers of every cell that appears in the
#    certificate (supp z, supp phi, rho, facet representatives) are recomputed and asserted equal to REF_JSON
#    (order, contributes).
#  * rho = the (n+1)-cells whose REF_JSON 'faces' list a cell of supp phi (the default mode takes the cells with a
#    recomputed facet representative in supp phi; for each cell found this way the recomputed facets are asserted
#    to contain one; (n+1)-cells whose stored 'faces' avoid supp phi are not recomputed).
#  * per cell exactly the same self-checks as in the default mode (check_cell, aggregated coefficients vs the
#    re-run and vs REF_JSON, optionally exact minimal vectors); the exact selection check (cycle, cocycle) uses the
#    recomputed coefficients of supp z and of rho; for the other (n+1)-cells phi o d vanishes because they have no
#    facet representative in supp phi (REF_JSON).
#  * the certificate is written by streaming (same key order and separators as json.dump of build_cert's dict:
#    byte-identical output to the default mode), gzip if CERT_OUT ends in .gz.

_G = {}   # worker state (fork-inherited)


def stream_cells(path, bufsize=1 << 24):
    """yield (dim, cell dict) from the 'cells' section of a vor_complex.dump_json file (plain or .gz), streamed;
    also returns nothing else.  The file is {"D":..,"N":..,"conventions":..,"cells":{"3":[{..},..],"4":[..],..}}."""
    dec = json.JSONDecoder()
    f = gzip.open(path, 'rt') if path.endswith('.gz') else open(path)
    buf = f.read(bufsize)
    pos = buf.index('"cells":{') + len('"cells":{')
    st = {'eof': False}

    def fill():
        nonlocal buf, pos
        chunk = f.read(bufsize)
        if not chunk:
            st['eof'] = True
            return
        buf = buf[pos:] + chunk
        pos = 0
    dim = None
    while True:
        while True:
            while pos < len(buf) and buf[pos] in ', \n':
                pos += 1
            if pos < len(buf):
                break
            fill()
            if st['eof']:
                return
        if buf[pos] == '}':
            return
        if buf[pos] == '"':
            while buf.find('":[', pos) < 0:
                fill()
                assert not st['eof'], 'truncated JSON'
            e = buf.index('":[', pos)
            dim = int(buf[pos + 1:e])
            pos = e + 3
            continue
        if buf[pos] == ']':
            pos += 1
            continue
        while True:
            try:
                obj, end = dec.raw_decode(buf, pos)
                break
            except json.JSONDecodeError:
                fill()
                if st['eof']:
                    raise
        pos = end
        yield dim, obj


def json_header(path):
    import re
    f = gzip.open(path, 'rt') if path.endswith('.gz') else open(path)
    head = f.read(4096)
    f.close()
    m = re.match(r'\{"D":(-?\d+),"N":(\d+),', head)
    assert m, 'unexpected JSON header'
    return int(m.group(1)), int(m.group(2))


def _pid(cid):
    d, i = cid[1:].split('_')
    return int(d), int(i)


def _own_lower(cid):
    cache = _G['own_cache']
    o = cache.get(cid)
    if o is None:
        d, i = _pid(cid)
        c = _G['cells'][d][i]
        o = OwnCell(_G['R'], {'lines': [list(v) for v in c.vecs], 'basis': list(c.bas), 'dim': c.dim})
        if len(cache) > 30000:
            cache.clear()
        cache[cid] = o
    return o


def _ok_fn(name):
    ct = _G['ct']

    def ok(cid):
        d, i = _pid(cid)
        return ct[d][i][name]
    return ok


def _atomic_write_json(path, obj):
    tmp = path + '.tmp%d' % os.getpid()
    with gzip.open(tmp, 'wt', compresslevel=1) as fh:
        json.dump(obj, fh, separators=(',', ':'))
    os.replace(tmp, path)


def _recheck_min(F, N, c):
    mv = V.min_vectors(F, N, c.point)
    assert not isinstance(mv, tuple), 'interior form not positive definite'
    assert set(mv) == set(c.vecs) and all(x == 1 for x in mv.values()), 'Min(A) != lines'


def _work_A(k):
    """chunk k of the cells with facets (supp z, rho): stabiliser, facets/transports, record, self-checks."""
    F, R, N, chars, chi = _G['F'], _G['R'], _G['N'], _G['chars'], _G['chi']
    path = os.path.join(_G['work'], 'A_%06d.json.gz' % k)
    if os.path.exists(path):
        return k, None
    t0 = time.time()
    chd = dict(chars)
    nfac = {'rep': 0, 'nonWR': 0}
    res = {'cells': [], 'agg': {}, 'reps': set(), 'hit': [], 'npc': 0, 'nB': {nm: [0, 0] for nm in chd}, 'wt': {}}
    for cid in _G['chunksA'][k]:
        d, i = _pid(cid)
        raw = _G['raw'][cid]
        c = V.Cell(F, N, [tuple(v) for v in raw['lines']], raw['point'])
        VC.set_stab(c, VC.stab_data(F, c, chars))
        assert len(c.stab) == raw['so'] and c.contrib == raw['ct'], ('stab/contrib differ from REF_JSON', cid)
        out, recs = VC.cell_faces(F, N, c, _G['cells'][d - 1], _G['idx'][d - 1], chars, _G['iso_limit'], True)
        rec = make_record(F, N, chars, d, i, c, recs)
        agg_c = {nm: {} for nm in chd}
        res['npc'] += check_cell(R, chd, cid, rec, OwnCell(R, rec), _own_lower, agg_c, nfac)
        reps = facet_reps_all(rec)
        res['reps'] |= facet_reps_needed(rec, chi)
        if d == _G['n'] + 1:
            assert reps & _G['phi'], ('rho cell without a facet representative in supp phi', cid)
            res['hit'].append(cid)
            for rp in reps & _G['phi']:   # star weight terms |Stab sigma| / |Stab rho| (exact)
                res['wt'][rp] = str(Fraction(res['wt'].get(rp, '0')) + Fraction(_G['so'][d - 1][_pid(rp)[1]], len(c.stab)))
        ref_faces = {int(j): v for j, v in raw['faces'].items()}
        for nm in chd:
            if 'claimed' in rec['orientability'][nm]:
                ok = _ok_fn(nm)
                res['nB'][nm][0] += agg_check(nm, 'this re-run', cid, d, out, agg_c[nm], ok)
                res['nB'][nm][1] += agg_check(nm, 'REF_JSON', cid, d, ref_faces, agg_c[nm], ok)
        if 'claimed' in rec['orientability'][chi] and agg_c[chi]:
            res['agg'][cid] = agg_c[chi]
        if _G['check_min']:
            _recheck_min(F, N, c)
        res['cells'].append([cid, cert_cell_rec(rec, chi, True, cid in _G['phi'])])
    res['reps'] = sorted(res['reps'])
    res['nfac'] = nfac
    res['secs'] = time.time() - t0
    _atomic_write_json(path, res)
    return k, res['secs']


def _work_B(k):
    """chunk k of the cells without facets (supp phi, facet representatives): stabiliser, record, checks."""
    F, R, N, chars, chi = _G['F'], _G['R'], _G['N'], _G['chars'], _G['chi']
    path = os.path.join(_G['work'], 'B_%06d.json.gz' % k)
    if os.path.exists(path):
        return k, None
    t0 = time.time()
    chd = dict(chars)
    nfac = {'rep': 0, 'nonWR': 0}
    res = {'cells': []}
    for cid in _G['chunksB'][k]:
        d, i = _pid(cid)
        c = _G['cells'][d][i]
        VC.set_stab(c, VC.stab_data(F, c, chars))
        assert len(c.stab) == _G['so'][d][i] and c.contrib == _G['ct'][d][i], ('stab/contrib differ from REF_JSON', cid)
        rec = make_record(F, N, chars, d, i, c, None)
        check_cell(R, chd, cid, rec, OwnCell(R, rec), _own_lower, {nm: {} for nm in chd}, nfac)
        if _G['check_min']:
            _recheck_min(F, N, c)
        res['cells'].append([cid, cert_cell_rec(rec, chi, False, cid in _G['phi'])])
    res['secs'] = time.time() - t0
    _atomic_write_json(path, res)
    return k, res['secs']


def _run_stage(name, fn, nchunks, jobs, prog):
    """run fn(k) for all chunks k without a result file (jobs forked workers, or inline for jobs=1)."""
    todo = [k for k in range(nchunks) if not os.path.exists(os.path.join(_G['work'], '%s_%06d.json.gz' % (name, k)))]
    prog(f'stage {name}: {nchunks} chunks, {nchunks - len(todo)} already done, {len(todo)} to do, jobs={jobs}')
    t0 = time.time()
    done = 0
    cpu = 0.0
    if jobs <= 1:
        it = (fn(k) for k in todo)
        ex = None
    else:
        import concurrent.futures as cf
        import multiprocessing as mp
        import gc
        gc.collect()
        gc.freeze()
        ex = cf.ProcessPoolExecutor(max_workers=jobs, mp_context=mp.get_context('fork'))
        it = ex.map(fn, todo)    # ordered results; workers run ahead independently
    last = 0
    try:
        for k, secs in it:
            done += 1
            cpu += secs or 0
            if time.time() - last > 60 or done == len(todo):
                last = time.time()
                el = last - t0
                prog(f'stage {name}: {done}/{len(todo)} chunks, {el:.0f}s elapsed, ETA {el / done * (len(todo) - done):.0f}s, '
                     f'worker cpu {cpu:.0f}s')
    finally:
        if ex is not None:
            ex.shutdown(wait=True, cancel_futures=True)


def _read_chunk(work, name, k):
    with gzip.open(os.path.join(work, '%s_%06d.json.gz' % (name, k)), 'rt') as fh:
        return json.load(fh)


def run_restricted(a):
    import hashlib
    import resource
    chi, n, cert_out = a.cert[0], int(a.cert[1]), a.cert[2]
    assert a.cert_select, '--restricted needs --cert-select (the cycle and cocycle are not searched here)'
    refp = a.json or find_ref_json(a.src)
    assert refp, 'REF_JSON not found'
    work = a.work or (cert_out + '.work')
    os.makedirs(work, exist_ok=True)
    pf = open(os.path.join(work, 'progress.txt'), 'a')

    def prog(msg):
        line = time.strftime('%Y-%m-%d %H:%M:%S ') + msg
        print(line, flush=True)
        pf.write(line + '\n')
        pf.flush()
    T0 = time.time()
    D, N = json_header(refp)
    sel = json.load(open(a.cert_select))
    assert sel.get('format') == 'gl-voronoi-selection/1' and sel['chi'] == chi and sel['degree'] == n, \
        'selection file: wrong format, character or degree'
    zids = list(sel['z'])
    phi_ids = set(sel['phi'])
    assert all(_pid(c)[0] == n for c in list(zids) + list(phi_ids)), 'selection: ids not of dimension n'
    zidx = {_pid(c)[1] for c in zids}
    phi_str = {str(_pid(c)[1]) for c in phi_ids}
    sel_sha = hashlib.sha256(open(a.cert_select, 'rb').read()).hexdigest()
    F, R = V.Field(D), Ring(D, N)
    assert (F.t, F.n) == (R.t, R.s), 'ring conventions differ'
    iso_limit = a.iso_limit if a.iso_limit >= 0 else (8 if N >= 4 else None)
    prog(f'restricted export: N={N} D={D} chi={chi} n={n} jobs={a.jobs} json={refp} selection={a.cert_select} '
         f'|z|={len(zids)} |phi|={len(phi_ids)} iso_limit={iso_limit}')
    # ---- stream the JSON: lower cells (n-1, n) as Cell objects, raw data of z cells and of rho candidates
    cells = {n - 1: [], n: []}
    ct = {n - 1: [], n: []}
    so = {n - 1: [], n: []}
    raw = {}
    chars = None
    seen = {}
    t = time.time()
    for d, c in stream_cells(refp):
        i = seen.get(d, 0)
        seen[d] = i + 1
        assert c['index'] == i, ('index != position', d, i)
        if chars is None:
            chars = [(nm, CHAR_POW[nm]) for nm in c['contributes']]
            assert chi in dict(chars)
        if d in (n - 1, n):
            pt = [s2q(x) for x in c['interior_form']]
            x = V.Cell(F, N, [tuple(v) for v in c['lines']], pt)
            assert x.dim == d, ('dimension differs from its list', d, i)
            x.contrib = c['contributes']
            cells[d].append(x)
            ct[d].append(c['contributes'])
            so[d].append(c['stab_order'])
            if d == n and i in zidx:
                raw[f'd{d}_{i}'] = {'lines': c['lines'], 'point': pt, 'faces': c['faces'], 'ct': c['contributes'],
                                    'so': c['stab_order']}
        elif d == n + 1 and any(j in phi_str for j in c['faces']):
            raw[f'd{d}_{i}'] = {'lines': c['lines'], 'point': [s2q(x) for x in c['interior_form']],
                                'faces': c['faces'], 'ct': c['contributes'], 'so': c['stab_order']}
        if sum(seen.values()) % 200000 == 0:
            prog(f'streamed {dict(seen)}, rho candidates {sum(1 for k_ in raw if _pid(k_)[0] == n + 1)} '
                 f'[{time.time() - t:.0f}s]')
    assert n - 1 in seen and n in seen and n + 1 in seen, ('JSON lacks dimensions', seen)
    assert len(cells[n - 1]) == seen[n - 1] and len(cells[n]) == seen[n]
    for cid in list(phi_ids) + zids:
        assert _pid(cid)[1] < seen[n], ('selection id out of range', cid)
    rho_ids = sorted((c_ for c_ in raw if _pid(c_)[0] == n + 1), key=lambda x: _pid(x)[1])
    prog(f'streamed {dict(seen)} in {time.time() - t:.0f}s; lower cells built ({len(cells[n - 1])}, {len(cells[n])}); '
         f'rho candidates (REF_JSON faces meet supp phi) {len(rho_ids)}; peak RSS '
         f'{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.2f} GB')
    idx = {d: VC.inv_index(cells[d]) for d in cells}
    prog(f'inv_index built [{time.time() - t:.0f}s]')
    # ---- stage A
    idsA = sorted(zids, key=lambda x: _pid(x)[1]) + rho_ids
    chunksA = [idsA[i:i + a.chunk] for i in range(0, len(idsA), a.chunk)]
    manifest = {'cert_format': 'gl-voronoi-cert/pub1', 'selection_sha256': sel_sha, 'json': os.path.basename(refp), 'json_size': os.path.getsize(refp),
                'chunk': a.chunk, 'nA': len(idsA), 'iso_limit': iso_limit, 'chars': chars, 'check_min': bool(a.check_min),
                'ids_sha256': hashlib.sha256(' '.join(idsA).encode()).hexdigest()}
    mp_ = os.path.join(work, 'manifest.json')
    if os.path.exists(mp_):
        assert json.load(open(mp_)) == json.loads(json.dumps(manifest)), f'work directory {work} belongs to another run (delete it)'
    else:
        json.dump(manifest, open(mp_, 'w'))
    _G.update(F=F, R=R, N=N, n=n, chars=chars, chi=chi, cells=cells, idx=idx, ct=ct, so=so, raw=raw,
              phi=phi_ids, work=work, iso_limit=iso_limit, check_min=bool(a.check_min), own_cache={},
              chunksA=chunksA)
    _run_stage('A', _work_A, len(chunksA), a.jobs, prog)
    # ---- collect stage A (streamed over the chunk files)
    agg = {}
    reps = set()
    hit = []
    nfac = {'rep': 0, 'nonWR': 0}
    npc = 0
    nB = {nm: [0, 0] for nm, _ in chars}
    weights = {c_: Fraction(0) for c_ in phi_ids}
    for k in range(len(chunksA)):
        r = _read_chunk(work, 'A', k)
        agg.update(r['agg'])
        for c_, v_ in r['wt'].items():
            weights[c_] += Fraction(v_)
        reps |= set(r['reps'])
        hit += r['hit']
        npc += r['npc']
        for kk in nfac:
            nfac[kk] += r['nfac'][kk]
        for nm in nB:
            nB[nm][0] += r['nB'][nm][0]
            nB[nm][1] += r['nB'][nm][1]
    assert hit == rho_ids, 'rho: recomputed list differs from the candidates'
    prog(f'stage A collected: cells {len(idsA)}, facets {nfac}, per-facet producer coefficients compared {npc}; '
         f'self-check B pairs (this re-run, REF_JSON) {nB}')
    # ---- exact selection check against the recomputed coefficients
    ok_chi = lambda cid: raw[cid]['ct'][chi]
    C = {n - 1: [f'd{n-1}_{i}' for i in range(len(cells[n - 1])) if ct[n - 1][i][chi]],
         n: [f'd{n}_{i}' for i in range(len(cells[n])) if ct[n][i][chi]],
         n + 1: [c_ for c_ in rho_ids if ok_chi(c_)]}
    z, phi = _file_selection(a.cert_select, None, {n - 1: C[n - 1], n: C[n], n + 1: C[n + 1]}, {chi: agg}, chi, n)
    assert list(z) == zids
    # ---- stage B: cells without facets
    needB = sorted((set(phi) | {r_ for r_ in reps}) - set(z), key=lambda x: (_pid(x)[0], _pid(x)[1]))
    assert all(_pid(c_)[0] in (n - 1, n) for c_ in needB)
    chunksB = [needB[i:i + a.chunk] for i in range(0, len(needB), a.chunk)]
    mb = os.path.join(work, 'manifestB.json')
    mB = {'ids_sha256': hashlib.sha256(' '.join(needB).encode()).hexdigest(), 'n': len(needB),
          'cert_format': 'gl-voronoi-cert/pub1'}
    if os.path.exists(mb):
        assert json.load(open(mb)) == mB, 'stage B work files belong to another selection (delete the work directory)'
    else:
        json.dump(mB, open(mb, 'w'))
    _G['chunksB'] = chunksB
    prog(f'stage B: {len(needB)} cells (supp phi and facet representatives outside supp z), {len(chunksB)} chunks')
    _run_stage('B', _work_B, len(chunksB), a.jobs, prog)
    # ---- write the certificate (streamed; cells in order of (dim, index))
    import heapq
    meta = {'characters': dict(chars), 'N': N, 'ring': {'D': F.D, 't': R.t, 's': R.s},
            'source': {'mode': 'json', 'ref_json': os.path.basename(refp)}}
    head, tail = cert_head_tail(meta, chi, n, z, phi, rho_ids, weights)
    zrecs = []
    for k in range(len(chunksA)):
        r = _read_chunk(work, 'A', k)
        zrecs += [cr for cr in r['cells'] if cr[0] in z]
        if len(zrecs) == len(z):
            break
    assert len(zrecs) == len(z)

    def gen_B():
        for k in range(len(chunksB)):
            for cr in _read_chunk(work, 'B', k)['cells']:
                yield cr

    def gen_rho():
        for k in range(len(chunksA)):
            for cr in _read_chunk(work, 'A', k)['cells']:
                if _pid(cr[0])[0] == n + 1:
                    yield cr
    key = lambda cr: (_pid(cr[0])[0], _pid(cr[0])[1])
    import itertools
    stream = itertools.chain(heapq.merge(gen_B(), iter(sorted(zrecs, key=key)), key=key), gen_rho())
    tmp = cert_out + '.tmp'
    h = hashlib.sha256()
    ncell = {}
    fh = gzip.open(tmp, 'wb', compresslevel=6) if cert_out.endswith('.gz') else open(tmp, 'wb')
    with fh:
        def w(s_):
            b = s_.encode()
            h.update(b)
            fh.write(b)
        w(head)
        first = True
        last_key = None
        for cid, crec in stream:
            kk = key((cid,))
            assert last_key is None or kk > last_key, ('cells not strictly sorted', cid)
            last_key = kk
            ncell[kk[0]] = ncell.get(kk[0], 0) + 1
            w(('' if first else ',') + json.dumps(cid) + ':' + json.dumps(crec, separators=(',', ':')))
            first = False
        w(tail)
    os.replace(tmp, cert_out)
    need_all = set(z) | set(phi) | set(rho_ids) | reps
    assert sum(ncell.values()) == len(need_all), ('cell count', sum(ncell.values()), len(need_all))
    summ = {'cells_per_dim': {str(d): ncell[d] for d in sorted(ncell)}, 'cells': sum(ncell.values()),
            'supp_z': len(z), 'supp_phi': len(phi), 'rho': len(rho_ids),
            'phi_z': str(sum(z[c_] * phi.get(c_, 0) for c_ in z)), 'facets_checked': nfac,
            'producer_coefficients_compared': npc, 'selfcheckB_pairs': nB,
            'cert_bytes': os.path.getsize(cert_out), 'cert_uncompressed_sha256': h.hexdigest(),
            'seconds': round(time.time() - T0), 'peak_rss_parent_gb': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6,
            'peak_rss_children_gb': resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e6, 'jobs': a.jobs}
    json.dump(summ, open(os.path.join(work, 'summary.json'), 'w'), indent=1)
    prog(f'wrote {cert_out} ({summ["cert_bytes"]} bytes); {summ}')
    prog('FINAL: restricted export done, all self-checks passed')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('src')
    ap.add_argument('--json')
    ap.add_argument('--out')
    ap.add_argument('--source', choices=['stage2', 'json'])
    ap.add_argument('--D', type=int)
    ap.add_argument('--iso-limit', type=int, default=-1)
    ap.add_argument('--check-min', action='store_true')
    ap.add_argument('--cert', nargs=3, metavar=('CHI', 'DEGREE', 'CERT_OUT'))
    ap.add_argument('--cert-select', metavar='SEL_JSON',
                    help='take z and phi from a sparse_cert.py selection file instead of dense nullspaces')
    ap.add_argument('--restricted', action='store_true',
                    help='export only the cells of the certificate (needs --cert and --cert-select); streamed input')
    ap.add_argument('--jobs', type=int, default=1, help='--restricted: parallel workers')
    ap.add_argument('--work', help='--restricted: work directory with finished chunks (default CERT_OUT.work)')
    ap.add_argument('--chunk', type=int, default=50, help='--restricted: cells per chunk')
    a = ap.parse_args()
    if a.restricted:
        assert a.cert, '--restricted needs --cert'
        return run_restricted(a)
    refp = a.json or find_ref_json(a.src)
    ref = json.load(open(refp)) if refp else None
    outdir = a.src if os.path.isdir(a.src) else (os.path.dirname(a.src) or '.')
    source = a.source or ('stage2' if os.path.isdir(os.path.join(outdir, 'stage2')) else 'json')
    if ref:
        D, N = ref['D'], ref['N']
        names = list(next(iter(ref['cells'].values()))[0]['contributes'])
        chars = [(nm, CHAR_POW[nm]) for nm in names]
    else:
        assert a.D is not None and source == 'stage2', 'need REF_JSON, or --D with a stage2 OUTDIR'
        D, N, chars = a.D, 4, chars_default(a.D)
    iso_limit = a.iso_limit if a.iso_limit >= 0 else (8 if N >= 4 else None)
    F, R = V.Field(D), Ring(D, N)
    assert (F.t, F.n) == (R.t, R.s), 'ring conventions differ'
    log(f'N={N} D={D} chars={chars} source={source} ref={refp} iso_limit={iso_limit}')
    refraw = []
    if ref:
        for d in sorted(ref['cells'], key=int):
            for c in ref['cells'][d]:
                refraw.append((frozenset(tuple(v) for v in c['lines']), [s2q(x) for x in c['interior_form']],
                               N * N - c['rank']))
    src_info = {'mode': source, 'ref_json': os.path.basename(refp) if refp else None}
    if source == 'stage2':
        raw, ncls, und = load_stage2(outdir)
        log(f'stage 2: {ncls} class records, {und} undecided, {len(raw)} certified faces')
        assert und == 0, 'undecided classes in stage 2'
        rawsets = {M for M, _, _ in raw}
        missing = [M for M, _, _ in refraw if M not in rawsets]
        assert not missing, f'{len(missing)} REF_JSON representatives not among the stage-2 faces'
        raw = refraw + raw
        src_info.update({'stage2_classes': ncls, 'stage2_faces': len(raw) - len(refraw)})
    else:
        raw = refraw
    bydim = run_stage3(F, N, raw, chars, iso_limit)
    if ref:
        for d in bydim:
            rl = ref['cells'][str(d)]
            assert len(rl) == len(bydim[d]), ('count differs from REF_JSON', d)
            for c, r in zip(bydim[d], rl):
                assert [list(v) for v in c.vecs] == r['lines'], ('representative differs from REF_JSON', d)
                assert len(c.stab) == r['stab_order'] and c.contrib == r['contributes'], ('stab/contrib', d)
        assert set(bydim) == {int(d) for d in ref['cells']}
        log('classification, stabiliser orders, chi-orientability identical to REF_JSON')
    exp = build_export(F, R, N, bydim, chars, iso_limit, src_info)
    agg = self_check(R, exp, ref, bydim, check_min=(F, N) if a.check_min else None)
    outp = a.out or os.path.join(outdir, f'cells_N{N}_D{-D}.json.gz')
    with gzip.open(outp, 'wt') as fh:
        json.dump(exp, fh, separators=(',', ':'))
    log(f'wrote {outp} ({os.path.getsize(outp)} bytes)')
    if a.cert:
        chi, n, cp = a.cert[0], int(a.cert[1]), a.cert[2]
        cert = build_cert(exp, agg, chi, n, select=a.cert_select)
        with open(cp, 'w') as fh:
            json.dump(cert, fh, separators=(',', ':'))
        log(f'wrote {cp} ({os.path.getsize(cp)} bytes)')
    log('FINAL: export done, all self-checks passed')


if __name__ == '__main__':
    main()
