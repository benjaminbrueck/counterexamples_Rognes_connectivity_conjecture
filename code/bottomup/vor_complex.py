"""vor_complex.py -- cell classification up to GL_N(O), stabilisers, boundary maps, twisted homology.
Notation: D discriminant (paper: d = -2,-7,-11 for D = -8,-7,-11), rank N (paper n), cell dimension n (paper k); see paper's notation table.

Purpose: from vor_lib's certified cells build the (chi-twisted) Voronoi complex and its rational homology.
Usage: imported by run_gates.py.  Conventions: see the header of vor_lib.py (orientation, boundary sign,
contribution rule or_sigma(g) chi(g) = 1, H_n(V^chi) = H_{n-N+1}(GL_N(O); St (x) Q_chi), Steinberg homology).
Checks done here: every spanning facet of every listed cone is itself a listed cell (completeness check);
signs independent of the transporting element (all isomorphisms tried); d o d = 0 exactly; mass formula.
Facet matching in boundaries (and the duplicate test in classify): candidate representatives are restricted by
exact Gamma-invariants (inv_key, lattice_key, sub_key; proofs in their docstrings) instead of a linear scan;
find_isos still decides, on the equivalent-possible candidates in the original order, so the outputs do not depend on the invariants.
Per-cell kernels (for parallel callers; the serial functions use the same kernels): classify_bucket (the duplicate
test inside one bucket of equal Cell.inv; buckets are independent) with bydim_from_reps; stab_data / set_stab;
cell_faces (the boundary of one cell from its lines, its contrib and the lower-dimensional representatives).
Each kernel's result depends only on its explicit inputs, so a parallel run reproduces the serial output exactly.
Ranks of boundary matrices: exact, by sparse_rank (structured Gaussian elimination with unit or singleton pivots
in Python integers, remaining core by flint fmpq_mat.rank); matrices with <= DENSE_CHECK entries are also ranked
densely by flint fmpq_mat.rank and must agree.  (Replaces a dense fmpq_mat.rank of the whole matrix, which ran
out of memory, > 12 GB, for rank 4, D=-8.)
"""
import json, math, time
from flint import fmpq, fmpq_mat, fmpz_mat
import vor_lib as V


# ------------------------------------------------------------------ exact double description (facets of a cone)
def cone_facets(vecs):
    """vecs: rational vectors spanning Q^r (pointed cone).  Returns list of facet normals (integer lists)
    f with f.v >= 0 for all v, as extreme rays of the dual cone, plus their zero sets."""
    r = len(vecs[0])
    G = []
    for v in vecs:
        den = 1
        for x in v:
            den = den * x.q // math.gcd(den, x.q)
        G.append([int(x * den) for x in v])
    I0 = V.lin_indep_subset([[fmpq(x) for x in g] for g in G])
    assert len(I0) == r
    Minv = fmpq_mat(r, r, [G[i][c] for i in I0 for c in range(r)]).inv()
    rays = []
    for c in range(r):
        f = [Minv[k, c] for k in range(r)]
        den = 1
        for x in f:
            den = den * x.q // math.gcd(den, x.q)
        f = [int(x * den) for x in f]
        rays.append((f, frozenset(I0[k] for k in range(r) if k != c)))

    def dot(f, g):
        return sum(a * b for a, b in zip(f, g))

    for k in range(len(G)):
        if k in I0:
            continue
        s = [dot(f, G[k]) for f, _ in rays]
        pos = [i for i in range(len(rays)) if s[i] > 0]
        neg = [i for i in range(len(rays)) if s[i] < 0]
        zer = [i for i in range(len(rays)) if s[i] == 0]
        new = [rays[i] for i in pos] + [(rays[i][0], rays[i][1] | {k}) for i in zer]
        for p in pos:
            for q in neg:
                Zc = rays[p][1] & rays[q][1]
                if len(Zc) < r - 2:
                    continue
                if any(i not in (p, q) and Zc <= rays[i][1] for i in range(len(rays))):
                    continue
                f = [s[p] * a - s[q] * b for a, b in zip(rays[q][0], rays[p][0])]
                gg = 0
                for x in f:
                    gg = math.gcd(gg, abs(x))
                f = [x // gg for x in f]
                new.append((f, Zc | {k}))
        rays = new
    for f, Z in rays:
        assert all(dot(f, g) >= 0 for g in G)
    return rays


# ------------------------------------------------------------------ classification
def classify(F, N, raw_cells, log=print):
    """raw_cells: list of (frozenset of lines, point, wdim).  Returns dict dim -> list of representative Cells.
    Two raw cells can only be Gamma-equivalent if their invariants Cell.inv agree, so the duplicate test runs
    within one bucket of equal inv; each bucket is processed in raw order (classify_bucket).  Buckets are
    independent: a parallel caller may run classify_bucket per bucket and assemble with bydim_from_reps."""
    reps = {}
    for M, pt, wd in raw_cells:
        c = raw_cell(F, N, M, pt, wd)
        lst = reps.setdefault(c.inv, [])
        if not is_duplicate(c, lst):
            lst.append(c)
    return bydim_from_reps(reps.values())


def raw_cell(F, N, M, pt, wd):
    """the Cell of a raw face (lines M, interior point pt, W-dimension wd), with the consistency checks."""
    c = V.Cell(F, N, M, pt)
    assert c.rank == N * N - wd, (c.rank, wd)
    assert c.spans()
    return c


def is_duplicate(c, lst):
    """True iff c is Gamma-equivalent to a cell of lst (all with c.inv; tried in list order, first iso only)."""
    cand = lst
    if len(lst) > 1:     # skip only reps with a different Gamma-invariant (not equivalent): same outcome
        cand = [lst[i] for i in refine_candidates(c, range(len(lst)), lst)]
    return any(V.find_isos(c, d, first_only=True) for d in cand)


def classify_bucket(F, N, entries):
    """entries: raw faces (M, pt, wd) with equal Cell.inv, in raw order.  Returns the positions (in entries) of
    the representatives kept by classify, in order (the same duplicate test in the same order as classify)."""
    lst, pos = [], []
    for k, (M, pt, wd) in enumerate(entries):
        c = raw_cell(F, N, M, pt, wd)
        if not is_duplicate(c, lst):
            lst.append(c)
            pos.append(k)
    return pos


def bydim_from_reps(rep_lists):
    """rep_lists: the representative lists of the inv-buckets, buckets in order of first occurrence of their inv
    in the raw list.  Returns dict dim -> list, each list stably sorted by (number of lines, inv)."""
    bydim = {}
    for lst in rep_lists:
        for c in lst:
            bydim.setdefault(c.dim, []).append(c)
    for d in bydim:
        bydim[d].sort(key=lambda c: (len(c.vecs), c.inv))
    return bydim


def stabilisers(F, bydim, chars):
    """fill c.stab (all elements), c.gens, c.or_all, c.det_all, c.contrib[chi] (per cell: stab_data, set_stab)."""
    for d, lst in bydim.items():
        for c in lst:
            set_stab(c, stab_data(F, c, chars))


def stab_data(F, c, chars):
    """(stab, gens, or signs of gens, det of gens, contrib) of one cell; plain Python data (picklable)."""
    st = V.find_isos(c, c)
    gens = V.gen_set(F, st)
    # or_sigma and chi are homomorphisms Stab -> {+-1}: testing generators suffices
    ors = [V.or_sign(c, g) for g in gens]
    dets = [V.det_unit(F, g) for g in gens]
    contrib = {}
    for name, k in chars:
        contrib[name] = all(o * F.unit_pow_sign(du, k) == 1 for o, du in zip(ors, dets))
    return st, gens, ors, dets, contrib


def set_stab(c, data):
    st, gens, ors, dets, contrib = data
    c.stab = st
    c.gens = gens
    c.or_all = dict(zip(gens, ors))
    c.det_all = dict(zip(gens, dets))
    c.contrib = contrib


def inv_key(c):
    """Gamma-invariant of a cell (hashable, exact): Cell.inv = (rank of span q(M), |M|, sorted multiset of
    R[v], v in M, R = (sum_{v in M} v v^*)^{-1}), with every rational written as the reduced pair (p, q), q > 0
    (fmpq is always reduced, so x == y  <=>  (x.p, x.q) == (y.p, y.q); the key does not depend on fmpq hashing).
    Hence inv_key(c1) == inv_key(c2)  <=>  c1.inv == c2.inv.

    Invariance (proof).  Let gamma in GL_N(O) with gamma M1 = M2 as sets of lines, i.e. for every v in M1,
    gamma v = u_v v' with v' in M2 the canonical representative and u_v in O^x, and v -> v' a bijection M1 -> M2.
    (i) |M1| = |M2|.  (ii) q(gamma v) = gamma q(v) gamma^* and q(u v) = |u|^2 q(v) = q(v) (|u| = 1 for units of an
    imaginary quadratic O), so X -> gamma X gamma^* (a real-linear automorphism of the Hermitian matrices) maps
    span q(M1) onto span q(M2): equal ranks.  (iii) S_i = sum_{v in M_i} q(v) is positive definite (M_i spans K^N;
    all cells and facets passed to find_isos span, see boundaries/classify), and by (ii) S2 = gamma S1 gamma^*, so
    R2 = S2^{-1} = gamma^{-*} R1 gamma^{-1} and R2[v'] = R2[u_v^{-1} gamma v] = |u_v|^{-2} (gamma v)^* gamma^{-*} R1
    gamma^{-1} (gamma v) = R1[v]; with the bijection v -> v' the multisets {R1[v]} and {R2[v']} agree.  The value
    R[v] does not depend on the unit representative of the line (R[u v] = |u|^2 R[v] = R[v]).  So isomorphic cells
    have equal keys; find_isos(c1, c2) returns [] at once when c1.inv != c2.inv (its first test), so restricting
    a candidate list to the equal-key bucket removes exactly the calls that return [] without a search."""
    return (c.inv[0], c.inv[1], tuple((int(x.p), int(x.q)) for x in c.inv[2]))


def lattice_key(c):
    """Second Gamma-invariant (exact, cached as c.latkey): the elementary divisors d_1 | ... | d_2N of the finite
    abelian group O^N / Lambda(M), Lambda(M) = sum_{v in M} O v = Z-span{v, w v : v in M} in O^N = Z^{2N} (pairs
    (x_k, y_k) = x_k + y_k w).  Computed by flint fmpz_mat.hnf of the 2|M| x 2N generator matrix (exact; M spans K^N,
    so the first 2N HNF rows are a Z-basis of Lambda(M), checked) and fmpz_mat.snf of that 2N x 2N block (exact).

    Invariance (proof).  gamma in GL_N(O) acts on O^N by an O-linear, hence Z-linear, automorphism (gamma^{-1} has
    entries in O).  If gamma M1 = M2 as sets of lines, gamma v = u_v v' (u_v in O^x, v' in M2, bijection v -> v'),
    then gamma Lambda(M1) = sum O gamma v = sum O u_v v' = sum O v' = Lambda(M2) (O u_v = O).  So gamma induces a
    group isomorphism O^N / Lambda(M1) -> O^N / Lambda(M2), and the elementary divisors (unique by the structure
    theorem; SNF of any Z-basis matrix) agree.  The value does not depend on the unit representative of a line
    (O u v = O v).  Hence lattice_key(c1) != lattice_key(c2) implies that no gamma maps M1 onto M2, so
    find_isos(c1, c2) (which returns only verified gamma with gamma M1 = M2) returns [] for such a pair.
    Motivation: for |M| = N (3-cells, M a K-basis) the Gram matrix of R on M is the identity, so inv_key is the
    same for all of them and find_isos cannot prune; the index [O^N : Lambda(M)] = N(det M) separates them."""
    k = getattr(c, 'latkey', None)
    if k is None:
        F, N = c.F, c.N
        n2 = 2 * N
        H = _lattice_gens(F, N, c.vecs).hnf()
        assert all(H[i, i] != 0 for i in range(n2)) and all(H[i, j] == 0 for i in range(n2, H.nrows())
                                                              for j in range(n2)), 'lines do not span'
        S = fmpz_mat(n2, n2, [H[i, j] for i in range(n2) for j in range(n2)]).snf()
        assert S.is_snf()
        k = tuple(int(S[i, i]) for i in range(n2))
        c.latkey = k
    return k


def _lattice_gens(F, N, vecs):
    ent = []
    for v in vecs:
        ent += v
        for i in range(N):
            ent += F.omul((0, 1), (v[2 * i], v[2 * i + 1]))
    return fmpz_mat(2 * len(vecs), 2 * N, ent)


def sub_key(c):
    """Third Gamma-invariant (exact, cached as c.subkey): the sorted multiset, over v in M, of the invariant factors
    of Z^{2N} / Lambda(M \\ {v}) (the nonzero diagonal entries of the Smith normal form, flint fmpz_mat.snf, of the
    generator matrix of Lambda(M \\ {v}); they and their number determine the group up to isomorphism).
    Invariance (proof): with gamma, u_v, v -> v' as in lattice_key, gamma Lambda(M1 \\ {v}) = Lambda(M2 \\ {v'})
    and gamma is an automorphism of O^N = Z^{2N}, so the quotient groups are isomorphic for corresponding v; the
    bijection v -> v' makes the multisets equal.  Independent of unit representatives (O u v = O v)."""
    k = getattr(c, 'subkey', None)
    if k is None:
        F, N = c.F, c.N
        out = []
        for i in range(len(c.vecs)):
            S = _lattice_gens(F, N, c.vecs[:i] + c.vecs[i + 1:]).snf()
            assert S.is_snf()
            out.append(tuple(int(S[r, r]) for r in range(min(S.nrows(), 2 * N)) if S[r, r] != 0))
        k = tuple(sorted(out))
        c.subkey = k
    return k


def refine_candidates(c, idx, lst):
    """the positions j in idx (order kept) with lattice_key(lst[j]) == lattice_key(c) and, if more than one is left,
    sub_key(lst[j]) == sub_key(c).  Callers pass only j with lst[j].inv == c.inv.  Every dropped j has a different
    Gamma-invariant, so lst[j] is not Gamma-equivalent to c and find_isos between them returns []."""
    lk = lattice_key(c)
    idx = [j for j in idx if lattice_key(lst[j]) == lk]
    if len(idx) > 1:
        sk = sub_key(c)
        idx = [j for j in idx if sub_key(lst[j]) == sk]
    return idx


def inv_index(lst):
    """dict inv_key -> list of positions in lst (ascending, i.e. the order of a linear scan of lst)."""
    idx = {}
    for j, t in enumerate(lst):
        idx.setdefault(inv_key(t), []).append(j)
    return idx


def boundaries(F, N, bydim, chars, iso_limit=None, record=False):
    """for each cell sigma of dim n with n-1 in bydim: list of (j, {chi: coefficient}) for faces.
    record=True (export hook, no effect on results): also c.facet_records = one tuple per facet of the cone,
    (sorted line indices Z, j or None if non-spanning, transport gamma (first iso: gamma.lines(tau_j) = lines Z,
    column action) or None, {chi: per-facet coefficient, 0 if transport-dependent} or None).
    Facet matching: the candidates tau_j are only those with inv_key(tau_j) == inv_key(facet) (inv_index) and, if
    there is more than one, equal lattice_key and sub_key (refine_candidates), tried in increasing j.  All keys are
    Gamma-invariants (proofs in their docstrings), so every skipped j is not Gamma-equivalent to the facet and
    find_isos(tau_j, facet, limit) would return []; the remaining calls are the same calls in the same order as in
    a linear scan over all j.  So the match j, the transports (first iso and the iso_limit list) and all
    coefficients are identical to the linear scan.  The sign det_{bas_sigma}(q(p),
    gamma.bas_tau) does not depend on chi and is computed once per transport gamma."""
    index = {d: inv_index(lst) for d, lst in bydim.items()}
    for d, lst in bydim.items():
        for c in lst:
            c.faces = None
            if d - 1 not in bydim:
                continue
            out, recs = cell_faces(F, N, c, bydim[d - 1], index[d - 1], chars, iso_limit, record)
            c.faces = out
            if record:
                c.facet_records = recs


def cell_faces(F, N, c, lower, lower_idx, chars, iso_limit=None, record=False):
    """boundary of one cell c (c.contrib set): returns (faces, facet records or None) as described in boundaries;
    lower = the representatives of dimension c.dim - 1 (contrib set), lower_idx = inv_index(lower).
    Depends only on c.vecs, c.contrib, the vecs and contrib of the lower cells (in order), chars, iso_limit."""
    qc = [c.coords(q) for q in c.q]
    rays = cone_facets(qc)
    out = {}
    recs = [] if record else None
    for f, Z in rays:
        sub = [c.vecs[i] for i in sorted(Z)]
        if not V.spans_K(F, N, sub):
            if record:
                recs.append((sorted(Z), None, None, None))
            continue
        fc = V.Cell(F, N, sub)
        assert fc.rank == c.rank - 1
        match = None
        cand = lower_idx.get(inv_key(fc), ())
        if len(cand) > 1:
            cand = refine_candidates(fc, cand, lower)
        for j in cand:
            t = lower[j]
            isos = V.find_isos(t, fc, limit=iso_limit)
            if isos:
                match = (j, t, isos)
                break
        assert match is not None, ('spanning facet not in cell list: incomplete enumeration', c.dim, sub)
        j, t, isos = match
        p = next(i for i in range(len(c.vecs)) if i not in Z)
        sd = []
        for g in isos:
            rows = list(qc[p])
            for kk in t.bas:
                gv = V.omat_apply(F, g, t.vecs[kk])
                rows += c.coords(V.qvec(F, V.vecK(F, gv)))
            sd.append((V.sign(fmpq_mat(c.rank, c.rank, rows).det()), V.det_unit(F, g)))
        coef = {}
        for name, k in chars:
            vals = set()
            for s, du in sd:
                vals.add(s * F.unit_pow_sign(du, k))
            if t.contrib[name] and c.contrib[name]:
                assert len(vals) == 1, ('sign depends on transporting element', vals)
            coef[name] = vals.pop() if len(vals) == 1 else 0
        ent = out.setdefault(j, {name: 0 for name, _ in chars})
        for name in coef:
            ent[name] += coef[name]
        if record:
            recs.append((sorted(Z), j, isos[0], dict(coef)))
    return out, recs


# ------------------------------------------------------------------ exact rank of sparse integer matrices
DENSE_CHECK = 5_000_000   # boundary matrices with <= this many entries: rank also by flint fmpq_mat.rank (must agree)


def sparse_rank(cols, nrows, stats=None):
    """Exact rank over Q of the integer matrix with nrows rows and columns cols[b] = {row: nonzero int}.
    Structured Gaussian elimination: for a pivot (r, c) with a = M[r,c] != 0, rank M = 1 + rank S with the Schur
    complement S = M_{-r,-c} - M_{-r,c} M_{r,-c} / a.  Admissible pivots: a = +-1 (then 1/a = a, S is integral and
    computed with exact Python integers), or any a != 0 if row r or column c has no other nonzero entry (then
    S = M_{-r,-c}, no arithmetic).  The pivot order (shortest column, then shortest row: fill-in heuristic) only
    affects speed and memory, never the value.  When no admissible pivot is left, the remaining core matrix is
    passed to flint fmpq_mat.rank (exact).  Returns the rank; stats (dict) gets pivot and core sizes."""
    import heapq
    rows = {}
    colrows = {}
    for b, col in enumerate(cols):
        nz = {a: v for a, v in col.items() if v}
        if nz:
            colrows[b] = set(nz)
            for a, v in nz.items():
                assert 0 <= a < nrows and isinstance(v, int)
                rows.setdefault(a, {})[b] = v
    rank, npiv = 0, 0
    heap = [(len(rs), b) for b, rs in colrows.items()]
    heapq.heapify(heap)
    stuck = set()
    while heap:
        ln, c = heapq.heappop(heap)
        if c not in colrows:
            continue
        rs = colrows[c]
        if ln != len(rs):
            heapq.heappush(heap, (len(rs), c))
            continue
        if not rs:
            del colrows[c]
            continue
        if len(rs) == 1:
            cand = list(rs)
        else:
            cand = [r for r in rs if rows[r][c] in (1, -1) or len(rows[r]) == 1]
        if not cand:
            stuck.add(c)
            continue
        r = min(cand, key=lambda x: (len(rows[x]), x))
        a = rows[r][c]
        prow = rows.pop(r)
        for cc in prow:
            colrows[cc].discard(r)
        others = colrows.pop(c)
        assert not others or len(prow) == 1 or a in (1, -1)
        touched = set()
        for r2 in others:
            row2 = rows[r2]
            f = row2.pop(c)
            fac = f * a                      # = f / a for a = +-1; unused if prow has no other entry
            for cc, v in prow.items():
                if cc == c:
                    continue
                nv = row2.get(cc, 0) - fac * v
                if nv:
                    if cc not in row2:
                        colrows[cc].add(r2)
                    row2[cc] = nv
                elif cc in row2:
                    del row2[cc]
                    colrows[cc].discard(r2)
                touched.add(cc)
            if not row2:
                del rows[r2]
        for cc in prow:
            if cc != c and cc in colrows:
                touched.add(cc)
        for cc in touched:
            stuck.discard(cc)
            heapq.heappush(heap, (len(colrows[cc]), cc))
        rank += 1
        npiv += 1
    core_cols = sorted(c for c in colrows if colrows[c])
    core_rows = sorted({r for c in core_cols for r in colrows[c]})
    if stats is not None:
        stats.update({'pivots': npiv, 'core': (len(core_rows), len(core_cols))})
    if core_cols:
        rp = {r: k for k, r in enumerate(core_rows)}
        M = fmpq_mat(len(core_rows), len(core_cols))
        for b, c in enumerate(core_cols):
            for r in colrows[c]:
                M[rp[r], b] = rows[r][c]
        rank += M.rank()
    return rank


def homology(bydim, chars, N, complete_top=True, log=None):
    """rational homology of each twisted complex; returns {chi: {n: dim H_n}} and checks d o d = 0.
    If not complete_top (only a window of cells), H_n is reported only for n < max dim.
    Boundary matrices are kept sparse (column b = {row position: coefficient}, rows/columns = chi-contributing
    cells in list order); d o d = 0 is checked exactly on the sparse product; ranks by sparse_rank (exact),
    for matrices with <= DENSE_CHECK entries also by the dense flint fmpq_mat.rank (asserted equal)."""
    res = {}
    dims = sorted(bydim)
    for name, _ in chars:
        C = {d: [i for i, c in enumerate(bydim[d]) if c.contrib[name]] for d in dims}
        mats = {}
        for d in dims:
            if d - 1 not in bydim:
                continue
            rows, cols = C[d - 1], C[d]
            if not (rows and cols):
                mats[d] = None
                continue
            rpos = {j: a for a, j in enumerate(rows)}
            M = []
            for i in cols:
                col = {}
                for j, v in bydim[d][i].faces.items():
                    x = v.get(name, 0)
                    if x and j in rpos:
                        col[rpos[j]] = x
                M.append(col)
            mats[d] = (len(rows), M)
        for d in dims:
            if d in mats and d - 1 in mats and mats[d] is not None and mats[d - 1] is not None:
                A = mats[d - 1][1]
                for col in mats[d][1]:
                    acc = {}
                    for jp, v in col.items():
                        for a, w in A[jp].items():
                            acc[a] = acc.get(a, 0) + w * v
                    assert all(x == 0 for x in acc.values()), ('d o d != 0', name, d)
        ranks = {}

        def rank_of(d):
            if d not in ranks:
                if d not in mats or mats[d] is None:
                    ranks[d] = 0
                else:
                    nr, M = mats[d]
                    st = {}
                    r = sparse_rank(M, nr, st)
                    if nr * len(M) <= DENSE_CHECK:
                        Md = fmpq_mat(nr, len(M))
                        for b, col in enumerate(M):
                            for a, x in col.items():
                                Md[a, b] = x
                        assert Md.rank() == r, ('sparse rank != dense rank', name, d)
                        st['dense_check'] = True
                    if log is not None:
                        log(f'rank d_{d} ({name}): {nr} x {len(M)}, rank {r}, {st}')
                    ranks[d] = r
            return ranks[d]
        H = {}
        for d in (dims if complete_top else dims[:-1]):
            H[d] = len(C[d]) - rank_of(d) - rank_of(d + 1)
        res[name] = H
    return res


def mass(bydim):
    return sum((fmpq((-1) ** d, len(c.stab)) for d, lst in bydim.items() for c in lst), fmpq(0))


def fstr(x):
    return str(x)


def dump_json(F, N, bydim, chars, path):
    out = {'D': F.D, 'N': N, 'conventions': 'see vor_lib.py header', 'cells': {}}
    for d in sorted(bydim):
        out['cells'][d] = []
        for i, c in enumerate(bydim[d]):
            out['cells'][d].append({
                'index': i, 'lines': [list(v) for v in c.vecs], 'rank': c.rank,
                'interior_form': [fstr(x) for x in c.point] if c.point is not None else None,
                'stab_order': len(c.stab),
                'gens': [[list(map(list, row)) for row in g] for g in c.gens],
                'gen_or': [c.or_all[g] for g in c.gens], 'gen_det': [list(c.det_all[g]) for g in c.gens],
                'contributes': c.contrib,
                'faces': {str(j): v for j, v in (c.faces or {}).items()}})
    with open(path, 'w') as fh:
        json.dump(out, fh, separators=(',', ':'))
