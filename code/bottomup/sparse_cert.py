"""sparse_cert.py -- sparse exact selection of a cycle z and a cocycle phi for a nonzero class in H_n(Vor; chi).
Notation: D discriminant (paper: d = -2,-7,-11 for D = -8,-7,-11), rank N (paper n), cell dimension n (paper k); see paper's notation table.

PURPOSE.  For large complexes (e.g. GL_4, D = -11: |C_4|,|C_5|,|C_6| = 10497, 138926, 927189 contributing orbits
for chi = det) the dense nullspaces used by h5_certificate.py / export_cells.build_cert are infeasible.  This module
finds, by exact sparse elimination over Q,
  z   in C_n   with d_n z = 0                                   (a cycle),
  phi in C^n   with phi o d_{n+1} = 0                            (a cocycle),
  phi(z) != 0,
and writes them as a selection file (format below) that export_cells.py --cert-select turns into a certificate.
If z = d_{n+1} w were a boundary, phi(z) = (phi o d_{n+1})(w) = 0; so phi(z) != 0 proves [z] != 0 in H_n.

COMPLEX AND CONVENTIONS (identical to h5_certificate.py and export_cells.build_cert).
 * C_d = Q-vector space on the chi-contributing Gamma-orbits of WR d-cells (the stored representatives; flag
   'contributes'[chi] of vor_complex.dump_json, i.e. or_sigma * chi = +1 on Stab(sigma)), each oriented by the
   stored orientation basis.  A non-contributing orbit spans no chain: in (C_d (x) Q_chi)_Gamma its class is
   0 (some g in Stab(sigma) has or*chi = -1, so [sigma] = -[sigma]).
 * d_d: C_d -> C_{d-1} has the matrix entries 'faces'[j][chi] of the stored cells (vor_complex.boundaries:
   chi(gamma) * sign det(q(p), gamma.basis(tau_j)) summed over the facets matched to tau_j), restricted to pairs
   of contributing cells.  Stored coefficients of a contributing cell on a NON-contributing facet orbit are
   dropped (they are counted and reported; their value is transport dependent and they multiply the zero class).
 * Degree: Voronoi degree n <-> Steinberg homology H_n(V^chi) = H_{n-N+1}(GL_N(O); St (x) Q_chi) (DGGHSY Thm 3.7 and Borel-Serre duality for chi = 1; assumed for chi != 1);
   for N = 4, n = 5 <-> H_2(GL_4(O); St (x) Q_chi) (= H^10(GL_4(O); Q_chi) by Borel-Serre duality).
 * Ids: 'd{dim}_{index}', index = position in the input's list of that dimension (as in export_cells.py).
 * Inputs: the JSON of vor_complex.dump_json (plain or .gz; streamed cell by cell) or a per-cell export
   'gl-voronoi-cells/1' of export_cells.py (coefficient of (cell, rep) = sum of the per-facet 'producer_coeff').

METHOD (all decisions in exact Python integers / fractions.Fraction; no floating point decides anything).
 1. Structured Gaussian elimination of d_{n+1} (rows = n-cells, columns = (n+1)-cells), pivot order as in
    vor_complex.sparse_rank (shortest column first, admissible pivots +-1 or a singleton row/column; remaining
    "core" eliminated with arbitrary rational pivots if small, else its rank by flint and left unresolved).
    For each pivot (r, c, a) the column of the current Schur complement is recorded.  Left kernel: if
    M = [[a, u], [v, S']] (pivot first), then y' M = 0 iff y' = (-(y.v)/a, y) with y S = 0, S = S' - v u / a.
    So every y on the non-pivot rows with y S_final = 0 extends uniquely (back substitution in reverse pivot
    order) to a cocycle; for a row r0 that is zero in S_final, phi_{r0} := extension of e_{r0} (the fundamental
    circuit of r0 in the row matroid of d_{n+1}).
 2. Choice of the class: d_n restricted to the non-pivot rows NP of step 1 is eliminated; for a free column f
    the vector z_f (back substitution, right kernel) is a cycle supported on NP.  For r0 in NP that is zero in
    S_final, phi_{r0}(z_f) = z_f[r0] (phi_{r0} is e_{r0} on NP), so phi_{r0} detects the class of z_f iff
    z_f[r0] != 0.  Candidates r0 are ranked by the weighted support of phi_{r0}.
 3. Support reduction (heuristic, time bounded): local moves phi <- phi + t * (row tau of d_n) (a coboundary;
    the class and phi(z) are unchanged), t chosen to cancel entries, accepted if the weighted support drops.
 4. Small cycle: d_n (all columns) is eliminated with phi appended as an extra, never pivoted row; phi then
    becomes phi_B = phi - psi o d_n with phi_B = 0 on the pivot columns B, and for every free column f the
    fundamental cycle z_f satisfies phi(z_f) = phi_B[f].  Among the free f with phi_B[f] != 0 the z_f with the
    smallest support is taken.
 5. Independent verification (verify_file): re-reads the input file and checks, cell by cell and without any
    elimination data (three passes over the file, so the result does not depend on the order of its blocks;
    CLI --verify-selection, old name --verify), d_n z = 0, phi o d_{n+1} = 0 on every contributing (n+1)-cell, phi(z) != 0, that z and phi
    live on contributing n-cells, and d_n o d_{n+1} = 0 on the contributing complex; it also counts the rho
    cells (all (n+1)-orbits listing a cell of supp phi among their faces, as export_cells.build_cert defines rho).

RESTRICTED MODE (--restrict; replaces steps 1-2).  Step 1 needs the full elimination of d_{n+1}; for GL_4,
D = -11 (138926 x 927189) its Schur complement reaches ~1e8 entries (about 10 GB in this implementation at
100000 of 128689 pivots).  Instead, a row subset H of n-cells is chosen (here: plane rank c(L) >= 3, see
plane_ranks; a search heuristic, no input to the proof), the left kernel of d_{n+1}[H, columns meeting H] is
computed (every such vector is a cocycle of the whole complex), and its basis vectors are tested exactly for being
coboundaries (coboundary_residue: reduction modulo the rows of d_n).  The first non-coboundary is phi_raw; steps
3-5 follow, with proxy weights outside H multiplied by --bias.  If no basis vector is a non-coboundary, the
search fails (no class has a representative supported on H, as far as the resolved elimination shows).

COST PROXY (heuristic only, for step 2/3).  The certificate checker walks one star per cell of supp phi; the
cost of a star grows with the number of cofaces.  Proxy weight of an n-cell sigma:
    w(sigma) = sum over the (n+1)-orbits rho listing sigma among their faces of |Stab sigma| / |Stab rho|
(all orbits, any character; an estimate of the number of Stab(sigma)-classes of cofaces).  On the GL_4, D = -7
data (cells export + star logs) log w correlates with log(star time) at 0.95 (50 stars, checker) and 0.89
(700 stars, producer).  w is a float and only steers the heuristic.  Option --unit-weights: w = 1.
This w ("star weight" wstar, stored unmodified in Complex.wstar; 0 for an n-cell that is a facet of no (n+1)-orbit)
is the default steering weight.  The weight actually used (Complex.w, set by apply_weights) is
    w(sigma) = max(wstar(sigma), 1e-9) ** P  [* BIAS if sigma is outside H]    (1 with --unit-weights, then * BIAS)
    w(sigma) = +inf  if wstar(sigma) > CAP                                      ("forbidden" cells)
with P = --weight-power (default 1), BIAS = --bias (restricted mode only), CAP = --star-cap (default none).  With a
cap: (i) restricted mode first searches on H minus the forbidden cells and falls back to H if that subspace contains
no non-coboundary; (ii) step 3 adds the exact candidate exact_on_support(phi, S = non-forbidden cells), which
vanishes on every forbidden cell iff some cocycle of the class does (core of that elimination resolved); (iii) the
local search never introduces a forbidden cell; (iv) the LP fixes the forbidden variables to 0.  If no cocycle of
the class avoids the forbidden cells, the result contains some (reported as 'forbidden_in_supp'); it is still a
valid selection.  Option --kernel-order cost (restricted mode): the kernel vectors are tested in order of exact
weighted cost instead of the reachability support bound; --kernel-moves: the kernel vectors found to be coboundaries
(exact test) are added to the local-search moves.  None of these options enters a decision: phi stays an exact
cocycle in a fixed class (moves are exact coboundaries), and z, phi(z) and verify_file are exact as before.
Reported per selection ('star' stats): sum, max of wstar over supp phi, number of cells with wstar >= 100, number of
forbidden cells.

SELECTION FILE (JSON): {"format": "gl-voronoi-selection/1", "chi": NAME, "degree": n,
  "source": {"file": basename, "sha256": of the input file as stored}, "z": {ID: "int"}, "phi": {ID: "int"},
  "phi(z)": "int", "stats": {...}}.  z and phi are primitive integer vectors (scaled from the rationals).

Usage:
  python3 sparse_cert.py INPUT CHI N --out SEL.json [--summary SUMMARY.json] [--time-reduce SEC]
                         [--candidates K] [--unit-weights] [--no-verify]
  python3 sparse_cert.py --verify-selection INPUT SEL.json [--summary SUMMARY.json]
  python3 sparse_cert.py INPUT D N --plane-ranks PLANES.json          (c(L) per contributing n-cell, det character)
  python3 sparse_cert.py INPUT CHI N --out SEL.json --restrict PLANES.json 3 [--bias 1000]
                         [--star-cap CAP] [--weight-power P] [--kernel-order support|cost] [--kernel-moves]
"""
import sys, os, gzip, json, time, argparse, heapq, hashlib, resource, math
from fractions import Fraction


def log(msg):
    print(time.strftime('%H:%M:%S ') + msg + f'  [rss {rss_gb():.2f} GB]', flush=True)


def rss_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


# ================================================================ input
def _open_text(path):
    with open(path, 'rb') as fh:
        gz = fh.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if gz else open(path, 'r')


def file_sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b''):
            h.update(chunk)
    return h.hexdigest()


def input_format(path):
    with _open_text(path) as fh:
        head = fh.read(4096)
    return 'cells-export' if '"format":"gl-voronoi-cells/1"' in head.replace(' ', '') else 'vor-json'


def stream_vor_json(path, bufsize=1 << 24):
    """yield (dim, cell dict) for every cell of a vor_complex.dump_json file, in file order, without loading the
    whole file.  Layout: {..., "cells": {"3": [cell, ...], "4": [...], ...}} (dump_json, separators (',', ':'))."""
    dec = json.JSONDecoder()
    fh = _open_text(path)
    buf, pos, eof = '', 0, False

    def more():
        nonlocal buf, pos, eof
        chunk = fh.read(bufsize)
        if not chunk:
            eof = True
            return False
        buf = buf[pos:] + chunk
        pos = 0
        return True

    def peek():                       # next non-whitespace character (refilling as needed)
        nonlocal pos
        while True:
            while pos < len(buf) and buf[pos] in ' \n\r\t':
                pos += 1
            if pos < len(buf):
                return buf[pos]
            if not more():
                return ''

    while '"cells":' not in buf:
        assert more(), 'no "cells" key'
    pos = buf.index('"cells":') + len('"cells":')
    assert peek() == '{'
    pos += 1
    while True:
        ch = peek()
        if ch == '}':
            break
        if ch == ',':
            pos += 1
            continue
        assert ch == '"', ('unexpected', buf[pos:pos + 50])
        while buf.find(':', pos) < 0:
            assert more()
        e = buf.index(':', pos)
        dim = int(json.loads(buf[pos:e]))
        pos = e + 1
        assert peek() == '['
        pos += 1
        while True:
            ch = peek()
            if ch == ']':
                pos += 1
                break
            if ch == ',':
                pos += 1
                continue
            while True:
                try:
                    obj, end = dec.raw_decode(buf, pos)
                    break
                except json.JSONDecodeError:
                    assert more(), 'truncated JSON'
            pos = end
            yield dim, obj
    fh.close()


def cells_export_records(path):
    """yield (dim, index, contributes(chi->bool), stab_order, faces {rep index: {chi: coefficient}}) from a
    gl-voronoi-cells/1 export; coefficient = sum of producer_coeff over the facets with that rep."""
    with _open_text(path) as fh:
        E = json.load(fh)
    assert E.get('format') == 'gl-voronoi-cells/1'
    chars = list(E['characters'])
    recs = []
    for cid, r in E['cells'].items():
        d, i = int(r['dim']), int(r['index'])
        assert cid == f'd{d}_{i}'
        contrib = {nm: 'claimed' in r['orientability'][nm] for nm in chars}
        st = next(iter(r['orientability'].values()))['stab_order']
        faces = {}
        for f in r['facets']:
            if 'rep' not in f:
                continue
            dd, j = f['rep'][1:].split('_')
            assert int(dd) == d - 1
            ent = faces.setdefault(int(j), {nm: 0 for nm in chars})
            for nm, v in f.get('producer_coeff', {}).items():
                ent[nm] += v
        recs.append((d, i, contrib, st, faces))
    recs.sort(key=lambda x: (x[0], x[1]))
    return recs


def records(path):
    """uniform iterator: (dim, index, contributes, stab_order, faces {int j: {chi: int}}) in (dim, index) order."""
    if input_format(path) == 'cells-export':
        yield from cells_export_records(path)
        return
    for d, c in stream_vor_json(path):
        yield d, c['index'], c['contributes'], c['stab_order'], {int(j): v for j, v in c['faces'].items()}


class Complex:
    """the chi-twisted complex in degrees n-1, n, n+1 (contributing orbits only), sparse, plus weights."""

    def __init__(self, path, chi, n, unit_weights=False):
        t0 = time.time()
        self.path, self.chi, self.n = path, chi, n
        self.ncells = {}                         # all orbits per dim
        self.ids = {n - 1: [], n: [], n + 1: []}  # orbit indices of contributing cells, increasing
        pos = {n - 1: {}, n: {}}
        stab_all_n = {}                          # orbit index -> |Stab|, all n-cells
        wall = {}                                # orbit index of n-cell -> proxy weight (float, heuristic only)
        self.cols = {n: [], n + 1: []}           # per contributing column: list of (row position, int)
        self.dropped = {n: [0, 0], n + 1: [0, 0]}  # [entries on non-contributing rows, of which nonzero]
        last = (-1, -1)
        for d, i, contrib, st, faces in records(path):
            assert (d, i) > last, 'cells not in (dim, index) order'
            last = (d, i)
            self.ncells[d] = self.ncells.get(d, 0) + 1
            assert i == self.ncells[d] - 1, 'indices not consecutive'
            if d == n:
                stab_all_n[i] = st
            if d == n + 1:
                for j in faces:
                    wall[j] = wall.get(j, 0.0) + stab_all_n[j] / st
            if d not in self.ids or not contrib[chi]:
                continue
            self.ids[d].append(i)
            if d in pos:
                pos[d][i] = len(self.ids[d]) - 1
            if d in self.cols:
                col = []
                for j, cf in faces.items():
                    v = cf.get(chi, 0)
                    assert isinstance(v, int)
                    p = pos[d - 1].get(j)
                    if p is None:
                        self.dropped[d][0] += 1
                        self.dropped[d][1] += v != 0
                    elif v:
                        col.append((p, v))
                col.sort()
                self.cols[d].append(col)
        self.dim = {d: len(self.ids[d]) for d in self.ids}
        ids_n = self.ids[n]
        self.wstar = [wall.get(i, 0.0) for i in ids_n]
        self.unit_weights = unit_weights
        self.w = [1.0 if unit_weights else max(x, 1e-9) for x in self.wstar]
        self.forbidden = set()
        self.stab = [stab_all_n[i] for i in ids_n]
        # rows of d_n (the coboundary of the 4-cell basis vectors), as dicts column -> value
        self.rows_n = [dict() for _ in range(self.dim[n - 1])]
        for b, col in enumerate(self.cols[n]):
            for p, v in col:
                self.rows_n[p][b] = v
        nnz = {d: sum(len(c) for c in self.cols[d]) for d in self.cols}
        log(f'loaded {os.path.basename(path)}: orbits {dict(sorted(self.ncells.items()))}; contributing '
            f'{self.dim}; nnz d_{n} {nnz[n]}, d_{n+1} {nnz[n+1]}; dropped (non-contributing rows: entries, nonzero) '
            f'{self.dropped} [{time.time()-t0:.0f}s]')

    def cid(self, d, p):
        return f'd{d}_{self.ids[d][p]}'

    @classmethod
    def from_matrices(cls, n, dims, cols_n, cols_n1, w=None, chi='det'):
        """test constructor: dims = (|C_{n-1}|, |C_n|, |C_{n+1}|), columns as lists of (row, int)."""
        self = cls.__new__(cls)
        self.path, self.chi, self.n = None, chi, n
        self.ids = {n - 1 + k: list(range(dims[k])) for k in range(3)}
        self.dim = {d: len(v) for d, v in self.ids.items()}
        self.ncells = dict(self.dim)
        self.cols = {n: [sorted(c) for c in cols_n], n + 1: [sorted(c) for c in cols_n1]}
        self.dropped = {n: [0, 0], n + 1: [0, 0]}
        self.w = list(w) if w else [1.0] * dims[1]
        self.wstar = list(self.w)
        self.unit_weights = False
        self.forbidden = set()
        self.stab = [1] * dims[1]
        self.rows_n = [dict() for _ in range(dims[0])]
        for b, col in enumerate(self.cols[n]):
            for p, v in col:
                self.rows_n[p][b] = v
        return self


def apply_weights(cx, H=None, bias=1.0, cap=None, power=1.0):
    """set cx.w (steering weights, header 'COST PROXY') and cx.forbidden (positions with wstar > cap) from
    cx.wstar.  Without cap / power the values are those of the original code (max(wstar, 1e-9), times bias outside
    H).  Heuristic only."""
    w = [1.0 if cx.unit_weights else max(x, 1e-9) for x in cx.wstar]
    if power != 1.0:
        w = [x ** power for x in w]
    if H is not None:
        w = [x if p in H else x * bias for p, x in enumerate(w)]
    cx.forbidden = set() if cap is None else {p for p, x in enumerate(cx.wstar) if x > cap}
    for p in cx.forbidden:
        w[p] = math.inf
    cx.w = w
    return cx


def star_stats(phi, cx):
    """report only: star weights (wstar, unmodified) over supp phi."""
    ws = [cx.wstar[k] for k, v in phi.items() if v]
    return {'supp': len(ws), 'wstar_total': round(sum(ws), 2), 'wstar_max': round(max(ws, default=0.0), 2),
            'n_wstar_ge_100': sum(1 for x in ws if x >= 100), 'forbidden_in_supp':
            sum(1 for k, v in phi.items() if v and k in cx.forbidden)}


def jnum(x):
    """JSON-safe rounded float (inf -> 'inf')."""
    return round(x, 2) if math.isfinite(x) else 'inf'


# ================================================================ elimination
class Elimination:
    """structured Gaussian elimination of an integer matrix given by columns (list of [(row, value)]).
    record='left': per pivot the current column (rows != pivot row) -> left kernel vectors.
    record='right': per pivot the current pivot row (cols != pivot col) -> right kernel vectors.
    extra: a row vector {col: value} reduced along (never pivoted); see header, step 4.
    Core: when no admissible pivot (+-1, singleton row or column) is left, the remaining matrix is eliminated
    with arbitrary rational pivots if it has <= core_limit row x column product, else only its rank is computed
    (flint, exact) and the core rows/columns are reported as unresolved.
    allowed: if given, only these columns are pivoted; the others are carried along (their entries enter the
    pivot rows, hence the reduction of extra), as needed for the exact reconstruction in step 3."""

    def __init__(self, cols, nrows, record='left', extra=None, core_limit=4_000_000, logf=None,
                 colprio=None, allowed=None):
        # Data structures (memory matters: D = -11 has ~1e8 Schur entries at the peak):
        #   rows[r] = {c: value} (exact), cnt[c] = exact number of nonzeros of column c,
        #   colrows[c] = list of rows that MAY contain c (stale entries removed lazily by _col),
        #   heap of (count, prio, c) with at most one live entry per column (keyed[c] = its count); a column whose
        #   count grew is re-pushed when its old (smaller) key is popped; a decrease pushes a new key.
        t0 = time.time()
        self.nrows, self.ncols = nrows, len(cols)
        self.record = record
        rows = {}
        colrows = {}
        cnt = [0] * len(cols)
        for b, col in enumerate(cols):
            lst = []
            for a, v in col:
                if v:
                    assert 0 <= a < nrows
                    rows.setdefault(a, {})[b] = v
                    lst.append(a)
            if lst:
                colrows[b] = lst
                cnt[b] = len(lst)
        self.rows, self.colrows, self.cnt = rows, colrows, cnt
        self.piv = []                    # (r, c, a, rec)
        self.extra = dict(extra) if extra is not None else None
        self.pivrow, self.pivcol = set(), set()
        prio = colprio or (lambda c: 0)
        ok = (lambda c: True) if allowed is None else (lambda c: c in allowed)
        self.allowed = allowed
        keyed = {}
        heap = []
        for b in colrows:
            if ok(b):
                heap.append((cnt[b], prio(b), b))
                keyed[b] = cnt[b]
        heapq.heapify(heap)
        npiv = 0
        while heap:
            ln, _, c = heapq.heappop(heap)
            if keyed.get(c) != ln:
                continue                 # superseded entry
            del keyed[c]
            if c not in colrows or c in self.pivcol:
                continue
            if cnt[c] != ln:             # count grew since the push
                heapq.heappush(heap, (cnt[c], prio(c), c))
                keyed[c] = cnt[c]
                continue
            rs = self._col(c)
            if not rs:
                continue
            if len(rs) == 1:
                cand = rs
            else:
                cand = [r for r in rs if rows[r][c] in (1, -1) or len(rows[r]) == 1]
            if not cand:
                continue                 # stuck for now (not keyed): re-pushed when touched
            r = min(cand, key=lambda x: (len(rows[x]), x))
            touched = self._pivot(r, c)
            for cc in touched:
                if ok(cc) and cc not in self.pivcol:
                    k = keyed.get(cc)
                    if k is None or cnt[cc] < k:
                        heapq.heappush(heap, (cnt[cc], prio(cc), cc))
                        keyed[cc] = cnt[cc]
            npiv += 1
            if logf and npiv % 20000 == 0:
                logf(f'  elimination: {npiv} pivots, {len(rows)} rows left, Schur nnz {sum(cnt)}, heap {len(heap)} '
                     f'[{time.time()-t0:.0f}s]')
        del heap, keyed
        self.unit_pivots = npiv
        core_cols = sorted(c for c in colrows if cnt[c] and ok(c) and c not in self.pivcol)
        core_rows = sorted({r for c in core_cols for r in self._col(c)})
        self.core_shape = (len(core_rows), len(core_cols))
        self.core_rank = 0
        self.core_resolved = True
        if core_cols and len(core_rows) * len(core_cols) <= core_limit:
            while True:
                live = [c for c in colrows if cnt[c] and ok(c) and c not in self.pivcol]
                if not live:
                    break
                best = None
                for c in live:
                    rs = self._col(c)
                    for r in rs:
                        key = ((len(rs) - 1) * (len(rows[r]) - 1), abs(rows[r][c]), r, c)
                        if best is None or key < best:
                            best = key
                _, _, r, c = best
                self._pivot(r, c)
                self.core_rank += 1
        elif core_cols:
            from flint import fmpq_mat
            rp = {r: k for k, r in enumerate(core_rows)}
            M = fmpq_mat(len(core_rows), len(core_cols))
            for b, c in enumerate(core_cols):
                for r in self._col(c):
                    M[rp[r], b] = rows[r][c]
            self.core_rank = M.rank()
            self.core_resolved = False
        self.core_rows = set(core_rows) if not self.core_resolved else set()
        self.core_cols = set(core_cols) if not self.core_resolved else set()
        self.rank = len(self.piv) + (0 if self.core_resolved else self.core_rank)
        self.time = time.time() - t0
        del self.rows, self.colrows, self.cnt
        if logf:
            logf(f'  elimination done: rank {self.rank} ({self.unit_pivots} unit/singleton pivots, core '
                 f'{self.core_shape} rank {self.core_rank}, resolved {self.core_resolved}) [{self.time:.0f}s]')

    def _col(self, c):
        """the rows containing column c now (cleans the lazy list)."""
        rows = self.rows
        lst = self.colrows.get(c, [])
        live = list(dict.fromkeys(r for r in lst if r in rows and c in rows[r]))
        assert len(live) == self.cnt[c], ('column count out of sync', c, len(live), self.cnt[c])
        if live:
            self.colrows[c] = live
        else:
            self.colrows.pop(c, None)
        return live

    def _pivot(self, r, c):
        rows, colrows, cnt = self.rows, self.colrows, self.cnt
        others = [x for x in self._col(c) if x != r]
        a = rows[r][c]
        prow = rows.pop(r)
        for cc in prow:
            cnt[cc] -= 1
        colrows.pop(c, None)
        rec_col = [(r2, rows[r2][c]) for r2 in others]
        rec_row = [(cc, v) for cc, v in prow.items() if cc != c]
        unit = a in (1, -1)
        if self.extra is not None and c in self.extra:
            t = self.extra.pop(c) * a if unit else Fraction(self.extra.pop(c)) / a
            for cc, v in rec_row:
                nv = self.extra.get(cc, 0) - t * v
                if nv:
                    self.extra[cc] = nv
                else:
                    self.extra.pop(cc, None)
        touched = set(cc for cc, _ in rec_row)
        for r2, f in rec_col:
            row2 = rows[r2]
            del row2[c]
            fac = f * a if unit else Fraction(f) / a
            for cc, v in rec_row:
                old = row2.get(cc)
                nv = (old or 0) - fac * v
                if nv:
                    if old is None:
                        colrows.setdefault(cc, []).append(r2)
                        cnt[cc] += 1
                    row2[cc] = nv
                elif old is not None:
                    del row2[cc]
                    cnt[cc] -= 1
            if not row2:
                del rows[r2]
        cnt[c] = 0
        self.piv.append((r, c, a, rec_col if self.record == 'left' else rec_row if self.record == 'right' else None))
        self.pivrow.add(r)
        self.pivcol.add(c)
        return touched

    def zero_rows(self):
        """non-pivot rows that are zero in the final Schur complement (left kernel coordinates)."""
        return [r for r in range(self.nrows) if r not in self.pivrow and r not in self.core_rows]

    def free_cols(self):
        """non-pivot columns that are zero in the final Schur complement (right kernel coordinates)."""
        return [c for c in range(self.ncols) if c not in self.pivcol and c not in self.core_cols
                and (self.allowed is None or c in self.allowed)]

    def left_vector(self, y):
        """y: {row: value} on zero rows -> phi with phi M = 0 (back substitution, reverse pivot order)."""
        assert self.record == 'left'
        phi = dict(y)
        for r, c, a, col in reversed(self.piv):
            s = 0
            for r2, f in col:
                v = phi.get(r2)
                if v:
                    s += v * f
            if s:
                phi[r] = -s * a if a in (1, -1) else -Fraction(s) / a
        return phi

    def right_vector(self, x):
        """x: {col: value} on free columns -> z with M z = 0."""
        assert self.record == 'right'
        z = dict(x)
        for r, c, a, row in reversed(self.piv):
            s = 0
            for cc, v in row:
                u = z.get(cc)
                if u:
                    s += u * v
            if s:
                z[c] = -s * a if a in (1, -1) else -Fraction(s) / a
        return z

    def left_support(self, r0, cap=None):
        """support size of left_vector({r0: 1}) by reachability (no arithmetic; an upper bound: cancellation
        can only shrink the support).  cap: stop early."""
        sup = {r0}
        for r, c, a, col in reversed(self.piv):
            for r2, _ in col:
                if r2 in sup:
                    sup.add(r)
                    break
            if cap and len(sup) > cap:
                return None
        return len(sup)


# ================================================================ helpers
def integral(vec):
    """scale a rational vector {k: Fraction|int} to a primitive integer vector (positive first entry)."""
    vec = {k: v for k, v in vec.items() if v}
    den = 1
    for v in vec.values():
        if isinstance(v, Fraction):
            den = den * v.denominator // math.gcd(den, v.denominator)
    out = {k: int(v * den) for k, v in vec.items()}
    g = 0
    for v in out.values():
        g = math.gcd(g, v)
    first = out[min(out)]
    s = 1 if first > 0 else -1
    return {k: s * v // g for k, v in out.items()}


def apply_cols(cols, x):
    """M x for M given by columns, x = {col: value}."""
    out = {}
    for c, v in x.items():
        for r, a in cols[c]:
            out[r] = out.get(r, 0) + a * v
    return {r: v for r, v in out.items() if v}


def pair(phi, z):
    return sum(v * phi.get(k, 0) for k, v in z.items())


def wsupp(phi, w):
    return sum(w[k] for k, v in phi.items() if v)


# ================================================================ support reduction (heuristic)
def reduce_support(phi, rows_n, colrows_n, w, time_limit, logf=None):
    """local search: phi <- phi + t * row_tau (row of d_n = coboundary of the n-1 cell tau), t cancelling one
    entry; accept if the weighted support strictly decreases.  Exact values (Fraction); weights only steer."""
    t0 = time.time()
    phi = {k: v for k, v in phi.items() if v}
    passes, moves = 0, 0
    while time.time() - t0 < time_limit:
        passes += 1
        improved = 0
        cand = set()
        for k in phi:
            cand.update(colrows_n[k])
        for tau in sorted(cand):
            if time.time() - t0 > time_limit:
                break
            row = rows_n[tau]
            if not row:
                continue
            ts = {}
            for k, a in row.items():
                v = phi.get(k)
                if v:
                    t = Fraction(-v) / a if a not in (1, -1) else -v * a
                    ts[t] = ts.get(t, 0.0) + w[k]
            if not ts:
                continue
            base_new = sum(w[k] for k in row if k not in phi)
            best_t, best_gain = None, 1e-12
            for t, killed in ts.items():
                gain = killed - base_new
                if gain > best_gain:
                    best_t, best_gain = t, gain
            if best_t is None:
                continue
            for k, a in row.items():
                nv = phi.get(k, 0) + best_t * a
                if nv:
                    phi[k] = nv
                else:
                    phi.pop(k, None)
            improved += 1
            moves += 1
        if logf:
            logf(f'  reduce pass {passes}: {improved} moves, |supp phi| {len(phi)}, cost {wsupp(phi, w):.1f}')
        if not improved:
            break
    return phi, {'passes': passes, 'moves': moves, 'seconds': round(time.time() - t0, 1)}


def lp_support_guesses(cx, phi0, starts, time_limit=1800.0, eps=0.1, logf=None):
    """HINT ONLY (floating point, scipy HiGHS): weighted L1 minimisation over the class phi0 + {psi o d_n}:
        min sum_k c_k |phi_k|  s.t.  phi = phi0 - psi d_n   (phi = p - q, p, q >= 0; psi free).
    One LP per entry of starts: None -> c = proxy weights w; a cocycle phi_s -> reweighted
    c_k = w_k / (|phi_s[k]| / max|phi_s| + eps) (favours supp phi_s; reweighted L1 as a proxy for the support
    size); 'chain' -> reweighted from the float solution of the previous LP.  Returns one support guess per LP
    ({k : |phi_k| > 1e-9 max|phi|}).  Every guess is made exact by exact_on_support, which does not trust it."""
    import numpy as np
    import scipy.sparse as sp
    from scipy.optimize import linprog
    n = cx.n
    m, r = cx.dim[n], cx.dim[n - 1]
    w = np.array(cx.w, dtype=float)
    forb = ~np.isfinite(w)                                      # forbidden cells (--star-cap): fixed to 0
    w[forb] = 0.0
    ri, ci, vv = [], [], []
    for b, col in enumerate(cx.cols[n]):
        for a, v in col:
            ri.append(b)
            ci.append(a)
            vv.append(float(v))
    Dt = sp.csr_matrix((vv, (ri, ci)), shape=(m, r))           # (psi d_n)_b = sum_a psi_a d_n[a, b]
    I = sp.identity(m, format='csr')
    A = sp.hstack([I, -I, Dt]).tocsr()                          # p - q + psi d_n = phi0
    mx = max(abs(v) for v in phi0.values())
    b = np.zeros(m)
    for k, v in phi0.items():
        b[k] = float(Fraction(v) / mx)
    pb = [(0, 0) if f else (0, None) for f in forb.tolist()]
    bounds = pb + pb + [(None, None)] * r
    out = []
    prev = None
    t0 = time.time()
    for it, st in enumerate(starts):
        left = time_limit - (time.time() - t0)
        if left <= 10:
            break
        if st is None:
            c = w.copy()
        else:
            if isinstance(st, str):
                if prev is None:
                    continue
                mag = np.abs(prev)
            else:
                mag = np.zeros(m)
                sm = max(abs(v) for v in st.values())
                for k, v in st.items():
                    mag[k] = abs(float(Fraction(v) / sm))
            c = w / (mag / mag.max() + eps)
        t = time.time()
        res = linprog(np.concatenate([c, c, np.zeros(r)]), A_eq=A, b_eq=b, bounds=bounds, method='highs',
                      options={'time_limit': left})
        if res.status != 0 or res.x is None:
            if logf:
                logf(f'  LP {it}: status {res.status} ({res.message}); skipped')
            continue
        phi = res.x[:m] - res.x[m:2 * m]
        prev = phi
        amax = float(np.abs(phi).max())
        S = set(np.flatnonzero(np.abs(phi) > 1e-9 * amax).tolist())
        out.append(S)
        if logf:
            logf(f'  LP {it}: support guess {len(S)}, weighted {float(w[list(S)].sum()):.1f} [{time.time()-t:.0f}s]')
    return out


def exact_on_support(cx, phi0, S):
    """exact: eliminate d_n pivoting only on columns outside S, with phi0 as extra row.  The result
    phi = phi0 - psi d_n (a cocycle in the class of phi0) vanishes on the pivot columns, hence on every column
    outside S if some cocycle of the class vanishes there (they span the same space); otherwise its support
    exceeds S.  Exact integers / Fractions."""
    n = cx.n
    allowed = set(range(cx.dim[n])) - set(S)
    E = Elimination(cx.cols[n], cx.dim[n - 1], record=None, extra=phi0, allowed=allowed)
    return {k: v for k, v in E.extra.items() if v}


# ================================================================ restricted search (heuristic choice of H)
def plane_ranks(path, n, D, N=4):
    """for every chi-contributing n-cell (character det assumed by the caller's input) the pair
    (c, m): c = max over K-planes W spanned by two lines of L of rk_Q span{q(v) : v in L, v in W}, m = number of
    lines of L in a maximising W (exact, export_cells.Ring / echelon).  Used only to choose a row subset H."""
    import itertools
    from export_cells import Ring, echelon
    R = Ring(D, N)

    def krank(vs):
        rows = []
        for v in vs:
            rows.append(list(v))
            wv = []
            for i in range(N):
                wv += R.mul((0, 1), (v[2 * i], v[2 * i + 1]))
            rows.append(wv)
        return echelon(rows)[0] // 2

    out = {}
    if input_format(path) == 'cells-export':
        with _open_text(path) as fh:
            E = json.load(fh)
        it = ((int(r['dim']), int(r['index']), r['lines'], 'claimed' in r['orientability']['det'])
              for r in E['cells'].values())
    else:
        it = ((d, c['index'], c['lines'], c['contributes']['det']) for d, c in stream_vor_json(path))
    for d, i, L, ok in it:
        if d != n or not ok:
            continue
        best = (0, 0)
        for a, b in itertools.combinations(range(len(L)), 2):
            if krank([L[a], L[b]]) < 2:
                continue
            W = [v for v in L if krank([L[a], L[b], v]) == 2]
            best = max(best, (echelon([R.q(v) for v in W])[0], len(W)))
        out[i] = best
    return out


def coboundary_residue(E5, phi):
    """reduce phi modulo the row space of d_n (E5 = Elimination of d_n, record='right', core resolved):
    returns phi - psi d_n vanishing on the pivot columns; it is 0 iff phi is a coboundary.  Exact."""
    assert E5.record == 'right' and E5.core_resolved
    phi = {k: v for k, v in phi.items() if v}
    for r, c, a, row in E5.piv:
        x = phi.pop(c, 0)
        if not x:
            continue
        t = x * a if a in (1, -1) else Fraction(x) / a
        for cc, v in row:
            nv = phi.get(cc, 0) - t * v
            if nv:
                phi[cc] = nv
            else:
                phi.pop(cc, None)
    return phi


def restricted_cocycle(cx, H, time_limit=1800.0, logf=log, order='support', moves=False, move_cap=50000):
    """a cocycle supported on the n-cell positions H that is not a coboundary: left kernel of d_{n+1}
    restricted to the rows H and the columns meeting H (a cocycle of the whole complex, since every other column
    has no entry in H); its basis vectors (zero rows of the elimination) are tested with coboundary_residue, in
    order of support size (order='support', reachability bound) or of exact weighted cost wsupp(., cx.w)
    (order='cost'; then every basis vector is computed).  Raises if none is found (then no class has a
    representative supported on H, as far as the resolved part of the elimination shows).
    moves=True: also returns the basis vectors found (exactly) to be coboundaries, with support <= move_cap, as
    extra local-search moves (they keep the class).  Returns (phi, stats, moves list)."""
    n = cx.n
    t0 = time.time()
    H = sorted(H)
    hpos = {k: i for i, k in enumerate(H)}
    sub = []
    for col in cx.cols[n + 1]:
        e = [(hpos[a], v) for a, v in col if a in hpos]
        if e:
            sub.append(e)
    logf(f'restricted: {len(H)} rows, {len(sub)} columns meeting them')
    E = Elimination(sub, len(H), record='left', logf=logf)
    del sub
    zr = E.zero_rows()
    E5 = Elimination(cx.cols[n], cx.dim[n - 1], record='right')
    st = {'H': len(H), 'rank': E.rank, 'core': list(E.core_shape), 'core_resolved': E.core_resolved,
          'zero_rows': len(zr), 'tested': 0, 'order': order}
    vec = lambda r: {H[k]: v for k, v in E.left_vector({r: 1}).items() if v}
    if order == 'cost':
        cand = []
        for r in zr:                                    # vectors recomputed below (memory)
            ph = vec(r)
            cand.append((wsupp(ph, cx.w), len(ph), r, None))
        cand.sort(key=lambda x: x[:3])
    else:
        cand = [(None, s_, r, None) for s_, r in sorted((E.left_support(r), r) for r in zr)]
    found, cob = None, []
    for _, _, r, ph in cand:
        if time.time() - t0 > time_limit:
            break
        st['tested'] += 1
        if ph is None:
            ph = vec(r)
        res = coboundary_residue(E5, ph)
        if res:
            if found is None:
                found = ph
                st.update({'supp_phi_raw': len(ph), 'cost_phi_raw': jnum(wsupp(ph, cx.w)),
                           'seconds': round(time.time() - t0, 1)})
                logf(f'  restricted cocycle: |supp| {len(ph)}, cost {wsupp(ph, cx.w):.1f} (tested {st["tested"]} '
                     f'of {len(zr)} kernel vectors, order {order})')
                if not moves:
                    break
        elif moves and len(ph) <= move_cap:
            cob.append(integral(ph))
    if found is None:
        raise AssertionError(f'restricted search: no non-coboundary among {st["tested"]} of {len(zr)} kernel vectors')
    if moves:
        st['coboundary_moves'] = len(cob)
    return found, st, cob


# ================================================================ selection
def select(cx, time_reduce=600.0, n_candidates=200, lp_rounds=3, lp_time=1800.0, restrict=None, logf=log,
           kernel_order='support', kernel_moves=False):
    """restrict: optional set of n-cell positions H; then steps 1-2 are replaced by restricted_cocycle (a
    non-coboundary cocycle supported on H, if one exists), and z is checked only at step 4.  With forbidden cells
    (cx.forbidden, see apply_weights) the restricted search first uses H minus cx.forbidden, else H."""
    n = cx.n
    st = {'n': n, 'chi': cx.chi, 'contributing': {str(d): cx.dim[d] for d in cx.dim},
          'dropped_noncontrib_rows': {f'd_{d}': cx.dropped[d] for d in cx.dropped}}
    t0 = time.time()
    zf = None
    extra_moves = []
    if restrict is not None:
        kw = dict(logf=logf, order=kernel_order, moves=kernel_moves)
        res = None
        if cx.forbidden and set(restrict) & cx.forbidden:
            try:
                res = restricted_cocycle(cx, set(restrict) - cx.forbidden, **kw)
                res[1]['H_minus_forbidden'] = True
            except AssertionError as e:
                logf(f'  restricted search on H minus {len(set(restrict) & cx.forbidden)} forbidden cells failed '
                     f'({e}); falling back to H')
        if res is None:
            res = restricted_cocycle(cx, restrict, **kw)
            res[1]['H_minus_forbidden'] = False
        phi, st['restricted'], extra_moves = res
        val = None
    else:
        # 1. left elimination of d_{n+1}
        logf(f'step 1: elimination of d_{n+1} ({cx.dim[n]} x {cx.dim[n+1]})')
        E1 = Elimination(cx.cols[n + 1], cx.dim[n], record='left', logf=logf)
        cx.cols[n + 1] = None                       # not needed below (verify_file re-reads the input); frees memory
        zr = E1.zero_rows()
        NP = sorted(set(zr) | E1.core_rows)
        st['step1'] = {'rank_d_n+1': E1.rank, 'unit_pivots': E1.unit_pivots, 'core': list(E1.core_shape),
                       'core_rank': E1.core_rank, 'core_resolved': E1.core_resolved, 'zero_rows': len(zr),
                       'seconds': round(E1.time, 1), 'recorded_entries': sum(len(p[3]) for p in E1.piv)}
        # 2. cycles supported on the non-pivot rows NP: elimination of d_n restricted to the columns NP
        logf(f'step 2: elimination of d_{n} on the {len(NP)} non-pivot columns')
        sub = [cx.cols[n][k] for k in NP]
        E2 = Elimination(sub, cx.dim[n - 1], record='right', logf=logf)
        free2 = E2.free_cols()
        zrs = set(zr)
        st['step2'] = {'columns': len(NP), 'rank': E2.rank, 'free': len(free2)}
        zf = None
        for f in free2:
            if NP[f] in zrs:
                zl = E2.right_vector({f: 1})
                zf = {NP[k]: v for k, v in zl.items() if v}
                break
        assert zf is not None, 'no free column on a zero row: core handling needed (not implemented)'
        assert not apply_cols(cx.cols[n], zf), 'z_f is not a cycle'
        cands = sorted(k for k in zf if k in zrs)
        logf(f'  cycle on NP: |supp| {len(zf)}, candidate rows r0 (zero rows in supp) {len(cands)}')
        # rank candidates by support size (reachability bound), then compute exactly
        tsup = time.time()
        sizes = []
        cap = None
        for k in cands[:max(n_candidates * 20, 1000)]:
            s = E1.left_support(k, cap=cap)
            if s is not None:
                sizes.append((s, k))
                sizes.sort()
                if len(sizes) >= n_candidates:
                    cap = sizes[n_candidates - 1][0]
                    sizes = sizes[:n_candidates]
            if time.time() - tsup > max(60.0, time_reduce / 4):
                break
        best = None
        for s, k in sizes[:max(5, n_candidates // 10)]:
            phi = E1.left_vector({k: 1})
            phi = {a: v for a, v in phi.items() if v}
            c = wsupp(phi, cx.w)
            if best is None or c < best[0]:
                best = (c, k, phi)
        _, r0, phi = best
        val = pair(phi, zf)
        assert val == zf[r0] and val != 0, 'phi_{r0}(z_f) != z_f[r0]'
        st['step2'].update({'supp_z_NP': len(zf), 'candidates_r0': len(cands), 'candidates_scanned': len(sizes),
                            'r0': cx.cid(n, r0), 'supp_phi_raw': len(phi), 'cost_phi_raw': round(wsupp(phi, cx.w), 2),
                            'seconds_candidates': round(time.time() - tsup, 1)})
        logf(f'  phi_r0: r0 = {cx.cid(n, r0)}, |supp phi| {len(phi)}, cost {wsupp(phi, cx.w):.1f}')
        del E1, E2
    # 3. support reduction modulo coboundaries: (a) local search from phi_r0; (b) LP support guesses (hint),
    #    each made exact by exact_on_support, then local search; the candidate of least proxy cost is kept.
    #    Moves: rows of d_n, plus (kernel_moves) coboundaries found by restricted_cocycle.  With forbidden cells:
    #    (c) exact elimination of the forbidden cells from phi_local (exact_on_support), then local search.
    moves_rows = cx.rows_n + extra_moves
    colrows_n = [[] for _ in range(cx.dim[n])]
    for tau, row in enumerate(moves_rows):
        for k in row:
            colrows_n[k].append(tau)
    cands3 = []
    phi_ls, rst = reduce_support(phi, moves_rows, colrows_n, cx.w, time_reduce, logf=logf)
    cands3.append(('local', phi_ls, rst))
    st['step3'] = {'local': dict(rst, supp_phi=len(phi_ls), cost_phi=jnum(wsupp(phi_ls, cx.w)),
                                 star=star_stats(phi_ls, cx)), 'lp': [], 'moves_extra': len(extra_moves)}
    logf(f'  local search: |supp phi| {len(phi_ls)}, cost {wsupp(phi_ls, cx.w):.1f}, star {star_stats(phi_ls, cx)}')
    if cx.forbidden and any(k in cx.forbidden for k in phi_ls):
        t = time.time()
        allowed_S = set(range(cx.dim[n])) - cx.forbidden
        ph = exact_on_support(cx, phi_ls, allowed_S)
        left = sum(1 for k in ph if k in cx.forbidden)
        ph2, rst2 = reduce_support(ph, moves_rows, colrows_n, cx.w, time_reduce, logf=logf)
        cands3.append(('avoid', ph2, rst2))
        st['step3']['avoid'] = dict(rst2, exact=len(ph), forbidden_left_exact=left, supp_phi=len(ph2),
                                    cost_phi=jnum(wsupp(ph2, cx.w)), star=star_stats(ph2, cx),
                                    seconds_total=round(time.time() - t, 1))
        logf(f'  avoid forbidden: exact |supp| {len(ph)} ({left} forbidden left), after local search {len(ph2)}, '
             f'cost {wsupp(ph2, cx.w):.1f}, star {star_stats(ph2, cx)}')
    if lp_rounds:
        try:
            guesses = lp_support_guesses(cx, phi, [None, 'chain', phi_ls][:lp_rounds], time_limit=lp_time, logf=logf)
        except Exception as e:                      # the LP is only a hint; its failure costs nothing
            logf(f'  LP failed: {e!r}')
            guesses = []
        for i, S_ in enumerate(guesses):
            t = time.time()
            ph = exact_on_support(cx, phi, S_)
            ph2, rst2 = reduce_support(ph, moves_rows, colrows_n, cx.w, min(time_reduce, 300.0))
            cands3.append((f'lp{i}', ph2, rst2))
            st['step3']['lp'].append({'guess': len(S_), 'exact': len(ph), 'exact_outside_guess': len(set(ph) - S_),
                                      'after_local': len(ph2), 'cost': jnum(wsupp(ph2, cx.w)),
                                      'seconds': round(time.time() - t, 1)})
            logf(f'  LP guess {i}: exact |supp| {len(ph)} ({len(set(ph) - S_)} outside the guess), after local '
                 f'search {len(ph2)}, cost {wsupp(ph2, cx.w):.1f}')
    name, phi, _ = min(cands3, key=lambda x: (wsupp(x[1], cx.w), len(x[1])))
    if zf is not None:
        for _, ph, _ in cands3:
            assert pair(ph, zf) == val, 'coboundary change altered phi(z)'
    st['step3'].update({'chosen': name, 'supp_phi': len(phi), 'cost_phi': jnum(wsupp(phi, cx.w))})
    logf(f'  chosen: {name}, |supp phi| {len(phi)}, cost {wsupp(phi, cx.w):.1f}')
    # 4. small cycle: elimination of d_n with phi as extra row
    logf(f'step 4: elimination of d_{n} ({cx.dim[n-1]} x {cx.dim[n]}) with phi as extra row')
    E3 = Elimination(cx.cols[n], cx.dim[n - 1], record='right', extra=phi, logf=logf)
    free3 = [f for f in E3.free_cols() if E3.extra.get(f)]
    bestz = None
    for f in free3[:5000]:
        z = E3.right_vector({f: 1})
        z = {k: v for k, v in z.items() if v}
        if bestz is None or len(z) < len(bestz[1]):
            bestz = (f, z)
    assert bestz is not None, 'no free column with phi_B != 0'
    f, z = bestz
    assert pair(phi, z) == E3.extra[f]
    st['step4'] = {'rank_d_n': E3.rank, 'free': len(E3.free_cols()), 'free_detecting': len(free3),
                   'supp_phiB': len(E3.extra), 'seconds': round(E3.time, 1)}
    # integral, primitive
    zi, phii = integral(z), integral(phi)
    v = pair(phii, zi)
    assert v != 0
    st['result'] = {'supp_z': len(zi), 'supp_phi': len(phii), 'cost_phi': jnum(wsupp(phii, cx.w)),
                    'star': star_stats(phii, cx),
                    'phi(z)': str(v), 'max_abs_z': str(max(abs(x) for x in zi.values())),
                    'max_abs_phi': str(max(abs(x) for x in phii.values()))}
    st['seconds_total'] = round(time.time() - t0, 1)
    logf(f'selection: |supp z| {len(zi)}, |supp phi| {len(phii)} (raw {st.get("step2", st.get("restricted", {})).get("supp_phi_raw")}), '
         f'phi(z) = {v}')
    sel = {'format': 'gl-voronoi-selection/1', 'chi': cx.chi, 'degree': n,
           'z': {cx.cid(n, k): str(x) for k, x in sorted(zi.items())},
           'phi': {cx.cid(n, k): str(x) for k, x in sorted(phii.items())},
           'phi(z)': str(v)}
    return sel, st


# ================================================================ independent verification
def verify_file(path, sel, logf=log):
    """re-read the input; check d_n z = 0, phi o d_{n+1} = 0, phi(z) != 0, supports on contributing n-cells,
    d_n o d_{n+1} = 0 on the contributing complex (exact integers); count rho.  No elimination data used."""
    t0 = time.time()
    chi, n = sel['chi'], sel['degree']
    pid = lambda s: (int(s[1:].split('_')[0]), int(s.split('_')[1]))
    z, phi = {}, {}
    for src, dst in ((sel['z'], z), (sel['phi'], phi)):
        for k, v in src.items():
            d, i = pid(k)
            assert d == n
            dst[i] = int(v)
            assert dst[i] != 0
    contrib = {n - 1: set(), n: set()}
    dn = {}                                          # contributing n-cell -> {contributing (n-1)-row: coef}
    bnd = {}                                         # d_n z accumulated on (n-1)-cells (contributing rows)
    out = {'rho_all': 0, 'rho_contributing': 0, 'cols_checked': 0, 'dd_cols_checked': 0,
           'dropped_noncontrib': {f'd_{n}': [0, 0], f'd_{n+1}': [0, 0]}, 'z_noncontrib_rows': 0}
    # pass 1: contributing cells of dimensions n-1 and n (the result must not depend on the order of the blocks in the file)
    for d, i, cb, st, faces in records(path):
        if d in contrib and cb[chi]:
            contrib[d].add(i)
    # pass 2: n-cells (columns of d_n restricted to contributing rows, d_n z)
    for d, i, cb, st, faces in records(path):
        if d != n:
            continue
        if cb[chi]:
            col = {}
            for j, cf in faces.items():
                v = cf.get(chi, 0)
                if j in contrib[n - 1]:
                    if v:
                        col[j] = v
                else:
                    out['dropped_noncontrib'][f'd_{n}'][0] += 1
                    out['dropped_noncontrib'][f'd_{n}'][1] += v != 0
            dn[i] = col
            if i in z:
                for j, v in col.items():
                    bnd[j] = bnd.get(j, 0) + v * z[i]
        else:
            assert i not in z and i not in phi, ('selection on a non-contributing cell', i)
    # pass 3: (n+1)-cells (phi o d_{n+1}, d_n o d_{n+1})
    for d, i, cb, st, faces in records(path):
        if d == n + 1:
            hit = any(j in phi for j in faces)
            out['rho_all'] += hit
            if not cb[chi]:
                continue
            out['rho_contributing'] += hit
            s = 0
            dd = {}
            for j, cf in faces.items():
                v = cf.get(chi, 0)
                if j not in contrib[n]:
                    out['dropped_noncontrib'][f'd_{n+1}'][0] += 1
                    out['dropped_noncontrib'][f'd_{n+1}'][1] += v != 0
                    continue
                if v:
                    s += v * phi.get(j, 0)
                    for k, u in dn[j].items():
                        dd[k] = dd.get(k, 0) + v * u
            assert s == 0, ('phi o d_{n+1} != 0 on', i)
            assert not any(dd.values()), ('d o d != 0 on', i)
            out['cols_checked'] += 1
            out['dd_cols_checked'] += 1
    assert set(z) <= contrib[n] and set(phi) <= contrib[n]
    assert not any(bnd.values()), 'd_n z != 0'
    val = sum(v * phi.get(i, 0) for i, v in z.items())
    assert val != 0, 'phi(z) = 0'
    assert str(val) == sel['phi(z)'], ('phi(z) differs from the selection file', val, sel['phi(z)'])
    out.update({'phi(z)': str(val), 'supp_z': len(z), 'supp_phi': len(phi), 'seconds': round(time.time() - t0, 1),
                'verdict': 'd_n z = 0, phi o d_{n+1} = 0, phi(z) != 0, d_n d_{n+1} = 0 (exact)'})
    logf(f'verify: {out}')
    return out


# ================================================================ main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('input')
    ap.add_argument('chi_or_sel')
    ap.add_argument('n', nargs='?', type=int)
    ap.add_argument('--out')
    ap.add_argument('--summary')
    ap.add_argument('--verify-selection', '--verify', dest='verify', action='store_true',
                    help='only verify INPUT against the selection file (--verify: old name)')
    ap.add_argument('--time-reduce', type=float, default=600.0)
    ap.add_argument('--candidates', type=int, default=200)
    ap.add_argument('--unit-weights', action='store_true')
    ap.add_argument('--lp-rounds', type=int, default=3)
    ap.add_argument('--lp-time', type=float, default=1800.0)
    ap.add_argument('--no-verify', action='store_true')
    ap.add_argument('--plane-ranks', metavar='OUT', help='compute (c, m) of plane_ranks for the n-cells and exit')
    ap.add_argument('--restrict', nargs=2, metavar=('PLANE_JSON', 'MINC'),
                    help='search the cocycle among n-cells with plane rank c >= MINC (file of --plane-ranks)')
    ap.add_argument('--bias', type=float, default=1000.0,
                    help='with --restrict: proxy weights of n-cells outside H multiplied by this factor')
    ap.add_argument('--star-cap', type=float, default=None,
                    help='forbid (infinite weight) n-cells with star weight wstar > CAP (header, COST PROXY)')
    ap.add_argument('--weight-power', type=float, default=1.0, help='steering weight wstar ** P (default 1)')
    ap.add_argument('--kernel-order', choices=('support', 'cost'), default='support',
                    help='with --restrict: order in which kernel vectors are tested')
    ap.add_argument('--kernel-moves', action='store_true',
                    help='with --restrict: use kernel vectors that are coboundaries as extra local-search moves')
    a = ap.parse_args()
    if a.plane_ranks:
        D = int(a.chi_or_sel)
        pr = plane_ranks(a.input, a.n, D)
        with open(a.plane_ranks, 'w') as fh:
            json.dump({str(k): v for k, v in sorted(pr.items())}, fh)
        import collections
        log(f'plane ranks: {sorted(collections.Counter(tuple(v) for v in pr.values()).items())}')
        return
    src = {'file': os.path.basename(a.input), 'sha256': file_sha256(a.input)}
    if a.verify:
        sel = json.load(open(a.chi_or_sel))
        res = verify_file(a.input, sel)
        summ = {'verify': res, 'source': src}
    else:
        cx = Complex(a.input, a.chi_or_sel, a.n, unit_weights=a.unit_weights)
        H = None
        if a.restrict:
            with _open_text(a.restrict[0]) as fh:
                pr = json.load(fh)
            H = {p for p, i in enumerate(cx.ids[a.n]) if pr[str(i)][0] >= int(a.restrict[1])}
            log(f'restricted mode: |H| = {len(H)} (plane rank >= {a.restrict[1]}), weights outside x {a.bias}')
        apply_weights(cx, H=H, bias=a.bias, cap=a.star_cap, power=a.weight_power)
        log(f'weights: power {a.weight_power}, star cap {a.star_cap}: {len(cx.forbidden)} forbidden n-cells'
            + (f' ({len(cx.forbidden & H)} in H)' if H is not None else ''))
        sel, st = select(cx, time_reduce=a.time_reduce, n_candidates=a.candidates, lp_rounds=a.lp_rounds,
                         lp_time=a.lp_time, restrict=H, kernel_order=a.kernel_order, kernel_moves=a.kernel_moves)
        st['weights'] = {'unit': a.unit_weights, 'power': a.weight_power, 'star_cap': a.star_cap,
                         'forbidden': len(cx.forbidden), 'kernel_order': a.kernel_order,
                         'kernel_moves': a.kernel_moves}
        if H is not None:
            st['restrict'] = {'plane_file': os.path.basename(a.restrict[0]), 'min_c': int(a.restrict[1]),
                              'H': len(H), 'bias': a.bias, 'supp_phi_outside_H':
                              sum(1 for k in sel['phi'] if int(k.split('_')[1]) not in
                                  {cx.ids[a.n][p] for p in H})}
        st['peak_rss_gb_after_select'] = round(rss_gb(), 2)
        sel['source'] = src
        sel['stats'] = st
        with open(a.out, 'w') as fh:
            json.dump(sel, fh, separators=(',', ':'))
        log(f'wrote {a.out}')
        del cx
        summ = {'select': st, 'source': src}
        if not a.no_verify:
            summ['verify'] = verify_file(a.input, sel)
    summ['peak_rss_gb'] = round(rss_gb(), 2)
    if a.summary:
        with open(a.summary, 'w') as fh:
            json.dump(summ, fh, indent=1)
    log('FINAL: ' + ('verified' if 'verify' in summ else 'selected (not verified)'))


if __name__ == '__main__':
    main()
