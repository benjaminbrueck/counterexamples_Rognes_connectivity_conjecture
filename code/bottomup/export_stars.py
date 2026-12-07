"""export_stars.py -- add star data (perfect forms, walls, cofaces: the star of a cell sigma) to a certificate.
Notation: D discriminant (paper: d = -2,-7,-11 for D = -8,-7,-11), rank N (paper n), cell dimension n (paper k); see paper's notation table.

Usage:
  python3 export_stars.py CERT_IN CERT_OUT --library LIB.json [--ids ID1,ID2,... | --sample K --seed S]
                          [--jobs J] [--shards P | --shard-size K] [--stars-per-worker S] [--tasks-per-worker T]
                          [--pred-exponents B1,B2] [--stats STATS.json] [--verify-dd] [--verify-vertices]
                          [--progress FILE] [--worker-mem-gb G] [--retry-mem-gb G2] [--library-sha256 HEX]
                          [--library-mode store|objects]
CERT_IN: certificate in the format gl-voronoi-cert/pub1 (code/certificate/FORMAT.md; .gz allowed) without stars;
CERT_OUT: the same certificate plus "perfect_forms" (every library class: form, min_vectors in library order)
and "star_shards" (path relative to CERT_OUT's directory, sha256 of the file); nothing else changes.  Stars are
built for every id in supp(phi) (or the --ids / --sample subset) and written next to CERT_OUT as shard files
STEM.stars-KKKK.json.gz in the format gl-voronoi-stars/pub1 (JSON Lines, gzip with mtime 0, compact JSON; FORMAT.md
section 2: format line; per star a header line {"sigma": ID, "S0_size": V}, V vertex lines [k, CLASS, G], V
adjacency lines [k, EDGES, COFACES] in vertex order).  A coface that matches no id of "R" is written with RHO and
H = null (the checker rejects it; it is also reported, exit code 1).
Shard plan (plan_shards; depends only on CERT_IN, --ids/--sample, --shards, --pred-exponents; never on the order or
timing of the computation).  Every star gets a predicted number of vertices v = w^b1 / |Stab sigma|^b2 (up to a
factor; w = star weight, read from CERT_IN producer.star_weights written by export_cells.py, 1 if absent;
|Stab sigma| = 'stab_order' of the cell; exponents b1, b2: --pred-exponents, default 1.79,1.08 for D=-8 and 2.2,1.1
otherwise, the log-log fits of runs/2026-11-19_stars_cost).  The stars are distributed greedily, heaviest first, over
P shards (--shards P, default min(#stars, 256); --shard-size K means P = ceil(#stars / K)) so that the predicted
vertex sums are about equal; a star whose prediction reaches the average shard load is alone in its shard.  Shards
are numbered by decreasing predicted load and computed in that order (heaviest first), within a shard the stars are in
decreasing prediction.  One shard = one worker task; a worker process is replaced after --stars-per-worker stars
(default 256; 0 = never; the coface cache of a worker lives across its stars) or --tasks-per-worker shards (default
0 = never); each shard also gets a stats sidecar STEM.stars-KKKK.stats.json (with the predicted and the actual
vertex counts).  A worker above --worker-mem-gb (resident), or one that dies, loses only its shard, which is retried
once on half the workers with bound --retry-mem-gb (run_shards); --progress: time-stamped file ending in a FINAL
line.  Short vectors: all enumerations (first vertex, flips, vertex checks, library load) go through
perfect_library (exact, LLL-reduced basis); nothing here calls the unreduced vor_lib.min_vectors.
Memory: by default (--library-mode store) the parent writes the library once into a binary file
OUTDIR/.STEM.library.bin, which all workers memory-map read-only and from which they materialise classes on demand
(section "library: shared read-only binary store"); --library-mode objects: every worker loads its own copy (same
output).  The parent builds the store before it loads the certificate (the two parses are never held together).
In a worker, the two kinds of lines of a star (vertex lines; adjacency lines, which are written as soon as the
vertex is expanded) are appended to two temporary gzip files next to the shard (SHARD.tmpPID.star.{v,a}.gz,
SpilledStar) and streamed into the shard after the header line, then removed, so the star's text is not held in
memory; discovered vertices are kept as tuples with flattened matrices.  Temporary files of a killed worker carry its
pid and the shard's ".tmp" prefix: they are never read and are removed by the cleanup of the run and on resume.
Resumable: re-running the same command keeps complete shards ("Run semantics" in the driver section); exit code
3 = some shards unfinished (CERT_OUT not written), 1 = unmatched cofaces.  LIB.json: perfect-form library of
perfect_library.py for the same (N, D).  The stats JSON has one record per star (perfect forms, walls and quotient-cone
generators per vertex, cofaces, perfect-form classes met, time) and a list of cofaces that matched no id of "R".

Mathematics (conventions of vor_lib.py and perfect_library.py; certificate conventions of FORMAT.md section 1).
For a well-rounded cell sigma with line set M (rank r) the star of sigma consists of: the perfect forms A (min 1) with
Min(A) containing M (JSON key "vertices"; the perfect cones C_Min(A) cover the star); for each such A the facets of
the perfect cone C_Min(A) containing M, i.e. the walls through sigma (key "walls", pairs of adjacent A in "edges"); and
the cells of rank r+1 containing M (key "cofaces") = faces of rank r+1 of the cones C_Min(A) containing M, over all A.
(Equivalently, in the dual picture, the forms A[w] >= 1 for all w != 0 with A[v] = 1 on M form a polytope whose
vertices are these A; the paper's closure argument for the star replaces that polytope.)  Computed here:
 1. First vertex: from the exact interior form B of sigma (Min(B) = M, checked), repeatedly move along B + tH,
    H != 0 with H[v] = 0 on Min(B), to the exact first wall (perfect_library.flip), until Min(B) has rank N^2.
    The resulting perfect form is identified with a library class: g A_i with g L_i = Min (find_isos).
 2. A vertex is a pair (i, g), g in GL_N(O), the form g.A_i with minimal vectors g L_i.  Its walls are the facets
    of C_{L_i} (the library's facet orbits expanded over Stab(A_i)) containing g^{-1} M, transported by g.  The
    neighbour across the wall g h F_k (h in Stab(A_i), F_k a facet orbit representative with neighbour e_k A_j) is
    the vertex (j, g h e_k).
 3. Two vertices (i, g), (i, g') are Stab(sigma)-equivalent iff g^{-1}M and g'^{-1}M lie in one Stab(A_i)-orbit of
    subsets of L_i (if s g L_i = g' L_i with s M = M then g'^{-1} s g is in Stab(A_i) and maps g^{-1}M to g'^{-1}M;
    conversely s = g' h g^{-1}).  The key of a vertex is (i, lexicographically least image of g^{-1}M under
    Stab(A_i)); the edge element "g" in Stab(sigma) mapping the stored vertex to the actual neighbour is
    g_u h_u^{-1} h_r g_r^{-1} (h_u, h_r the elements attaining the least image), checked to fix M.
 4. Cofaces at a vertex: for each line x of L_i outside g^{-1}M, the smallest face of C_{L_i} containing
    g^{-1}M and x is the intersection of the walls containing x (all of L_i if there is none); those of rank r+1
    are the cofaces (every ray of the quotient cone C_{L_i} / lin q(M) contains the image of some x).  Each is
    matched with an "R" cell by find_isos (h . L(rho) = coface lines), cached per (class, Stab(A_i)-orbit).
 Breadth-first search over the vertex keys gives one vertex per Stab(sigma)-orbit (the star is closed under crossing
 walls through sigma: closure argument of the paper, instead of connectedness of a polytope graph).  Completeness of the walls rests on the library's facet orbits; --verify-dd recomputes the facets of
 every quotient cone by an exact double description (vor_complex.cone_facets) and compares; the certificate checker
 (step complete, code/certificate/README.md) re-verifies all star data independently.
Output conventions: lines canonical (lexicographically largest unit multiple); a vertex is (class i, g) with
Min = g . L_i ("min_vectors" of perfect_forms[i] = L_i in library order); WALL/SUBSET = indices j into L_i, meaning the
lines g . L_i[j]; matrices N rows of N pairs (x, y) = x + y w acting on columns; forms as
HERM [a, b] = a + b w (from vor_lib's sqrt(m) coordinates: [s - t, 2t] if D = 1 mod 4, else [s, t]).
Arithmetic: python-flint fmpq/fmpz and Python integers only; no floating point in any decision.
"""
import argparse, gc, gzip, hashlib, heapq, json, math, os, random, struct, sys, time
from collections import Counter, OrderedDict
from fractions import Fraction
import numpy as np
from flint import fmpq
import vor_lib as V
import vor_complex as VC
import perfect_library as PL

Q0, Q1 = V.Q0, V.Q1


# ------------------------------------------------------------------ conversions
def frac_to_fmpq(x):
    f = Fraction(x)
    return fmpq(f.numerator, f.denominator)


def kelt_cert_to_lib(F, z):
    a, b = frac_to_fmpq(z[0]), frac_to_fmpq(z[1])
    return (a + b * F.om[0], b * F.om[1])          # a + b w, w = om[0] + om[1] sqrt(m)


def kelt_lib_to_cert(F, z):
    b = z[1] / F.om[1]                              # z = a' + b w  <=>  sqrt(m)-part z[1] = b om[1]
    a = z[0] - b * F.om[0]
    return [str(a), str(b)]


def herm_cert_to_lib(F, N, H):
    K = [[kelt_cert_to_lib(F, H[i][j]) for j in range(N)] for i in range(N)]
    for i in range(N):
        for j in range(N):
            assert K[j][i] == F.kconj(K[i][j]), 'interior form not Hermitian'
    P = V.pairs(N)
    return [K[i][i][0] for i in range(N)] + [K[i][j][0] for i, j in P] + [K[i][j][1] for i, j in P]


def herm_lib_to_cert(F, N, a):
    A = V.form_matrix(F, N, a)
    return [[kelt_lib_to_cert(F, A[i][j]) for j in range(N)] for i in range(N)]


def mat_out(g):
    return [[list(x) for x in row] for row in g]


def mat_in(g):
    return tuple(tuple(tuple(x) for x in row) for row in g)


def vertex_lines(F, classes, vx):
    """lines of a compact vertex {"class": i, "g": g}: index j <-> line g . L_i[j] (canonical)"""
    g = mat_in(vx['g'])
    return [V.normalize(F, V.omat_apply(F, g, v)) for v in classes[vx['class']].lines]


def identity(N):
    return tuple(tuple((1, 0) if i == j else (0, 0) for j in range(N)) for i in range(N))


# ------------------------------------------------------------------ certificate format (the only format-dependent code)
# Everything that depends on the certificate format version is here: the accepted input format, the output format
# string and the perfect_forms record.  All other certificate keys are copied from CERT_IN unchanged; the producer
# reads only 'n', 'ring' ({'d': d}, d squarefree; D = d if d = 1 mod 4 else 4d), 'phi', 'R', 'producer' (star_weights)
# and the cells' 'min_vectors', 'form', 'stabiliser_order'.
CERT_IN_FORMATS = ('gl-voronoi-cert/pub1',)
CERT_OUT_FORMAT = 'gl-voronoi-cert/pub1'
SHARD_FORMAT = 'gl-voronoi-stars/pub1'


def disc_from_d(d):
    """discriminant D of Q(sqrt d) for squarefree d: d if d = 1 mod 4, else 4d (-2 -> -8)"""
    return d if d % 4 == 1 else 4 * d
SHARD_FIRST_LINE = json.dumps({'format': SHARD_FORMAT}, separators=(',', ':')).encode() + b'\n'


def perfect_form_record(F, N, c):
    """entry of "perfect_forms" for library class c (form in certificate coordinates, minimal vectors in library
    order)"""
    return {'form': herm_lib_to_cert(F, N, c.a), 'min_vectors': [list(v) for v in c.lines]}


# ------------------------------------------------------------------ rho matching
def inv_key(inv):
    """picklable exact form of vor_lib.Cell.inv (rank, number of lines, sorted values; fmpq as reduced strings)"""
    return (inv[0], inv[1], tuple(str(x) for x in inv[2]))


def rho_buckets(F, N, cells, rho_ids, lines_path):
    """[(inv_key, [(rho id, offset, count), ...]), ...]: the certificate's rho cells grouped by the Gamma-invariant
    vor_lib.Cell.inv, in the order of rho_ids within each group (Cell objects are not kept).  The sorted lines of
    all rho cells are written to lines_path as one flat int32 array (2N integers per line, in the order of
    rho_ids); (offset, count) = position in lines (counted in lines) and number of lines.  Workers memory-map the
    file (RhoIndex), so the line data exist once in the page cache, not once per worker process."""
    out = {}
    pos = 0
    tmp = f'{lines_path}.tmp{os.getpid()}'
    with open(tmp, 'wb') as fh:
        for rid in rho_ids:
            L = tuple(sorted(tuple(v) for v in cells[rid]['min_vectors']))
            arr = np.array(L, dtype=np.int64)
            assert arr.shape == (len(L), 2 * N) and np.abs(arr).max() < 2 ** 31, 'rho lines do not fit int32'
            fh.write(arr.astype(np.int32).tobytes())
            out.setdefault(inv_key(V.Cell(F, N, L).inv), []).append((rid, pos, len(L)))
            pos += len(L)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, lines_path)
    return list(out.items())


class RhoIndex:
    """match(lines) -> (rho id, m) with m . L(rho) = lines (find_isos, first rho cell of the invariant's group that
    is equivalent), or None if no rho cell is equivalent.  The lines of the rho cells are read on demand from the
    memory-mapped file of rho_buckets; Cells of candidates are built on demand and kept in a cache of at most
    cell_limit entries (emptied when full), to bound the memory."""

    def __init__(self, F, N, buckets, lines_path, cell_limit=5000):
        self.F, self.N = F, N
        self.by_key = dict(buckets)
        self.lines = np.memmap(lines_path, dtype=np.int32, mode='r') if os.path.getsize(lines_path) else \
            np.zeros(0, dtype=np.int32)
        self.cells, self.cell_limit = {}, cell_limit

    def _cell(self, rid, off, n):
        rc = self.cells.get(rid)
        if rc is None:
            if len(self.cells) >= self.cell_limit:
                self.cells.clear()
            w = 2 * self.N
            arr = np.asarray(self.lines[off * w:(off + n) * w]).reshape(n, w)
            L = tuple(tuple(int(x) for x in row) for row in arr)
            rc = self.cells[rid] = V.Cell(self.F, self.N, L)
        return rc

    def match(self, lines):
        c = V.Cell(self.F, self.N, lines)
        for rid, off, n in self.by_key.get(inv_key(c.inv), []):
            g = V.find_isos(self._cell(rid, off, n), c, first_only=True)
            if g:
                return rid, g[0]
        return None


# ------------------------------------------------------------------ library: compact facet data
def compact_facets(c):
    """Compact form of perfect_library.PerfectClass.expand_facets (same facet ids, same order: orbits k in library
    order, within an orbit first occurrence over perm_reps): fl_mask[fid] (int mask of L_i), fl_k[fid] (orbit),
    fl_h[fid] (stab index h with facet = h . facet_k); by_line_bits[x] = packed bit row (numpy uint8, little bit
    order) of the facet ids containing line x.  Facet orbits are assumed pairwise disjoint (checked by
    perfect_library.load / expand_facets; main() compares the two expansions).  by_line_bits is the bit transpose
    of the masks, formed in chunks of _BITS_CHUNK facets (a multiple of 8, so the packed chunks concatenate to the
    packing of the whole matrix) to keep the transient memory small."""
    L = len(c.lines)
    P = np.array([c.perms[h] for h in c.perm_reps], dtype=np.int64)
    masks, ks, hs = [], [], []
    for k, f in enumerate(c.facets):
        idxs = [x for x in range(L) if f['mask'] >> x & 1]
        B = np.zeros((len(c.perm_reps), L), dtype=bool)
        B[np.arange(len(c.perm_reps))[:, None], P[:, idxs]] = True
        seen = {}
        for r, row in enumerate(np.packbits(B, axis=1, bitorder='little')):
            key = row.tobytes()
            if key not in seen:
                seen[key] = r
        for key, r in seen.items():
            masks.append(int.from_bytes(key, 'little'))
            ks.append(k)
            hs.append(c.perm_reps[r])
    c.fl_mask = masks
    c.fl_k = np.array(ks, dtype=np.int32)
    c.fl_h = np.array(hs, dtype=np.int32)
    c.n_facets = len(masks)
    MB = (L + 7) // 8
    parts = []
    for a in range(0, len(masks), _BITS_CHUNK):
        rows = np.frombuffer(b''.join(m.to_bytes(MB, 'little') for m in masks[a:a + _BITS_CHUNK]),
                             dtype=np.uint8).reshape(-1, MB)
        parts.append(np.packbits(np.unpackbits(rows, axis=1, bitorder='little')[:, :L].T, axis=1,
                                 bitorder='little'))
    c.by_line_bits = np.concatenate(parts, axis=1) if parts else np.zeros((L, 0), dtype=np.uint8)


_BITS_CHUNK = 1 << 18


def facets_containing(c, sub):
    """ascending facet ids (compact_facets numbering) of the facets of C_{L_i} containing all lines in sub"""
    acc = np.bitwise_and.reduce(c.by_line_bits[list(sub)], axis=0)
    return [int(x) for x in np.flatnonzero(np.unpackbits(acc, bitorder='little')[:c.n_facets])]


def lean_class(F, N, rec):
    """one library class record -> PerfectClass with compact facets and nb_inv (the per-class step of
    load_library_lean)"""
    lines = [tuple(v) for v in rec['lines']]
    c = PL.PerfectClass(F, N, lines, [frac_to_fmpq(x) for x in rec['form']])
    c.stab = [mat_in(g) for g in rec['stab']]
    c.perms = [tuple(c.index[V.normalize(F, V.omat_apply(F, g, v))] for v in c.lines) for g in c.stab]
    c.set_inverses()
    for f in rec['facets']:
        c.facets.append({'mask': c.mask(f['subset']), 'subset': f['subset'], 'nb_class': f['nb_class'],
                         'nb_g': mat_in(f['nb_g'])})
    compact_facets(c)
    c.nb_inv = [PL.omat_inv(F, f['nb_g']) for f in c.facets]
    return c


def load_library_lean(path):
    """perfect_library.load(path, verify=False) without its facet expansion (dicts and sets of all facets);
    compact_facets instead.  The library itself is verified once by main() (perfect_library.load, verify=True).
    Used by the workers only with --library-mode objects (each worker then holds its own copy)."""
    with open_any(path) as fh:
        lib = json.load(fh)
    N, D = lib['N'], lib['D']
    F = V.Field(D)
    classes = [lean_class(F, N, rec) for rec in lib['classes']]
    return F, N, D, classes


# ------------------------------------------------------------------ library: shared read-only binary store
# Memory model (--library-mode store, the default).  The parent converts the library once, class by class, into a
# binary file OUTDIR/.STEM.library.bin; every worker memory-maps it read-only (LibraryStore), so its pages exist once
# in the page cache for all workers of a node, and a worker materialises a class (StoredClass) only when the star
# computation asks for it.  A StoredClass holds the lines, the line index and numpy views into the mapped file; the
# per-element objects (stabiliser elements, permutations, facet records, neighbour transports and their inverses,
# facet masks) are built from the mapped integers at each access (no copy is kept); its Cell (vor_lib.Cell, for
# find_isos in first_vertex) and its form are built on first use.  Materialised classes are kept in a bounded LRU
# cache (LibraryStore.cache_limit).  The Cell invariant of every class is stored as a 16-byte digest
# (inv_digest) so that StarContext can find the candidate classes of a perfect form without building all Cells; a
# digest is a filter only, the decision is find_isos (equal digests of unequal invariants would only add a
# candidate that find_isos rejects).
# File layout (little-endian): a 64-byte preamble (struct '<8sqqqqq': magic, number of classes n, number of header
# columns H, offset of the header table, N, D), the class sections (each 8-byte aligned; arrays of one class
# 8-byte aligned), then the header table (int64, n x H, columns STORE_COLS: sizes L (lines), S (|Stab|), R
# (perm_reps), K (facet orbits), NF (facets), MB = ceil(L/8), FB = ceil(NF/8), FORMLEN, then the absolute byte
# offset of each array, then the end of the section).  Arrays: lines int64 (L, 2N); form ASCII (the N^2 fmpq
# strings joined by ','); stab int64 (S, N, N, 2); perms int32 (S, L); stab_inv int32 (S); perm_reps int32 (R);
# omask uint8 (K, MB) (facet orbit masks); nb_class int32 (K); nb_g, nb_inv int64 (K, N, N, 2); fl_mask uint8
# (NF, MB) (little-endian bytes of the Python int masks); fl_k, fl_h int32 (NF); by_line_bits uint8 (L, FB);
# inv uint8 (16).  Exactness: integers only; int64 overflow raises in numpy; every class is re-materialised from
# its section bytes and compared with the object built by lean_class (all fields, all elements) before it is
# written, and after writing every section of the file is re-read and compared (sha256) with the checked bytes.
STORE_MAGIC = b'GLVLIB01'
STORE_COLS = ('L', 'S', 'R', 'K', 'NF', 'MB', 'FB', 'FORMLEN', 'lines', 'form', 'stab', 'perms', 'stab_inv',
              'perm_reps', 'omask', 'nb_class', 'nb_g', 'nb_inv', 'fl_mask', 'fl_k', 'fl_h', 'by_line_bits', 'inv',
              'end')
_SC = {k: n for n, k in enumerate(STORE_COLS)}
_PRE = '<8sqqqqq'


def inv_digest(inv):
    """16-byte digest of a vor_lib.Cell invariant (via inv_key; a filter for candidate classes only)"""
    return hashlib.sha256(json.dumps(inv_key(inv)).encode()).digest()[:16]


def _mats_i64(mats, N):
    a = np.array(mats, dtype=np.int64)   # OverflowError if an entry does not fit
    return a.reshape(len(mats), N, N, 2)


def _masks_u8(masks, MB):
    out = bytearray(len(masks) * MB)
    for n, m in enumerate(masks):
        out[n * MB:(n + 1) * MB] = m.to_bytes(MB, 'little')
    return np.frombuffer(bytes(out), dtype=np.uint8)


def _class_section(c, N, base):
    """(section bytes, header row with absolute offsets = base + relative) of a lean_class object"""
    L, S, K, NF = len(c.lines), len(c.stab), len(c.facets), c.n_facets
    MB = (L + 7) // 8
    assert sorted(c.stab_inv) == list(range(S))
    form = ','.join(str(x) for x in c.a).encode()
    arrs = [('lines', np.array(c.lines, dtype=np.int64).reshape(L, 2 * N)),
            ('form', np.frombuffer(form, dtype=np.uint8)),
            ('stab', _mats_i64(c.stab, N)),
            ('perms', np.array(c.perms, dtype=np.int32).reshape(S, L)),
            ('stab_inv', np.array([c.stab_inv[k] for k in range(S)], dtype=np.int32)),
            ('perm_reps', np.array(c.perm_reps, dtype=np.int32)),
            ('omask', _masks_u8([f['mask'] for f in c.facets], MB)),
            ('nb_class', np.array([f['nb_class'] for f in c.facets], dtype=np.int32)),
            ('nb_g', _mats_i64([f['nb_g'] for f in c.facets], N)),
            ('nb_inv', _mats_i64(c.nb_inv, N)),
            ('fl_mask', _masks_u8(c.fl_mask, MB)),
            ('fl_k', np.asarray(c.fl_k, dtype=np.int32)),
            ('fl_h', np.asarray(c.fl_h, dtype=np.int32)),
            ('by_line_bits', np.ascontiguousarray(c.by_line_bits, dtype=np.uint8)),
            ('inv', np.frombuffer(inv_digest(c.cell.inv), dtype=np.uint8))]
    assert np.abs(arrs[3][1]).max(initial=0) < L and np.abs(arrs[4][1]).max(initial=0) < S
    row = [0] * len(STORE_COLS)
    for k, v in zip(STORE_COLS[:8], (L, S, len(c.perm_reps), K, NF, MB, c.by_line_bits.shape[1], len(form))):
        row[_SC[k]] = v
    parts, pos = [], 0
    for name, a in arrs:
        row[_SC[name]] = base + pos
        b = a.tobytes()
        pad = -len(b) % 8
        parts.append(b + b'\0' * pad)
        pos += len(b) + pad
    row[_SC['end']] = base + pos
    return b''.join(parts), row


class _MatSeq:
    """read-only sequence of N x N matrices over O (int64 array (n, N, N, 2)) as tuples of pairs of Python ints"""
    __slots__ = ('a',)

    def __init__(self, a):
        self.a = a

    def __len__(self):
        return self.a.shape[0]

    def __getitem__(self, k):
        return tuple(tuple(tuple(p) for p in row) for row in self.a[k].tolist())

    def __iter__(self):
        return (self[k] for k in range(len(self)))


class _MemoMatSeq(_MatSeq):
    """_MatSeq keeping each element once built (for the stabiliser: few elements, many accesses)"""
    __slots__ = ('memo',)

    def __init__(self, a):
        self.a, self.memo = a, {}

    def __getitem__(self, k):
        m = self.memo.get(k)
        if m is None:
            m = self.memo[k] = _MatSeq.__getitem__(self, k)
        return m


class _TupSeq(_MatSeq):
    """rows of an integer array as tuples of Python ints"""
    def __getitem__(self, k):
        return tuple(self.a[k].tolist())


class _IntSeq(_MatSeq):
    def __getitem__(self, k):
        return int(self.a[k])


class _MaskSeq(_MatSeq):
    """rows of little-endian mask bytes (uint8 array (n, MB)) as Python ints (read through a memoryview, no copy)"""
    __slots__ = ('mv', 'mb')

    def __init__(self, a):
        self.a, self.mb = a, a.shape[1]
        self.mv = memoryview(np.ascontiguousarray(a).reshape(-1))

    def __getitem__(self, k):
        k = int(k)
        if not 0 <= k < self.a.shape[0]:
            raise IndexError(k)
        return int.from_bytes(self.mv[k * self.mb:(k + 1) * self.mb], 'little')


class _FacetSeq:
    """facet orbit records {'mask', 'nb_class', 'nb_g'} built on access ('subset' is not stored)"""
    __slots__ = ('omask', 'nb_class', 'nb_g')

    def __init__(self, omask, nb_class, nb_g):
        self.omask, self.nb_class, self.nb_g = _MaskSeq(omask), nb_class, _MatSeq(nb_g)

    def __len__(self):
        return self.nb_class.shape[0]

    def __getitem__(self, k):
        return {'mask': self.omask[k], 'nb_class': int(self.nb_class[k]), 'nb_g': self.nb_g[k]}

    def __iter__(self):
        return (self[k] for k in range(len(self)))


class StoredClass(PL.PerfectClass):
    """a library class read from a store section (buf: uint8 array, r: header row with offsets into buf); same
    attributes as lean_class (canon_subset and mask inherited), elements built on access"""

    def __init__(self, F, N, buf, r):
        self.F, self.N = F, N
        L, S, R, K, NF, MB, FB, FL = r[:8]

        def arr(name, dt, shape):
            off = r[_SC[name]]
            n = int(np.prod(shape)) * np.dtype(dt).itemsize
            return buf[off:off + n].view(dt).reshape(shape)
        self.lines = [tuple(v) for v in arr('lines', np.int64, (L, 2 * N)).tolist()]
        self.index = {v: k for k, v in enumerate(self.lines)}
        self._form = arr('form', np.uint8, (FL,)).tobytes().decode()
        self._a = self._cell = None
        perms = arr('perms', np.int32, (S, L))
        self.stab = _MemoMatSeq(arr('stab', np.int64, (S, N, N, 2)))
        self.perms = _TupSeq(perms)
        self.stab_inv = _IntSeq(arr('stab_inv', np.int32, (S,)))
        self.perm_reps = arr('perm_reps', np.int32, (R,)).tolist()
        self._P = perms[self.perm_reps].astype(np.int64)
        self.facets = _FacetSeq(arr('omask', np.uint8, (K, MB)), arr('nb_class', np.int32, (K,)),
                                arr('nb_g', np.int64, (K, N, N, 2)))
        self.nb_inv = _MatSeq(arr('nb_inv', np.int64, (K, N, N, 2)))
        self.fl_mask = _MaskSeq(arr('fl_mask', np.uint8, (NF, MB)))
        self.fl_k = arr('fl_k', np.int32, (NF,))
        self.fl_h = arr('fl_h', np.int32, (NF,))
        self.n_facets = NF
        self.by_line_bits = arr('by_line_bits', np.uint8, (L, FB))
        self.inv_digest = arr('inv', np.uint8, (16,)).tobytes()

    @property
    def a(self):
        if self._a is None:
            self._a = [frac_to_fmpq(x) for x in self._form.split(',')]
        return self._a

    @property
    def cell(self):
        if self._cell is None:
            self._cell = V.Cell(self.F, self.N, self.lines)
        return self._cell


def _same_class(sc, c, N):
    """True iff the StoredClass sc equals the lean_class object c in every field used by the star computation"""
    if sc.lines != c.lines or sc.index != c.index or sc.a != c.a:
        return False
    if len(sc.stab) != len(c.stab) or any(sc.stab[h] != c.stab[h] for h in range(len(c.stab))):
        return False
    if any(sc.perms[h] != c.perms[h] or sc.stab_inv[h] != c.stab_inv[h] for h in range(len(c.stab))):
        return False
    if sc.perm_reps != c.perm_reps or len(sc.facets) != len(c.facets) or len(sc.nb_inv) != len(c.nb_inv):
        return False
    for k, f in enumerate(c.facets):
        g = sc.facets[k]
        if g['mask'] != f['mask'] or g['nb_class'] != f['nb_class'] or g['nb_g'] != f['nb_g'] \
                or sc.nb_inv[k] != mat_in(c.nb_inv[k]):
            return False
    if sc.n_facets != c.n_facets or len(sc.fl_mask) != len(c.fl_mask) \
            or any(sc.fl_mask[n] != m for n, m in enumerate(c.fl_mask)):
        return False
    P = np.array([c.perms[h] for h in c.perm_reps], dtype=np.int64).reshape(len(c.perm_reps), len(c.lines))
    return bool(np.array_equal(sc.fl_k, c.fl_k) and np.array_equal(sc.fl_h, c.fl_h)
                and np.array_equal(sc.by_line_bits, c.by_line_bits) and np.array_equal(sc._P, P)
                and sc.inv_digest == inv_digest(c.cell.inv))


def build_library_store(lib_path, store_path, log=print):
    """write the binary store of the library (layout above) to store_path (atomically), class by class: each class
    is built by lean_class, converted, re-materialised from its bytes and compared with the object (assertion), then
    written; finally every section of the written file is compared (sha256) with the checked bytes.  Peak memory:
    the parsed library JSON plus one class.  Returns (F, N, D, number of classes)."""
    with open_any(lib_path) as fh:
        lib = json.load(fh)
    N, D = lib['N'], lib['D']
    F = V.Field(D)
    recs = lib['classes']
    del lib
    n = len(recs)
    sdir, sbase = os.path.split(os.path.abspath(store_path))
    for fn in os.listdir(sdir):   # temporary files of an interrupted build
        if fn.startswith(sbase + '.tmp'):
            os.remove(os.path.join(sdir, fn))
    tmp = f'{store_path}.tmp{os.getpid()}'
    rows, digests = [], []
    t0 = time.time()
    with open(tmp, 'wb') as fh:
        fh.write(b'\0' * 64)
        pos = 64
        for i in range(n):
            c = lean_class(F, N, recs[i])
            recs[i] = None
            sec, row = _class_section(c, N, pos)
            rel = [x - pos if k >= _SC['lines'] else x for k, x in enumerate(row)]
            sc = StoredClass(F, N, np.frombuffer(sec, dtype=np.uint8), rel)
            assert _same_class(sc, c, N), f'store: class {i} does not round-trip'
            del sc, c
            fh.write(sec)
            digests.append(hashlib.sha256(sec).digest())
            rows.append(row)
            pos += len(sec)
            if (i + 1) % 1000 == 0 or i + 1 == n:
                log(f'library store: {i + 1}/{n} classes, {pos >> 20} MB, {round(time.time() - t0)} s')
        hdr = np.array(rows, dtype=np.int64).reshape(n, len(STORE_COLS))
        fh.write(hdr.tobytes())
        fh.seek(0)
        fh.write(struct.pack(_PRE, STORE_MAGIC, n, len(STORE_COLS), pos, N, D).ljust(64, b'\0'))
        fh.flush()
        os.fsync(fh.fileno())
    st = LibraryStore(tmp)
    assert len(st) == n and st.N == N and st.D == D and np.array_equal(st.hdr, hdr), 'store: header'
    for i in range(n):
        a, b = rows[i][_SC['lines']], rows[i][_SC['end']]
        assert hashlib.sha256(st.buf[a:b].tobytes()).digest() == digests[i], f'store: section {i} differs'
    del st
    os.replace(tmp, store_path)
    log(f'library store {os.path.basename(store_path)}: {n} classes, {os.path.getsize(store_path) >> 20} MB, '
        f'all classes round-trip, {round(time.time() - t0)} s')
    return F, N, D, n


class LibraryStore:
    """read-only sequence of StoredClass over a memory-mapped store file; materialised classes are kept in an LRU
    cache of at most cache_limit entries"""

    def __init__(self, path, cache_limit=2048):
        self.buf = np.memmap(path, dtype=np.uint8, mode='r')
        magic, n, H, hoff, N, D = struct.unpack(_PRE, self.buf[:struct.calcsize(_PRE)].tobytes())
        assert magic == STORE_MAGIC and H == len(STORE_COLS), f'{path}: not a library store of this version'
        self.hdr = self.buf[hoff:hoff + n * H * 8].view(np.int64).reshape(n, H)
        self.N, self.D, self.F = N, D, V.Field(D)
        self.cache_limit = cache_limit
        self._cache = OrderedDict()

    def __len__(self):
        return self.hdr.shape[0]

    def __getitem__(self, i):
        i = int(i)
        if not 0 <= i < len(self):
            raise IndexError(i)
        c = self._cache.get(i)
        if c is None:
            c = StoredClass(self.F, self.N, self.buf, self.hdr[i].tolist())
            self._cache[i] = c
            if len(self._cache) > self.cache_limit:
                self._cache.popitem(last=False)
        else:
            self._cache.move_to_end(i)
        return c

    def __iter__(self):
        return (self[i] for i in range(len(self)))

    def inv_groups(self):
        """{inv digest: [class indices, ascending]}"""
        out = {}
        off = self.hdr[:, _SC['inv']]
        for i in range(len(self)):
            out.setdefault(self.buf[off[i]:off[i] + 16].tobytes(), []).append(i)
        return out


# ------------------------------------------------------------------ star computation
class SpilledStar:
    """text of a star in gl-voronoi-stars/pub1 whose lines are kept in temporary files instead of memory: the vertex
    lines '[k,CLASS,G]\n' in PREFIX.v.gz and the adjacency lines '[k,EDGES,COFACES]\n' in PREFIX.a.gz (gzip level 1,
    an intermediate only; ASCII JSON).  add(0, line) / add(1, line) append a line (without newline) to the vertex /
    adjacency file; chunks(sid) yields the star as bytes in pieces: header line, all vertex lines, all adjacency
    lines; remove() deletes the files."""

    def __init__(self, prefix):
        self.paths = [f'{prefix}.{x}.gz' for x in 'va']
        self._fh = [gzip.open(p, 'wb', compresslevel=1) for p in self.paths]
        self._n = [0, 0]

    def add(self, k, line):
        self._fh[k].write((line + '\n').encode('ascii'))
        self._n[k] += 1

    def close(self):
        for fh in self._fh:
            fh.close()

    def header(self, sid):
        assert self._n[0] == self._n[1] > 0, 'vertex and adjacency lines differ in number'
        return (json.dumps({'sigma': sid, 'S0_size': self._n[0]}, separators=(',', ':')) + '\n').encode()

    def chunks(self, sid, size=1 << 20):
        yield self.header(sid)
        for path in self.paths:
            with gzip.open(path, 'rb') as fh:
                for b in iter(lambda: fh.read(size), b''):
                    yield b

    def text(self, sid):
        return b''.join(self.chunks(sid)).decode('ascii')

    def remove(self):
        for fh in self._fh:
            try:
                fh.close()
            except Exception:
                pass
        for path in self.paths:
            try:
                os.remove(path)
            except OSError:
                pass


class MemStar(SpilledStar):
    """the same interface with the lines held in memory (star(..., as_json=True) without spill)"""

    def __init__(self):
        self.lines = [[], []]
        self._n = [0, 0]

    def add(self, k, line):
        self.lines[k].append(line)
        self._n[k] += 1

    def close(self):
        pass

    def chunks(self, sid, size=None):
        yield self.header(sid)
        for ls in self.lines:
            if ls:
                yield ('\n'.join(ls) + '\n').encode('ascii')

    def remove(self):
        self.lines = [[], []]


def _flat(g):
    return tuple(x for row in g for z in row for x in z)


def _unflat(f, N):
    return tuple(tuple((f[2 * (N * i + j)], f[2 * (N * i + j) + 1]) for j in range(N)) for i in range(N))


class StarContext:
    def __init__(self, F, N, classes, rho_match, cache_limit=2_000_000):
        self.F, self.N, self.classes, self.rho_match = F, N, classes, rho_match
        self.cache_limit = cache_limit   # coface_cache is emptied when it reaches this size (memory bound)
        self.coface_cache = {}   # (i, canonical subset as bytes) -> rank, or (rank, None | (rho id, m flattened))
        self._mats = {}          # interned flattened matrices of coface_cache
        if isinstance(classes, LibraryStore):   # candidate classes by invariant digest (no Cells built)
            self.class_inv, self._inv = classes.inv_groups(), inv_digest
        else:
            self.class_inv, self._inv = {}, (lambda inv: inv)
            for i, c in enumerate(classes):
                self.class_inv.setdefault(c.cell.inv, []).append(i)
                if not hasattr(c, 'by_line_bits'):
                    compact_facets(c)

    def clear_caches(self):
        self.coface_cache.clear()
        self._mats.clear()

    def _coface(self, i, c, canon, r):
        """(rank of the face canon of C_{L_i}, rho match or None if rank == r + 1 else False); cached per
        (class, Stab(A_i)-orbit of the face); the match is the same whichever star asks first."""
        ck = (i, bytes(canon)) if len(c.lines) <= 256 else (i, canon)
        ent = self.coface_cache.get(ck)
        if ent is None:
            if len(self.coface_cache) >= self.cache_limit:
                self.clear_caches()
            ent = self.coface_cache[ck] = V.qrank([PL.ell(self.F, c.lines[x]) for x in canon])
        if isinstance(ent, int):
            if ent != r + 1:
                return ent, False
            mt = self.rho_match(sorted(c.lines[x] for x in canon))
            if mt is not None:
                flat = tuple(x for row in mt[1] for z in row for x in z)
                mt = (mt[0], self._mats.setdefault(flat, flat))
            ent = self.coface_cache[ck] = (ent, mt)
        if ent[0] != r + 1:
            return ent[0], False
        if ent[1] is None:
            return ent[0], None
        rid, flat = ent[1]
        it = iter(flat)
        return ent[0], (rid, tuple(tuple((next(it), next(it)) for _ in range(self.N)) for _ in range(self.N)))

    # -- step 1
    def first_vertex(self, M, a_int):
        F, N = self.F, self.N
        ok, mn = PL.exact_min(F, N, a_int)
        if not ok or mn != set(M):
            raise ValueError('interior form: min != 1 or Min != lines of the cell')
        b, base = a_int, set(mn)
        while V.qrank([PL.ell(F, v) for v in base]) < N * N:
            h = PL.nullspace_q([PL.ell(F, v) for v in base], N * N)[0]
            _, b, base = PL.flip(F, N, b, h, base)
        cell = V.Cell(F, N, sorted(base))
        for i in self.class_inv.get(self._inv(cell.inv), []):
            g = V.find_isos(self.classes[i].cell, cell, first_only=True)
            if g:
                return i, g[0]
        raise ValueError('perfect form reached from the interior form is in no library class')

    # -- steps 2-4
    def star(self, M, a_int, verify_dd=False, verify_vertices=False, as_json=False, spill=None):
        """(star, stats); without as_json star = {'vertices': [{'class', 'g'}], 'edges': [[{'wall', 'to', 'g'}]],
        'cofaces': [[{'subset', 'rho', 'h'}]]} (per vertex), for tests; with as_json the star is a MemStar, or with
        spill=PREFIX a SpilledStar (lines in temporary files PREFIX.{v,a}.gz as they are made, so the text is never
        held in memory; the caller streams and removes it; on an exception the files are removed here), whose
        chunks(sid) are the star's lines in the shard format (compact JSON, separators (',', ':')).  Discovered
        vertices are kept as tuples (class, g, g^-1 flattened, h, subset)."""
        sink = (SpilledStar(spill) if spill else MemStar()) if as_json else None
        try:
            return self._star(M, a_int, verify_dd, verify_vertices, as_json, sink)
        except BaseException:
            if sink is not None:
                sink.remove()
            raise

    def _star(self, M, a_int, verify_dd, verify_vertices, as_json, sink):
        F, N, cls_all = self.F, self.N, self.classes
        enc = lambda x: json.dumps(x, separators=(',', ':'))
        t0 = time.time()
        M = [V.normalize(F, tuple(v)) for v in M]
        Mset = set(M)
        r = V.qrank([PL.ell(F, v) for v in M])
        i0, g0 = self.first_vertex(M, a_int)
        mul = lambda x, y: V.omat_mul(F, x, y)

        def key_of(i, ginv):
            c = cls_all[i]
            sub = [c.index[V.normalize(F, V.omat_apply(F, ginv, v))] for v in M]
            canon, h = c.canon_subset(sub)
            return (i, canon), h, sub

        reps = []
        keymap = {}

        def add(i, g, ginv):
            k, h, sub = key_of(i, ginv)
            if k in keymap:
                return keymap[k], h, False
            keymap[k] = len(reps)
            reps.append((i, _flat(g), _flat(ginv), h, tuple(sub)))   # (class, g, g^-1, h, subset)
            return len(reps) - 1, h, True

        add(i0, g0, PL.omat_inv(F, g0))
        stars_v, stars_e, stars_c = [], [], []
        vstats, unmatched, rho_ids, n_cof = [], [], set(), 0
        q = 0
        while q < len(reps):
            i, g, ginv, _, sub = reps[q]
            vk = q   # vertex index = position in reps
            q += 1
            g, ginv = _unflat(g, N), _unflat(ginv, N)
            c = cls_all[i]
            subset = set(sub)
            actual = [V.normalize(F, V.omat_apply(F, g, v)) for v in c.lines]   # Min(vertex) = g . L_i
            if verify_vertices:
                ok, mn = PL.exact_min(F, N, PL.act_form(F, N, c.a, ginv))
                assert ok and mn == set(actual), 'vertex form check failed'
            if sink is not None:
                sink.add(0, enc([vk, i, mat_out(g)]))
            else:
                stars_v.append({'class': i, 'g': mat_out(g)})
            # walls
            walls = []
            for fid in facets_containing(c, sub):
                m, k, hidx = c.fl_mask[fid], int(c.fl_k[fid]), int(c.fl_h[fid])
                f = c.facets[k]
                j = f['nb_class']
                gu = mul(mul(g, c.stab[hidx]), f['nb_g'])
                guinv = mul(mul(c.nb_inv[k], c.stab[c.stab_inv[hidx]]), ginv)
                ridx, hu, _ = add(j, gu, guinv)
                rr = reps[ridx]
                cj = cls_all[j]
                gedge = mul(mul(mul(gu, cj.stab[cj.stab_inv[hu]]), cj.stab[rr[3]]), _unflat(rr[2], N))
                assert {V.normalize(F, V.omat_apply(F, gedge, v)) for v in M} == Mset, 'edge element does not fix M'
                widx = [x for x in range(len(c.lines)) if m >> x & 1]
                walls.append((m, widx, ridx, gedge))
            if not walls:
                raise AssertionError('vertex without walls')
            edges = [[widx, ridx, mat_out(ge)] for m, widx, ridx, ge in walls]
            # cofaces
            full = (1 << len(c.lines)) - 1
            faces = set()
            for x in range(len(c.lines)):
                if x in subset:
                    continue
                inter = full
                for m, _, _, _ in walls:
                    if m >> x & 1:
                        inter &= m
                faces.add(inter)
            cof = []
            for fm in sorted(faces):
                fidx = [x for x in range(len(c.lines)) if fm >> x & 1]
                canon, hc = c.canon_subset(fidx)
                rk, mt = self._coface(i, c, canon, r)
                if rk != r + 1:
                    continue
                lines_act = sorted(actual[x] for x in fidx)
                if mt is None:
                    rec = [fidx, None, None]
                    unmatched.append([list(v) for v in lines_act])
                else:
                    rid, m0 = mt
                    h = mul(mul(g, c.stab[c.stab_inv[hc]]), m0)
                    rec = [fidx, rid, mat_out(h)]
                    rho_ids.add(rid)
                cof.append(rec)
            n_cof += len(cof)
            if sink is not None:
                sink.add(1, enc([vk, edges, cof]))
            else:
                stars_e.append([{'wall': w_, 'to': t_, 'g': g_} for w_, t_, g_ in edges])
                stars_c.append([{'subset': f_, 'rho': r_, 'h': h_} for f_, r_, h_ in cof])
            dd = None
            if verify_dd:
                dd = self.dd_walls(c, sub)
                found = {m for m, _, _, _ in walls}
                assert dd == found, f'walls differ from the double description: {len(found)} vs {len(dd)}'
            vstats.append({'class': i, 'walls': len(walls), 'generators': len(c.lines) - len(M),
                           'cofaces': len(cof), 'dd_checked': dd is not None})
        if sink is not None:
            sink.close()
            star = sink
        else:
            star = {'vertices': stars_v, 'edges': stars_e, 'cofaces': stars_c}
        stats = {'rank': r, 'vertices': len(reps), 'per_vertex': vstats,
                 'classes_met': dict(Counter(str(v['class']) for v in vstats)),
                 'cofaces_total': n_cof,
                 'rho_ids': sorted(rho_ids),
                 'unmatched': unmatched, 'seconds': round(time.time() - t0, 2)}
        return star, stats

    def dd_walls(self, c, sub):
        """facets of the quotient cone C_{L_i} / lin q(sub) by exact double description, as masks of L_i."""
        F, N = self.F, self.N
        ns = PL.nullspace_q([PL.ell(F, c.lines[x]) for x in sub], N * N)
        others = [x for x in range(len(c.lines)) if x not in set(sub)]
        gens = [[PL.dot(hk, PL.ell(F, c.lines[x])) for hk in ns] for x in others]
        base = 0
        for x in sub:
            base |= 1 << x
        if len(ns) == 1:   # quotient is a ray: the only wall is M itself
            return {base}
        out = set()
        for f, Z in VC.cone_facets(gens):
            m = base
            for k in Z:
                m |= 1 << others[k]
            out.add(m)
        return out


# ------------------------------------------------------------------ certificate driver
# Run semantics.  Shard plan: see plan_shards (depends on the certificate and the options only); shard k = file
# STEM.stars-KKKK.json.gz with the star ids chunks[k] in this order.  A worker writes a shard to a temporary file,
# then its stats sidecar STEM.stars-KKKK.stats.json, then renames the shard (os.replace), so a shard under its final
# name is complete.  On start, a shard counts as done iff its final file has a valid sidecar for the planned ids (in
# order) with the sha256 of the file's bytes, or else is a readable gzip of a gl-voronoi-stars/pub1 file whose star ids are exactly
# the planned ids (in order) and whose stars have the announced numbers of vertex and adjacency lines (read_shard); others are
# recomputed (overwritten).  For a done shard without a matching sidecar, the stats are reconstructed from the
# shard ("seconds": null).  Workers are separate processes (spawn; replaced after --stars-per-worker stars): a dead
# worker or a failed shard is reported and the program exits with code 3 without writing CERT_OUT; re-running the same
# command resumes.  CERT_OUT (with the sha256 of every shard file) and the stats file are written (atomically) only when all
# shards are done.
def open_any(path, mode='rt'):
    return gzip.open(path, mode) if path.endswith('.gz') else open(path, mode)


def load_json_nodup(path):
    def hook(pairs):
        d = {}
        for k, v in pairs:
            if k in d:
                raise ValueError(f'repeated key {k}')
            d[k] = v
        return d
    with open_any(path) as fh:
        return json.load(fh, object_pairs_hook=hook)


def shard_name(stem, k):
    return f'{stem}.stars-{k:04d}.json.gz'


def sidecar_name(stem, k):
    return f'{stem}.stars-{k:04d}.stats.json'


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def write_atomic(path, data):
    tmp = f'{path}.tmp{os.getpid()}'
    with open(tmp, 'wb') as fh:
        fh.write(data)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


SHARD_GZIP_LEVEL = 6   # level 9 is ~3 times slower for ~3 % smaller files; the checker only needs the bytes


def write_shard_stream(path, items):
    """write a gl-voronoi-stars/pub1 shard from (sid, star) pairs, star = a SpilledStar / MemStar (streamed from its
    files, which are removed after use), as gzip (mtime 0, no name, level SHARD_GZIP_LEVEL; the bytes depend only
    on the input bytes).  Returns the sha256 of the file."""
    with open(path, 'wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0, compresslevel=SHARD_GZIP_LEVEL) as gz:
            gz.write(SHARD_FIRST_LINE)
            for sid, sj in items:
                for b in sj.chunks(sid):
                    gz.write(b)
                sj.remove()
        raw.flush()
        os.fsync(raw.fileno())
    return sha256_file(path)


def iter_shard_lines(path):
    """yield the lines (bytes, with newline) of a shard file; a truncated or corrupt gzip raises"""
    with gzip.open(path, 'rb') as fh:
        for ln in fh:
            yield ln


def read_shard(path, ids):
    """(per-star vertex counts [V, ...], None) if the file is a complete, well-formed shard with exactly the star
    ids `ids` (in order) and, per star, V vertex lines [k,...] and V adjacency lines [k,...] with k = 0..V-1 in
    order, else (None, reason).  Streaming (the whole gzip is read, which checks its CRC), the lines are not parsed
    beyond the header and the leading index."""
    try:
        lines = iter_shard_lines(path)
        if next(lines, None) != SHARD_FIRST_LINE:
            return None, f'not a {SHARD_FORMAT} file'
        counts = []
        for sid in ids:
            hd = next(lines, None)
            if hd is None:
                return None, f'star {sid} missing'
            h = json.loads(hd)
            if not isinstance(h, dict) or list(h) != ['sigma', 'S0_size'] or h['sigma'] != sid \
                    or not isinstance(h['S0_size'], int) or h['S0_size'] < 1:
                return None, f'header of star {sid} malformed or star ids differ from the shard plan'
            V = h['S0_size']
            for part in range(2):
                for k in range(V):
                    ln = next(lines, None)
                    if ln is None or not ln.startswith(b'[%d,' % k) or not ln.endswith(b'\n'):
                        return None, f'star {sid}: line {k} of part {part} missing or malformed'
            counts.append(V)
        if next(lines, None) is not None:
            return None, 'trailing lines'
        return counts, None
    except Exception as e:   # truncated gzip, CRC error, invalid JSON, ...
        return None, f'unreadable ({type(e).__name__}: {e})'


def stats_from_shard(F, classes, path, ids, cells):
    """per-star stats records reconstructed from a complete shard (no timing); cells: {id: lines}"""
    out = []
    lines = iter_shard_lines(path)
    next(lines)
    for sid in ids:
        nv = json.loads(next(lines))['S0_size']
        M = [V.normalize(F, tuple(v)) for v in cells[sid]]
        r = V.qrank([PL.ell(F, v) for v in M])
        vraw = [next(lines) for _ in range(nv)]
        vstats, unmatched, rho_ids = [], [], set()
        for k in range(nv):
            _, es, cf = json.loads(next(lines))
            _, vcls, vg = json.loads(vraw[k])
            vl = None
            for sub, rho, _ in cf:
                if rho is None:
                    vl = vl or vertex_lines(F, classes, {'class': vcls, 'g': vg})
                    unmatched.append([list(v) for v in sorted(vl[x] for x in sub)])
                else:
                    rho_ids.add(rho)
            vstats.append({'class': vcls, 'walls': len(es), 'generators': len(classes[vcls].lines) - len(M),
                           'cofaces': len(cf), 'dd_checked': None})
        out.append({'rank': r, 'vertices': nv, 'per_vertex': vstats,
                    'classes_met': dict(Counter(str(v['class']) for v in vstats)),
                    'cofaces_total': sum(v['cofaces'] for v in vstats), 'rho_ids': sorted(rho_ids),
                    'unmatched': unmatched, 'seconds': None, 'reconstructed_from_shard': True, 'id': sid})
    return out


# ------------------------------------------------------------------ shard plan
PRED_EXPONENTS = {-8: (1.79, 1.08)}   # (b1, b2) of log v = a + b1 log w - b2 log|Stab|, runs/2026-11-19_stars_cost
PRED_EXPONENTS_DEFAULT = (2.2, 1.1)


def predicted_vertices(w, stab, b1, b2):
    """predicted number of vertices of a star, up to a common factor (the constant a of the fit cancels in all
    balancing decisions); w = star weight (> 0), stab = |Stab sigma|.  Rounded so that the plan does not depend on
    the last bits of the floating point functions."""
    return round(math.exp(b1 * math.log(w) - b2 * math.log(stab)), 3)


def plan_shards(ids, pred, P):
    """list of shards (lists of star ids), heaviest shard first.  Stars sorted by (-pred, id); a star whose
    prediction is at least the average load of the shards still to fill takes a shard alone; the others go greedily
    (longest processing time first) to the shard of least predicted load (ties: lowest shard number).  Empty shards
    are dropped; the shards are returned by decreasing predicted load (ties: first id), the stars of a shard in the
    order assigned (decreasing prediction).  Deterministic function of (ids, pred, P)."""
    order = sorted(ids, key=lambda x: (-pred[x], x))
    P = max(1, min(P, len(order)))
    total = sum(pred[x] for x in order)
    alone, rest, left = [], list(order), P
    while rest and left > 1 and pred[rest[0]] * left >= total:
        x = rest.pop(0)
        alone.append([x])
        total -= pred[x]
        left -= 1
    bins = [[] for _ in range(left)]
    heap = [(0.0, j) for j in range(left)]
    heapq.heapify(heap)
    for x in rest:
        load, j = heapq.heappop(heap)
        bins[j].append(x)
        heapq.heappush(heap, (load + pred[x], j))
    shards = [b for b in alone + bins if b]
    shards.sort(key=lambda b: (-sum(pred[x] for x in b), b[0]))
    assert sorted(x for b in shards for x in b) == sorted(ids)
    return shards


_W = {}


def _worker_init(lib_path, buckets, lines_path, store_path=None):
    """library (memory-mapped store_path if given, else its own copy loaded from lib_path), rho index
    (memory-mapped lines of lines_path); the cells of a shard come with its task"""
    if store_path:
        classes = LibraryStore(store_path)
        F, N = classes.F, classes.N
    else:
        F, N, D, classes = load_library_lean(lib_path)
    gc.collect()
    _W['ctx'] = StarContext(F, N, classes, RhoIndex(F, N, buckets, lines_path).match)
    _W['cells'] = {}
    _W['F'], _W['N'] = F, N


def _worker_star(sid, verify_dd, verify_vertices, spill=None):
    F, N = _W['F'], _W['N']
    lines, form = _W['cells'][sid]
    M = [tuple(v) for v in lines]
    a = herm_cert_to_lib(F, N, form)
    star, stats = _W['ctx'].star(M, a, verify_dd=verify_dd, verify_vertices=verify_vertices, as_json=True,
                                 spill=spill)
    stats['id'] = sid
    print(f'{time.strftime("%H:%M:%S")} star {sid}: {stats["vertices"]} vertices, {stats["cofaces_total"]} cofaces, '
          f'{stats["seconds"]}s', file=sys.stderr, flush=True)
    return star, stats


def _peak_rss_mb():
    """peak resident memory of this process image in MB (Linux VmHWM; ru_maxrss would include the parent's memory
    from before exec of a spawned worker)"""
    try:
        with open('/proc/self/status') as fh:
            for ln in fh:
                if ln.startswith('VmHWM:'):
                    return round(int(ln.split()[1]) / 1024)
    except OSError:
        pass
    import resource
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)


def _worker_shard(args):
    """one shard = one task: compute its stars streaming into a temporary gzip file, write the stats sidecar,
    rename the shard; return (k, name, sha256)"""
    k, ids, out_dir, stem, verify_dd, verify_vertices, cells, predicted = args   # cells: {id: (lines, form)}
    _W['cells'] = cells
    name = shard_name(stem, k)
    final = os.path.join(out_dir, name)
    tmp = f'{final}.tmp{os.getpid()}'
    stats = []
    t0 = time.time()

    def items():   # each star's lines go through temporary files TMP.star.{v,a}.gz (SpilledStar)
        for sid in ids:
            sj, st = _worker_star(sid, verify_dd, verify_vertices, spill=f'{tmp}.star')
            stats.append(st)
            yield sid, sj

    sha = write_shard_stream(tmp, items())
    side = {'format': 'gl-voronoi-stars-stats/1', 'shard': name, 'sha256': sha, 'ids': list(ids), 'stats': stats,
            'predicted_vertices': predicted, 'seconds': round(time.time() - t0, 1), 'peak_rss_mb': _peak_rss_mb()}
    write_atomic(os.path.join(out_dir, sidecar_name(stem, k)), json.dumps(side).encode())
    os.replace(tmp, final)
    print(f'{time.strftime("%H:%M:%S")} shard {k} written: {name}, {len(ids)} stars, '
          f'{sum(st["vertices"] for st in stats)} vertices (predicted {sum(predicted)}), {side["seconds"]}s, '
          f'peak RSS {side["peak_rss_mb"]} MB', file=sys.stderr, flush=True)
    if _W.get('clear_per_shard'):
        _W['ctx'].clear_caches()
    return k, name, sha


def read_sidecar(path, ids, sha):
    try:
        with open(path) as fh:
            side = json.load(fh)
    except Exception:
        return None
    if side.get('format') != 'gl-voronoi-stars-stats/1' or side.get('ids') != list(ids) \
            or side.get('sha256') != sha or [st.get('id') for st in side.get('stats', [])] != list(ids):
        return None
    return side


def _worker_main(conn, lib_path, buckets, lines_path, store_path=None):
    """loop of a worker process: receive a shard task, send ('ok', (k, name, sha)) or ('err', kind, message);
    kind 'memory' = MemoryError (the parent requeues the shard), 'error' = any other exception"""
    _worker_init(lib_path, buckets, lines_path, store_path)
    while True:
        task = conn.recv()
        if task is None:
            return
        try:
            conn.send(('ok', _worker_shard(task)))
        except MemoryError as e:
            conn.send(('err', 'memory', f'MemoryError: {e}'))
        except Exception as e:
            conn.send(('err', 'error', f'{type(e).__name__}: {e}'))
        _W['cells'] = {}
        gc.collect()
        _malloc_trim()


def _rss_mb(pid):
    """current resident set of process pid in MB (Linux /proc), or None"""
    try:
        with open(f'/proc/{pid}/status') as fh:
            for ln in fh:
                if ln.startswith('VmRSS:'):
                    return int(ln.split()[1]) / 1024
    except OSError:
        pass
    return None


def _run_round(tasks, jobs, lib_path, buckets, lines_path, tasks_per_worker, mem_mb, log, label, store_path=None,
               stars_per_worker=0):
    """run the shard tasks (in the given order) on `jobs` worker processes (spawn; each is replaced after
    tasks_per_worker shards or stars_per_worker stars, 0 = never, and whenever it is killed).  A worker whose resident memory exceeds mem_mb (0 = no
    bound; checked about every 2 s), that dies, or that raises MemoryError loses its shard: the shard goes to
    `deferred` (reason recorded), the other workers go on.  Any other exception: shard in `failed`.
    Returns (done {k: (name, sha)}, deferred {k: reason}, failed {k: message})."""
    import multiprocessing as mp
    from multiprocessing.connection import wait
    ctx = mp.get_context('spawn')
    queue = list(tasks)
    done, deferred, failed = {}, {}, {}
    slots = []

    def spawn():
        parent, child = ctx.Pipe()
        pr = ctx.Process(target=_worker_main, args=(child, lib_path, buckets, lines_path, store_path),
                         daemon=True)
        pr.start()
        child.close()
        return {'proc': pr, 'conn': parent, 'task': None, 'n': 0, 'stars': 0, 'peak': 0.0}

    def retire(sl, kill=False):
        if kill:
            sl['proc'].kill()
        else:
            try:
                sl['conn'].send(None)
            except (OSError, BrokenPipeError):
                pass
        sl['proc'].join(60)
        if sl['proc'].is_alive():
            sl['proc'].kill()
            sl['proc'].join()
        sl['conn'].close()

    try:
        slots = [spawn() for _ in range(max(1, min(jobs, len(queue))))]
        t_start, n_total = time.time(), len(queue)
        while queue or any(sl['task'] for sl in slots):
            for i, sl in enumerate(slots):
                if sl['task'] is None and queue:
                    if (tasks_per_worker and sl['n'] >= tasks_per_worker) or \
                            (stars_per_worker and sl['stars'] >= stars_per_worker):
                        retire(sl)
                        sl = slots[i] = spawn()
                    sl['task'] = queue.pop(0)
                    sl['n'] += 1
                    sl['stars'] += len(sl['task'][1])
                    sl['conn'].send(sl['task'])
            busy = [sl for sl in slots if sl['task'] is not None]
            if not busy:
                break
            ready = wait([sl['conn'] for sl in busy] + [sl['proc'].sentinel for sl in busy], timeout=2.0)
            for i, sl in enumerate(slots):
                if sl['task'] is None:
                    continue
                k = sl['task'][0]
                rss = _rss_mb(sl['proc'].pid)
                if rss:
                    sl['peak'] = max(sl['peak'], rss)
                msg = None
                if sl['conn'] in ready and sl['conn'].poll():
                    try:
                        msg = sl['conn'].recv()
                    except (EOFError, OSError):
                        msg = None
                if msg is not None:
                    sl['task'] = None
                    if msg[0] == 'ok':
                        _, name, sha = msg[1]
                        done[k] = (name, sha)
                        el = time.time() - t_start
                        log(f'[{label}] shard {k} done ({len(done)}/{n_total} this round, {el:.0f}s elapsed, '
                            f'{len(deferred)} deferred, {len(failed)} failed)')
                    elif msg[1] == 'memory':
                        deferred[k] = msg[2]
                        log(f'[{label}] shard {k} deferred: {msg[2]}')
                    else:
                        failed[k] = msg[2]
                        log(f'ERROR: shard {k}: {msg[2]}')
                elif mem_mb and rss and rss > mem_mb:
                    deferred[k] = f'memory limit: worker RSS {rss / 1024:.1f} GB exceeded {mem_mb / 1024:.1f} GB'
                    log(f'[{label}] shard {k} deferred: {deferred[k]}; worker killed')
                    retire(sl, kill=True)
                    slots[i] = spawn()
                elif not sl['proc'].is_alive():
                    deferred[k] = f'worker died: exit code {sl["proc"].exitcode}, peak RSS {sl["peak"] / 1024:.1f} GB ' \
                                  f'(negative = signal, -9 = killed, e.g. out of memory)'
                    log(f'[{label}] shard {k} deferred: {deferred[k]}')
                    retire(sl, kill=True)
                    slots[i] = spawn()
    finally:
        for sl in slots:
            try:
                retire(sl, kill=sl['task'] is not None)
            except Exception:
                pass
    return done, deferred, failed


def run_shards(tasks, jobs, lib_path, buckets, lines_path, tasks_per_worker, mem_gb=0.0, retry_mem_gb=0.0,
               log=print, store_path=None, stars_per_worker=0):
    """compute the shards in tasks (in order; heaviest first is the caller's business); returns
    ({k: (name, sha)}, {k: error message}).  Round 1: `jobs` workers, memory bound mem_gb per worker (0 = none).
    Shards that exceed it (or whose worker dies or raises MemoryError) are requeued after the round: round 2 with
    max(1, jobs // 2) workers and bound retry_mem_gb (default 2 * mem_gb; 0 = none if mem_gb = 0).  Shards still
    unfinished are reported in the returned failures (resume with a larger bound)."""
    by_k = {t[0]: t for t in tasks}
    if jobs <= 1 and not mem_gb:   # in-process, as before
        _worker_init(lib_path, buckets, lines_path, store_path)
        _W['clear_per_shard'] = True
        done, failed = {}, {}
        for t in tasks:
            try:
                k, name, sha = _worker_shard(t)
                done[k] = (name, sha)
            except Exception as e:
                failed[t[0]] = f'{type(e).__name__}: {e}'
                log(f'ERROR: shard {t[0]}: {failed[t[0]]}')
        return done, failed
    done, deferred, failed = _run_round(tasks, jobs, lib_path, buckets, lines_path, tasks_per_worker,
                                        mem_gb * 1024, log, 'round 1', store_path, stars_per_worker)
    if deferred:
        retry = retry_mem_gb or 2 * mem_gb
        j2 = max(1, jobs // 2)
        log(f'round 2: {len(deferred)} deferred shards {sorted(deferred)} on {j2} workers, memory bound '
            f'{retry:.1f} GB')
        d2, deferred2, failed2 = _run_round([by_k[k] for k in sorted(deferred)], j2, lib_path, buckets, lines_path,
                                            tasks_per_worker, retry * 1024, log, 'round 2', store_path,
                                            stars_per_worker)
        done.update(d2)
        failed.update(failed2)
        for k, why in deferred2.items():
            failed[k] = f'{why} (also in round 2 with bound {retry:.1f} GB; resume with a larger --worker-mem-gb)'
    return done, failed


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('cert_in')
    ap.add_argument('cert_out')
    ap.add_argument('--library', required=True)
    ap.add_argument('--library-sha256', help='sha256 (prefix allowed) of the uncompressed library JSON; if given, the '
                    'library is not re-verified by perfect_library.load (needed for D=-11, see the code comment)')
    ap.add_argument('--ids')
    ap.add_argument('--sample', type=int)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--jobs', type=int, default=1)
    ap.add_argument('--shards', type=int, default=0,
                    help='number of shards P (default min(#stars, 256)); see plan_shards')
    ap.add_argument('--shard-size', type=int, default=0, help='alternative to --shards: P = ceil(#stars / K)')
    ap.add_argument('--pred-exponents', help='B1,B2 of the vertex predictor w^B1 / |Stab|^B2 (default by D, see above)')
    ap.add_argument('--stars-per-worker', type=int, default=256,
                    help='stars computed by a worker process before it is replaced (0 = never; default 256)')
    ap.add_argument('--tasks-per-worker', type=int, default=0,
                    help='shards per worker process before it is replaced (0 = never; default 0)')
    ap.add_argument('--stats')
    ap.add_argument('--progress', help='append time-stamped progress lines to this file; the last line is '
                    '"FINAL: DONE ..." (all shards complete, CERT_OUT written) or "FINAL: UNFINISHED ..." / "FINAL: ERROR ..."')
    ap.add_argument('--worker-mem-gb', type=float, default=0.0,
                    help='resident-memory bound per worker process in GB (0 = none): a worker above it is killed and '
                    'its shard requeued once (see run_shards)')
    ap.add_argument('--retry-mem-gb', type=float, default=0.0,
                    help='bound for the requeued shards (default 2 x --worker-mem-gb; used with half the workers)')
    ap.add_argument('--library-mode', choices=('store', 'objects'), default='store',
                    help='store (default): the parent writes the library once into a binary file next to CERT_OUT that '
                    'all workers memory-map (shared pages); objects: every worker loads its own copy of the library '
                    '(the earlier memory model; same output)')
    ap.add_argument('--verify-dd', action='store_true')
    ap.add_argument('--verify-vertices', action='store_true')
    args = ap.parse_args()
    t0 = time.time()
    def log(msg):
        line = f'{time.strftime("%F %T")} {msg}'
        print(line, file=sys.stderr, flush=True)
        if args.progress:
            with open(args.progress, 'a') as fp:
                fp.write(line + '\n')
    code = _main(args, log, t0)
    final = {0: 'FINAL: DONE', 1: 'FINAL: ERROR unmatched cofaces (see log)', 3: 'FINAL: UNFINISHED shards (re-run the same command to resume)'}
    log(final.get(code, f'FINAL: ERROR code {code}') + f' (exit code {code}, {round(time.time() - t0)} s)')
    return code


def _malloc_trim():
    """return freed heap memory to the system (glibc; no-op elsewhere)"""
    try:
        import ctypes
        ctypes.CDLL('libc.so.6').malloc_trim(0)
    except (OSError, AttributeError):
        pass


def _main(args, log, t0):
    # the library (and its store) first, the certificate afterwards: the two large parses are not held together
    tl = time.time()
    out_dir = os.path.dirname(os.path.abspath(args.cert_out))
    stem = os.path.basename(args.cert_out).split('.json')[0]
    store_path = None
    if args.library_sha256:
        # large libraries (D=-11: 11096 classes): perfect_library.load(verify=True) expands all facets (hours,
        # tens of GB); the library was verified when it was built.  Here its identity is checked by the sha256 of the
        # uncompressed JSON, and it is read as the workers read it.
        h = hashlib.sha256()
        with open_any(args.library, 'rb') as fh:
            for b in iter(lambda: fh.read(1 << 20), b''):
                h.update(b)
        assert h.hexdigest().startswith(args.library_sha256.lower()), \
            f'library sha256 {h.hexdigest()} does not start with {args.library_sha256}'
        log(f'library sha256 {h.hexdigest()} matches; perfect_library.load verification skipped (--library-sha256)')
        if args.library_mode == 'objects':
            F, N, D, classes = load_library_lean(args.library)
    else:
        F, N, D, classes = PL.load(args.library, verify=True, log=log)
        for i, c in enumerate(classes):   # the workers' compact facet numbering equals perfect_library's
            compact_facets(c)
            assert c.fl_mask == [m for m, _ in c.facet_list] and \
                list(zip(c.fl_k.tolist(), c.fl_h.tolist())) == [kh for _, kh in c.facet_list], f'class {i}: facet ids'
            del c.all_facets, c.facet_list, c.by_line
        if args.library_mode == 'store':
            del classes
            gc.collect()
    if args.library_mode == 'store':
        # one binary copy of the library for all workers (memory model: section "library: shared read-only binary
        # store"); classes = the memory-mapped store (used below for the perfect forms and resumed stats only)
        store_path = os.path.join(out_dir, f'.{stem}.library.bin')
        F, N, D, _ = build_library_store(args.library, store_path, log)
        _malloc_trim()
        classes = LibraryStore(store_path)
    t_lib = time.time() - tl
    cert = load_json_nodup(args.cert_in)
    assert cert.get('format') in CERT_IN_FORMATS, cert.get('format')
    log(f'certificate loaded ({len(cert["cells"])} cells)')
    tl = time.time()
    pf = [perfect_form_record(F, N, c) for c in classes]
    t_lib += time.time() - tl
    assert N == cert['n'] and D == disc_from_d(cert['ring']['d'])
    ids = sorted(i for i, f in cert['phi'].items() if Fraction(f) != 0)  # supp phi only (zero entries are not in it)
    if args.ids:
        ids = args.ids.split(',')
        assert all(i in cert['cells'] for i in ids)
    elif args.sample:
        ids = sorted(random.Random(args.seed).sample(ids, min(args.sample, len(ids))))
    assert len(set(ids)) == len(ids), 'repeated star ids'
    # shard plan (a function of the certificate and the options only)
    if args.pred_exponents:
        b1, b2 = (float(x) for x in args.pred_exponents.split(','))
    else:
        b1, b2 = PRED_EXPONENTS.get(D, PRED_EXPONENTS_DEFAULT)
    wts = cert.get('producer', {}).get('star_weights', {})
    if not all(i in wts for i in ids):
        log(f'WARNING: producer.star_weights missing for some stars: weight 1 used there (shards balanced by '
            f'|Stab sigma| only)')
    pred = {}
    for i in ids:
        so = cert['cells'][i]['stabiliser_order']
        assert isinstance(so, int) and so >= 1, ('missing stabiliser_order on a star cell', i)
        w = Fraction(wts[i]) if i in wts else Fraction(1)
        assert w > 0, ('star weight not positive', i)
        pred[i] = predicted_vertices(float(w), so, b1, b2)
    nshards = args.shards or (-(-len(ids) // args.shard_size) if args.shard_size else min(len(ids), 256))
    chunks = plan_shards(ids, pred, nshards)
    log(f'shard plan: {len(chunks)} shards for {len(ids)} stars (predictor exponents {b1}, {b2}); predicted vertices '
        f'(relative units) per shard: max {max(sum(pred[x] for x in c) for c in chunks):.4g}, mean '
        f'{sum(pred.values()) / len(chunks):.4g}, largest star {max(pred.values()):.4g}')
    # resume: shards already complete
    pending = []
    for k, ch in enumerate(chunks):
        path = os.path.join(out_dir, shard_name(stem, k))
        for fn in os.listdir(out_dir):   # temporary files of an interrupted run
            if fn.startswith(shard_name(stem, k) + '.tmp') or fn.startswith(sidecar_name(stem, k) + '.tmp'):
                os.remove(os.path.join(out_dir, fn))
        if not os.path.exists(path):
            pending.append(k)
            continue
        sha = sha256_file(path)
        side_path = os.path.join(out_dir, sidecar_name(stem, k))
        if read_sidecar(side_path, ch, sha) is None:
            counts, why = read_shard(path, ch)
            if counts is None:
                log(f'shard {k}: existing file {shard_name(stem, k)} not usable ({why}); recomputing')
                pending.append(k)
                continue
            sts = stats_from_shard(F, classes, path, ch, {sid: cert['cells'][sid]['min_vectors'] for sid in ch})
            side = {'format': 'gl-voronoi-stars-stats/1', 'shard': shard_name(stem, k), 'sha256': sha,
                    'ids': list(ch), 'stats': sts, 'predicted_vertices': [pred[x] for x in ch], 'seconds': None,
                    'reconstructed_from_shard': True}
            write_atomic(side_path, json.dumps(side).encode())
        log(f'shard {k}: complete from an earlier run, kept')
    log(f'{len(chunks) - len(pending)} shards complete, {len(pending)} to compute')
    failed = {}
    if pending:
        todo = {sid for k in pending for sid in chunks[k]}
        cells = {sid: ([tuple(v) for v in cert['cells'][sid]['min_vectors']], cert['cells'][sid]['form'])
                 for sid in todo}
        lines_path = os.path.join(out_dir, f'.{stem}.rho_lines.bin')
        tb = time.time()
        buckets = rho_buckets(F, N, cert['cells'], cert['R'], lines_path)
        log(f'rho index: {sum(len(b) for _, b in buckets)} cells in {len(buckets)} invariant groups, '
            f'{round(time.time() - tb)} s, lines file {os.path.getsize(lines_path) >> 20} MB')
        del cert, classes
        gc.collect()
        _malloc_trim()   # the parent only waits from here on
        # heaviest shards first (shards are numbered by decreasing predicted load, see plan_shards)
        order = sorted(pending)
        tasks = [(k, chunks[k], out_dir, stem, args.verify_dd, args.verify_vertices,
                  {sid: cells[sid] for sid in chunks[k]}, [pred[sid] for sid in chunks[k]]) for k in order]
        log(f'computing {len(tasks)} shards heaviest first: {order[:8]}{" ..." if len(order) > 8 else ""}')
        _, failed = run_shards(tasks, args.jobs, args.library, buckets, lines_path, args.tasks_per_worker,
                               args.worker_mem_gb, args.retry_mem_gb, log, store_path, args.stars_per_worker)
        del buckets, cells, tasks
        for fn in os.listdir(out_dir):   # partial files of killed workers
            if fn.startswith(stem + '.stars-') and '.tmp' in fn:
                os.remove(os.path.join(out_dir, fn))
        try:
            os.remove(lines_path)
        except OSError:
            pass
        cert = None
    if store_path:
        try:
            os.remove(store_path)
        except OSError:
            pass
    if failed:
        for k in sorted(failed):
            log(f'UNFINISHED shard {k} ({shard_name(stem, k)}): {failed[k]}')
        log(f'ERROR: {len(failed)} of {len(chunks)} shards unfinished: {sorted(failed)}; {args.cert_out} not '
            f'written; re-run the same command to resume')
        return 3
    # all shards complete: final check of every shard file, then CERT_OUT and the stats
    shards, n_stars, n_unm = [], 0, 0
    stats_parts = []
    for k, ch in enumerate(chunks):
        name = shard_name(stem, k)
        path = os.path.join(out_dir, name)
        sha = sha256_file(path)
        side = read_sidecar(os.path.join(out_dir, sidecar_name(stem, k)), ch, sha)
        if side is None:
            log(f'ERROR: shard {k}: file or stats sidecar changed or missing; re-run to recompute')
            return 3
        shards.append({'path': name, 'sha256': sha})
        for st in side['stats']:
            n_stars += 1
            for u in st['unmatched']:
                n_unm += 1
                log(f'WARNING: star {st["id"]}: coface matches no rho cell (missing (n+1)-cell?): {u}')
        stats_parts.append(os.path.join(out_dir, sidecar_name(stem, k)))
    if cert is None:
        cert = load_json_nodup(args.cert_in)
    cert['format'] = CERT_OUT_FORMAT
    cert['perfect_forms'] = pf
    cert['star_shards'] = shards
    prod = cert.get('producer', {})
    prod['stars'] = {'program': 'export_stars.py', 'library': os.path.basename(args.library), 'n_stars': n_stars,
                     'n_shards': len(shards)}
    cert['producer'] = prod
    tmp = os.path.join(out_dir, f'.tmp{os.getpid()}.' + os.path.basename(args.cert_out))   # same suffix
    with open_any(tmp, 'wt') as fh:
        json.dump(cert, fh)
    os.replace(tmp, args.cert_out)
    total = round(time.time() - t0, 1)
    if args.stats:
        tmp = f'{args.stats}.tmp{os.getpid()}'
        with open(tmp, 'w') as fh:
            fh.write(json.dumps({'n_stars': n_stars, 'n_shards': len(shards),
                                 'library_load_verify_seconds': round(t_lib, 1), 'total_seconds': total,
                                 'unmatched_cofaces': n_unm})[:-1] + ', "stars": [\n')
            first = True
            for p in stats_parts:
                with open(p) as fs:
                    for st in json.load(fs)['stats']:
                        fh.write(('' if first else ',\n') + json.dumps(st))
                        first = False
            fh.write('\n]}\n')
        os.replace(tmp, args.stats)
    log(f'wrote {args.cert_out} and {len(shards)} shards: {n_stars} stars, unmatched cofaces {n_unm}, '
        f'{total}s (this invocation)')
    return 1 if n_unm else 0


if __name__ == '__main__':
    sys.exit(main())
