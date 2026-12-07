#!/usr/bin/env python3
"""make_negative_controls.py -- negative controls of format gl-voronoi-cert/pub1 (FORMAT.md) from the test fixtures.

Input: the certificates and star shards in test/fixtures/ (cert_*.json, shard_*.jsonl.gz); used are
cert_n3_d-7_trivial_k5_stars.json (with its shards; full PASS with stars), cert_n3_d-2_trivial_k5.json (no stars) and,
for a facet that is not well rounded (only possible for dim sigma <= 4 when n = 3), cert_n3_d-7_trivial_k4_stars.json.
Controls that add a cell build its form in exact arithmetic in K (Fractions) from forms of the fixture.
Output: each control is ONE mutation of such a fixture that must PASS, and declares the check it violates; the expected
verdict is FAIL with exactly the tag set of that check (by design, not taken from a checker's output).  Tags are the checks
of the checker (input, cells, boundaries, cycle, phi, cocycle, pairing, complete); the checker stops after the first check
with a failure, so a mutation that violates two checks declares only the tag of the earlier check.  Written to
<fixtures>/negative/<case>.json.gz (gzip, mtime 0: byte-reproducible), with the shards the mutated certificates refer to
next to them (shard_<sha256 prefix>.jsonl.gz, copy_shard_*.jsonl.gz), plus expected.json:
case -> {"what", "file", "tags", "options"}.
Static controls (committed files that this script does not write; their expected.json entries are copied from the
committed expected.json): input_duplicate_key (a hand-edited text: the repeated key "k" inserted in the stored key
order of the certificate, which the fixtures, written with sorted keys, no longer record), pairing_z_boundary_n2_d-7_det,
pairing_z_boundary_n3_d-2_trivial, phi_equivalent_cells, pairing_z_cell_equivalent_to_phi_cell, phi_not_chi_orientable,
phi_stabiliser_order_wrong, cocycle_unpaired_facet_equivalent_to_phi_cell.
Usage: python3 make_negative_controls.py [--fixtures DIR] [--out DIR]     Runtime: seconds.
"""
import sys, os, json, gzip, copy, hashlib, argparse
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))


# ------------------------------------------------------------------ fixtures (input)
def shard_bytes(lines, fmt="gl-voronoi-stars/pub1"):
    text = "".join(json.dumps(x, separators=(",", ":")) + "\n" for x in [{"format": fmt}] + lines)
    return gzip.compress(text.encode(), mtime=0)


def read_shard(path):  # -> list of the lines after the format line
    with gzip.open(path, "rt") as fh:
        return [json.loads(l) for l in fh][1:]


def write_shard(outdir, data):  # -> star_shards entry; files named by content
    h = hashlib.sha256(data).hexdigest()
    name = f"shard_{h[:16]}.jsonl.gz"
    with open(os.path.join(outdir, name), "wb") as fh:
        fh.write(data)
    return {"path": name, "sha256": h}


def with_star_shards(c, parts, outdir, mutate=None, fmt="gl-voronoi-stars/pub1"):
    """certificate c without star_shards + shard line lists (one list per shard) -> certificate with star_shards written
    into outdir; mutate(parts) may change a copy of the lines before writing."""
    c = copy.deepcopy(c)
    parts = copy.deepcopy(parts)
    if mutate:
        mutate(parts)
    c["star_shards"] = [write_shard(outdir, shard_bytes(p, fmt)) for p in parts]
    return c


def load_fixture(fdir, name):  # -> (certificate without star_shards, shard line lists or None)
    with open(os.path.join(fdir, f"cert_{name}.json")) as fh:
        c = json.load(fh)
    sh = c.pop("star_shards", None)
    return c, (None if sh is None else [read_shard(os.path.join(fdir, e["path"])) for e in sh])


# ------------------------------------------------------------------ exact arithmetic in K = Q(w), w^2 = t w - s
# (for building forms of new cells; FORMAT.md section 1).  Elements of K: pairs (x, y) of Fractions, x + y w.
RINGS = {-2: (0, 2), -7: (1, 2), -11: (1, 3)}


class Field:
    def __init__(self, d):
        self.t, self.s = RINGS[d]

    def mul(self, a, b):
        return (a[0] * b[0] - self.s * a[1] * b[1], a[0] * b[1] + a[1] * b[0] + self.t * a[1] * b[1])

    def conj(self, a):  # x + y wbar, wbar = t - w
        return (a[0] + self.t * a[1], -a[1])

    def norm(self, a):
        return a[0] * a[0] + self.t * a[0] * a[1] + self.s * a[1] * a[1]

    def inv(self, a):
        c, m = self.conj(a), self.norm(a)
        return (c[0] / m, c[1] / m)


def kadd(*xs):
    return (sum((x[0] for x in xs), Fraction(0)), sum((x[1] for x in xs), Fraction(0)))


def kneg(a):
    return (-a[0], -a[1])


def kvec(v):  # VEC -> list of elements of K
    return [(Fraction(v[2 * i]), Fraction(v[2 * i + 1])) for i in range(len(v) // 2)]


def kmat(m):  # MAT or HERM -> matrix over K
    return [[(Fraction(e[0]), Fraction(e[1])) for e in r] for r in m]


def herm_json(B):
    return [[[str(e[0]), str(e[1])] for e in r] for r in B]


def q_vector(Kf, v):  # as q_vector in src/arithmetic.jl: |v_i|^2, then (x_ij, y_ij) with v_i conj(v_j) = x_ij + y_ij w, i < j
    x = kvec(v)
    out = [Kf.norm(a) for a in x]
    for i in range(len(x)):
        for j in range(i + 1, len(x)):
            out += list(Kf.mul(x[i], Kf.conj(x[j])))
    return out


def greedy_basis_Q(rows):  # positions of a greedy maximal Q-linearly independent subset of rows
    basis, pivots, chosen = [], [], []
    for i, r in enumerate(rows):
        r = [Fraction(e) for e in r]
        for b, p in zip(basis, pivots):
            if r[p] != 0:
                f = r[p] / b[p]
                r = [x - f * y for x, y in zip(r, b)]
        if any(r):
            basis.append(r)
            pivots.append(next(j for j, e in enumerate(r) if e != 0))
            chosen.append(i)
    return chosen


def rank_K(Kf, rows):  # rank over K of a list of vectors over K
    basis, pivots = [], []
    for r in rows:
        r = list(r)
        for b, p in zip(basis, pivots):
            if r[p] != (0, 0):
                f = Kf.mul(r[p], Kf.inv(b[p]))
                r = [kadd(x, kneg(Kf.mul(f, y))) for x, y in zip(r, b)]
        if any(e != (0, 0) for e in r):
            basis.append(r)
            pivots.append(next(j for j, e in enumerate(r) if e != (0, 0)))
    return len(basis)


def inverse_K(Kf, g):  # inverse of a square matrix over K (Gauss-Jordan)
    n = len(g)
    A = [list(g[i]) + [(Fraction(int(i == j)), Fraction(0)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(i for i in range(c, n) if A[i][c] != (0, 0))
        A[c], A[p] = A[p], A[c]
        ip = Kf.inv(A[c][c])
        A[c] = [Kf.mul(ip, e) for e in A[c]]
        for i in range(n):
            if i != c and A[i][c] != (0, 0):
                f = A[i][c]
                A[i] = [kadd(x, kneg(Kf.mul(f, y))) for x, y in zip(A[i], A[c])]
    return [r[n:] for r in A]


def form_value(Kf, B, v):  # B[v] = v^* B v (as rational_gram_matrix in src/cells.jl)
    x = kvec(v)
    n = len(x)
    val = kadd(*[Kf.mul(Kf.mul(Kf.conj(x[i]), B[i][j]), x[j]) for i in range(n) for j in range(n)])
    assert val[1] == 0
    return val[0]


def transported_form(Kf, B0, g):  # the form B with B[g y] = B0[y]: B = (g^-1)^* B0 g^-1, so Min(B) = g Min(B0)
    n = len(B0)
    h = inverse_K(Kf, kmat(g))
    return [[kadd(*[Kf.mul(Kf.mul(Kf.conj(h[a][i]), B0[a][b]), h[b][j]) for a in range(n) for b in range(n)])
             for j in range(n)] for i in range(n)]


def subcell(Kf, vectors, B):  # a cell entry with the given (canonical, distinct) vectors and form B
    qs = [q_vector(Kf, v) for v in vectors]
    orientation = greedy_basis_Q(qs)
    assert all(form_value(Kf, B, v) == 1 for v in vectors)
    return {"dim": len(orientation) - 1, "min_vectors": copy.deepcopy(vectors), "orientation": orientation,
            "form": herm_json(B)}


# ------------------------------------------------------------------ controls
CASES = {}
STATIC = ["input_duplicate_key", "pairing_z_boundary_n2_d-7_det", "pairing_z_boundary_n3_d-2_trivial", "phi_equivalent_cells",
          "pairing_z_cell_equivalent_to_phi_cell", "phi_not_chi_orientable", "phi_stabiliser_order_wrong",
          "cocycle_unpaired_facet_equivalent_to_phi_cell"]


def add(out, case, what, cert, tags, stars=True, jobs=0, text=None):
    data = (text if text is not None else json.dumps(cert, separators=(",", ":"), sort_keys=True)).encode()
    with open(os.path.join(out, case + ".json.gz"), "wb") as fh:
        fh.write(gzip.compress(data, mtime=0))
    CASES[case] = {"what": what, "file": case + ".json.gz", "tags": sorted(tags), "options": {"stars": stars, "jobs": jobs}}


def mut(c, f):
    c = copy.deepcopy(c)
    f(c)
    return c


def first_star(parts):  # (shard part, index of the header, |S0|) of the first star of shard 0
    p = parts[0]
    h = next(i for i, x in enumerate(p) if isinstance(x, dict) and "sigma" in x)
    return p, h, p[h]["S0_size"]


def adj(parts, i=0):  # adjacency line of cell i of S0 of the first star
    p, h, V = first_star(parts)
    return p[h + 1 + V + i]


def controls(fdir, out):
    os.makedirs(out, exist_ok=True)
    B, stars = load_fixture(fdir, "n3_d-7_trivial_k5_stars")   # full PASS with stars (n = 3, k = 5, chi trivial)
    E = load_fixture(fdir, "n3_d-2_trivial_k5")[0]             # |supp z| = 10, no stars
    Bs = with_star_shards(B, stars, out)
    a = lambda case, what, c, tags, **kw: add(out, case, what, c, tags, **kw)
    cell = lambda c, i: c["cells"][i]
    rho0, z0, wit = "6_0", "5_1", "4_1"                        # a cell of R, the z cell, a vanishing-witness cell (a tau0)
    phi_only = next(i for i in B["phi"] if i not in B["z"])
    # input: form and schema
    a("input_format_other", "another format tag (gl-voronoi-cert/pub2)", mut(Bs, lambda c: c.update(format="gl-voronoi-cert/pub2")), ["[input]"])
    a("input_format_other_same_keys", "the format tag of the star files (gl-voronoi-stars/pub1), keys of a certificate", mut(Bs, lambda c: c.update(format="gl-voronoi-stars/pub1")), ["[input]"])
    a("input_ring_d3", "d = -3 (out of scope)", mut(Bs, lambda c: c.update(ring={"d": -3})), ["[input]"])
    a("input_ring_d8", "d = -8 (the discriminant of d = -2, not in {-2, -7, -11})", mut(Bs, lambda c: c.update(ring={"d": -8})), ["[input]"])
    a("input_ring_extra_t", "ring {d, t} (t is fixed by d, not stored)", mut(Bs, lambda c: c["ring"].update(t=1)), ["[input]"])
    a("input_chi_2", "chi = 2 (an integer)", mut(Bs, lambda c: c.update(chi=2)), ["[input]"])
    a("input_chi_1", "chi = 1 (an integer encoding of det)", mut(Bs, lambda c: c.update(chi=1)), ["[input]"])
    a("input_chi_Det", "chi = \"Det\" (case matters)", mut(Bs, lambda c: c.update(chi="Det")), ["[input]"])
    a("input_n_bool", "n = true", mut(Bs, lambda c: c.update(n=True)), ["[input]"])
    a("input_unknown_key_cell", "unknown cell key 'form_basis'", mut(Bs, lambda c: cell(c, z0).update(form_basis=[])), ["[input]"])
    a("input_subset_in_facet_pair", "unknown facet-pair key 'subset'",
      mut(Bs, lambda c: cell(c, rho0)["facet_pairs"][0].update(subset=[0])), ["[input]"])
    a("input_orientability_claimed", "unknown cell key 'orientability' {'claimed'}",
      mut(Bs, lambda c: cell(c, z0).update(orientability={"claimed": "chi-orientable"})), ["[input]"])
    a("input_stabiliser_order_missing", "stabiliser_order missing on a supp phi cell", mut(Bs, lambda c: cell(c, z0).pop("stabiliser_order")), ["[input]"])
    a("input_stabiliser_order_extra", "stabiliser_order on a cell outside supp phi", mut(Bs, lambda c: cell(c, rho0).update(stabiliser_order=2)), ["[input]"])
    a("input_facet_pairs_missing", "cell of R without facet_pairs", mut(Bs, lambda c: cell(c, rho0).pop("facet_pairs")), ["[input]"])
    a("input_facet_pairs_on_vanishing_witness", "facet_pairs on a vanishing-witness cell", mut(Bs, lambda c: cell(c, wit).update(facet_pairs=[])), ["[input]"])
    a("input_unreferenced_cell", "a cell nobody refers to (copy of a vanishing-witness tau0)", mut(Bs, lambda c: c["cells"].update(extra=copy.deepcopy(cell(c, wit)))), ["[input]"])
    a("input_tau0_unknown", "facet pair tau0 not a cell id", mut(Bs, lambda c: cell(c, rho0)["facet_pairs"][0].update(tau0="nope")), ["[input]"])
    a("input_g_padded", "facet pair g with n+1 rows", mut(Bs, lambda c: cell(c, rho0)["facet_pairs"][0]["g"].append([[0, 0]] * 3)), ["[input]"])
    a("input_min_vector_short", "a minimal vector of length 2n-1", mut(Bs, lambda c: cell(c, rho0)["min_vectors"][0].pop()), ["[input]"])
    a("input_R_repeated", "an id twice in R", mut(Bs, lambda c: c["R"].append(rho0)), ["[input]"])
    a("input_z_unknown_id", "z on an unknown id", mut(Bs, lambda c: c["z"].update(nope="1")), ["[input]"])
    a("input_phi_bad_rational", "phi value 1/0", mut(Bs, lambda c: c["phi"].update({phi_only: "1/0"})), ["[input]"])
    a("input_perfect_forms_without_star_shards", "perfect_forms without star_shards", mut(Bs, lambda c: c.pop("star_shards")), ["[input]"])
    a("input_shard_absolute_path", "absolute shard path", mut(Bs, lambda c: c["star_shards"][0].update(path="/x.jsonl.gz")), ["[input]"])
    # input: an unknown key next to a key of the format
    top_keys = {"N": "n", "degree": "k", "rho": "R"}
    for o, n in top_keys.items():
        a(f"input_unknown_key_{o}", f"unknown key '{o}' next to '{n}'", mut(Bs, lambda c, o=o, n=n: c.update({o: c[n]})), ["[input]"])
    a("input_unknown_key_chi_power", "unknown key 'chi_power' next to 'chi'", mut(Bs, lambda c: c.update(chi_power=0)), ["[input]"])
    for o, v in (("D", -7), ("s", 2)):
        a(f"input_unknown_key_ring_{o}", f"unknown ring key '{o}' next to 'd'", mut(Bs, lambda c, o=o, v=v: c["ring"].update({o: v})), ["[input]"])
    cell_keys = {"lines": "min_vectors", "basis": "orientation", "interior_form": "form"}
    for o, n in cell_keys.items():
        a(f"input_unknown_key_{o}", f"unknown cell key '{o}' next to '{n}'", mut(Bs, lambda c, o=o, n=n: cell(c, rho0).update({o: cell(c, rho0)[n]})), ["[input]"])
    a("input_unknown_key_stab_order", "unknown cell key 'stab_order' next to 'stabiliser_order'",
      mut(Bs, lambda c: cell(c, z0).update(stab_order=cell(c, z0)["stabiliser_order"])), ["[input]"])
    a("input_unknown_key_facets", "unknown cell key 'facets' next to 'facet_pairs'",
      mut(Bs, lambda c: cell(c, rho0).update(facets=cell(c, rho0)["facet_pairs"])), ["[input]"])
    a("input_unknown_key_orientability", "unknown cell key 'orientability' {'witness'} next to 'vanishing_witness'",
      mut(Bs, lambda c: cell(c, wit).update(orientability={"witness": cell(c, wit)["vanishing_witness"]})), ["[input]"])
    a("input_unknown_key_witness", "unknown cell key 'witness' next to 'vanishing_witness'",
      mut(Bs, lambda c: cell(c, wit).update(witness=cell(c, wit)["vanishing_witness"])), ["[input]"])
    for o, n in (("rep", "tau0"), ("gamma", "g")):
        a(f"input_unknown_key_{o}", f"unknown facet-pair key '{o}' next to '{n}'",
          mut(Bs, lambda c, o=o, n=n: cell(c, rho0)["facet_pairs"][0].update({o: cell(c, rho0)["facet_pairs"][0][n]})), ["[input]"])
    a("input_unknown_key_min", "unknown perfect-form key 'min' next to 'min_vectors'",
      mut(Bs, lambda c: c["perfect_forms"][0].update(min=c["perfect_forms"][0]["min_vectors"])), ["[input]"])
    # cells (stored vectors, dimension, orientation), input (determinant), cycle (vanishing witness)
    def negline(c):
        cell(c, rho0)["min_vectors"][0] = [-x for x in cell(c, rho0)["min_vectors"][0]]
    a("cells_min_vector_not_canonical", "a minimal vector stored as -v", mut(Bs, negline), ["[cells]"])
    a("cells_min_vector_repeated", "a minimal vector twice", mut(Bs, lambda c: cell(c, rho0)["min_vectors"].append(cell(c, rho0)["min_vectors"][0])), ["[cells]"])
    a("cells_min_vector_zero", "a zero minimal vector", mut(Bs, lambda c: cell(c, rho0)["min_vectors"].append([0] * 6)), ["[cells]"])
    a("cells_dim_wrong", "dim off by one", mut(Bs, lambda c: cell(c, rho0).update(dim=cell(c, rho0)["dim"] + 1)), ["[cells]"])
    a("cells_orientation_short", "orientation with r-1 indices", mut(Bs, lambda c: cell(c, rho0)["orientation"].pop()), ["[cells]"])
    def basis_dep(c):
        x = cell(c, rho0)
        x["min_vectors"].append([2 * v for v in x["min_vectors"][x["orientation"][0]]])   # 2 v: canonical, distinct, q(2v) = 4 q(v)
        x["orientation"][1] = len(x["min_vectors"]) - 1
    a("cells_orientation_dependent", "orientation contains v and 2v (q dependent)", mut(Bs, basis_dep), ["[cells]"])
    def scale_gamma(c):
        g = cell(c, rho0)["facet_pairs"][0]["g"]
        g[0] = [[2 * e[0], 2 * e[1]] for e in g[0]]
    a("input_g_det_not_unit", "facet pair g with a row doubled", mut(Bs, scale_gamma), ["[input]"])
    a("input_vanishing_witness_det_not_unit", "vanishing_witness diag(1,1,2)",
      mut(Bs, lambda c: cell(c, wit).update(vanishing_witness=[[[1, 0], [0, 0], [0, 0]], [[0, 0], [1, 0], [0, 0]], [[0, 0], [0, 0], [2, 0]]])), ["[input]"])
    I3 = [[[1, 0], [0, 0], [0, 0]], [[0, 0], [1, 0], [0, 0]], [[0, 0], [0, 0], [1, 0]]]
    swap = [[[0, 0], [1, 0], [0, 0]], [[1, 0], [0, 0], [0, 0]], [[0, 0], [0, 0], [1, 0]]]
    a("cycle_vanishing_witness_not_in_stabiliser", "vanishing_witness that does not fix the minimal vectors", mut(Bs, lambda c: cell(c, wit).update(vanishing_witness=swap)), ["[cycle]"])
    a("phi_vanishing_witness_cell", "a vanishing-witness cell put into supp phi (its new phi value also breaks (C2), a later check)", mut(Bs, lambda c: (c["phi"].update({"5_5": "1"}), cell(c, "5_5").update(stabiliser_order=1))), ["[phi]"])
    a("cycle_vanishing_witness_identity", "vanishing_witness = identity (or*chi = +1)", mut(Bs, lambda c: cell(c, wit).update(vanishing_witness=I3)), ["[cycle]"])
    # boundaries, cycle, phi, cocycle
    def gamma_swap(c):                                         # two facet pairs with different tau0 exchange their tau0
        f, j = next((cell(c, r)["facet_pairs"], j) for r in c["R"] if "facet_pairs" in cell(c, r)
                    for j in range(len(cell(c, r)["facet_pairs"])) if cell(c, r)["facet_pairs"][j]["tau0"] != cell(c, r)["facet_pairs"][0]["tau0"])
        f[0]["tau0"], f[j]["tau0"] = f[j]["tau0"], f[0]["tau0"]
    a("boundaries_tau0_swapped", "two facet pairs of a cell of R exchange their tau0", mut(Bs, gamma_swap), ["[boundaries]"])
    a("boundaries_g_not_into_cell", "a facet pair g replaced by one of another cell", mut(Bs, lambda c: cell(c, rho0)["facet_pairs"][1].update(g=cell(c, "6_1")["facet_pairs"][0]["g"])), ["[boundaries]"])
    a("boundaries_facet_pair_twice", "a facet pair of a cell of R twice", mut(Bs, lambda c: cell(c, rho0)["facet_pairs"].append(cell(c, rho0)["facet_pairs"][0])), ["[boundaries]"])
    a("boundaries_facet_pair_dropped_z", "a facet pair of the z cell dropped", mut(Bs, lambda c: cell(c, z0)["facet_pairs"].pop()), ["[boundaries]"])
    Kf = Field(B["ring"]["d"])

    def image(g, v):  # g v for g in GL_n(O), v in O^n, as a canonical VEC (tuple)
        x, h = kvec(v), kmat(g)
        y = [kadd(*[Kf.mul(h[i][j], x[j]) for j in range(len(x))]) for i in range(len(x))]
        w = [int(e) for a_ in y for e in a_]
        return tuple(w) if next(e for e in w if e != 0) > 0 else tuple(-e for e in w)

    def lower_face(c):
        # tau0 = the face F1 cap F2 of the z cell sigma (codimension 2, well rounded), where F_i = g_i tau0_i are the facets
        # of its first two facet pairs; facet pair (tau0, I).  Form of tau0: (B_1 + B_2)/2 with B_i the form of tau0_i
        # transported by g_i (Min(B_i) = Min(F_i), m(B_i) = 1), so Min = Min(F1) cap Min(F2), m = 1.
        s = cell(c, z0)
        pairs = [(cell(c, p["tau0"]), p["g"]) for p in s["facet_pairs"][:2]]
        mins = [set(image(g, v) for v in t["min_vectors"]) for t, g in pairs]
        vectors = [v for v in s["min_vectors"] if tuple(v) in mins[0] & mins[1]]
        B1, B2 = [transported_form(Kf, kmat(t["form"]), g) for t, g in pairs]
        Bf = [[((x[0] + y[0]) / 2, (x[1] + y[1]) / 2) for x, y in zip(r1, r2)] for r1, r2 in zip(B1, B2)]
        new_cell = subcell(Kf, vectors, Bf)
        assert new_cell["dim"] == s["dim"] - 2 and rank_K(Kf, [kvec(v) for v in vectors]) == c["n"]
        c["cells"]["lower_face"] = new_cell
        s["facet_pairs"].append({"tau0": "lower_face", "g": I3})
    a("boundaries_facet_pair_lower_face", "facet pair (tau0, I) of the z cell with Min(tau0) = Min(F1) cap Min(F2), "
      "a well-rounded face of codimension 2 (g Min(tau0) lies in Min(sigma), but is not the set of a facet)",
      mut(Bs, lower_face), ["[boundaries]"])
    B4, stars4 = load_fixture(fdir, "n3_d-7_trivial_k4_stars")   # k = 4: a cell of z with a facet that is not well rounded

    def not_wr_facet(c):
        # sigma = the z cell; W = K-span of the first two K-independent vectors a, b of Min(sigma) such that
        # Min(sigma) cap W has q-rank dim sigma (a facet of sigma, not well rounded since W != K^3).  tau0 = that facet,
        # with the form B_sigma + P, P[x] = |c^T x|^2, c = a x b (kernel W): Min = Min(sigma) cap W, m = 1.  Pair (tau0, I).
        Kb = Field(c["ring"]["d"])
        assert c["n"] == 3 and len(c["z"]) == 1
        s = cell(c, next(iter(c["z"])))
        M = s["min_vectors"]
        for i, j in ((i, j) for i in range(len(M)) for j in range(i + 1, len(M))):
            if rank_K(Kb, [kvec(M[i]), kvec(M[j])]) < 2:
                continue
            vectors = [v for v in M if rank_K(Kb, [kvec(M[i]), kvec(M[j]), kvec(v)]) == 2]
            if len(greedy_basis_Q([q_vector(Kb, v) for v in vectors])) == s["dim"]:
                break
        else:
            raise AssertionError("no facet that is not well rounded")
        a_, b_ = kvec(M[i]), kvec(M[j])
        cr = [kadd(Kb.mul(a_[(l + 1) % 3], b_[(l + 2) % 3]), kneg(Kb.mul(a_[(l + 2) % 3], b_[(l + 1) % 3]))) for l in range(3)]
        Bs_ = kmat(s["form"])
        Bf = [[kadd(Bs_[x][y], Kb.mul(Kb.conj(cr[x]), cr[y])) for y in range(3)] for x in range(3)]
        new_cell = subcell(Kb, vectors, Bf)
        assert new_cell["dim"] == s["dim"] - 1 and rank_K(Kb, [kvec(v) for v in vectors]) == 2
        c["cells"]["facet_not_wr"] = new_cell
        s["facet_pairs"].append({"tau0": "facet_not_wr", "g": I3})
    a("boundaries_tau0_not_well_rounded", "n3_d-7_trivial_k4_stars: facet pair (tau0, I) of the z cell with tau0 its facet "
      "that is not well rounded (Min in a 2-dim subspace)", mut(with_star_shards(B4, stars4, out), not_wr_facet), ["[boundaries]"])
    zs = sorted(E["z"])
    a("cycle_z_coefficient", "one z coefficient changed", mut(E, lambda c: c["z"].update({zs[0]: str(Fraction(c["z"][zs[0]]) * 2)})), ["[cycle]"], stars=False)
    a("cycle_z_wrong_dim", "an id of R in z", mut(Bs, lambda c: c["z"].update({rho0: "1"})), ["[cycle]"])
    a("phi_wrong_dim", "an id of R in phi", mut(Bs, lambda c: (c["phi"].update({rho0: "1"}), cell(c, rho0).update(stabiliser_order=1))), ["[phi]"])
    a("cocycle_phi_value", "a phi value outside supp z changed", mut(Bs, lambda c: c["phi"].update({phi_only: str(Fraction(c["phi"][phi_only]) + 1)})), ["[cocycle]"])
    a("cocycle_R_wrong_dim", "the z cell in R", mut(Bs, lambda c: c["R"].append(z0)), ["[cocycle]"])
    # cells (forms)
    def form(c, f):
        x = cell(c, rho0)["form"]
        cell(c, rho0)["form"] = [[f(i, j, x[i][j]) for j in range(3)] for i in range(3)]
    neg = lambda e: [str(-Fraction(e[0])), str(-Fraction(e[1]))]
    a("cells_form_not_hermitian", "form with an asymmetric off-diagonal entry",
      mut(Bs, lambda c: form(c, lambda i, j, e: [str(Fraction(e[0]) + 1), e[1]] if (i, j) == (0, 1) else e)), ["[cells]"])
    a("cells_form_not_posdef", "form negated", mut(Bs, lambda c: form(c, lambda i, j, e: neg(e))), ["[cells]"])
    a("cells_form_scaled", "form times 2 (min 2)",
      mut(Bs, lambda c: form(c, lambda i, j, e: [str(2 * Fraction(e[0])), str(2 * Fraction(e[1]))])), ["[cells]"])
    a("cells_form_of_other_cell", "form of another cell", mut(Bs, lambda c: cell(c, rho0).update(form=cell(c, "6_1")["form"])), ["[cells]"])
    # complete
    def sh(case, what, f):
        a(case, what, with_star_shards(B, stars, out, mutate=f), ["[complete]"])
    a("complete_no_shards", "no star data in a full run", mut(B, lambda c: c.pop("perfect_forms")), ["[complete]"])
    a("complete_shard_file_missing", "shard path to a missing file", mut(Bs, lambda c: c["star_shards"][0].update(path="missing.jsonl.gz")), ["[complete]"])
    a("complete_shard_sha256_wrong", "shard sha256 of other bytes", mut(Bs, lambda c: c["star_shards"][0].update(sha256="0" * 64)), ["[complete]"])
    a("complete_shard_dropped", "one shard left out: stars missing", mut(Bs, lambda c: c["star_shards"].pop()), ["[complete]"])
    def dup_shard(c):
        e = c["star_shards"][0]
        src = os.path.join(out, e["path"])
        with open(src, "rb") as fh:
            data = fh.read()
        name = "copy_" + e["path"]
        with open(os.path.join(out, name), "wb") as fh:
            fh.write(data)
        c["star_shards"].append({"path": name, "sha256": e["sha256"]})
    a("complete_star_in_two_shards", "the same shard listed under two paths", mut(Bs, dup_shard), ["[complete]"])
    a("complete_perfect_form_scaled", "a perfect form times 2", mut(Bs, lambda c: c["perfect_forms"][0].update(
        form=[[[str(2 * Fraction(e[0])), str(2 * Fraction(e[1]))] for e in r] for r in c["perfect_forms"][0]["form"]])), ["[complete]"])
    a("complete_perfect_form_min_vector_dropped", "a minimal vector dropped from a class", mut(Bs, lambda c: c["perfect_forms"][0]["min_vectors"].pop()), ["[complete]"])
    a("complete_perfect_form_not_perfect", "form and Min of the z cell (dim 5: the q(v) span dimension 6 < 9) appended to "
      "perfect_forms (positive definite, Min correct, not perfect; used by no star)",
      mut(Bs, lambda c: c["perfect_forms"].append({"form": cell(c, z0)["form"], "min_vectors": cell(c, z0)["min_vectors"]})), ["[complete]"])
    a("complete_format_stars_1", "shard line 1 not the format tag (the certificate format tag gl-voronoi-cert/pub1)", with_star_shards(B, stars, out, fmt="gl-voronoi-cert/pub1"), ["[complete]"])
    a("complete_format_stars_2", "another shard format tag (gl-voronoi-stars/pub2)", with_star_shards(B, stars, out, fmt="gl-voronoi-stars/pub2"), ["[complete]"])
    def vtx_g(P):                                              # g of the last cell of S0 replaced: g.min_vectors misses M
        p, h, V = first_star(P)
        p[h + V][2] = I3 if p[h + V][2] != I3 else swap
    sh("complete_top_cell_not_containing_sigma", "g of a cell of S0 replaced (g.min_vectors does not contain M)", vtx_g)
    a("complete_top_cell_not_containing_sigma_jobs2", "the same, checked by 2 child processes", with_star_shards(B, stars, out, mutate=vtx_g), ["[complete]"], jobs=2)
    def cof_h_id(P):
        p, h, V = first_star(P)
        cf = next(x[2][0] for x in p[h + 1 + V:h + 1 + 2 * V] if x[2] and x[2][0][2] != I3)
        cf[2] = I3
    sh("complete_face_h_identity", "h of a (k+1)-face replaced by the identity (h.Min(rho) != tau)", cof_h_id)
    def cof_null(P):
        p, h, V = first_star(P)
        cf = next(x[2][0] for x in p[h + 1 + V:h + 1 + 2 * V] if x[2])
        cf[1], cf[2] = None, None
    sh("complete_face_null", "an unmatched (k+1)-face as the producer writes it: [tau, null, null]", cof_null)
    def twice(P):
        p, h, V = first_star(P)
        p.extend(copy.deepcopy(p[h:h + 1 + 2 * V]))
    sh("complete_star_twice_in_shard", "the first star repeated in its shard", twice)
    def edge_range(P):
        p, h, V = first_star(P)
        p[h + 1 + V][1][0][1] = V
    sh("complete_facet_out_of_range", "a facet entry to cell S0_size of S0", edge_range)
    sh("complete_header_S0_size_zero", "star header with S0_size 0", lambda P: first_star(P)[0][first_star(P)[1]].update(S0_size=0))
    def class_neg(c):
        m = c["perfect_forms"][0]["min_vectors"]
        m[0] = [-x for x in m[0]]
    a("complete_perfect_form_not_canonical", "a minimal vector of a class stored as -v", mut(Bs, class_neg), ["[complete]"])
    sh("complete_star_not_phi", "star header sigma not in supp phi", lambda P: first_star(P)[0][first_star(P)[1]].update(sigma=rho0))
    sh("complete_header_S0_size_plus_1", "star header claims one cell of S0 more", lambda P: first_star(P)[0][first_star(P)[1]].update(S0_size=first_star(P)[2] + 1))
    def vidx(P):
        p, h, V = first_star(P)
        p[h + 1][0] = 1
    sh("complete_top_cell_index", "S0 line with a wrong index", vidx)
    def vclass(P):
        p, h, V = first_star(P)
        p[h + 1][1] = 99
    sh("complete_top_cell_perfect_form_out_of_range", "S0 line with class out of range", vclass)
    sh("complete_facet_dropped", "first facet entry of cell 0 of S0 dropped", lambda P: adj(P)[1].pop(0))
    sh("complete_facet_twice", "a facet entry listed twice", lambda P: adj(P)[1].append(adj(P)[1][0]))
    def edge_self(P):
        e = adj(P)[1][0]
        e[1] = 0
    sh("complete_facet_to_self", "a facet entry of cell 0 of S0 redirected to cell 0", edge_self)
    def edge_g2(P):
        e = adj(P)[1][0]
        e[2] = [[[2 * x[0], 2 * x[1]] for x in r] for r in e[2]]
    sh("complete_facet_g_not_unit", "a facet entry g doubled", edge_g2)
    sh("complete_face_dropped", "a (k+1)-face of cell 0 of S0 dropped", lambda P: adj(P)[2].pop(0))
    sh("complete_face_twice", "a (k+1)-face listed twice", lambda P: adj(P)[2].append(adj(P)[2][0]))
    def cof_rho(P):
        adj(P)[2][0][1] = z0
    sh("complete_face_not_R", "(k+1)-face with rho outside R", cof_rho)
    def cof_h(P):
        adj(P)[2][0][2] = [[[2 * x[0], 2 * x[1]] for x in r] for r in adj(P)[2][0][2]]
    sh("complete_face_h_not_unit", "(k+1)-face h doubled", cof_h)
    def trunc(P):
        p, h, V = first_star(P)
        del p[h + 1 + 2 * V - 1:]
    sh("complete_truncated", "shard ends inside a star", trunc)
    def unknown_header(P):                                     # star header {star, vertices}
        p, h, V = first_star(P)
        p[h] = {"star": p[h]["sigma"], "vertices": V}
    sh("complete_header_unknown_keys", "star header with the unknown keys (star, vertices) instead of (sigma, S0_size)", unknown_header)
    sh("complete_header_unknown_key", "star header with 'vertices' next to 'S0_size'",
       lambda P: first_star(P)[0][first_star(P)[1]].update(vertices=first_star(P)[2]))
    with open(os.path.join(fdir, "negative", "expected.json")) as fh:   # static controls: entries kept as committed
        old = json.load(fh)
    for case in STATIC:
        CASES[case] = old[case]
    with open(os.path.join(out, "expected.json"), "w") as fh:
        json.dump(CASES, fh, indent=1, sort_keys=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fixtures", default=os.path.join(HERE, "fixtures"), help="directory of the committed certificates")
    ap.add_argument("--out", default=None, help="output directory (default: <fixtures>/negative)")
    a = ap.parse_args()
    controls(a.fixtures, a.out or os.path.join(a.fixtures, "negative"))
