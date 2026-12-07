"""test_export_stars.py -- stars of export_stars.py against complete Voronoi complexes in rank 2 and 3.
Notation: D discriminant (paper: d = -2,-7,-11 for D = -8,-7,-11), rank N (paper n), cell dimension n (paper k); see paper's notation table.

Usage: python3 test_export_stars.py DRIVER_BINARY WORKDIR [N:D ...]     (default cases 2:-7 2:-8 2:-11 3:-7 3:-8)
       python3 test_export_stars.py --cert CERT_WITH_STARS [ID ...]        (check star data in certificate format)
For each case: builds the perfect-form library (perfect_library.build, driver pc_perfect_facets), the complete
complex (run_gates.run, bottom-up enumeration, independent of polyhedral_common), and for every cell sigma of
dimension n <= N^2 - 2 the star of export_stars.StarContext with --verify-dd and --verify-vertices semantics.
Checks per case (T0): the star computation never calls the unreduced vor_lib.min_vectors (it is replaced by a function
that raises; all enumerations go through perfect_library.min_vectors_red, exact in an LLL-reduced basis);
export_stars.compact_facets numbers the facets as perfect_library's expansion; the streamed JSON
of a star (as_json) equals the dumped dict; a streamed shard equals write_bytes_gz of the whole object; read_shard
rejects wrong id order and truncated files.
Checks per cell:
 (T1) for every class rho of (n+1)-cells: number of Stab(sigma)-orbits of cofaces found in the star that are
      equivalent to rho  ==  number of Stab(rho)-orbits of facets of rho equivalent to sigma in the global complex
      (both count the Gamma-orbits of incident pairs (sigma, rho)); no coface unmatched;
 (T2) walls at every vertex == facets of the quotient cone by exact double description (verify_dd);
 (T3) every vertex form has min 1 and Min = its lines (verify_vertices); every edge element fixes M, its target
      contains the wall and differs from the source; every coface transport h maps L(rho) onto the coface lines.
Exit code 0 iff all checks pass.  Prints one summary line per (case, dimension).
--cert: reads the stars of a certificate (FORMAT.md section 2; star shards with sha256) only through the certificate
 conventions and checks: class forms (parsed from HERM) have min 1, Min = "min_vectors", rank N^2; vertex lines g . min_class
 contain M, g in GL_N(O); walls contain M, have rank N^2 - 1,
 and the set of walls of each vertex equals the facets of the quotient cone by exact double description; edge
 elements are in GL_N(O), fix M, map the target vertex onto a set containing the wall and different from the
 source; cofaces equal the rank-(r+1) intersections of walls containing a line outside M, refer to listed rho
 cells, and h . L(rho) = coface lines.  (A test of the output conventions, not a replacement for the checker.)
"""
import gzip, hashlib, json, os, sys, time
from collections import Counter
import vor_lib as V
import vor_complex as VC
import run_gates as RG
import perfect_library as PL
import export_stars as ES


def canon_lines(F, stab, lines):
    best = None
    for s in stab:
        t = tuple(sorted(V.normalize(F, V.omat_apply(F, s, v)) for v in lines))
        if best is None or t < best:
            best = t
    return best


_MIN_VECTORS = V.min_vectors


def run_case(N, D, driver, workdir):
    V.min_vectors = _MIN_VECTORS   # restore (patched below for the star computation)
    F = V.Field(D)
    lib_path = os.path.join(workdir, f'lib_N{N}_D{-D}.json')
    t0 = time.time()
    PL.build(N, D, driver, lib_path, workdir, log=lambda s: None)
    F, N, D, classes = PL.load(lib_path, verify=True)
    for c in classes:   # (T0) compact facet numbering of export_stars == perfect_library's expansion
        ES.compact_facets(c)
        assert c.fl_mask == [m for m, _ in c.facet_list] and \
            list(zip(c.fl_k.tolist(), c.fl_h.tolist())) == [kh for _, kh in c.facet_list]
    t_lib = time.time() - t0
    RG.OUTDIR = workdir
    t0 = time.time()
    bydim, _ = RG.run(D, N)
    chars = RG.chars_for(D)
    VC.boundaries(F, N, bydim, chars, record=True)
    t_cx = time.time() - t0
    print(f'case N={N} D={D}: library {t_lib:.1f}s, complex {t_cx:.1f}s, dims '
          f'{ {d: len(bydim[d]) for d in sorted(bydim)} }', flush=True)
    ok = True
    nshard = 0
    for n in sorted(bydim):
        if n > N * N - 2 or n + 1 not in bydim:
            continue
        rhos = bydim[n + 1]

        def rho_match(lines, rhos=rhos):
            c = V.Cell(F, N, lines)
            for jr, rc in enumerate(rhos):
                if rc.inv == c.inv:
                    g = V.find_isos(rc, c, first_only=True)
                    if g:
                        return str(jr), g[0]
            return None

        ctx = ES.StarContext(F, N, classes, rho_match)

        def _unreduced(*a, **k):
            raise AssertionError('unreduced vor_lib.min_vectors called by the star computation')
        V.min_vectors = _unreduced   # (T0) the star computation enumerates only via perfect_library.min_vectors_red
        # global incidences: glob[j][jr] = number of Stab(rho)-orbits of facets of rho in the class of sigma_j
        glob = [Counter() for _ in bydim[n]]
        for jr, rc in enumerate(rhos):
            seen = set()
            for Z, j, gam, _ in rc.facet_records:
                if j is None:
                    continue
                key = canon_lines(F, rc.stab, [rc.vecs[z] for z in Z])
                if key not in seen:
                    seen.add(key)
                    glob[j][str(jr)] += 1
        t0 = time.time()
        nv, nc, bad = 0, 0, 0
        for j, sc in enumerate(bydim[n]):
            star, st = ctx.star(list(sc.vecs), sc.point, verify_dd=True, verify_vertices=True)
            sj, _ = ctx.star(list(sc.vecs), sc.point, as_json=True)   # (T0) streamed JSON == dumped dict
            assert sj == json.dumps(star, separators=(',', ':'))
            nshard += 1
            if nshard <= 3:   # (T0) streamed shard file == write_bytes_gz of the whole object, read back intact
                p1, p2 = os.path.join(workdir, 'tshard1.json.gz'), os.path.join(workdir, 'tshard2.json.gz')
                sha1 = ES.write_bytes_gz(p1, {'format': 'gl-voronoi-stars/pub1', 'stars': {'a': star, 'b': star}})
                sha2 = ES.write_shard_stream(p2, iter([('a', sj), ('b', sj)]))
                assert sha1 == sha2 and ES.read_shard(p2, ['a', 'b'])[0] == {'a': star, 'b': star}
                assert ES.read_shard(p2, ['b', 'a'])[0] is None
                with open(p2, 'rb') as fh:
                    data = fh.read()
                with open(p2, 'wb') as fh:
                    fh.write(data[:-9])
                assert ES.read_shard(p2, ['a', 'b'])[0] is None   # truncated file is rejected
            nv += st['vertices']
            Mset = set(sc.vecs)
            loc = Counter()
            seen = set()
            vl = [ES.vertex_lines(F, classes, vx) for vx in star['vertices']]
            for k, vx in enumerate(star['vertices']):
                mn = vl[k]
                for e in star['edges'][k]:
                    g = ES.mat_in(e['g'])
                    assert {V.normalize(F, V.omat_apply(F, g, v)) for v in sc.vecs} == Mset
                    tgt = {V.normalize(F, V.omat_apply(F, g, tuple(v))) for v in vl[e['to']]}
                    assert {mn[x] for x in e['wall']} <= tgt and tgt != set(mn)
                for cf in star['cofaces'][k]:
                    lines = [mn[x] for x in cf['subset']]
                    if cf['rho'] is None:
                        print(f'  UNMATCHED coface of dim-{n} cell {j}: {lines}')
                        bad += 1
                        continue
                    rc = rhos[int(cf['rho'])]
                    h = ES.mat_in(cf['h'])
                    assert {V.normalize(F, V.omat_apply(F, h, v)) for v in rc.vecs} == set(lines)
                    key = canon_lines(F, sc.stab, lines)
                    if key not in seen:
                        seen.add(key)
                        loc[cf['rho']] += 1
            nc += sum(loc.values())
            if loc != glob[j]:
                bad += 1
                print(f'  MISMATCH dim {n} cell {j}: star {dict(loc)} global {dict(glob[j])}')
        ok &= bad == 0
        print(f'  dim {n}: {len(bydim[n])} cells, {nv} vertex orbits, {nc} coface orbits '
              f'(global {sum(sum(c.values()) for c in glob)}), mismatches {bad} [{time.time()-t0:.1f}s]', flush=True)
    return ok


def load_shards(path):
    """{star id: STAR} from the certificate's star shards (paths relative to its directory; sha256 checked)"""
    cert = ES.load_json_nodup(path)
    stars = {}
    for rec in cert['star_shards']:
        sp = os.path.join(os.path.dirname(os.path.abspath(path)), rec['path'])
        data = open(sp, 'rb').read()
        assert hashlib.sha256(data).hexdigest() == rec['sha256'], (rec['path'], 'sha256')
        lines = (gzip.decompress(data) if sp.endswith('.gz') else data).decode().splitlines()
        assert json.loads(lines[0]) == {'format': ES.SHARD_FORMAT}, lines[0]
        pos = 1
        while pos < len(lines):          # star = header {"sigma", "S0_size"}, V vertex lines, V adjacency lines
            h = json.loads(lines[pos])
            sid, nv = h['sigma'], h['S0_size']
            assert sid not in stars
            vl = [json.loads(x) for x in lines[pos + 1:pos + 1 + nv]]
            al = [json.loads(x) for x in lines[pos + 1 + nv:pos + 1 + 2 * nv]]
            assert [x[0] for x in vl] == list(range(nv)) == [x[0] for x in al]
            stars[sid] = {'vertices': [{'class': c, 'g': g} for _, c, g in vl],
                          'edges': [[{'wall': w, 'to': t, 'g': g} for w, t, g in es] for _, es, _ in al],
                          'cofaces': [[{'subset': f, 'rho': r, 'h': hh} for f, r, hh in cf] for _, _, cf in al]}
            pos += 1 + 2 * nv
    return cert, stars


def check_cert(path, ids=None):
    cert, stars = load_shards(path)
    N, D = cert['n'], ES.disc_from_d(cert['ring']['d'])
    F = V.Field(D)
    rho = set(cert['R'])
    classes = []
    for i, pf in enumerate(cert['perfect_forms']):   # class forms: min 1, Min = 'min', rank N^2
        mn = [tuple(v) for v in pf['min_vectors']]
        a = ES.herm_cert_to_lib(F, N, pf['form'])
        good, mset = PL.exact_min(F, N, a)
        assert good and mset == set(mn) and len(mn) == len(set(mn)), (i, 'class form')
        assert V.qrank([PL.ell(F, v) for v in mn]) == N * N, (i, 'class not perfect')
        classes.append(PL.PerfectClass(F, N, mn, a))
    ok = True
    for sid in (ids or sorted(stars)):
        t0 = time.time()
        star = stars[sid]
        M = {tuple(v) for v in cert['cells'][sid]['min_vectors']}
        r = V.qrank([PL.ell(F, v) for v in M])
        mins = [ES.vertex_lines(F, classes, vx) for vx in star['vertices']]
        nw = nc = 0
        for k, vx in enumerate(star['vertices']):
            mn, cls = mins[k], classes[vx['class']]
            assert F.onorm(V.omat_det(F, ES.mat_in(vx['g']))) == 1 and M <= set(mn)
            sub = [x for x in range(len(mn)) if mn[x] in M]
            dd = ES.StarContext(F, N, [], None).dd_walls(cls, sub)   # in class indices (g is linear on H)
            walls = set()
            for e in star['edges'][k]:
                m = 0
                for x in e['wall']:
                    m |= 1 << x
                assert m not in walls
                walls.add(m)
                T = [mn[x] for x in e['wall']]
                assert M <= set(T) and V.qrank([PL.ell(F, v) for v in T]) == N * N - 1
                g = ES.mat_in(e['g'])
                assert F.onorm(V.omat_det(F, g)) == 1
                assert {V.normalize(F, V.omat_apply(F, g, v)) for v in M} == M
                tgt = {V.normalize(F, V.omat_apply(F, g, v)) for v in mins[e['to']]}
                assert set(T) <= tgt and tgt != set(mn)
            assert walls == dd, (sid, k, 'walls != double description')
            nw += len(walls)
            full = (1 << len(mn)) - 1
            faces = set()
            for x in range(len(mn)):
                if mn[x] in M:
                    continue
                inter = full
                for m in walls:
                    if m >> x & 1:
                        inter &= m
                if V.qrank([PL.ell(F, mn[y]) for y in range(len(mn)) if inter >> y & 1]) == r + 1:
                    faces.add(inter)
            got = set()
            for cf in star['cofaces'][k]:
                m = 0
                for x in cf['subset']:
                    m |= 1 << x
                got.add(m)
                assert cf['rho'] in rho, (sid, k, 'coface without rho')
                h = ES.mat_in(cf['h'])
                assert F.onorm(V.omat_det(F, h)) == 1
                img = {V.normalize(F, V.omat_apply(F, h, tuple(v))) for v in cert['cells'][cf['rho']]['min_vectors']}
                assert img == {mn[x] for x in cf['subset']}
            assert got == faces and len(got) == len(star['cofaces'][k]), (sid, k, 'cofaces')
            nc += len(got)
        print(f'star {sid}: {len(mins)} vertices, {nw} walls, {nc} cofaces: OK [{time.time()-t0:.1f}s]', flush=True)
    return ok


if __name__ == '__main__' and sys.argv[1] == '--cert':
    sys.exit(0 if check_cert(sys.argv[2], sys.argv[3:] or None) else 1)
elif __name__ == '__main__':
    driver, workdir = os.path.abspath(sys.argv[1]), sys.argv[2]
    os.makedirs(workdir, exist_ok=True)
    cases = sys.argv[3:] or ['2:-7', '2:-8', '2:-11', '3:-7', '3:-8']
    allok = True
    for cs in cases:
        N, D = (int(x) for x in cs.split(':'))
        allok &= run_case(N, D, driver, workdir)
    print('PASS' if allok else 'FAIL')
    sys.exit(0 if allok else 1)
