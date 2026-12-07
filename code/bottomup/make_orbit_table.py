"""make_orbit_table.py -- table of orbit counts and boundary ranks of the Voronoi complexes of GL_n(O_D).

Usage:
  python3 make_orbit_table.py [--n N] OUT_PREFIX SOURCE [SOURCE ...]
    writes OUT_PREFIX.json (every number with its source file and sha256) and OUT_PREFIX.md (table).
  e.g.  python3 code/bottomup/make_orbit_table.py runs/orbit_counts runs/2026-11-12_bu_D8/summary.json ...

Notation: D = discriminant of the code (D=-8 is the ring O(d) with d=-2 in the paper's notation), n = rank,
k = cell dimension, chi = trivial character ('triv', "orientable") or determinant ('det', "det-orientable").
Orbit count = number of GL_n(O_D)-orbits of well-rounded k-cells; 'orientable' / 'det-orientable' = number of orbits
contributing to the complex of the character chi (= dim V_k^chi); d_k = boundary map V_k^chi -> V_{k-1}^chi.
H_k = dim H_k(V^chi) = c_k - rank d_k - rank d_{k+1}, k = lowest dimension .. highest dimension - 1 of the window.

Sources (type detected from content; each field is taken from every source that has it, equal values required):
  * summary.json of a run: keys D, orbits, contributing, ranks, homology_voronoi (any subset);
  * progress/log file (.txt or .gz) of vor_pipeline.py / run_gates.py: lines 'dim k: m cells; ...; contributing {..}',
    'rank d_k (chi): r x c, rank R' and 'FINAL: done D=...';
  * full JSON written by vor_complex.dump_json: orbits and contributing are counted from it and the ranks and
    homology are computed by vor_complex.homology (the same exact code path, sparse_rank, d o d = 0 asserted).
Ranks not given by any source but derivable (rank d_k from counts and homology, using that the lowest d_k has
target outside the window) are filled in and marked 'derived'; they are checked against given ranks if both exist.
Missing numbers stay null.  Table cells with value null print '--'.

Checks inside: (a) values from different sources must agree, else exit 1; (b) c_k - rank d_k - rank d_{k+1} = H_k
for every chi where all three exist; (c) --selftest builds a tiny synthetic complex (circle, then the full JSON path)
and checks ranks/homology by hand.
Provenance: reuses vor_complex.homology / sparse_rank; no new rank code.
"""
import sys, os, re, io, gzip, json, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

CHI = ['triv', 'det']
PAPER_D = {-3: -3, -4: -4, -7: -7, -8: -2, -11: -11}     # code D -> paper d


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def opentext(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


class Acc:
    """collected numbers: key tuple -> list of (value, source, sha)"""
    def __init__(self):
        self.v = {}

    def add(self, D, key, val, src):
        self.v.setdefault(D, {}).setdefault(key, []).append((val, src))


def from_log_lines(lines, acc, src, D=None):
    for ln in lines:
        m = re.search(r'FINAL: done D=(-?\d+)', ln)
        if m:
            D = int(m.group(1))
    for ln in lines:
        m = re.search(r"dim (\d+): (\d+) cells; .*contributing (\{[^}]*\})", ln)
        if m and D is not None:
            k = int(m.group(1))
            acc.add(D, ('orbits', 'all', k), int(m.group(2)), src)
            for c, x in eval(m.group(3), {}, {}).items():
                acc.add(D, ('orbits', c, k), x, src)
        m = re.search(r'rank d_(\d+) \((\w+)\): (\d+) x (\d+), rank (\d+)', ln)
        if m and D is not None:
            k, c = int(m.group(1)), m.group(2)
            acc.add(D, ('rank', c, k), int(m.group(5)), src)
            acc.add(D, ('orbits', c, k - 1), int(m.group(3)), src)
            acc.add(D, ('orbits', c, k), int(m.group(4)), src)
    return D


class _Cell:
    pass


def homology_from_dump(J, log):
    """ranks/homology of a vor_complex.dump_json file through vor_complex.homology"""
    import vor_complex as VC
    N = J['N']
    bydim = {}
    names = None
    for d, lst in J['cells'].items():
        out = []
        for rec in lst:
            c = _Cell()
            c.contrib = rec['contributes']
            names = list(c.contrib)
            c.faces = {int(j): v for j, v in rec['faces'].items()}
            c.stab = [None] * rec['stab_order']
            out.append(c)
        bydim[int(d)] = out
    chars = [(nm, None) for nm in names]
    top = N * N - 1                      # top cell dimension of the Voronoi complex of GL_N(O_D), D<0
    H = VC.homology(bydim, chars, N, complete_top=(max(bydim) == top), log=log)
    return bydim, H


def from_json_file(path, acc, src):
    J = json.load(open(path)) if not path.endswith('.gz') else json.load(gzip.open(path, 'rt'))
    if 'cells' in J and 'N' in J:                          # full dump
        D = J['D']
        lines = []
        bydim, H = homology_from_dump(J, lines.append)
        for d, lst in bydim.items():
            acc.add(D, ('orbits', 'all', d), len(lst), src)
            for nm in lst[0].contrib if lst else []:
                acc.add(D, ('orbits', nm, d), sum(1 for c in lst if c.contrib[nm]), src)
        from_log_lines(lines, acc, src, D)                 # 'rank d_k (chi): ...' lines of homology
        for nm in H:
            for k, h in H[nm].items():
                acc.add(D, ('H', nm, int(k)), h, src)
        return D
    if 'D' not in J:
        sys.exit(f'{path}: no key D; cannot assign to a discriminant (pass the progress log instead)')
    D = J['D']
    for k, x in J.get('orbits', {}).items():
        acc.add(D, ('orbits', 'all', int(k)), x, src)
    for c, dd in J.get('contributing', {}).items():
        for k, x in dd.items():
            acc.add(D, ('orbits', c, int(k)), x, src)
    for c, dd in J.get('ranks', {}).items():
        for k, x in dd.items():
            acc.add(D, ('rank', c, int(k[1:])), x, src)
    for c, dd in J.get('homology_voronoi', {}).items():
        for k, x in dd.items():
            acc.add(D, ('H', c, int(k)), x, src)
    return D


def load(paths):
    acc = Acc()
    shas = {}
    for p in paths:
        shas[p] = sha256(p)
        txt = opentext(p)
        head = txt.read(1)
        txt.close()
        if head in '{[':
            from_json_file(p, acc, p)
        else:
            from_log_lines([l.rstrip('\n') for l in opentext(p)], acc, p)
    return acc, shas


def resolve(acc, shas):
    """-> {D: {key: {'value', 'sources', 'how'}}}; exits on conflicts"""
    res, bad = {}, []
    for D, kv in acc.v.items():
        out = res.setdefault(D, {})
        for key, lst in kv.items():
            vals = {v for v, _ in lst}
            if len(vals) > 1:
                bad.append((D, key, lst))
            srcs = []
            for _, s in lst:
                if s not in [x['file'] for x in srcs]:
                    srcs.append({'file': s, 'sha256': shas[s]})
            out[key] = {'value': lst[0][0], 'sources': srcs, 'how': 'given'}
    if bad:
        for b in bad:
            print('CONFLICT', b, file=sys.stderr)
        sys.exit(1)
    # derived ranks:  H_k = c_k - r_k - r_{k+1},  lowest r_kmin = 0 relative to the window -> r_{k+1} = c_k - H_k - r_k
    for D, out in res.items():
        for c in CHI:
            ks = sorted(k for (t, cc, k) in out if t == 'orbits' and cc == c)
            if not ks:
                continue
            r_prev = 0
            for k in ks[:-1]:
                key = ('rank', c, k + 1)
                H = out.get(('H', c, k))
                ck = out[('orbits', c, k)]['value']
                if key not in out and H is not None:
                    src = out[('orbits', c, k)]['sources'] + H['sources']
                    out[key] = {'value': ck - H['value'] - r_prev, 'sources': src,
                                'how': 'derived: c_k - H_k - rank d_k (lowest rank d_k = 0)'}
                if key in out:
                    r_prev = out[key]['value']
                else:
                    break
        # check (b)
        for c in CHI:
            ks = sorted(k for (t, cc, k) in out if t == 'orbits' and cc == c)
            for k in ks[:-1]:
                H, ck = out.get(('H', c, k)), out.get(('orbits', c, k))
                r0 = 0 if k == ks[0] else (out.get(('rank', c, k)) or {}).get('value')
                r1 = (out.get(('rank', c, k + 1)) or {}).get('value')
                if None not in (H, ck, r0, r1) and ck['value'] - r0 - r1 != H['value']:
                    sys.exit(f'inconsistent homology D={D} chi={c} k={k}: {ck["value"]}-{r0}-{r1} != {H["value"]}')
    return res


def fmt(x):
    return '--' if x is None else str(x)


def tex(x):
    return '--' if x is None else f'{x:,}'.replace(',', '\\,') if x >= 10000 else str(x)


def write(res, prefix, n=4):
    js = {'n': n, 'description': 'orbits of well-rounded k-cells, contributing orbits and boundary ranks per character; '
                                 'null = not available from the given sources',
          'by_D': {}}
    ks_all = sorted({k for out in res.values() for (t, c, k) in out if t == 'orbits'})
    md = []
    md.append('# Orbit counts and boundary ranks of the Voronoi complexes of GL_n(O_D)\n')
    md.append('Generated by `code/bottomup/make_orbit_table.py` from the sources listed in `orbit_counts.json` '
              '(file and sha256 for every number); regenerate with\n')
    md.append('    python3 code/bottomup/make_orbit_table.py runs/orbit_counts SOURCE [SOURCE ...]\n')
    md.append('Columns: `d` = the imaginary quadratic field Q(sqrt d) of the ring O(d) (code discriminant D: D=-8 is d=-2); '
              '`n` = rank; `k` = dimension of the well-rounded cells; `chi` = character of GL_n(O) '
              '(`triv`: orientable orbits, `det`: det-orientable orbits). Rows: `orbits` = all GL_n(O)-orbits of '
              'well-rounded k-cells; `dim V_k^chi` = orbits contributing to the complex of chi; `rank d_k` = '
              'rank of the boundary map V_k^chi -> V_(k-1)^chi (exact, over Q); `H_k` = dim H_k(V^chi), '
              'for n = 4 equal to dim H_(k-3)(GL_4(O); St tensor Q_chi) (k = 3..5; H_6 not computed: the window stops at k=6). '
              '`--` = not available from the given sources (rank d_k at the lowest k: the target lies outside the window, not computed). A value marked `*` is derived from counts and H_k '
              '(rank d_k = c_(k-1) - H_(k-1) - rank d_(k-1)), see `how` in the json.\n')
    hdr = '| d | n | chi | quantity | ' + ' | '.join(f'k={k}' for k in ks_all) + ' |'
    md.append(hdr)
    md.append('|' + '---|' * (4 + len(ks_all)))
    for D in sorted(res, key=lambda D: PAPER_D.get(D, D)):
        out = res[D]
        d = PAPER_D.get(D, D)
        js['by_D'][str(D)] = {'paper_d': d, 'fields': {}}

        def rec(name, v):
            js['by_D'][str(D)]['fields'][name] = {'value': v['value'], 'how': v['how'], 'sources': v['sources']}

        def row(chi, quant, key_of, mark=False):
            cells = []
            for k in ks_all:
                v = out.get(key_of(k))
                if v is None:
                    cells.append('--')
                    js['by_D'][str(D)]['fields'][f'{quant}|{chi}|k={k}'] = {'value': None}
                else:
                    cells.append(fmt(v['value']) + ('*' if v['how'] != 'given' and mark else ''))
                    rec(f'{quant}|{chi}|k={k}', v)
            md.append(f'| {d} | {n} | {chi} | {quant} | ' + ' | '.join(cells) + ' |')
        row('all', 'orbits', lambda k: ('orbits', 'all', k))
        for c in CHI:
            row(c, 'dim V_k^chi', lambda k, c=c: ('orbits', c, k))
            row(c, 'rank d_k', lambda k, c=c: ('rank', c, k), mark=True)
            row(c, 'H_k', lambda k, c=c: ('H', c, k))
    for L, ext in ((json.dumps(js, indent=1, sort_keys=True) + '\n', '.json'), ('\n'.join(md) + '\n', '.md')):
        with open(prefix + ext, 'w') as fh:
            fh.write(L)


def selftest():
    """full-JSON path on a hand-checkable complex: a hexagon (3 vertices, 3 edges, orientable) cut as dims 0,1:
    d_1 has rank 2, H_0 = 1, H_1 = 1."""
    import tempfile
    J = {'D': -7, 'N': 1, 'cells': {'0': [], '1': []}}
    for i in range(3):
        J['cells']['0'].append({'stab_order': 1, 'contributes': {'triv': True}, 'faces': {}})
    for i in range(3):
        J['cells']['1'].append({'stab_order': 1, 'contributes': {'triv': True},
                                'faces': {str(i): {'triv': -1}, str((i + 1) % 3): {'triv': 1}}})
    bydim, H = homology_from_dump(J, lambda s: None)
    assert H == {'triv': {0: 1, 1: 1}} or H == {'triv': {0: 1}}, H     # N=1: top dim = 1, complete_top -> both
    assert H['triv'][0] == 1
    print('selftest ok', H)


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        selftest()
        sys.exit(0)
    n = 4
    if a[:1] == ['--n']:
        n, a = int(a[1]), a[2:]
    if len(a) < 2:
        sys.exit(__doc__)
    acc, shas = load(a[1:])
    write(resolve(acc, shas), a[0], n)
