"""run_gates.py -- gates G1 (rank 2), G2 (rank 3, D=-7) and G3 (rank 4, D=-4,-3, cell dims 3..6).
Notation: D discriminant (paper: d = -2,-7,-11 for D = -8,-7,-11), rank N (paper n), cell dimension n (paper k); see paper's notation table.

Usage: python3 run_gates.py G1|G2|G2x|G3|run:N:D OUTDIR [progress_file]   (G2x = extra rank-3 checks D=-3,-4;
run:N:D = a single complete complex for GL_N(O_D), e.g. run:3:-8, no published reference).
Output: summary to stdout (and time-stamped progress lines to progress_file if given);
JSON per complex in OUTDIR/vor_N{N}_D{-D}.json.
Targets (fixed before running): G1: D=-7,-8,-11: H^*(GL2;Q) = (1,0,0), det part (0,1,0); D=-3: (1,0,0), det^3 (0,0,0).
G2: GL3(O_-7): DGGHSY Table 3 (counts 3,6,9,11,8,2,2; orientable 0,0,3,10,6,1,2; stabilisers); H^*={0:1,3:2,4:1};
det part 0.  G3: GL4, dims 3..6: D=-4 counts 4,10,33,98, orientable 0,0,5,48 (Table 12); D=-3 counts 2,5,12,34,
orientable 0,0,0,8 (Table 11); stabiliser orders as in the tables; H_3 = H_4 = H_5 = 0 (trivial coefficients).
"""
import sys, time, os
import vor_lib as V
import vor_complex as VC

OUTDIR = None
PROG = None


def log(msg):
    line = time.strftime('%Y-%m-%d %H:%M:%S ') + msg
    print(line, flush=True)
    if PROG:
        with open(PROG, 'a') as fh:
            fh.write(line + '\n')


def chars_for(D):
    if D == -3:
        return [('triv', 0), ('det3', 3)]
    if D == -4:
        return [('triv', 0)]
    return [('triv', 0), ('det', 1)]


def factor_str(n):
    s, p = [], 2
    while n > 1:
        e = 0
        while n % p == 0:
            n //= p; e += 1
        if e:
            s.append(f'{p}^{e}')
        p += 1
    return '.'.join(s) or '1'


def run(D, N, max_cell_dim=None, iso_limit=None, tag=''):
    """all cells (max_cell_dim None) or the cells of dim <= max_cell_dim (W-dim >= N^2-1-max_cell_dim)."""
    F = V.Field(D)
    chars = chars_for(D)
    wmin = 0 if max_cell_dim is None else N * N - 1 - max_cell_dim
    t0 = time.time()
    st = {}
    classes = [(h, idx) for h, idx, _ in V.basis_classes_fast(F, N, D, stats=st)]
    t1 = time.time()
    log(f'GL_{N}(O_{D}): Delta_N={V.delta_bound(N, D):.3f}; candidates {st.get("candidates")} (prefix tests '
        f'{st.get("prefix_tests", 0)}, pruned {st.get("pruned", 0)}); classes up to monomials {len(classes)} [{t1-t0:.0f}s]')
    raw, agg, feas, withc = [], {'lp': 0, 'relint': 0, 'added': 0}, 0, 0
    for i, (h, idx) in enumerate(classes):
        bp = V.BasisPolytope(F, N, h, with_group=False)
        if not bp.feasible():
            continue
        feas += 1
        bp.build_group()
        tb = time.time()
        cs = [c for c in bp.cells(wmin) if c[2] >= wmin]  # top faces of low-dimensional P_B lie outside the window
        withc += bool(cs)
        raw += cs
        for k in agg:
            agg[k] += bp.stats[k]
        if N >= 4:
            log(f'  basis class {i} (index {idx}, |Stab(B)|={bp.group}, |S_B|={sum(1 for c in bp.cons if c["kind"]=="lat" and c["SB"])}, '
                f'|S| end={sum(1 for c in bp.cons if c["kind"]=="lat")}): {len(cs)} face orbits, stats {bp.stats} [{time.time()-tb:.0f}s]')
    t2 = time.time()
    log(f'  feasible classes {feas}, with cells {withc}; raw face orbits {len(raw)}; {agg} [{t2-t1:.0f}s]')
    bydim = VC.classify(F, N, raw)
    VC.stabilisers(F, bydim, chars)
    t3 = time.time()
    VC.boundaries(F, N, bydim, chars, iso_limit=iso_limit)
    H = VC.homology(bydim, chars, N, complete_top=max_cell_dim is None)
    t4 = time.time()
    log(f'  times: classify+stab {t3-t2:.0f}s, boundary+homology {t4-t3:.0f}s, total {t4-t0:.0f}s')
    for d in sorted(bydim):
        lst = bydim[d]
        orders = {}
        for c in lst:
            orders[len(c.stab)] = orders.get(len(c.stab), 0) + 1
        orient = {name: sum(c.contrib[name] for c in lst) for name, _ in chars}
        log(f'  dim {d}: {len(lst)} cells; |M| {[len(c.vecs) for c in lst]}; stab '
            f'{", ".join(f"{factor_str(o)}({k})" for o, k in sorted(orders.items()))}; contributing {orient}')
    if max_cell_dim is None:
        log(f'  mass formula sum (-1)^n/|Stab| = {VC.mass(bydim)}')
    for name, _ in chars:
        coh = {N * N - 1 - n: h for n, h in H[name].items() if h}
        log(f'  chi={name}: H_n(Vor) = {H[name]}  ->  H^q(GL_{N}) nonzero: {coh}')
    VC.dump_json(F, N, bydim, chars, os.path.join(OUTDIR, f'vor_N{N}_D{-D}{tag}.json'))
    return bydim, H


if __name__ == '__main__':
    which = sys.argv[1]
    OUTDIR = sys.argv[2]
    os.makedirs(OUTDIR, exist_ok=True)
    if len(sys.argv) > 3:
        PROG = sys.argv[3]
    if which == 'G1':
        for D in (-7, -3, -8, -11):
            run(D, 2)
    if which == 'G2':
        run(-7, 3)
    if which == 'G2x':
        run(-3, 3); run(-4, 3)
    if which == 'G3':
        run(-4, 4, max_cell_dim=6, iso_limit=8, tag='_dim3-6')
        run(-3, 4, max_cell_dim=6, iso_limit=8, tag='_dim3-6')
    if which.startswith('run:'):
        _, n_, d_ = which.split(':')
        run(int(d_), int(n_))
    log('FINAL: done ' + which)
