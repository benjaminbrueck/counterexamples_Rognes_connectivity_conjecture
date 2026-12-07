"""pilot.py -- feasibility pilot for vor_pipeline.py (rank 4, cell dims 3..6) on new rings; 1 core.
Notation: D discriminant (paper: d = -2,-7,-11 for D = -8,-7,-11), rank N (paper n), cell dimension n (paper k); see paper's notation table.

Usage: python3 pilot.py D OUTDIR [IMAX=16] [PER_INDEX=5] [CAP=120] [HIGH=24] [SEED=1]
(a) feasible rank-3 prefixes (as vor_pipeline); (b) estimated number of stage-1 candidates per total index
(orbits of (O/a)^3 approximated by N(a)^3/|G_prefix|, exact for index <= IMAX); (c) exact stage 1 restricted to
index <= IMAX (all low-index classes; these carry the expensive stage-2 work); (d) random candidates of index >
IMAX: sub-configuration pass rate, then stage-2 timing on HIGH of them; (e) stage-2 timing (per-class subprocess,
timeout CAP s) on up to PER_INDEX random classes per index value <= IMAX.  Output: OUTDIR/pilot.json + log.
Uses vor_pipeline.stage1-style code and vor_pipeline.stage2_chunk unchanged.  Results: estimates only.
"""
import sys, os, json, time, random, math
import multiprocessing as mp
import vor_lib as V
import vor_pipeline as P

N = 4


def run_one(args, q):
    D, key, hs, idx, path = args
    try:
        _, out = P.stage2_chunk((D, 0, [[key, hs, idx]], path))
        q.put(out[0])
    except Exception as e:
        q.put({'error': repr(e)})


def stage2_timed(D, key, hs, idx, tmp, cap):
    for f in os.listdir(tmp):
        os.remove(os.path.join(tmp, f)) if os.path.isfile(os.path.join(tmp, f)) else None
    cl = os.path.join(tmp, 'cls')
    if os.path.isdir(cl):
        for f in os.listdir(cl):
            os.remove(os.path.join(cl, f))
    q = mp.Queue()
    t = time.time()
    pr = mp.Process(target=run_one, args=((D, key, hs, idx, os.path.join(tmp, 'one.json')), q))
    pr.start()
    pr.join(cap)
    if pr.is_alive():
        pr.terminate(); pr.join()
        return {'index': idx, 'time': cap, 'censored': True}
    r = q.get() if not q.empty() else {'error': 'no result'}
    r.pop('key', None)
    r['wall'] = round(time.time() - t, 2)
    ncell = [0, 0, 0, 0]
    for _, _, d in r.get('cells', []):
        ncell[15 - d - 3] += 1
    r['faceorbits'] = ncell
    r.pop('cells', None)
    return r


def main(D, out, imax, per_index, cap, high, seed):
    os.makedirs(out, exist_ok=True)
    tmp = os.path.join(out, 'tmp'); os.makedirs(tmp, exist_ok=True)
    log = P.Log(os.path.join(out, 'pilot_log.txt'))
    rnd = random.Random(seed)
    F = V.Field(D)
    res = {'D': D, 'imax': imax}
    t0 = time.time()
    ok = V.prefix_feasible(F)
    st = {}
    prefixes = [hp for hp in V.superlattices(F, N - 1, D, prefix_ok=ok, stats=st) if ok(hp, N - 1)]
    mono, mono3 = V.monomial_arrays(F, N), V.monomial_arrays(F, N - 1)
    feas_keys = {P.keyjson(V.lattice_canon(F, N - 1, hp, mono3)) for hp in prefixes}
    ips = [math.prod(int(F.knorm(F.kinv(hp[i][i]))) for i in range(N - 1)) for hp in prefixes]
    Gs = [V.prefix_stab(F, hp) for hp in prefixes]
    res['prefixes'] = len(prefixes); res['prefix_index'] = sorted(ips); res['t_prefix'] = round(time.time() - t0, 1)
    log(f'D={D}: {len(prefixes)} feasible rank-3 prefixes, indices {sorted(ips)}, {len(feas_keys)} classes [{time.time()-t0:.0f}s]')
    bN = V.delta_bound(N, D) + 1e-9
    reps = {}
    for p in F.elements_up_to_norm(int(bN)):
        reps[max(F.omul(u, p) for u in F.units)] = F.onorm(p)
    alist = sorted(reps.items(), key=lambda t: t[1])
    # (b) candidate estimate by total index
    est = {}
    for hp, ip, G in zip(prefixes, ips, Gs):
        for a, na in alist:
            if ip * na > bN:
                break
            est[ip * na] = est.get(ip * na, 0) + na ** 3 / len(G)
    res['est_candidates_total'] = round(sum(est.values()))
    log(f'estimated stage-1 candidates (orbit approx) {sum(est.values()):.0f}; with index <= {imax}: '
        f'{sum(v for k, v in est.items() if k <= imax):.0f}')

    # (c) exact stage 1 for index <= imax
    t1 = time.time()
    classes, ncand, nsub = {}, 0, 0
    def process(hp, ip, a, na, y):
        h = V.append_column(F, hp, a, y)
        E, e = V.quotient_int(F, N, h)
        for drop in range(N - 1):
            I = [i for i in range(N) if i != drop]
            EI, eI = V.sub_elems(E, e, I)
            if P.keyjson(V.canon_from_elems(EI, eI, N - 1, mono3)) not in feas_keys:
                return None
        return h, json.dumps(P.keyjson(V.canon_from_elems(E, e, N, mono)))
    for hp, ip, G in zip(prefixes, ips, Gs):
        for a, na in alist:
            if ip * na > imax:
                break
            for y in V.last_column_reps(F, hp, a, G):
                ncand += 1
                r = process(hp, ip, a, na, y)
                if r is None:
                    nsub += 1
                    continue
                classes.setdefault(r[1], (P.ser_h(r[0]), ip * na))
    tc = (time.time() - t1) / max(ncand, 1)
    byidx = {}
    for k, (hs, idx) in classes.items():
        byidx[idx] = byidx.get(idx, 0) + 1
    res.update({'low_candidates': ncand, 'low_subfiltered': nsub, 'low_classes': len(classes),
                'low_classes_by_index': dict(sorted(byidx.items())), 'sec_per_candidate_low': round(tc, 4)})
    log(f'stage 1 (index <= {imax}): candidates {ncand}, filtered {nsub}, classes {len(classes)} by index '
        f'{dict(sorted(byidx.items()))} [{time.time()-t1:.0f}s, {tc*1000:.1f} ms/candidate]')

    # (d) random high-index candidates
    t2 = time.time()
    hi_pool = [(hp, ip, G, a, na) for hp, ip, G in zip(prefixes, ips, Gs) for a, na in alist
               if imax < ip * na <= bN]
    w = [na ** 3 / len(G) for hp, ip, G, a, na in hi_pool]
    ntry, npass, hi_classes = 0, 0, []
    while len(hi_classes) < high and ntry < 40 * high + 200 and hi_pool:
        hp, ip, G, a, na = rnd.choices(hi_pool, weights=w)[0]
        y = tuple(rnd.choice(F.residues(a)) for _ in range(N - 1))
        ntry += 1
        r = process(hp, ip, a, na, y)
        if r is not None:
            npass += 1
            hi_classes.append((r[1], P.ser_h(r[0]), ip * na))
    th = (time.time() - t2) / max(ntry, 1)
    res.update({'high_tries': ntry, 'high_pass': npass, 'sec_per_candidate_high': round(th, 4)})
    log(f'high-index random candidates: {ntry} tried, {npass} pass the sub-configuration filter '
        f'[{th*1000:.1f} ms/candidate]')

    # (e) stage-2 timing
    samp = []
    for idx in sorted(byidx):
        ks = sorted(k for k, v in classes.items() if v[1] == idx)
        for k in rnd.sample(ks, min(per_index, len(ks))):
            samp.append((k, classes[k][0], idx, 'low'))
    samp += [(k, hs, idx, 'high') for k, hs, idx in hi_classes]
    recs = []
    for k, hs, idx, kind in samp:
        r = stage2_timed(D, k, hs, idx, tmp, cap)
        r['stratum'] = kind
        r['stratum_size'] = byidx.get(idx) if kind == 'low' else None
        recs.append(r)
        log(f'  stage2 {kind} index {idx}: {json.dumps({x: r.get(x) for x in ("time", "censored", "feasible", "faceorbits", "undecided", "fallback", "stab", "error")})}')
        P.atomic_dump(dict(res, samples=recs), os.path.join(out, 'pilot.json'))
    res['samples'] = recs
    res['total_time'] = round(time.time() - t0)
    P.atomic_dump(res, os.path.join(out, 'pilot.json'))
    log(f'FINAL: pilot D={D} done [{time.time()-t0:.0f}s]')


if __name__ == '__main__':
    a = sys.argv
    main(int(a[1]), a[2], int(a[3]) if len(a) > 3 else 16, int(a[4]) if len(a) > 4 else 5,
         int(a[5]) if len(a) > 5 else 120, int(a[6]) if len(a) > 6 else 24, int(a[7]) if len(a) > 7 else 1)
