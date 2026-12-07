"""vor_pipeline.py -- restartable, parallel rank-4 run (cells of dim <= 6) for GL_4(O_D).
Notation: D discriminant (paper: d = -2,-7,-11 for D = -8,-7,-11), rank N (paper n), cell dimension n (paper k); see paper's notation table.

Usage: python3 vor_pipeline.py D OUTDIR [workers=3] [--stage1-only | --stage2-only] [--class-mem-gb G]   (workers = number of cores to use,
    by all three stages; --stageK-only stops after stage K with a 'FINAL: stage K only' line,
    so the stages can run as separate jobs with different resources: rerun without the flag to continue)
  e.g. setsid nohup python3 vor_pipeline.py -7 /path/to/outdir 3 &
Resume: rerun the same command; finished prefix files (stage 1) and
    per-class files (stage 2; also the old layout chunk_*.json / cls/c*_*.json) are skipped, except per-class
    files k*.json recording an undecided class, which are recomputed (and overwritten).
Stages: (1) basis classes: feasible rank-3 prefixes (C5), last column reduced by prefix symmetries (C6),
    sub-configuration filter on the 3-subsets containing the last coordinate (C5), exact canonical keys;
    one checkpoint file per prefix.  (2) per class: P_B proven empty? (light relaxation, sbound=2); else all
    Stab(B)-orbits of certified faces of W-dim >= 9 (vor_lib.BasisPolytope.cells); one checkpoint per class
    (stage2/cls/k<class index>.json, with wall 'time' and 'cpu' seconds); scheduled one class per task, heaviest first
    (cost_rank: index/exponent heuristic; order only), stage-3 input sorted by class index (scheduling-independent).
    (3) classification up to Gamma, stabilisers, boundaries, twisted homology in Voronoi degrees 3,4,5,
    JSON OUTDIR/vor_N4_D{-D}_dim3-6.json.  Progress: OUTDIR/progress.txt (time-stamped, final line 'FINAL:').
Stage 3, parallel (workers > 1; forkserver pools; homology stays serial): classification by invariant bucket
    (classify_parallel: Cell checks and inv_key per face, then one task per bucket of >= 2 faces running
    vor_complex.classify_bucket in raw order, assembled by vor_complex.bydim_from_reps); stabilisers one task per
    cell (vor_complex.stab_data); boundaries one task per cell (vor_complex.cell_faces; the representatives of the
    lower dimensions, lines and contrib, are sent once per worker through the pool initializer and rebuilt there as
    Cells).  Every task is a deterministic function of its inputs, and results are stored by (dim, index), so the
    output equals that of the serial code (vor_complex.classify / stabilisers / boundaries) byte for byte.
    workers == 1: no pool; the vor_complex functions run in this process on the same cells.
Stage 3, checkpoints in OUTDIR/stage3/ (pickle of plain Python data, written to a .tmp file, fsync, os.replace):
    classify.pkl (representatives: lines and interior point per dim, in final order), stab.pkl and bnd.pkl
    (per-cell stabiliser data / faces), while a step runs also block files stab_d<dim>_b<k>.pkl, bnd_d<dim>_b<k>.pkl
    (S3_BLOCK cells each, removed once the step's file is written).  Every file carries meta = (format version,
    D, N, MAXDIM, characters, ISO_LIMIT, sha256 of the stage-3 input = the 'cells' lists of all stage-2 records in
    class order, s3_input_sha); stab/bnd files also the sha256 of the classification (cells_data).  A file whose
    meta or classification hash differs, or that does not load, is rejected (logged) and recomputed; on a rerun
    the valid files are loaded and only the missing steps / blocks are computed.  Loads, rejections and saves are
    logged to progress.txt (block saves as periodic summaries).
Stage 2 memory guard (--class-mem-gb G, default off = one multiprocessing Pool, a worker killed from outside loses
    its task silently): every class runs in its own child process (at most 'workers' at a time); the parent polls the
    resident set size of each child and kills a child above G GB.  A killed or otherwise dead child (non-zero exit,
    signal, e.g. out-of-memory killer or an allocation abort inside python-flint, or a missing result file) does not
    stop the run: its class is written as an undecided per-class file with 'undecided' = 'memory limit: ...' resp.
    'worker died: ...' (+ time), exactly like other undecided classes: recomputed on resume (e.g. with a larger G),
    stage 3 refused ('STOP' line) while any is left.  The per-class computation and every decided record are the
    same as without the option.  Children raise their oom_score_adj (500), so a cgroup OOM kill hits a child before
    the main process, and they exit when the parent dies (lifeline pipe; prctl PR_SET_PDEATHSIG on Linux).  Without the option the Pool code path is unchanged.  A budget needs the child to be
    polled in time: a class that allocates more than G within one poll interval (0.05 s) can overshoot G.
Stage 2 intra-class checkpoints: stage2/ckpt/k<j>.rn<0|1>.pkl (class index j; rn = round_notpd retry flag), written
    atomically (tmp file, fsync, os.replace) by vor_lib.BasisPolytope.cells between frontier steps at most every
    CKPT_EVERY = 1800 s, and removed when the class record is written.  After a kill or crash the rerun resumes from
    the file and obtains the same faces as an uninterrupted run (rational interior points may differ when the capped
    paths below trigger).  A file whose fingerprint differs (BasisPolytope.state_fingerprint: field, rank, h, class
    key, search parameters and constants, group order, constraints and stats at entry, sha256 of vor_lib.py,
    NOTPD_KMAX, scipy version) or that does not load is ignored.  Leftover '*.tmp' files in stage2/cls and
    stage2/ckpt are deleted at the start of stage 2.  The record's 'time' and 'cpu' cover only the resumed part.
Stage 2 record 'stats' keys beyond the earlier ones: cert_lp (certificates found by the exact LP on a float support),
    cut_capped (cut rounds stopped at CERT_CAP bad lines), sv_lll (short-vector enumerations redone in an LLL basis
    after SV_NODE_BUDGET nodes).
Memory (main process, stage 2): finished records are accounted (counts) on the fly; with --stage2-only none is kept,
    otherwise only the 'cells' lists (all that stage 3 and its input hash use).
Memory (stages 1, 2): worker processes come from a 'forkserver' started before the stage-1 class list is built, so
    they do not inherit (and copy-on-write duplicate) the main process's data; each task carries its own inputs.
Memory (stage 3): stage-2 records are dropped once the face list is built and the face list once classified;
    boundary matrices are sparse and ranked by vor_complex.sparse_rank (exact).  Each boundary worker holds the
    lower-dimensional representatives as Cells (about 14 KB per cell, measured for D=-7).  (The former dense fmpq_mat
    boundary matrix and its flint rank ran out of memory, > 12 GB, for D=-8, d_6 of size 5686 x 30577.)
Conventions, completeness: vor_lib.py header and COMPLETENESS.md.
"""
import sys, os, json, time, math, hashlib, pickle
import multiprocessing
from flint import fmpq
import vor_lib as V
import vor_complex as VC

N = 4
MAXDIM = 6                      # cell dimensions 3..6
WMIN = N * N - 1 - MAXDIM       # W-dimension >= 9
CKPT_EVERY = 1800               # stage 2: seconds between intra-class checkpoints (BasisPolytope.cells)
CHUNK = 40


def chars_for(D):
    return {-3: [('triv', 0), ('det3', 3)], -4: [('triv', 0)]}.get(D, [('triv', 0), ('det', 1)])


def q2s(x):
    return f'{x.p}/{x.q}'


def s2q(s):
    a, b = s.split('/')
    return fmpq(int(a), int(b))


def ser_h(h):
    return [[[q2s(z[0]), q2s(z[1])] for z in row] for row in h]


def des_h(h):
    return [[(s2q(z[0]), s2q(z[1])) for z in row] for row in h]


def atomic_dump(obj, path):
    tmp = path + '.tmp'
    with open(tmp, 'w') as fh:
        json.dump(obj, fh, separators=(',', ':'))
    os.replace(tmp, path)


def _kb(path, field):
    try:
        with open(path) as fh:
            for l in fh:
                if l.startswith(field):
                    return int(l.split()[1])
    except OSError:
        pass
    return 0


def mem_note():
    """Memory of this process and its descendants (forkserver, workers), for progress lines (Linux /proc only;
    no effect on results).  main = resident set of this process (peak since start); workers = number of descendant
    processes and the sum of their proportional set sizes (PSS: shared pages split between sharers)."""
    try:
        me = os.getpid()
        kids = {}
        for d in os.listdir('/proc'):
            if d.isdigit():
                try:
                    with open(f'/proc/{d}/stat') as fh:
                        ppid = int(fh.read().rsplit(')', 1)[1].split()[1])
                    kids.setdefault(ppid, []).append(int(d))
                except (OSError, IndexError, ValueError):
                    pass
        desc, todo = [], [me]
        while todo:
            q = kids.get(todo.pop(), [])
            desc += q
            todo += q
        pss = sum(_kb(f'/proc/{q}/smaps_rollup', 'Pss:') for q in desc)
        g = lambda kb: f'{kb / 2**20:.2f}'
        return (f' [mem GB: main {g(_kb("/proc/self/status", "VmRSS:"))} (peak {g(_kb("/proc/self/status", "VmHWM:"))}),'
                f' {len(desc)} subprocesses {g(pss)}]')
    except Exception:
        return ''


class Log:
    def __init__(self, path):
        self.path = path

    def __call__(self, msg):
        line = time.strftime('%Y-%m-%d %H:%M:%S ') + msg + mem_note()
        print(line, flush=True)
        with open(self.path, 'a') as fh:
            fh.write(line + '\n')


# ---------------------------------------------------------------- stage 1 worker
def stage1_prefix(args):
    D, k, hp_s, feas_keys, path = args
    if os.path.exists(path):
        return k, json.load(open(path))
    F = V.Field(D)
    hp = des_h(hp_s)
    mono, mono3 = V.monomial_arrays(F, N), V.monomial_arrays(F, N - 1)
    feas_keys = {tuple(x) if not isinstance(x, tuple) else x for x in feas_keys}
    ip = 1
    for i in range(N - 1):
        ip *= int(F.knorm(F.kinv(hp[i][i])))
    bN = V.delta_bound(N, D) + 1e-9
    reps = {}
    for p in F.elements_up_to_norm(int(bN)):
        reps[max(F.omul(u, p) for u in F.units)] = F.onorm(p)
    G = V.prefix_stab(F, hp)
    out, ncand, nsub = {}, 0, 0
    for a, na in sorted(reps.items(), key=lambda t: t[1]):
        if ip * na > bN:
            break
        for y in V.last_column_reps(F, hp, a, G):
            ncand += 1
            h = V.append_column(F, hp, a, y)
            E, e = V.quotient_int(F, N, h)
            ok = True
            for drop in range(N - 1):           # 3-subsets containing the last coordinate
                I = [i for i in range(N) if i != drop]
                EI, eI = V.sub_elems(E, e, I)
                if keyjson(V.canon_from_elems(EI, eI, N - 1, mono3)) not in feas_keys:
                    ok = False
                    break
            if not ok:
                nsub += 1
                continue
            key = json.dumps(keyjson(V.canon_from_elems(E, e, N, mono)))
            if key not in out:
                out[key] = [ser_h(h), ip * na]
    res = {'candidates': ncand, 'subfiltered': nsub, 'classes': out}
    atomic_dump(res, path)
    return k, res


def keyjson(key):
    return (int(key[0]), int(key[1]), tuple(int(x) for x in key[2]))


# ---------------------------------------------------------------- stage 2 worker
_FIELD = {}


def _field(D):
    if D not in _FIELD:
        _FIELD[D] = V.Field(D)
    return _FIELD[D]


def cost_rank(item):
    """Scheduling heuristic only (never affects results): heavier-looking classes first.  Uses what stage 1 knows:
    the index of the lattice (item[2]) and the exponent e of O^4/L (item[0] = json key [e, index, codes]).
    Calibrated on D=-7 and D=-8 per-class times: classes of index 2..16 carry ~99.9% of the CPU (D=-8: index 16
    has classes up to ~1100 s); within them larger index first.  Others (almost all empty, ~0.05 s each) follow,
    smaller index first."""
    key, idx = item[0], item[2]
    e = json.loads(key)[0]
    return (0, -idx, -e) if 2 <= idx <= 16 else (1, idx, e)


def stage2_class(args):
    """One basis class -> record (identical computation to the old chunked worker).  Checkpoint: per-class file."""
    D, j, key, hs, idx, cpath = args
    if os.path.exists(cpath):
        rec = json.load(open(cpath))
        if rec['key'] == key and 'undecided' not in rec:   # undecided records are recomputed on resume
            return j, rec
    F = _field(D)
    t, c0 = time.time(), time.process_time()
    h = des_h(hs)
    rec = {'key': key, 'index': idx, 'feasible': False, 'cells': []}
    # First attempt = the former computation.  Only if it raises OverflowError (float() of an integer >= 2^1024
    # in the float LP filter, caused by long 'notpd' cutting vectors, vor_lib.short_vectors) the class is
    # recomputed from scratch with round_notpd=True (short cutting vectors; every decision exact as before).
    # Before, any exception ended the class as undecided, so classes that did not raise are computed and
    # recorded exactly as before (the key 'overflow_retry' exists only in recomputed records).
    ckdir = os.path.join(os.path.dirname(os.path.dirname(cpath)), 'ckpt')   # stage2/ckpt/k<j>.rn<0|1>.pkl
    ckp = lambda r: os.path.join(ckdir, os.path.basename(cpath)[:-5] + f'.rn{int(r)}.pkl')
    for rn in (False, True):
        rec.update({'feasible': False, 'cells': []})
        fb = 0
        try:
            bl = V.BasisPolytope(F, N, h, with_group=False, sbound=2, round_notpd=rn)
            top = bl.relint(set(), sb_only=False)
            fb += bl.stats.get('fallback', 0)
            # (C7) low-dim skip: P_B <= Q_light, so dim P_B <= dim of Q_light; no faces of W-dim >= WMIN if smaller
            if top is not None and top[2] < WMIN:
                rec['feasible'] = 'lowdim'
            elif top is not None:
                bp = V.BasisPolytope(F, N, h, with_group=False, round_notpd=rn)
                top2 = bp.relint(set(), sb_only=False)
                if top2 is not None and top2[2] < WMIN:
                    rec['feasible'] = 'lowdim'
                elif top2 is not None:
                    rec['feasible'] = True
                    bp.build_group()
                    # intra-class checkpoint (resume gives the identical record; file ignored if it does not match)
                    os.makedirs(ckdir, exist_ok=True)
                    prog = lambda d: print(time.strftime('%F %T'), f'stage 2 class {j} rn {int(rn)}',
                                           json.dumps(d), flush=True)
                    cs = [x for x in bp.cells(WMIN, ckpt_path=ckp(rn), ckpt_every=CKPT_EVERY, progress=prog,
                                              tag=key) if x[2] >= WMIN]
                    rec['cells'] = [[[list(v) for v in sorted(M)], [q2s(z) for z in pt], d] for M, pt, d in cs]
                    rec['stab'] = bp.group
                    rec['stats'] = bp.stats
                fb += bp.stats.get('fallback', 0)
            break
        except OverflowError as e:
            if not rn:
                rec['overflow_retry'] = f'{type(e).__name__}: {e}'
                rec.pop('stab', None); rec.pop('stats', None)
                continue
            rec['undecided'] = f'{type(e).__name__}: {e}'
        except Exception as e:  # never abort: record undecided classes for a later exact treatment
            rec['undecided'] = f'{type(e).__name__}: {e}'
            break
    rec['fallback'] = fb
    rec['time'] = round(time.time() - t, 2)
    rec['cpu'] = round(time.process_time() - c0, 2)
    atomic_dump(rec, cpath)
    for r in (0, 1):
        if os.path.exists(ckp(r)):
            os.remove(ckp(r))
    return j, rec


def _pdeathsig():
    """Linux: ask the kernel to SIGKILL this process when its parent dies; elsewhere (or on failure) nothing."""
    try:
        import ctypes, signal
        ctypes.CDLL('libc.so.6', use_errno=True).prctl(1, int(signal.SIGKILL), 0, 0, 0)   # PR_SET_PDEATHSIG = 1
    except Exception:
        pass


def _lifeline(life):
    """Thread body: returns when the parent end of the lifeline pipe is closed (parent died); then kill this process.
    (prctl alone does not suffice: under 'forkserver' the parent of a child is the fork server, which stays alive
    while children run.)"""
    try:
        life.recv()
    except (EOFError, OSError):
        pass
    os._exit(1)


def _s2_child(args, life=None):
    """Child process of the guarded stage 2: compute one class (result = its per-class file).  Exits when the
    parent dies (lifeline pipe, prctl)."""
    ppid = os.getppid()
    _pdeathsig()
    if os.getppid() != ppid:
        os._exit(1)
    if life is not None:
        import threading
        threading.Thread(target=_lifeline, args=(life,), daemon=True).start()
    try:
        with open('/proc/self/oom_score_adj', 'w') as fh:
            fh.write('500')
    except OSError:
        pass
    stage2_class(args)


def _rss_bytes(pid):
    try:
        with open(f'/proc/{pid}/statm') as fh:
            return int(fh.read().split()[1]) * os.sysconf('SC_PAGE_SIZE')
    except (OSError, IndexError, ValueError):
        return 0


def _undecided_rec(args, reason, el):
    D, j, key, hs, idx, cpath = args
    rec = {'key': key, 'index': idx, 'feasible': False, 'cells': [], 'undecided': reason,
           'fallback': 0, 'time': round(el, 2), 'cpu': 0}
    atomic_dump(rec, cpath)
    return rec


def stage2_guarded(jobs, workers, mem_gb, poll=0.05):
    """Generator of (j, record) in completion order; one child process per class, killed above mem_gb GB RSS."""
    limit = mem_gb * 2**30
    pending = list(reversed(jobs))                    # pop() = next in scheduling order
    running = []                                      # [proc, args, t0, peak]
    while pending or running:
        while pending and len(running) < workers:
            a = pending.pop()
            lr, lw = CTX.Pipe(duplex=False)           # lifeline: the write end stays in the parent only
            p = CTX.Process(target=_s2_child, args=(a, lr))
            p.start()
            lr.close()
            running.append([p, a, time.time(), 0, lw])
        progressed = False
        for e in running[:]:
            p, a, t0, peak, lw = e
            if p.is_alive():
                rss = _rss_bytes(p.pid)
                e[3] = peak = max(peak, rss)
                if rss > limit:
                    p.kill()
                    p.join()
                    rec = _undecided_rec(a, f'memory limit: worker RSS {rss/2**30:.1f} GB exceeded '
                                            f'--class-mem-gb {mem_gb:g}; class killed (recompute with a larger budget)',
                                         time.time() - t0)
                else:
                    continue
            else:
                p.join()
                rec = None
                if p.exitcode == 0:
                    try:
                        with open(a[5]) as fh:
                            rec = json.load(fh)
                        if rec['key'] != a[2]:
                            rec = None
                    except (OSError, ValueError, KeyError):
                        rec = None
                if rec is None or ('undecided' in rec and p.exitcode != 0):
                    rec = _undecided_rec(a, f'worker died: exit code {p.exitcode} (negative = signal), peak RSS '
                                            f'{peak/2**30:.1f} GB, no valid result file', time.time() - t0)
            lw.close()
            running.remove(e)
            progressed = True
            yield a[1], rec
        if not progressed:
            time.sleep(poll)


def remove_orphan_tmp(s2dir):
    """Delete leftover '*.tmp' files of interrupted atomic writes (per-class records, checkpoints); call before
    any child runs."""
    for sub in ('cls', 'ckpt'):
        d = os.path.join(s2dir, sub)
        if os.path.isdir(d):
            for f in os.listdir(d):
                if f.endswith('.tmp'):
                    try:
                        os.remove(os.path.join(d, f))
                    except OSError:
                        pass


def load_old_layout(items, s2dir):
    """Records of the old chunked layout (chunk_*.json, cls/c<chunk>_<pos>.json); chunk c held items[c*CHUNK:...].
    Only records whose key equals the current item's key are accepted; undecided records are dropped, so that the
    class is recomputed (its new record goes to the per-class layout, which is read first on later resumes)."""
    got = {}
    cdir = os.path.join(s2dir, 'cls')
    for c in range((len(items) + CHUNK - 1) // CHUNK):
        lo, hi = c * CHUNK, min(len(items), (c + 1) * CHUNK)
        p = os.path.join(s2dir, f'chunk_{c:05d}.json')
        if os.path.exists(p):
            recs = json.load(open(p))
            if len(recs) == hi - lo and all(r['key'] == items[lo + i][0] for i, r in enumerate(recs)):
                got.update({lo + i: r for i, r in enumerate(recs)})
                continue
        for i in range(hi - lo):
            q = os.path.join(cdir, f'c{c:05d}_{i:02d}.json')
            if os.path.exists(q):
                r = json.load(open(q))
                if r['key'] == items[lo + i][0]:
                    got[lo + i] = r
    return {j: r for j, r in got.items() if 'undecided' not in r}


def main(D, outdir, workers, stage1_only=False, stage2_only=False, class_mem_gb=0):
    os.makedirs(os.path.join(outdir, 'stage1'), exist_ok=True)
    os.makedirs(os.path.join(outdir, 'stage2'), exist_ok=True)
    log = Log(os.path.join(outdir, 'progress.txt'))
    F = V.Field(D)
    t0 = time.time()
    log(f'START GL_4(O_{D}), cell dims 3..{MAXDIM}, workers {workers}, pid {os.getpid()}')
    # ---- stage 1
    ok = V.prefix_feasible(F)
    st = {}
    prefixes = [hp for hp in V.superlattices(F, N - 1, D, prefix_ok=ok, stats=st) if ok(hp, N - 1)]
    mono3 = V.monomial_arrays(F, N - 1)
    feas_keys = [keyjson(V.lattice_canon(F, N - 1, hp, mono3)) for hp in prefixes]
    log(f'stage 1: {len(prefixes)} feasible rank-3 prefixes ({st}); {len(set(feas_keys))} rank-3 classes')
    jobs = [(D, k, ser_h(hp), feas_keys, os.path.join(outdir, 'stage1', f'prefix_{k:03d}.json'))
            for k, hp in enumerate(prefixes)]
    classes, ncand, nsub, done, byk = {}, 0, 0, 0, {}
    with CTX.Pool(workers) as pool:
        for k, res in pool.imap_unordered(stage1_prefix, jobs):
            done += 1
            byk[k] = jobs[k][4]                          # checkpoint path (written by the worker)
            ncand += res['candidates']; nsub += res['subfiltered']
            log(f'stage 1: prefixes {done}/{len(jobs)}; candidates {ncand}, sub-config filtered {nsub}')
    # merge in prefix order (not completion order): the representative of each class is the first one found
    # in prefix order, so representatives do not depend on worker scheduling
    for k in sorted(byk):
        with open(byk[k]) as fh:
            for key, v in json.load(fh)['classes'].items():
                classes.setdefault(key, v)
    del byk
    items = sorted(([key, v[0], v[1]] for key, v in classes.items()), key=lambda t: (t[2], t[0]))
    del classes
    log(f'stage 1 done: {len(items)} basis classes [{time.time()-t0:.0f}s]')
    if stage1_only:
        byidx = {}
        for key, hs, idx in items:
            byidx[idx] = byidx.get(idx, 0) + 1
        log(f'stage 1 classes by lattice index: {dict(sorted(byidx.items()))}')
        log(f'FINAL: stage 1 only, D={D}; {len(items)} basis classes; total {time.time()-t0:.0f}s')
        return
    # ---- stage 2: one task per class, heaviest first; records kept by class index (items order)
    s2dir = os.path.join(outdir, 'stage2')
    cdir = os.path.join(s2dir, 'cls')
    os.makedirs(cdir, exist_ok=True)
    ndone, nfeas, perdim, nund, nfb = 0, 0, {}, 0, 0
    byidx = {}                                            # class index -> {'cells': ...} (None with --stage2-only)

    def account(r):
        nonlocal nfeas, nund, nfb
        nfeas += r['feasible'] is True
        nund += 'undecided' in r
        nfb += r.get('fallback', 0)
        for _, _, d in r['cells']:
            cd = N * N - 1 - d          # cell dimension of a face of W-dimension d
            perdim[cd] = perdim.get(cd, 0) + 1

    def keep(j, r):                                       # account, then keep only what stage 3 needs
        account(r)
        byidx[j] = None if stage2_only else {'cells': r['cells']}
    old = load_old_layout(items, s2dir)                   # old layout (chunk files, c*_*.json) still honoured
    nold = len(old)
    for j, r in old.items():
        keep(j, r)
    del old
    jobs = []
    for j, (key, hs, idx) in enumerate(items):
        if j in byidx:
            continue
        cpath = os.path.join(cdir, f'k{j:06d}.json')      # new layout: per-class file named by class index
        if os.path.exists(cpath):
            r = json.load(open(cpath))
            if r['key'] == key and 'undecided' not in r:      # undecided records are recomputed
                keep(j, r)
                continue
            del r
        jobs.append((D, j, key, hs, idx, cpath))
    jobs.sort(key=lambda a: cost_rank((a[2], a[3], a[4])))
    log(f'stage 2: {len(items)} classes, {len(byidx)} already done ({nold} from old chunk layout), {len(jobs)} to run, workers {workers}'
        + (f', per-class memory budget {class_mem_gb:g} GB' if class_mem_gb else ''))
    t1 = time.time()
    ndone = len(byidx)

    def run_all(it):
        nonlocal ndone
        for nrun, (j, r) in enumerate(it, 1):
            keep(j, r)
            ndone += 1
            if 'undecided' in r:
                log(f'stage 2: class {j} (index {r["index"]}) UNDECIDED: {r["undecided"]}')
            if nrun % 50 == 0 or nrun == len(jobs) or r['time'] > 60:
                el = time.time() - t1
                log(f'stage 2: classes {ndone}/{len(items)}, feasible {nfeas}, undecided {nund}, LP fallbacks {nfb}, '
                    f'face orbits by cell dim {dict(sorted(perdim.items()))} [{el:.0f}s, eta {el/nrun*(len(jobs)-nrun):.0f}s]')
    remove_orphan_tmp(os.path.join(outdir, 'stage2'))
    if class_mem_gb:
        run_all(stage2_guarded(jobs, workers, class_mem_gb))
    else:
        with CTX.Pool(workers) as pool:
            run_all(pool.imap_unordered(stage2_class, jobs, chunksize=1))
    assert len(byidx) == len(items)
    allrecs = [byidx[j] for j in range(len(items))]       # deterministic order, independent of completion order
    if nund:
        log(f'WARNING: {nund} undecided classes (see their per-class files in stage2/cls/); stage 3 result incomplete for them')
    if stage2_only:
        log(f'FINAL: stage 2 only, D={D}; {len(items)} classes, feasible {nfeas}, undecided {nund}, '
            f'face orbits by cell dim {dict(sorted(perdim.items()))}; total {time.time()-t0:.0f}s')
        return
    if nund:  # an undecided class may hold faces: a homology result without them would be silently incomplete
        log(f'STOP: {nund} undecided classes; stage 3 not started. Resolve them (rerun stage 2) first.')
        sys.exit(3)
    # ---- stage 3
    chars = chars_for(D)
    t3 = time.time()
    meta = s3_meta(D, chars, s3_input_sha(allrecs))
    src = [[r['cells'] for r in allrecs]]                # handed over (and dropped) inside stage3_cells
    del allrecs, byidx                                   # memory: stage 3 needs only the faces
    bydim = stage3_cells(F, D, chars, outdir, workers, meta, src, log, t3)
    H = VC.homology(bydim, chars, N, complete_top=False, log=log)
    for d in sorted(bydim):
        lst = bydim[d]
        orders = {}
        for c in lst:
            orders[len(c.stab)] = orders.get(len(c.stab), 0) + 1
        orient = {name: sum(c.contrib[name] for c in lst) for name, _ in chars}
        log(f'dim {d}: {len(lst)} cells; stab {sorted(orders.items())}; contributing {orient}')
    for name, _ in chars:
        log(f'chi={name}: H_n(Vor) = {H[name]} -> H^q nonzero: { {N*N-1-n: h for n, h in H[name].items() if h} }')
    path = os.path.join(outdir, f'vor_N4_D{-D}_dim3-6.json')
    VC.dump_json(F, N, bydim, chars, path)
    log(f'FINAL: done D={D}; counts { {d: len(bydim[d]) for d in sorted(bydim)} }; H {H}; json {path} '
        f'({os.path.getsize(path)} bytes); total {time.time()-t0:.0f}s')


# ---------------------------------------------------------------- stage 3: checkpoints and parallel steps
S3_VERSION = 1          # format/semantics version of the stage-3 checkpoints
S3_BLOCK = 256          # cells per stabiliser / boundary block checkpoint
ISO_LIMIT = 8           # transports per facet tried by vor_complex.cell_faces (sign independence check)


def s3_input_sha(allrecs):
    """sha256 of the stage-3 input: the 'cells' lists of all stage-2 records in class order (JSON, one line per
    class).  The raw face list (and so the whole of stage 3) is a function of this byte string."""
    h = hashlib.sha256()
    for r in allrecs:
        h.update(json.dumps(r['cells'], separators=(',', ':')).encode())
        h.update(b'\n')
    return h.hexdigest()


def s3_meta(D, chars, sha):
    return {'version': S3_VERSION, 'D': D, 'N': N, 'maxdim': MAXDIM, 'chars': [[a, b] for a, b in chars],
            'iso_limit': ISO_LIMIT, 'input_sha256': sha}


def ck_save(obj, path):
    tmp = path + '.tmp'
    with open(tmp, 'wb') as fh:
        pickle.dump(obj, fh, protocol=pickle.HIGHEST_PROTOCOL)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def ck_load(path, meta, **want):
    """the checkpoint object at path if it exists, loads, and has meta == meta and obj[k] == v for want; else
    None ('missing') or the string reason it was rejected."""
    if not os.path.exists(path):
        return None
    try:
        with open(path, 'rb') as fh:
            obj = pickle.load(fh)
    except Exception as e:
        return f'unreadable ({type(e).__name__})'
    if not isinstance(obj, dict) or obj.get('meta') != meta:
        return 'stale (stage-2 input or parameters differ)'
    for k, v in want.items():
        if obj.get(k) != v:
            return f'stale ({k} differs)'
    return obj


def cells_data(bydim):
    """plain form of the representatives: [(dim, [(vecs, point as (p, q) pairs or None)])] in bydim order."""
    return [(d, [(c.vecs, None if c.point is None else tuple((int(x.p), int(x.q)) for x in c.point)) for c in lst])
            for d, lst in bydim.items()]


def cells_from_data(F, data):
    bydim = {}
    for d, lst in data:
        bydim[d] = [V.Cell(F, N, vecs, None if pt is None else [fmpq(p, q) for p, q in pt]) for vecs, pt in lst]
        assert all(c.dim == d for c in bydim[d])
    return bydim


def data_sha(data):
    return hashlib.sha256(json.dumps(data, separators=(',', ':')).encode()).hexdigest()


# worker-side state of the stage-3 pools (set by _s3_init in each worker process)
_S3 = {}


def _s3_init(D, chars, lower=None):
    _S3.clear()
    _S3.update({'F': V.Field(D), 'chars': chars, 'lower': lower or {}, 'cells': {}})


def _s3_lower(d):
    """worker: representatives of dimension d (with contrib) and their inv_index, built once per process."""
    if d not in _S3['cells']:
        F = _S3['F']
        lst = []
        for vecs, contrib in _S3['lower'][d]:
            c = V.Cell(F, N, vecs)
            c.contrib = contrib
            lst.append(c)
        _S3['cells'][d] = (lst, VC.inv_index(lst))
    return _S3['cells'][d]


def _s3_invkey(e):
    M, pt, wd = e
    return VC.inv_key(VC.raw_cell(_S3['F'], N, M, pt, wd))


def _s3_bucket(args):
    b, entries = args
    return b, VC.classify_bucket(_S3['F'], N, entries)


def _s3_stab(args):
    d, i, vecs = args
    F = _S3['F']
    return d, i, VC.stab_data(F, V.Cell(F, N, vecs), _S3['chars'])


def _s3_bnd(args):
    d, i, vecs, contrib = args
    F = _S3['F']
    c = V.Cell(F, N, vecs)
    c.contrib = contrib
    lower, idx = _s3_lower(d - 1)
    out, _ = VC.cell_faces(F, N, c, lower, idx, _S3['chars'], ISO_LIMIT)
    return d, i, out


def classify_parallel(F, D, raw, workers, log):
    """Same result as VC.classify(F, N, raw), computed by a pool: (a) Cell checks and inv_key of every raw face
    (ordered map); (b) buckets of equal inv_key (= equal Cell.inv, see VC.inv_key), in order of first occurrence,
    each deduplicated by VC.classify_bucket in raw order (buckets are independent; one bucket per task; a bucket
    of one face keeps it); (c) representatives rebuilt from their raw faces and assembled by VC.bydim_from_reps."""
    with CTX.Pool(workers, initializer=_s3_init, initargs=(D, [])) as pool:
        keys = list(pool.imap(_s3_invkey, raw, chunksize=64))
        buckets = {}
        for i, k in enumerate(keys):
            buckets.setdefault(k, []).append(i)
        del keys
        blist = list(buckets.values())
        del buckets
        log(f'stage 3: classify: {len(raw)} faces, {len(blist)} invariant buckets (largest {max(map(len, blist), default=0)})')
        pos = {b: [0] for b, idx in enumerate(blist) if len(idx) == 1}
        order = sorted((b for b, idx in enumerate(blist) if len(idx) > 1), key=lambda b: -len(blist[b]))
        tasks = ((b, [raw[i] for i in blist[b]]) for b in order)
        for b, p in pool.imap_unordered(_s3_bucket, tasks, chunksize=1):
            pos[b] = p
    reps = [[V.Cell(F, N, raw[idx[p]][0], raw[idx[p]][1]) for p in pos[b]] for b, idx in enumerate(blist)]
    return VC.bydim_from_reps(reps)


def stab_get(c):
    return (c.stab, c.gens, [c.or_all[g] for g in c.gens], [c.det_all[g] for g in c.gens], c.contrib)


def bnd_get(c):
    return c.faces


def bnd_set(c, faces):
    c.faces = faces


def s3_step(kind, bydim, dims, s3dir, meta, cls_sha, run, tasks, get, put, log, t3):
    """One per-cell stage-3 step (kind 'stab' or 'bnd') over the cells of dims, with checkpoints.
    Consolidated checkpoint s3dir/<kind>.pkl (all results); otherwise block files s3dir/<kind>_d<dim>_b<k>.pkl with
    the results of cells k*S3_BLOCK .. (k+1)*S3_BLOCK-1 of that dimension (written as soon as complete).  Valid
    files (same meta and classification hash) are loaded; the remaining cells are computed by run(tasks(cells)),
    which yields (dim, index, result) in any order; put(cell, result) stores a result in the cell."""
    path = os.path.join(s3dir, f'{kind}.pkl')
    obj = ck_load(path, meta, cls_sha=cls_sha)
    if isinstance(obj, dict):
        for d in dims:
            assert len(obj['res'][d]) == len(bydim[d])
            for c, r in zip(bydim[d], obj['res'][d]):
                put(c, r)
        log(f'stage 3: {kind}: loaded checkpoint {path}')
        return
    if obj is not None:
        log(f'stage 3: {kind}: checkpoint {path} rejected: {obj}')
    todo, sizes, nload, nrej = [], {}, 0, 0
    for d in dims:
        n = len(bydim[d])
        for k in range((n + S3_BLOCK - 1) // S3_BLOCK):
            lo, hi = k * S3_BLOCK, min(n, (k + 1) * S3_BLOCK)
            sizes[(d, k)] = hi - lo
            b = ck_load(os.path.join(s3dir, f'{kind}_d{d}_b{k:05d}.pkl'), meta, cls_sha=cls_sha, d=d, k=k)
            if isinstance(b, dict) and len(b['res']) == hi - lo:
                for c, r in zip(bydim[d][lo:hi], b['res']):
                    put(c, r)
                nload += 1
            else:
                nrej += b is not None
                todo.append((d, k))
    log(f'stage 3: {kind}: {len(sizes)} blocks of <= {S3_BLOCK} cells, {nload} loaded from block checkpoints'
        f'{f", {nrej} rejected" if nrej else ""}, {len(todo)} to compute')
    cells = [(d, i) for d, k in todo for i in range(k * S3_BLOCK, k * S3_BLOCK + sizes[(d, k)])]
    buf, nsaved, tlog = {}, 0, time.time()
    for d, i, r in run(tasks(cells)):
        k = i // S3_BLOCK
        bb = buf.setdefault((d, k), {})
        bb[i] = r
        if len(bb) == sizes[(d, k)]:
            lo = k * S3_BLOCK
            res = [bb[x] for x in range(lo, lo + sizes[(d, k)])]
            ck_save({'meta': meta, 'cls_sha': cls_sha, 'd': d, 'k': k, 'res': res},
                    os.path.join(s3dir, f'{kind}_d{d}_b{k:05d}.pkl'))
            for x, r2 in enumerate(res):
                put(bydim[d][lo + x], r2)
            del buf[(d, k)]
            nsaved += 1
            if time.time() - tlog > 60 or nsaved == len(todo):
                tlog = time.time()
                log(f'stage 3: {kind}: saved block checkpoints {nsaved}/{len(todo)} (last: dim {d} block {k}) '
                    f'[{time.time()-t3:.0f}s]')
    assert not buf
    ck_save({'meta': meta, 'cls_sha': cls_sha, 'res': {d: [get(c) for c in bydim[d]] for d in dims}}, path)
    for d, k in sizes:
        b = os.path.join(s3dir, f'{kind}_d{d}_b{k:05d}.pkl')
        if os.path.exists(b):
            os.remove(b)
    log(f'stage 3: {kind}: saved checkpoint {path} (block files removed)')


def stage3_cells(F, D, chars, outdir, workers, meta, src, log, t3):
    """classification, stabilisers, boundaries with checkpoints in OUTDIR/stage3/ (see module header).
    workers == 1: everything in this process with the vor_complex functions (VC.classify; VC.stab_data and
    VC.cell_faces per cell, as VC.stabilisers / VC.boundaries do); workers > 1: pools of that size.
    src = [list of the 'cells' lists of the stage-2 records, in class order]; emptied here (memory)."""
    rec_cells = src.pop()
    s3dir = os.path.join(outdir, 'stage3')
    os.makedirs(s3dir, exist_ok=True)
    log(f'stage 3: input sha256 {meta["input_sha256"]}, workers {workers}')
    # -- classification
    cpath = os.path.join(s3dir, 'classify.pkl')
    obj = ck_load(cpath, meta)
    if isinstance(obj, dict):
        del rec_cells
        data = obj['cells']
        bydim = cells_from_data(F, data)
        log(f'stage 3: classify: loaded checkpoint {cpath}')
    else:
        if obj is not None:
            log(f'stage 3: classify: checkpoint {cpath} rejected: {obj}')
        raw = []
        for cl in rec_cells:
            for M, pt, d in cl:
                raw.append((frozenset(tuple(v) for v in M), [s2q(z) for z in pt], d))
        del rec_cells
        if workers == 1:
            bydim = VC.classify(F, N, raw)
        else:
            bydim = classify_parallel(F, D, raw, workers, log)
        del raw
        data = cells_data(bydim)
        ck_save({'meta': meta, 'cells': data}, cpath)
        log(f'stage 3: classify: saved checkpoint {cpath}')
    cls_sha = data_sha(data)
    del data
    log(f'stage 3: classified {dict((d, len(bydim[d])) for d in sorted(bydim))} [{time.time()-t3:.0f}s]')
    dims = list(bydim)
    # -- stabilisers
    if workers == 1:
        def run_stab(tasks):
            return ((d, i, VC.stab_data(F, bydim[d][i], chars)) for d, i in tasks)
        s3_step('stab', bydim, dims, s3dir, meta, cls_sha, run_stab, lambda cs: cs, stab_get, VC.set_stab, log, t3)
    else:
        with CTX.Pool(workers, initializer=_s3_init, initargs=(D, chars)) as pool:
            def run_stab(tasks):
                return pool.imap_unordered(_s3_stab, tasks, chunksize=1)
            s3_step('stab', bydim, dims, s3dir, meta, cls_sha, run_stab,
                    lambda cs: ((d, i, bydim[d][i].vecs) for d, i in cs), stab_get, VC.set_stab, log, t3)
    log(f'stage 3: stabilisers [{time.time()-t3:.0f}s]')
    # -- boundaries (as VC.boundaries: no faces for the lowest dimension)
    for d in dims:
        if d - 1 not in bydim:
            for c in bydim[d]:
                c.faces = None
    bdims = [d for d in dims if d - 1 in bydim]
    if workers == 1:
        index = {d - 1: VC.inv_index(bydim[d - 1]) for d in bdims}

        def run_bnd(tasks):
            for d, i in tasks:
                out, _ = VC.cell_faces(F, N, bydim[d][i], bydim[d - 1], index[d - 1], chars, ISO_LIMIT)
                yield d, i, out
        s3_step('bnd', bydim, bdims, s3dir, meta, cls_sha, run_bnd, lambda cs: cs, bnd_get, bnd_set, log, t3)
        del index
    else:
        lower = {d - 1: [(c.vecs, c.contrib) for c in bydim[d - 1]] for d in bdims}
        with CTX.Pool(workers, initializer=_s3_init, initargs=(D, chars, lower)) as pool:
            def run_bnd(tasks):
                return pool.imap_unordered(_s3_bnd, tasks, chunksize=1)
            s3_step('bnd', bydim, bdims, s3dir, meta, cls_sha, run_bnd,
                    lambda cs: ((d, i, bydim[d][i].vecs, bydim[d][i].contrib) for d, i in cs), bnd_get, bnd_set,
                    log, t3)
        del lower
    log(f'stage 3: boundaries [{time.time()-t3:.0f}s]')
    return bydim


# Worker processes: 'forkserver' (not the Linux default 'fork'), see "Memory (stages 1, 2)" above.
CTX = multiprocessing.get_context('forkserver')

if __name__ == '__main__':
    argv, mem = sys.argv[1:], 0
    if '--class-mem-gb' in argv:
        i = argv.index('--class-mem-gb')
        mem = float(argv[i + 1])
        del argv[i:i + 2]
    flags = {'--stage1-only', '--stage2-only'}
    args = [a for a in argv if a not in flags]
    D, outdir = int(args[0]), args[1]
    workers = int(args[2]) if len(args) > 2 else 3
    s1, s2 = '--stage1-only' in argv, '--stage2-only' in argv
    if s1 and s2:
        sys.exit('use at most one of --stage1-only, --stage2-only')
    main(D, outdir, workers, stage1_only=s1, stage2_only=s2, class_mem_gb=mem)
