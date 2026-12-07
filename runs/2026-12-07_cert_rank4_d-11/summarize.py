#!/usr/bin/env python3
"""summarize.py RUN_DIR WORKDIR D_CHECK D_PRODUCER [strict] : write RUN_DIR/summary.json.

Reads RUN_DIR/logs/<step>.{time,mem.json,log}, RUN_DIR/check_summary.json, RUN_DIR/env.txt and the output files below
WORKDIR (pipe/, lib/, sel/, cert/). Output (paths relative to WORKDIR or RUN_DIR):
  verdict            PASS only if every step ran with exit status 0 and the checker summary says PASS
                     (for the expected ring); otherwise FAIL, with the reasons in overall.problems
  exit_codes         exit status per step (checker: 0 PASS, 1 FAIL, 2 partial, 3 setup error)
  steps              per step: wall_s, exit, peak memory in GB (parent / largest child / maximum over time of the sum over
                     the process tree, from memwatch.py), substeps_s (seconds printed by the step itself)
  phi(z), counts, failures, checker_wall_time_s   from check_summary.json
  selection          the summaries written by sparse_cert.py for the selection and for its verification
  commit, tag, remote, cores, jobs, memory_total_kb, machine   from env.txt
  outputs            size and sha256 of every large output file (enumeration output, library, selection, certificate,
                     star files); for the two certificate files also the sha256 of the uncompressed content
With "strict" the exit status is 1 unless the verdict is PASS (without it: 0 whenever summary.json was written).
Sanity check: python3 summarize.py --selftest (synthetic inputs, asserts the verdict logic)."""
import json, os, sys, hashlib, gzip, re, glob

STEPS = ['build', 'library', 'enum', 'select', 'cells', 'stars', 'check']


def jl(p):
    with open(p) as f:
        return json.load(f)


def sha(path, gz=False):
    h = hashlib.sha256()
    with (gzip.open(path, 'rb') if gz else open(path, 'rb')) as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def read_env(path):
    e = {}
    if os.path.exists(path):
        for l in open(path):
            if ': ' in l:
                k, v = l.rstrip('\n').split(': ', 1)
                e.setdefault(k.strip(), v.strip())
    return e


def summarize(H, W, d, D):
    steps = {}
    for s in STEPS:
        p = f'{H}/logs/{s}.time'
        if not os.path.exists(p):
            continue
        a, b = open(p).read().split()
        e = {'wall_s': round(float(a), 1), 'exit': int(b)}
        mp = f'{H}/logs/{s}.mem.json'
        if os.path.exists(mp):
            m = jl(mp)
            e['peak_memory_gb'] = {'parent': round(m['parent_hwm_gb'], 3), 'largest_child': round(m['max_child_hwm_gb'], 3),
                                   'process_tree_sum_max': round(m['tree_rss_sum_max_gb'], 3)}
        lp = f'{H}/logs/{s}.log'
        if os.path.exists(lp):
            sub = {x[0]: int(x[1]) for x in re.findall(r'^SUBSTEP (\S+) (\d+)s', open(lp, errors='replace').read(), re.M)}
            if sub:
                e['substeps_s'] = sub
        steps[s] = e
    out = {'d': d, 'D_producer': D, 'expect': f'4,{d},det,5', 'steps': steps,
           'exit_codes': {s: t['exit'] for s, t in steps.items()}}
    env = read_env(f'{H}/env.txt')
    for k_out, k_env in (('commit', 'commit'), ('tag', 'tag'), ('remote', 'remote'), ('cores', 'cores'),
                         ('memory_total_kb', 'memory_total_kb'), ('machine', 'cpu_model'), ('jobs', 'jobs')):
        if k_env in env:
            out[k_out] = int(env[k_env]) if k_out in ('cores', 'memory_total_kb') else env[k_env]
    cs = f'{H}/check_summary.json'
    chk = jl(cs) if os.path.exists(cs) else None
    if chk is not None:
        out['verdict'] = chk.get('verdict')
        for k, v in chk.items():
            if k not in ('trusted', 'verdict', 'wall_time_s'):
                out[k] = v
        out['checker_wall_time_s'] = chk.get('wall_time_s')
    sel = {}
    for name, key in (('sel/sel_summary.json', 'summary'), ('sel/verify_summary.json', 'verification')):
        if os.path.exists(f'{W}/{name}'):
            sel[key] = jl(f'{W}/{name}')
    if sel:
        out['selection'] = sel
    outs = {}
    for pat in ('pipe/vor_*.json', 'lib/lib_*.json', 'sel/sel_N4_*.json', 'cert/*.json.gz', 'cert/*.json'):
        for f in sorted(glob.glob(f'{W}/{pat}')):
            rel = os.path.relpath(f, W)
            if rel in outs:
                continue
            e = {'size': os.path.getsize(f), 'sha256': sha(f)}
            if re.search(r'cert_N4_D\d+_det5(_stars)?\.json\.gz$', f):
                e['sha256_uncompressed'] = sha(f, gz=True)
            outs[rel] = e
    out['outputs'] = outs
    problems = [f'step {s} not run' for s in STEPS if s not in steps]
    problems += [f'step {s} exit {t["exit"]}' for s, t in steps.items() if t['exit'] != 0]
    if chk is None:
        problems.append('check_summary.json missing')
    else:
        if chk.get('verdict') != 'PASS':
            problems.append(f'checker verdict {chk.get("verdict")}')
        if 'd' in chk and chk['d'] != d:
            problems.append(f'checker summary has d={chk["d"]}, expected {d}')
    out['overall'] = {'verdict': 'FAIL' if problems else 'PASS', 'problems': problems}
    if problems:
        out['verdict'] = 'FAIL'
    json.dump(out, open(f'{H}/summary.json', 'w'), indent=1)
    return out


def selftest():
    import tempfile, shutil
    t = tempfile.mkdtemp(); H, W = f'{t}/run', f'{t}/work'
    for p in (f'{H}/logs', f'{W}/cert', f'{W}/sel', f'{W}/pipe'):
        os.makedirs(p)
    for s in STEPS:
        open(f'{H}/logs/{s}.time', 'w').write('12.5 0\n')
    json.dump({'parent_hwm_gb': 1.0, 'max_child_hwm_gb': 0.5, 'tree_rss_sum_max_gb': 2.0}, open(f'{H}/logs/check.mem.json', 'w'))
    open(f'{H}/logs/select.log', 'w').write('SUBSTEP planes 3s\nSUBSTEP select 7s\n')
    open(f'{H}/env.txt', 'w').write('commit: abc\ncores: 4\n')
    json.dump({'verdict': 'PASS', 'failures': [], 'phi(z)': '-16', 'counts': {'x': 1}, 'trusted': ['t'],
               'wall_time_s': {'complete': 1.0}}, open(f'{H}/check_summary.json', 'w'))
    with gzip.open(f'{W}/cert/cert_N4_D7_det5.json.gz', 'wt') as f:
        f.write('{}')
    open(f'{W}/pipe/vor_N4_D7_dim3-6.json', 'w').write('{}')
    r = summarize(H, W, -7, -7)
    assert r['verdict'] == 'PASS' and r['steps']['select']['substeps_s'] == {'planes': 3, 'select': 7}, r
    assert r['outputs']['cert/cert_N4_D7_det5.json.gz']['sha256_uncompressed'] == hashlib.sha256(b'{}').hexdigest()
    open(f'{H}/logs/stars.time', 'w').write('5.0 1\n')
    r = summarize(H, W, -7, -7)
    assert r['verdict'] == 'FAIL' and 'step stars exit 1' in r['overall']['problems']
    os.remove(f'{H}/check_summary.json')
    r = summarize(H, W, -7, -7)
    assert r['verdict'] == 'FAIL' and 'check_summary.json missing' in r['overall']['problems']
    shutil.rmtree(t)
    print('selftest OK')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        selftest()
    elif len(sys.argv) in (5, 6):
        r = summarize(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
        print('summary.json written:', r['overall']['verdict'], r['overall']['problems'])
        if len(sys.argv) == 6 and sys.argv[5] == 'strict' and r['overall']['verdict'] != 'PASS':
            sys.exit(1)   # strict: exit status 1 unless the verdict is PASS
    else:
        sys.exit(__doc__)
