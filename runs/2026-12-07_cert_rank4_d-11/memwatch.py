#!/usr/bin/env python3
"""memwatch.py PID OUT.json : sample /proc until PID exits; record, for PID and each descendant, the peak VmHWM (kB)
and the command line, and the maximum over time of the summed VmRSS of the process tree.
Usage: memwatch.py PID OUT.json   (run alongside a job; exits when PID is gone).
Sampling: every 0.2 s for the first 20 samples, then every 2 s. A process that exits before the first sample is recorded
with peak 0 (OUT.json is still written, with "sampled": false for the watched process). A process that is not a
live child (zombie) has no VmHWM line; its peak is then the last value seen while it was running."""
import os, sys, time, json

def kids():
    m = {}
    for d in os.listdir('/proc'):
        if d.isdigit():
            try:
                s = open(f'/proc/{d}/stat').read()
                ppid = int(s[s.rindex(')') + 2:].split()[1]); m.setdefault(ppid, []).append(int(d))
            except Exception:
                pass
    return m

def status(p):
    r = {}
    for l in open(f'/proc/{p}/status'):
        if l.startswith(('VmHWM', 'VmRSS')):
            r[l.split(':')[0]] = int(l.split()[1])
    return r

def main(pid, out):
    peak = {pid: {'cmd': '(exited before the first sample)', 'hwm_kb': 0, 'sampled': False}}
    tree_max = 0; n = 0
    while os.path.exists(f'/proc/{pid}'):
        m = kids(); todo = [pid]; tree = []
        while todo:
            p = todo.pop(); tree.append(p); todo += m.get(p, [])
        tot = 0
        for p in tree:
            try:
                st = status(p); cmd = open(f'/proc/{p}/cmdline').read().replace('\0', ' ')[:120]
                tot += st.get('VmRSS', 0)
                e = peak.setdefault(p, {'cmd': cmd, 'hwm_kb': 0, 'sampled': True})
                if st:
                    e.update(cmd=cmd, sampled=True)
                e['hwm_kb'] = max(e['hwm_kb'], st.get('VmHWM', 0))
            except Exception:
                pass
        tree_max = max(tree_max, tot); n += 1
        time.sleep(0.2 if n <= 20 else 2)
    hs = sorted(peak.items(), key=lambda kv: -kv[1]['hwm_kb'])
    others = [v['hwm_kb'] for k, v in peak.items() if k != pid]
    res = {'parent_hwm_gb': peak[pid]['hwm_kb'] / 1048576, 'n_processes': len(peak),
           'max_child_hwm_gb': max(others or [0]) / 1048576,
           'tree_rss_sum_max_gb': tree_max / 1048576, 'top': [dict(pid=k, **v) for k, v in hs[:6]]}
    json.dump(res, open(out, 'w'), indent=1)

if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(int(sys.argv[1]), sys.argv[2])
