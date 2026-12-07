#!/usr/bin/env python3
"""merge_summaries.py OUT.json SUMMARY_A.json SUMMARY_B.json [...] : combine the summary.json files of several invocations of
run.sh (different machines, disjoint lists of rings) into one summary.json.
Fails (exit status 1, OUT.json not written) if a ring occurs in more than one input, if a ring of the full list is missing,
if a ring outside the full list occurs, or if an input is not a summary with verdict PASS.
Full list: the 18 rings d = 2,3,5,6,7,11,13,14,17,19,21,29,33,37,41,57,69,73.
Output: {"environments": [environment of each input, in the order given], "rings", "results" (keyed by d, as in the inputs; each
ring entry gets "invocation" = index of its input in "environments"), "problems": [], "verdict": "PASS"}.
Self-test: python3 merge_summaries.py --selftest"""
import json, sys

FULL = [2, 3, 5, 6, 7, 11, 13, 14, 17, 19, 21, 29, 33, 37, 41, 57, 69, 73]


def merge(paths):
    envs, results, problems = [], {}, []
    for i, p in enumerate(paths):
        s = json.load(open(p))
        if s.get('verdict') != 'PASS':
            problems.append(f'{p}: verdict {s.get("verdict")}')
        envs.append(s.get('environment', {}))
        for k, e in s.get('results', {}).items():
            if k in results:
                problems.append(f'ring {k} occurs twice (inputs {results[k]["invocation"]} and {i})')
                continue
            results[k] = dict(e, invocation=i)
    have = {int(k) for k in results}
    problems += [f'ring {d} missing' for d in FULL if d not in have]
    problems += [f'ring {d} not in the full list' for d in sorted(have - set(FULL))]
    return {'environments': envs, 'rings': sorted(have), 'results': {str(d): results[str(d)] for d in sorted(have)},
            'problems': problems, 'verdict': 'FAIL' if problems else 'PASS'}


def selftest():
    import tempfile, os
    t = tempfile.mkdtemp()
    def w(name, ds, verdict='PASS'):
        json.dump({'environment': {'commit': name}, 'rings': ds, 'verdict': verdict, 'results': {str(d): {'d': d} for d in ds}}, open(f'{t}/{name}', 'w'))
        return f'{t}/{name}'
    a, b = w('a', [73]), w('b', [d for d in FULL if d != 73])
    m = merge([a, b]); assert m['verdict'] == 'PASS' and m['rings'] == FULL and m['results']['73']['invocation'] == 0, m
    assert merge([a, w('c', FULL)])['verdict'] == 'FAIL'                      # overlap
    assert any('missing' in x for x in merge([a, w('d', [2, 3])])['problems'])   # missing
    assert merge([a, w('e', [d for d in FULL if d != 73], 'FAIL')])['verdict'] == 'FAIL'
    print('selftest OK')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        selftest()
    elif len(sys.argv) >= 4:
        m = merge(sys.argv[2:])
        if m['verdict'] != 'PASS':
            print('merge FAILED:', *m['problems'], sep='\n  ', file=sys.stderr); sys.exit(1)
        json.dump(m, open(sys.argv[1], 'w'), indent=1); print('merged', len(m['rings']), 'rings into', sys.argv[1])
    else:
        sys.exit(__doc__)
