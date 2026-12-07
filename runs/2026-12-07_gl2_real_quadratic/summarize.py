#!/usr/bin/env python3
"""Collect summary.json from the raw outputs of run.sh.
usage: summarize.py RAWDIR out_summary.json ENV.txt d [d ...]
Writes {"environment", "rings", "results", "problems", "verdict"}; verdict PASS only if every requested ring has exit code 0,
normal termination, no warnings, the program's d*d=0 test and equal Euler characteristics; exit status 1 otherwise
(summary.json is written in any case). "environment" is the key: value content of ENV.txt (commit, tag, remote, cores,
memory, JOBS, program sha256, ...). Per ring: wall_s, peak_rss_MB (GNU time), sha256 and size of the output files.
Reads RAWDIR/d<d>.{norb,homology,time,err,exit}. Level index i (0 = perfect forms) = Voronoi degree n = 5 - i.
b_n = dim_homology at level i = 5-n (program, exact rational arithmetic: NullspaceMat over mpq of [d_i | d_{i-1}^T]
on the orientation-surviving orbits, src_perfect/hecke_homology.h get_harmonic_basis).
Checks: Euler characteristic sum_n (-1)^n n_cell(n) == sum_n (-1)^n b_n; the program's own d*d=0 test line."""
import sys, re, os, json, hashlib

def d_to_SPD(d):
    if d % 4 == 1: S, P, D = 1, (1 - d) // 4, d
    else: S, P, D = 0, -d, 4 * d
    assert S * S - 4 * P == D
    return S, P, D

def main(O, out, env_file, ds):
    res = {}
    for d in ds:
        S, P, D = d_to_SPD(d)
        e = {"d": d, "D": D, "S": S, "P": P}
        q = f"{O}/d{d}"
        ex = open(q + ".exit").read().strip() if os.path.exists(q + ".exit") else None
        e["exit_code"] = None if ex is None else int(ex)
        if os.path.exists(q + ".time") and os.path.getsize(q + ".time") > 0:
            t = open(q + ".time").read()
            w = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([\d:.]+)", t).group(1)
            parts = [float(x) for x in w.split(":")]
            e["wall_s"] = sum(x * 60 ** i for i, x in enumerate(reversed(parts)))
            e["peak_rss_MB"] = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", t).group(1)) / 1024
        if e["exit_code"] == 0 and os.path.exists(q + ".norb") and os.path.exists(q + ".homology"):
            norb = [int(x) for x in re.search(r"\[([\d,]*)\]", open(q + ".norb").read()).group(1).split(",")]
            lev = [(int(a), int(b), int(c)) for a, b, c in
                   re.findall(r"index:=(\d+), n_cell:=(\d+), dim_homology:=(\d+)", open(q + ".homology").read())]
            assert [l[0] for l in lev] == list(range(len(lev))) and len(lev) == len(norb)
            assert norb[5] == 0
            e["orbits_by_n"] = {n: norb[5 - n] for n in range(1, 6)}
            e["perfect_form_classes"] = norb[0]
            e["contributing_orbits_by_n"] = {n: lev[5 - n][1] for n in range(1, 6)}
            e["betti_trivial_by_n"] = {n: lev[5 - n][2] for n in range(1, 6)}
            e["betti_b1_to_b5"] = [lev[5 - n][2] for n in range(1, 6)]
            chi_c = sum((-1) ** n * lev[5 - n][1] for n in range(1, 6))
            chi_b = sum((-1) ** n * lev[5 - n][2] for n in range(1, 6))
            e["euler_contributing_orbits"] = chi_c
            e["euler_betti"] = chi_b
            e["euler_ok"] = chi_c == chi_b
            err = open(q + ".err").read()
            e["d_squared_test"] = "are_product_zeros, test=true" in err
            e["normal_termination"] = "Normal termination of PERF_SerialPerfectComputation" in err
            e["warnings_or_errors_in_err"] = sorted({l.strip()[:120] for l in err.splitlines()
                                                     if re.search(r"warn|error|fail", l, re.I)})[:10]
            e["rank_arithmetic"] = "exact rational (gmp mpq), NullspaceMat, program-internal"
            for ext in ("homology", "norb", "cells"):
                f = f"{q}.{ext}"
                if os.path.exists(f):
                    e[f"sha256_{ext}"] = hashlib.sha256(open(f, "rb").read()).hexdigest()
                    e[f"size_{ext}"] = os.path.getsize(f)
        elif os.path.exists(q + ".norb"):
            # program run stopped at the wall-time cap after the complex was built: orbit counts only
            norb = [int(x) for x in re.search(r"\[([\d,]*)\]", open(q + ".norb").read()).group(1).split(",")]
            e["orbits_by_n"] = {n: norb[5 - n] for n in range(1, 6)}
            e["perfect_form_classes"] = norb[0]
            e["homology"] = "not finished (program stopped by the wall-time cap, exit code %s)" % e["exit_code"]
            e["peak_rss_MB"] = None
            e["sha256_norb"] = hashlib.sha256(open(q + ".norb", "rb").read()).hexdigest()
        res[str(d)] = e
    problems = []
    for k, e in res.items():
        if e.get("exit_code") != 0: problems.append(f"d={k}: exit code {e.get('exit_code')}")
        elif not (e.get("normal_termination") and e.get("d_squared_test") and e.get("euler_ok")
                  and not e.get("warnings_or_errors_in_err")): problems.append(f"d={k}: output checks failed")
    env = {}
    if os.path.exists(env_file):
        for l in open(env_file):
            if ": " in l:
                a, b = l.rstrip("\n").split(": ", 1); env.setdefault(a.strip(), b.strip())
    summary = {"environment": env, "rings": [int(d) for d in ds], "results": res, "problems": problems,
               "verdict": "FAIL" if problems else "PASS"}
    json.dump(summary, open(out, "w"), indent=1)
    print(json.dumps({k: (v.get("betti_b1_to_b5"), v.get("euler_ok"), v.get("wall_s")) for k, v in res.items()}))
    return 1 if problems else 0

if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3], [int(x) for x in sys.argv[4:]]))
