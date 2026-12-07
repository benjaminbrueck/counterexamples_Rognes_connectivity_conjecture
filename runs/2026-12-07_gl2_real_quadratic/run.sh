#!/bin/bash
# Voronoi complex and rational homology of GL_2(O_F), F = Q(sqrt d) real quadratic, with PERF_SerialPerfectComputation.
# Usage: run.sh REPO_ROOT WORKDIR [d ...]
#   REPO_ROOT  checkout of the repository (external/build.sh builds the program at the pinned commit);
#   WORKDIR    work directory (created); raw output in WORKDIR/raw, build in WORKDIR/pc_build;
#   d          squarefree integers > 1; default: the 18 rings of this folder, longest first.
# Environment: JOBS  number of program runs in parallel (default 1 = one ring after the other);
#   CAP  wall-time cap per program run in seconds (default 86400); PERF_BIN  path of an existing
#   PERF_SerialPerfectComputation (the build is then skipped); TIME_BIN  GNU time (default /usr/bin/time, needed for
#   wall time and peak memory).
# Per ring d writes WORKDIR/raw/d<d>.{nml,norb,homology,cells,out,err,time,exit}; d<d>.done on success (restartable:
#   finished rings are skipped; delete d<d>.done to redo). Progress lines in progress (this folder), last line FINAL: ...
# Outputs in this folder: progress, env.txt (commit, tag, remote URL of the repository, versions, machine, cores, memory,
#   JOBS), summary.json (via summarize.py, for the rings of this invocation only). Two invocations on different machines
#   (disjoint lists of rings) are combined by merge_summaries.py.
# Exit status: 0 only if the build (if needed), every ring in the list and the summary succeeded; otherwise non-zero.
set -uo pipefail
if [ $# -lt 2 ]; then echo "usage: run.sh REPO_ROOT WORKDIR [d ...]" >&2; exit 2; fi
R=$(cd "$1" && pwd) || exit 2
mkdir -p "$2" || exit 2
W=$(cd "$2" && pwd); shift 2
H=$(cd "$(dirname "$0")" && pwd)
CAP=${CAP:-86400}; JOBS=${JOBS:-1}; TIME_BIN=${TIME_BIN:-/usr/bin/time}
[ $# -eq 0 ] && set -- 73 57 19 69 14 33 41 11 37 29 7 6 17 21 13 3 2 5
for d in "$@"; do case "$d" in ''|*[!0-9]*) echo "bad ring '$d' (squarefree integer > 1 expected)" >&2; exit 2;; esac; done
case "$JOBS" in ''|0|*[!0-9]*) echo "JOBS must be a positive integer" >&2; exit 2;; esac
[ -x "$TIME_BIN" ] || { echo "GNU time not found at $TIME_BIN (set TIME_BIN)" >&2; exit 2; }
PC=$W/pc_build; O=$W/raw; mkdir -p "$O" "$H"
PROG=$H/progress
say() { echo "$(date -u +%FT%TZ) $*" >> "$PROG"; }
RC=0; rm -f "$H/summary.json"
# ---- build
if [ -n "${PERF_BIN:-}" ]; then B=$(readlink -f "$PERF_BIN")
else
  B=$PC/polyhedral_common/src_perfect/PERF_SerialPerfectComputation
  if [ ! -x "$B" ]; then
    say "START build"
    bash "$R/external/build.sh" "$PC" > "$H/build.log" 2>&1 || { RC=$?; say "FAILED build (exit $RC)"; say "FINAL: build failed"; exit $RC; }
    say "END build"
  fi
fi
[ -x "$B" ] || { say "FINAL: program $B missing"; exit 2; }
# ---- environment record
{
  echo "date_utc: $(date -u +%FT%TZ)"
  echo "commit: $(git -C "$R" rev-parse HEAD 2>/dev/null || echo unknown)"
  echo "tag: $(git -C "$R" describe --tags --exact-match 2>/dev/null || echo none)"
  echo "remote: $(git -C "$R" remote get-url origin 2>/dev/null | sed -E 's#//[^/@]*@#//#' || true)"
  echo "working_tree_modified: $(git -C "$R" status --porcelain --untracked-files=no 2>/dev/null | grep -q . && echo yes || echo no)"
  echo "polyhedral_common_commit: $(tr -d '[:space:]' < "$R/external/polyhedral_common/COMMIT" 2>/dev/null)"
  echo "program_sha256: $(sha256sum "$B" | cut -d' ' -f1)"
  echo "rings: $*"
  echo "jobs: $JOBS"
  echo "cap_s: $CAP"
  echo "kernel: $(uname -sr)"
  echo "cpu_model: $(grep -m1 'model name' /proc/cpuinfo | sed 's/.*: //')"
  echo "cores: $(nproc)"
  echo "memory_total_kb: $(awk '/MemTotal/ {print $2}' /proc/meminfo)"
  echo "compiler: $(${CXX:-g++} --version 2>/dev/null | head -1)"
  echo "python: $(python3 --version 2>&1)"
} > "$H/env.txt"
[ -f "$PC/env.txt" ] && cp "$PC/env.txt" "$H/build_env.txt"
# ---- rings
one() {
  d=$1
  [ -e "$O/d$d.done" ] && { echo "$(date -u +%FT%TZ) d=$d already done" >> "$PROG"; return; }
  rm -f "$O/d$d.exit"
  python3 -I "$H/gen_namelist.py" "$d" "$O" >> "$PROG" || { echo 2 > "$O/d$d.exit"; return; }
  echo "$(date -u +%FT%TZ) d=$d start (cap ${CAP}s)" >> "$PROG"
  ( cd "$O"; timeout "$CAP" "$TIME_BIN" -v -o "d$d.time" "$B" "d$d.nml" > "d$d.out" 2> "d$d.err"; echo $? > "d$d.exit" )
  echo "$(date -u +%FT%TZ) d=$d exit $(cat "$O/d$d.exit") $(grep -h 'Elapsed' "$O/d$d.time" 2>/dev/null)" >> "$PROG"
  [ "$(cat "$O/d$d.exit")" = 0 ] && touch "$O/d$d.done"
}
export -f one; export B O H CAP PROG TIME_BIN
printf '%s\n' "$@" | xargs -P "$JOBS" -I{} bash -c 'one {}'
for d in "$@"; do
  [ "$(cat "$O/d$d.exit" 2>/dev/null || echo 99)" = 0 ] || { RC=1; say "ring d=$d did not finish with exit status 0"; }
done
python3 -I "$H/summarize.py" "$O" "$H/summary.json" "$H/env.txt" "$@" > "$H/summarize.log" 2>&1 \
  || { SRC=$?; echo "summarize.py: a ring is not fine or summarize failed (exit $SRC), see summarize.log and summary.json" >&2; [ $RC -ne 0 ] || RC=$SRC; }
# replace absolute paths in the text files of this folder (build log, build environment, progress, summaries)
python3 -I - "$W" "$R" "${HOME:-/nonexistent}" "$H" <<'PYEOF'
import sys, os, glob, re
W, R, HM, H = sys.argv[1:5]
reps = sorted([(W, '<WORKDIR>'), (R, '<REPO_ROOT>'), (HM, '<HOME>'), (H, '<RUN_DIR>')], key=lambda x: -len(x[0]))
files = [H + '/' + n for n in ('build.log', 'build_env.txt', 'progress', 'env.txt', 'summary.json', 'summarize.log')]
for f in files:
    if os.path.isfile(f):
        s = open(f, errors='replace').read(); t = s
        for a, b in reps:
            if len(a) > 1:
                t = t.replace(a, b)
        t = re.sub(r'(?:^|(?<=[\s"\'=(,\[])|(?<=-[A-Za-z]))/(?:[\w.+-]+/)+', '<PATH>/', t, flags=re.M)   # any other absolute path: keep the last part
        if t != s:
            open(f, 'w').write(t)
PYEOF
say "FINAL: run.sh finished for d=$* exit $RC"; echo "FINAL: run.sh finished for d=$* exit $RC"
exit $RC
