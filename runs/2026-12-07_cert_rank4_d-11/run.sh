#!/bin/bash
# End-to-end regeneration and full check of the certificate for GL_4(O_K), K = Q(sqrt(-11)) (producer discriminant
# D = -11), rank 4, Voronoi degree 5, det character, from the start:
#   build of polyhedral_common (pinned) and of the perfect-form driver -> perfect-form library -> Voronoi enumeration
#   (cells of dimension 3..6) -> selection of cycle and cocycle (sparse_cert.py, exact; time-bounded support reduction,
#   not deterministic) -> certificate cells (restricted export) -> star shards -> Julia check (code/certificate).
# Notation: the checker uses d = -11 (option --expect 4,-11,det,5), the producer uses the discriminant D = -11
#   (arguments of vor_pipeline.py, perfect_library.py, sparse_cert.py; file names carry |D| = 11).
# Usage: run.sh REPO_ROOT WORKDIR [STEP]
#   REPO_ROOT  checkout of the repository (code/, external/); WORKDIR  work directory for all large files (created if
#   needed; not inside the repository's tracked files); STEP = build | library | enum | select | cells | stars | check
#   | all (default all).
#   all: runs the steps in order, skips a step whose logs/<step>.time records exit status 0 (restart = same command);
#   a named step is always re-run. FORCE=1 re-runs everything. Stops at the first failing step; the exit status of the
#   script is that of the failed step (or of summarize.py if it fails), 0 only if all steps and the summary succeeded.
#   The check step needs an empty or non-existing WORKDIR/check.work and stops with an error otherwise (nothing is
#   deleted by this script; remove the directory yourself before a fresh check).
#   Environment: JULIA (default julia on PATH); JOBS (worker processes of every step, unless the step's own variable
#   is set); ENUM_JOBS, LIB_JOBS, CELLS_JOBS, STARS_JOBS, CHECK_JOBS (defaults 2, 2, 2, 2, 2); ENUM_EXTRA (further
#   options of vor_pipeline.py); SHARDS (default 256, number of star shards); STARS_EXTRA (further options of
#   export_stars.py); DRIVER (path of an existing pc_perfect_facets binary: the build step is then skipped).
# Layout of WORKDIR: pc_build/ (build), lib/, pipe/ (enumeration), sel/ (selection), cert/ (certificate, star shards),
#   check.work/ (work directory of the checker).
# Outputs in this folder: progress (UTC time stamps; last line FINAL: ...), env.txt, logs/<step>.{log,time,mem.json},
#   sel_N4_D11_det5.json and the selection summaries (selection file stored if smaller than 1 MB), check_summary.json,
#   summary.json (via summarize.py). Absolute paths in these files are replaced by <WORKDIR> and <REPO_ROOT>.
# Needs network for the build (github.com, gitlab.com) and the system packages of external/install_deps.sh,
#   python-flint, numpy, scipy (code/bottomup/requirements.txt); Julia with the packages of
#   code/certificate instantiated (julia --project=code/certificate -e 'using Pkg; Pkg.instantiate()').
# Checks inside: every step's exit status; the enumeration and library files must exist after their steps; the
#   selection is verified from a fresh read of the enumeration output (sparse_cert.py --verify-selection); the checker
#   is called with --expect 4,-11,det,5 and its verdict, the expected ring and all exit codes enter summary.json.
set -uo pipefail
if [ $# -lt 2 ]; then echo "usage: run.sh REPO_ROOT WORKDIR [STEP]" >&2; exit 2; fi
R=$(cd "$1" && pwd) || exit 2
mkdir -p "$2" || exit 2
W=$(cd "$2" && pwd); STEP=${3:-all}; HERE=$(cd "$(dirname "$0")" && pwd)
JULIA=${JULIA:-julia}
ENUM_JOBS=${ENUM_JOBS:-${JOBS:-2}}; LIB_JOBS=${LIB_JOBS:-${JOBS:-2}}; CELLS_JOBS=${CELLS_JOBS:-${JOBS:-2}}
STARS_JOBS=${STARS_JOBS:-${JOBS:-2}}; CHECK_JOBS=${CHECK_JOBS:-${JOBS:-2}}
SHARDS=${SHARDS:-256}; ENUM_EXTRA=${ENUM_EXTRA:-}; STARS_EXTRA=${STARS_EXTRA:-}
DP=-11; DA=11; DCHK=-11
PIPE=$W/pipe; LIBD=$W/lib; SELD=$W/sel; CD=$W/cert; PC=$W/pc_build; CW=$W/check.work
BIN=${DRIVER:-$PC/pc_perfect_facets}
B=$R/code/bottomup
J=$PIPE/vor_N4_D${DA}_dim3-6.json; LIB=$LIBD/lib_N4_D${DA}.json; SEL=$SELD/sel_N4_D${DA}_det5.json
C=$CD/cert_N4_D${DA}_det5.json.gz; CS=$CD/cert_N4_D${DA}_det5_stars.json.gz
ALL="build library enum select cells stars check"
case "$STEP" in all|build|library|enum|select|cells|stars|check) ;; *) echo "unknown step $STEP" >&2; exit 2;; esac
mkdir -p "$PIPE" "$LIBD" "$SELD" "$CD" "$HERE/logs"
PROG=$HERE/progress
say() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" >> "$PROG"; }
timed() { # name cmd... : wall seconds + exit status -> logs/<name>.time; peak memory of the process tree -> logs/<name>.mem.json
  local n=$1; shift; local t0; t0=$(date +%s.%N); say "START $n"
  "$@" > "$HERE/logs/$n.log" 2>&1 & local p=$!
  python3 -I "$HERE/memwatch.py" $p "$HERE/logs/$n.mem.json" & local w=$!
  local rc=0; wait $p || rc=$?; wait $w
  awk -v a="$t0" -v b="$(date +%s.%N)" -v rc="$rc" 'BEGIN { printf "%.2f %d\n", b - a, rc }' > "$HERE/logs/$n.time"
  say "END $n exit $rc"; return $rc
}
done_ok() { [ "${FORCE:-0}" != 1 ] && [ -f "$HERE/logs/$1.time" ] && [ "$(awk '{print $2}' "$HERE/logs/$1.time")" = 0 ]; }
check_dir_empty() { [ ! -e "$CW" ] || { [ -d "$CW" ] && [ -z "$(ls -A "$CW" 2>/dev/null)" ]; }; }
write_env() {
  {
    echo "date_utc: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "commit: $(git -C "$R" rev-parse HEAD 2>/dev/null || echo unknown)"
    echo "tag: $(git -C "$R" describe --tags --exact-match 2>/dev/null || echo none)"
    echo "remote: $(git -C "$R" remote get-url origin 2>/dev/null | sed -E 's#//[^/@]*@#//#' || true)"
    echo "working_tree_modified: $(git -C "$R" status --porcelain --untracked-files=no 2>/dev/null | grep -q . && echo yes || echo no)"
    echo "polyhedral_common_commit: $(tr -d '[:space:]' < "$R/external/polyhedral_common/COMMIT" 2>/dev/null)"
    echo "step: $STEP"
    echo "jobs: enum=$ENUM_JOBS library=$LIB_JOBS cells=$CELLS_JOBS stars=$STARS_JOBS check=$CHECK_JOBS shards=$SHARDS"
    echo "kernel: $(uname -sr)"
    echo "cpu_model: $(grep -m1 'model name' /proc/cpuinfo | sed 's/.*: //')"
    echo "cores: $(nproc)"
    echo "memory_total_kb: $(awk '/MemTotal/ {print $2}' /proc/meminfo)"
    echo "python: $(python3 --version 2>&1)"
    python3 -c "import flint, numpy, scipy; print('python_packages: python-flint', flint.__version__, 'numpy', numpy.__version__, 'scipy', scipy.__version__)" 2>&1 || true
    echo "compiler: $(${CXX:-g++} --version 2>/dev/null | head -1)"
    echo "julia: $("$JULIA" --version 2>&1 | head -1)"
    [ -x "$BIN" ] && echo "driver_sha256: $(sha256sum "$BIN" | cut -d' ' -f1)"
  } > "$HERE/env.txt"
  [ -f "$PC/env.txt" ] && cp "$PC/env.txt" "$HERE/build_env.txt"
}
sanitize() { # replace absolute paths in the text files of this folder
  python3 -I - "$W" "$R" "${HOME:-/nonexistent}" "$HERE" <<'PYEOF'
import sys, os, glob, re
W, R, HM, H = sys.argv[1:5]
reps = sorted([(W, '<WORKDIR>'), (R, '<REPO_ROOT>'), (HM, '<HOME>'), (H, '<RUN_DIR>')], key=lambda x: -len(x[0]))
files = glob.glob(H + '/logs/*') + [H + '/progress', H + '/env.txt', H + '/build_env.txt', H + '/check_summary.json']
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
}
build_all() { bash "$R/external/build.sh" "$PC" && bash "$B/pc_driver/build.sh" "$PC" "$BIN"; }
step_build()   { timed build build_all; }
library_all() { # the restartable split of 'perfect_library.py build': driver, verification (LIB_JOBS workers), assembly, check
  cd "$B" || return 2
  local t=$SECONDS
  python3 perfect_library.py driver 4 $DP "$BIN" "$LIBD/work" || return $?
  echo "SUBSTEP driver $((SECONDS - t))s"; t=$SECONDS
  python3 perfect_library.py verify 4 $DP "$LIBD/work" --jobs "$LIB_JOBS" || return $?
  echo "SUBSTEP verify $((SECONDS - t))s"; t=$SECONDS
  python3 perfect_library.py assemble 4 $DP "$LIBD/work" "$LIB" || return $?
  python3 perfect_library.py check "$LIB" || return $?
  echo "SUBSTEP assemble_check $((SECONDS - t))s"
  test -s "$LIB"
}
step_library() { timed library library_all; }
step_enum()    { ( cd "$B" && timed enum bash -c "python3 vor_pipeline.py $DP '$PIPE' $ENUM_JOBS $ENUM_EXTRA && test -s '$J'" ); }
select_all() { # exact sparse selection of z and phi (restricted to 5-cells of plane rank >= 3), then verification
  cd "$B" || return 2
  local t=$SECONDS
  python3 sparse_cert.py "$J" $DP 5 --plane-ranks "$SELD/plane_ranks.json" || return $?
  echo "SUBSTEP plane_ranks $((SECONDS - t))s"; t=$SECONDS
  python3 sparse_cert.py "$J" det 5 --out "$SEL" --summary "$SELD/sel_summary.json" \
    --restrict "$SELD/plane_ranks.json" 3 --bias 1000 --time-reduce 600 || return $?
  echo "SUBSTEP selection $((SECONDS - t))s"; t=$SECONDS
  python3 sparse_cert.py --verify-selection "$J" "$SEL" --summary "$SELD/verify_summary.json" || return $?
  echo "SUBSTEP verification $((SECONDS - t))s"
}
step_select()  {
  timed select select_all || return $?
  if [ "$(stat -c %s "$SEL")" -lt 1000000 ]; then cp "$SEL" "$HERE/"; else say "selection file larger than 1 MB: not copied (sha256 in summary.json)"; fi
  cp "$SELD/sel_summary.json" "$SELD/verify_summary.json" "$HERE/"
}
step_cells()   { ( cd "$B" && timed cells python3 export_cells.py "$J" --restricted --jobs "$CELLS_JOBS" --cert det 5 "$C" --cert-select "$SEL" ); }
step_stars()   { ( cd "$B" && timed stars python3 export_stars.py "$C" "$CS" --library "$LIB" --shards "$SHARDS" --jobs "$STARS_JOBS" \
                    --stats "$CD/stars_stats.json" --progress "$HERE/logs/stars.progress" $STARS_EXTRA ); }
step_check()   {
  check_dir_empty || { echo "ERROR: $CW exists and is not empty; remove it for a fresh check" >&2; return 2; }
  rm -f "$HERE/check_summary.json"; mkdir -p "$CW"
  timed check "$JULIA" --project="$R/code/certificate" "$R/code/certificate/src/VoronoiCert.jl" "$CS" \
    --expect 4,$DCHK,det,5 --jobs "$CHECK_JOBS" --work "$CW" --summary "$HERE/check_summary.json"
}
if [ "$STEP" = all ]; then STEPS=$ALL; else STEPS=$STEP; fi
RC=0; rm -f "$HERE/summary.json"
write_env
# a fresh check is refused before any work is done if its work directory is in use
for s in $STEPS; do
  if [ "$s" = check ] && ! { [ "$STEP" = all ] && done_ok check; } && ! check_dir_empty; then
    echo "ERROR: $CW exists and is not empty; remove it for a fresh check" >&2
    say "FAILED preflight: check work directory not empty"; rm -f "$HERE/check_summary.json"; exit 2
  fi
done
for s in $STEPS; do
  if [ "$STEP" = all ] && done_ok "$s"; then say "SKIP $s (done)"; continue; fi
  if [ "$s" = build ] && [ -x "$BIN" ] && [ "$STEP" = all ] && [ "${FORCE:-0}" != 1 ]; then
    say "SKIP build (driver binary exists)"; echo "0 0" > "$HERE/logs/build.time"; continue
  fi
  rm -f "$HERE/logs/$s.time"; later=0   # results of this and of all later steps are stale once a step is re-run
  for x in $ALL; do [ "$later" = 1 ] && rm -f "$HERE/logs/$x.time"; [ "$x" = "$s" ] && later=1; done
  "step_$s" || { RC=$?; say "FAILED $s (exit $RC)"; break; }
done
F="FINAL:"
for s in $ALL; do
  if [ -f "$HERE/logs/$s.time" ]; then F="$F $s=exit$(awk '{print $2}' "$HERE/logs/$s.time")($(awk '{printf "%.0f", $1}' "$HERE/logs/$s.time")s)"; else F="$F $s=notrun"; fi
done
say "$F"; echo "$F"
sanitize
STRICT=""; [ "$STEP" = all ] && STRICT=strict   # a full run must end with verdict PASS; a single step need not
python3 -I "$HERE/summarize.py" "$HERE" "$W" "$DCHK" "$DP" $STRICT > "$HERE/logs/summarize.log" 2>&1 \
  || { SRC=$?; echo "summarize.py: verdict not PASS or failure (exit $SRC), see logs/summarize.log and summary.json" >&2; [ $RC -ne 0 ] || RC=$SRC; }
exit $RC
