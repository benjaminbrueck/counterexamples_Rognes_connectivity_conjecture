#!/usr/bin/env bash
# build.sh -- build the perfect-form / Voronoi-complex program of polyhedral_common at the pinned commit.
#
# Usage:  external/build.sh [BUILD_DIR]        (default: <repo root>/.scratch/pc_build)
# Needs (see install_deps.sh): g++ (C++20), make, cmake (for bliss), autotools, git, GMP, Boost
#   (serialization, mpi), OpenMPI, pkg-config; network access to github.com and gitlab.com.
# Output: BUILD_DIR/polyhedral_common/src_perfect/PERF_SerialPerfectComputation
#         BUILD_DIR/env.txt (commit, submodule hashes, compiler and library versions)
#         BUILD_DIR/deps/{eigen,bliss,nauty-install}
# The pinned commit is read from external/polyhedral_common/COMMIT.
# Method: upstream's legacy Makefile in src_perfect/ (the top-level CMakeLists.txt requires cmake >= 3.30).
#   Only PERF_SerialPerfectComputation is built (make PROGRAM=...); other programs: see README.md.
# Environment overrides (all optional; defaults = Debian/Ubuntu system paths, as before):
#   GMP_INCDIR (/usr/include), GMP_CXX_LINK ("-lgmp -lgmpxx"), BOOST_INCDIR (/usr/include),
#   BOOST_LINK ("-lboost_serialization"), MPI_LINK_CPP ("-lboost_mpi"): passed to upstream's Makefile as they are
#     (for non-system libraries put -L<dir> -Wl,-rpath,<dir> into the *_LINK variables).
#   MPI_CFLAGS, MPI_LIBS: compiler / linker flags of the MPI installation (e.g. from `mpicxx --showme:compile`
#     and `mpicxx --showme:link`). Upstream's Makefile calls `pkg-config --cflags|--libs ompi`; if either variable is
#     set, a small pkg-config wrapper in BUILD_DIR/shim answers the `ompi` queries from them (other queries are
#     passed to the real pkg-config, if any). Unset: the system pkg-config is used.
#   NAUTY_CONFIGURE_FLAGS: extra arguments for nauty's ./configure (e.g. --enable-generic: without it nauty is
#     compiled with -march=native of the build machine).
#   JOBS (4), POLYHEDRAL_COMMON_URL.
# Idempotent: re-running reuses existing clones and finished builds. The upstream sources are not modified.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
BUILD="${1:-$ROOT/.scratch/pc_build}"
mkdir -p "$BUILD"; BUILD="$(cd "$BUILD" && pwd)"
COMMIT="$(tr -d '[:space:]' < "$HERE/polyhedral_common/COMMIT")"
UPSTREAM="${POLYHEDRAL_COMMON_URL:-https://github.com/MathieuDutSik/polyhedral_common}"
JOBS="${JOBS:-4}"

# Pinned dependencies (as used by upstream's docker_files/docker_complete/Dockerfile; hashes recorded here).
EIGEN_TAG=3.3.9;          EIGEN_HASH=0fd6b4f71dd85b2009ee4d1aeb296e2c11fc9d68
BLISS_HASH=7243a3b68eae6e2e1c43cbec0db4fdd865726695      # github.com/MathieuDutSik/bliss
NAUTY_BRANCH=traces-grpsize-factors
NAUTY_HASH=cb9dc822f9d1aa3a02b1dcb7a18dd9609d838b1e      # github.com/MathieuDutSik/nauty

DEPS="$BUILD/deps"; mkdir -p "$DEPS"
check_hash() { # dir expected
  local got; got="$(git -C "$1" rev-parse HEAD)"
  [ "$got" = "$2" ] || { echo "ERROR: $1 is at $got, expected $2" >&2; exit 1; }
}

# --- Eigen 3.3.9 (header only)
if [ ! -d "$DEPS/eigen" ]; then
  git clone --depth 1 --branch "$EIGEN_TAG" https://gitlab.com/libeigen/eigen.git "$DEPS/eigen"
fi
check_hash "$DEPS/eigen" "$EIGEN_HASH"

# --- bliss
if [ ! -d "$DEPS/bliss" ]; then
  git clone https://github.com/MathieuDutSik/bliss "$DEPS/bliss"
  git -C "$DEPS/bliss" checkout -q "$BLISS_HASH"
fi
check_hash "$DEPS/bliss" "$BLISS_HASH"
if [ ! -f "$DEPS/bliss/build/libbliss.so" ]; then
  cmake -S "$DEPS/bliss" -B "$DEPS/bliss/build"
  cmake --build "$DEPS/bliss/build" -j"$JOBS"
fi

# --- nauty / Traces (branch with exact group-order factors)
if [ ! -d "$DEPS/nauty" ]; then
  git clone --branch "$NAUTY_BRANCH" https://github.com/MathieuDutSik/nauty "$DEPS/nauty"
  git -C "$DEPS/nauty" checkout -q "$NAUTY_HASH"
fi
check_hash "$DEPS/nauty" "$NAUTY_HASH"
if [ ! -f "$DEPS/nauty-install/lib/libnauty.a" ]; then
  # shellcheck disable=SC2086
  (cd "$DEPS/nauty" && ./configure --prefix="$DEPS/nauty-install" ${NAUTY_CONFIGURE_FLAGS:-} && make -j"$JOBS" && make install)
fi

# --- polyhedral_common at the pin
SRC="$BUILD/polyhedral_common"
if [ ! -d "$SRC/.git" ]; then
  git clone "$UPSTREAM" "$SRC"
fi
git -C "$SRC" fetch -q origin 2>/dev/null || true
git -C "$SRC" checkout -q "$COMMIT"
git -C "$SRC" submodule update --init --recursive
check_hash "$SRC" "$COMMIT"

# --- build (environment variables read by the upstream Makefile)
export GMP_INCDIR="${GMP_INCDIR:-/usr/include}" GMP_CXX_LINK="${GMP_CXX_LINK:--lgmp -lgmpxx}"
export BOOST_INCDIR="${BOOST_INCDIR:-/usr/include}" BOOST_LINK="${BOOST_LINK:--lboost_serialization}"
export MPI_LINK_CPP="${MPI_LINK_CPP:--lboost_mpi}"
if [ -n "${MPI_CFLAGS:-}${MPI_LIBS:-}" ]; then
  mkdir -p "$BUILD/shim"
  REALPK="$(command -v pkg-config || true)"
  cat > "$BUILD/shim/pkg-config" <<SHIM
#!/usr/bin/env bash
# answers 'pkg-config --cflags ompi' / '--libs ompi' from MPI_CFLAGS / MPI_LIBS; everything else goes to the real one
args=" \$* "
case "\$args" in
  *" ompi "*" --cflags "*|*" --cflags "*" ompi "*) echo '${MPI_CFLAGS:-}'; exit 0 ;;
  *" ompi "*" --libs "*|*" --libs "*" ompi "*) echo '${MPI_LIBS:-}'; exit 0 ;;
esac
[ -n "$REALPK" ] && exec "$REALPK" "\$@"
exit 1
SHIM
  chmod +x "$BUILD/shim/pkg-config"
  export PATH="$BUILD/shim:$PATH"
fi
export EIGEN_PATH="$DEPS/eigen"
export LIBBLISS_INCDIR="$DEPS/bliss/src"
export LIBBLISS_LINK="-L$DEPS/bliss/build -lbliss -Wl,-rpath,$DEPS/bliss/build"
export NAUTY_INCLUDE="-I$DEPS/nauty-install/include" NAUTY_LINK="$DEPS/nauty-install/lib/libnauty.a"
T0=$(date +%s)
( cd "$SRC/src_perfect" && make -j"$JOBS" PROGRAM=PERF_SerialPerfectComputation PERF_SerialPerfectComputation )
T1=$(date +%s)
BIN="$SRC/src_perfect/PERF_SerialPerfectComputation"
[ -x "$BIN" ] || { echo "ERROR: binary not produced" >&2; exit 1; }

# --- env.txt
{
  echo "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "polyhedral_common commit: $(git -C "$SRC" rev-parse HEAD)"
  echo "submodules:"; git -C "$SRC" submodule status --recursive | sed 's/^/  /'
  echo "eigen: $EIGEN_TAG $(git -C "$DEPS/eigen" rev-parse HEAD)"
  echo "bliss: $(git -C "$DEPS/bliss" rev-parse HEAD)"
  echo "nauty: $NAUTY_BRANCH $(git -C "$DEPS/nauty" rev-parse HEAD)"
  echo "compiler: $(g++ --version | head -1)"
  echo "cmake: $(cmake --version | head -1)"
  echo "make: $(make --version | head -1)"
  echo "overrides: GMP_INCDIR=$GMP_INCDIR GMP_CXX_LINK=$GMP_CXX_LINK BOOST_INCDIR=$BOOST_INCDIR BOOST_LINK=$BOOST_LINK MPI_LINK_CPP=$MPI_LINK_CPP MPI_CFLAGS=${MPI_CFLAGS:-} MPI_LIBS=${MPI_LIBS:-} NAUTY_CONFIGURE_FLAGS=${NAUTY_CONFIGURE_FLAGS:-}"
  echo "gmp: $(dpkg-query -W -f='${Version}' libgmp-dev 2>/dev/null || echo unknown)"
  echo "boost: $(dpkg-query -W -f='${Version}' libboost-dev 2>/dev/null || echo unknown)"
  echo "boost-serialization: $(dpkg-query -W -f='${Version}' libboost-serialization-dev 2>/dev/null || echo unknown)"
  echo "boost-mpi: $(dpkg-query -W -f='${Version}' libboost-mpi-dev 2>/dev/null || echo unknown)"
  echo "openmpi: $(dpkg-query -W -f='${Version}' libopenmpi-dev 2>/dev/null || echo unknown)"
  echo "flint (not linked in this build): $(dpkg-query -W -f='${Version}' libflint-dev 2>/dev/null || echo not installed)"
  echo "os: $(. /etc/os-release && echo "$PRETTY_NAME") kernel $(uname -r)"
  echo "nproc: $(nproc)  jobs: $JOBS"
  echo "build wall time of the program (s): $((T1-T0))"
  echo "binary: $BIN"
  echo "binary sha256: $(sha256sum "$BIN" | cut -d' ' -f1)"
} > "$BUILD/env.txt"
echo "OK: $BIN"
