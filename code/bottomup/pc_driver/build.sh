#!/usr/bin/env bash
# build.sh -- compile pc_perfect_facets against an already built polyhedral_common checkout.
# Usage: code/bottomup/pc_driver/build.sh [PC_BUILD_DIR] [OUT_BINARY]
#   PC_BUILD_DIR: the directory written by external/build.sh (default: <repo>/.scratch/pc_build); it must contain
#                 polyhedral_common/ (at the pinned commit) and deps/{eigen,bliss,nauty-install}.
#   OUT_BINARY:   default PC_BUILD_DIR/pc_perfect_facets
# Environment overrides (optional; defaults = system paths of Debian/Ubuntu, unchanged behaviour):
#   GMP_INCDIR (/usr/include), BOOST_INCDIR (/usr/include), GMP_CXX_LINK ("-lgmp -lgmpxx"),
#   BOOST_LINK ("-lboost_serialization"), MPI_LINK_CPP ("-lboost_mpi"),
#   MPI_CFLAGS / MPI_LIBS (flags of the MPI installation, e.g. from `mpicxx --showme:compile|link`; default:
#   `pkg-config --cflags|--libs ompi`), EXTRA_CXXFLAGS (e.g. -DDEBUG_ADJACENCY_SCHEME: upstream's own progress
#   output on stderr; default empty), OUT (output binary; same as the second argument, which takes precedence).
# Uses the include paths, flags and libraries of upstream's src_perfect/Makefile (same environment as
# external/build.sh); compiles only our source file, nothing upstream is modified.  About 2-3 minutes.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)"
BUILD="${1:-$ROOT/.scratch/pc_build}"
BUILD="$(cd "$BUILD" && pwd)"
OUT="${2:-${OUT:-$BUILD/pc_perfect_facets}}"
GMP_INCDIR="${GMP_INCDIR:-/usr/include}"; BOOST_INCDIR="${BOOST_INCDIR:-/usr/include}"
GMP_CXX_LINK="${GMP_CXX_LINK:--lgmp -lgmpxx}"; BOOST_LINK="${BOOST_LINK:--lboost_serialization}"
MPI_LINK_CPP="${MPI_LINK_CPP:--lboost_mpi}"
MPI_CFLAGS="${MPI_CFLAGS-$(pkg-config --cflags ompi)}"; MPI_LIBS="${MPI_LIBS-$(pkg-config --libs ompi)}"
EXTRA_CXXFLAGS="${EXTRA_CXXFLAGS:-}"
SRC="$BUILD/polyhedral_common"
DEPS="$BUILD/deps"
PIN="$(tr -d '[:space:]' < "$ROOT/external/polyhedral_common/COMMIT")"
GOT="$(git -C "$SRC" rev-parse HEAD)"
[ "$GOT" = "$PIN" ] || { echo "ERROR: $SRC is at $GOT, pin is $PIN" >&2; exit 1; }
P="$SRC/src_perfect"
INC=""
for d in src_basic src_number src_matrix src_comb src_graph src_group src_latt src_poly permutalib/src \
         src_lorentzian src_short src_isotropy src_dualdesc src_enum_schemes src_polydecomp src_sparse_solver; do
  INC="$INC -I$SRC/$d"
done
# upstream's src_basic etc. are symlinks/dirs inside src_perfect's parent; the Makefile uses ../<dir> from src_perfect
for d in sparse-map/include/tsl robin-map/include/tsl hopscotch-map/include/tsl; do
  INC="$INC -I$SRC/basic_common_cpp/$d"
done
# shellcheck disable=SC2086
g++ -std=c++20 -O3 -DGMP_POOL $EXTRA_CXXFLAGS -I"$P" $INC -I"$GMP_INCDIR" -I"$BOOST_INCDIR" -I"$DEPS/bliss/src" -isystem "$DEPS/eigen" \
    -I"$DEPS/nauty-install/include" $MPI_CFLAGS \
    "$HERE/pc_perfect_facets.cpp" -o "$OUT" \
    -lm $GMP_CXX_LINK -pthread -L"$DEPS/bliss/build" -lbliss -Wl,-rpath,"$DEPS/bliss/build" \
    $BOOST_LINK "$DEPS/nauty-install/lib/libnauty.a" $MPI_LIBS $MPI_LINK_CPP
echo "OK: $OUT"
{
  echo "polyhedral_common commit: $GOT"
  echo "compiler: $(g++ --version | head -1)"
  echo "extra cxxflags: $EXTRA_CXXFLAGS"
  echo "binary sha256: $(sha256sum "$OUT" | cut -d' ' -f1)"
} > "$OUT.env.txt"
