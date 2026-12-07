#!/usr/bin/env bash
# Install the system packages needed to build the polyhedral_common perfect-form programs
# (Ubuntu 24.04 package names; needs root or sudo). Not installed here: Eigen 3.3.9, bliss, nauty;
# build.sh fetches and builds those into the build directory.
set -euo pipefail
SUDO=""; [ "$(id -u)" -ne 0 ] && SUDO="sudo"
$SUDO apt-get update
$SUDO apt-get install -y --no-install-recommends \
  ca-certificates git make cmake pkg-config autoconf automake libtool g++ file bc \
  libgmp-dev libboost-dev libboost-serialization-dev libboost-mpi-dev \
  openmpi-bin libopenmpi-dev libflint-dev
