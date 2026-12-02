#!/bin/sh
# Builds the solver libraries that the bindings load, at the versions the
# bindings expect. Installs the libraries and their headers.
#
#   scripts/install-solvers.sh [--prefix DIR] [scs] [osqp] [clarabel]
#
# If you name no solver, the script installs all three. The default prefix
# is /usr/local. If the prefix is not writable, the install step uses doas,
# or sudo when there is no doas.
#
# The script needs cc, make, cmake and curl. SCS also needs BLAS and LAPACK.
# Clarabel also needs git and cargo. It compiles its own OpenBLAS and takes
# several minutes.
#
# The libraries do not depend on the processor of the machine that builds
# them. You can copy them to a different machine of the same architecture.
#
# The bindings open libscsdir.so, libosqp.so and libclarabel_c.so by name.
# Thus the loader must search the lib directory of the prefix. It usually
# searches /usr/local/lib after ldconfig. For a different prefix, set
# LD_LIBRARY_PATH to its lib directory. Also set CPATH to its include
# directory, for the struct layout tests.
set -eu

SCS_VERSION=3.3.2
OSQP_VERSION=1.0.0
CLARABEL_VERSION=0.11.1

prefix=/usr/local
solvers=
while [ $# -gt 0 ]; do
  case "$1" in
    --prefix) prefix=$2; shift 2 ;;
    scs | osqp | clarabel) solvers="$solvers $1"; shift ;;
    *) echo "usage: $0 [--prefix DIR] [scs] [osqp] [clarabel]" >&2; exit 2 ;;
  esac
done
[ -n "$solvers" ] || solvers="scs osqp clarabel"

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

mkdir -p "$prefix" 2>/dev/null || true
if [ -w "$prefix" ]; then
  as_root=
elif command -v doas >/dev/null 2>&1; then
  as_root=doas
else
  as_root=sudo
fi

fetch() { # repository, tag, directory
  mkdir -p "$3"
  curl -fsSL "https://github.com/$1/archive/refs/tags/$2.tar.gz" | tar xz -C "$3" --strip-components=1
}

for solver in $solvers; do
  case "$solver" in
    scs)
      echo "SCS $SCS_VERSION -> $prefix"
      fetch cvxgrp/scs "$SCS_VERSION" "$work/scs"
      # Without -march=native, which the makefile has by default.
      make -C "$work/scs" -j4 OPT="-O3 -fno-math-errno" out/libscsdir.so >"$work/scs.log" 2>&1 || { tail -20 "$work/scs.log"; exit 1; }
      $as_root mkdir -p "$prefix/lib" "$prefix/include/scs"
      $as_root cp -P "$work"/scs/out/libscsdir.so* "$prefix/lib/"
      $as_root cp "$work"/scs/include/*.h "$prefix/include/scs/"
      ;;
    osqp)
      echo "OSQP $OSQP_VERSION -> $prefix"
      fetch osqp/osqp "v$OSQP_VERSION" "$work/osqp"
      {
        cmake -S "$work/osqp" -B "$work/osqp/build" -DCMAKE_BUILD_TYPE=Release \
          -DCMAKE_INSTALL_PREFIX="$prefix" -DOSQP_BUILD_STATIC_LIB=OFF -DOSQP_BUILD_DEMO_EXE=OFF
        cmake --build "$work/osqp/build" -j4
      } >"$work/osqp.log" 2>&1 || { tail -20 "$work/osqp.log"; exit 1; }
      $as_root cmake --install "$work/osqp/build" >/dev/null
      ;;
    clarabel)
      # The C interface, with the solver itself as a submodule. Built with
      # semidefinite support, which the bindings' structs assume.
      echo "Clarabel $CLARABEL_VERSION -> $prefix"
      {
        git clone --depth 1 --branch "v$CLARABEL_VERSION" --recurse-submodules --shallow-submodules \
          https://github.com/oxfordcontrol/Clarabel.cpp "$work/clarabel"
        OPENBLAS_DYNAMIC_ARCH=1 cargo build --release --manifest-path "$work/clarabel/rust_wrapper/Cargo.toml" \
          --features sdp,clarabel/sdp-openblas
      } >"$work/clarabel.log" 2>&1 || { tail -20 "$work/clarabel.log"; exit 1; }
      $as_root mkdir -p "$prefix/lib" "$prefix/include/clarabel"
      $as_root cp "$work/clarabel/rust_wrapper/target/release/libclarabel_c.so" "$prefix/lib/"
      $as_root cp -R "$work/clarabel/include/clarabel.h" "$work/clarabel/include/c" "$prefix/include/clarabel/"
      ;;
  esac
done

if [ -n "$as_root" ] || [ "$(id -u)" = 0 ]; then $as_root ldconfig; fi
echo "done"
