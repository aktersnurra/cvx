#!/bin/sh
# Builds the Lean model, runs the proof gate, smoke-tests the oracle, and runs
# the differential test of the OCaml type checker against the oracle.
# Exits 0 only if every step passes.
set -eu
cd "$(dirname "$0")"

lake build CvxSpec oracle

proofs=CvxSpec/CurvatureProofs.lean
if grep -nE 'sorry|axiom|native_decide|unsafe|implemented_by|@\[extern' "$proofs"; then
  echo "gate: forbidden construct in $proofs" >&2
  exit 1
fi

# Every statement has an `example` in the check file.
for s in $(sed -n 's/^def \([A-Za-z]*\) : Prop :=.*/\1/p' CvxSpec/Curvature.lean); do
  grep -q "^example : $s := " CvxSpec/Check.lean || {
    echo "gate: statement $s has no proof in Check.lean" >&2
    exit 1
  }
done

# The check file compiles, and no proof depends on an unexpected axiom.
out=$(lake env lean CvxSpec/Check.lean)
bad=$(printf '%s\n' "$out" | tr ',[]' '\n\n\n' | tr -d ' ' \
  | grep -vE "^$|dependsonaxioms|doesnotdependonanyaxioms|^propext$|^Classical\.choice$|^Quot\.sound$" || true)
if [ -n "$bad" ]; then
  echo "gate: unexpected axioms:" >&2
  printf '%s\n' "$out" >&2
  exit 1
fi

# Oracle smoke test: accept, reject, type error, malformed input.
got=$(printf '%s\n' \
  'leaf' \
  'sub app convex nonmono leaf leaf' \
  'sub leaf app convex nonmono leaf' \
  'add app concave incr leaf app convex nonmono leaf' \
  'app convex nonmono app convex nonmono leaf' \
  'app convex incr app convex nonmono leaf' \
  'bogus' | .lake/build/bin/oracle)
want='yes,yes affine 1 1
yes,no convex 1 0
no,yes concave 0 1
no,no unknown 0 0
error unknown 0 0
yes,no convex 1 0
parse-error'
if [ "$got" != "$want" ]; then
  echo "oracle: unexpected output:" >&2
  printf '%s\n' "$got" >&2
  exit 1
fi

# Differential test: OCaml type checker against the oracle.
oracle=$(pwd)/.lake/build/bin/oracle
# The OCaml side is the real interface of the library, read from cvx.cmi.
(cd .. && dune build ./test/cvx/curvature_bridge.exe \
  && ./_build/default/test/cvx/curvature_bridge.exe "$oracle" \
       _build/default/lib/cvx/.cvx.objs/byte)

echo "verify: ok"
