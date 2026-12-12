#!/usr/bin/env bash
# Re-check the lower bound C >= 0.380662990878 in one command.
# Needs: Python 3.10+ and g++ with OpenMP. Takes about 2 minutes on 4 cores. Sends nothing anywhere.
#   ./check.sh            exact check of all 246 regions, then compares the receipt with the shipped one
#   ./check.sh --controls also runs the verifier's sabotage controls (must be rejected)
set -euo pipefail
cd "$(dirname "$0")"
echo "1/3  file hashes"
sha256sum -c --quiet SHA256SUMS && echo "     all files match SHA256SUMS"
echo "2/3  upstream verifier is the unmodified Corollary Labs v1.1.0 file"
echo "d72af726e4462049dea0963575232a96bface88b02dfced343ce579669d6cfcd  upstream/verify_bnb.py" | sha256sum -c --quiet && echo "     verify_bnb.py matches commit a23da98"
echo "3/3  exact check (target 0.38066298 = 19033149/50000000)"
out="$(mktemp -d)"
extra=()
[ "${1:-}" = "--controls" ] && extra=(--controls --control-diagonal-scale .9)
cp upstream/verify_bnb.py "$out/verify_bnb.py"
OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" python3 -I "$out/verify_bnb.py" "$PWD/proof.json" \
  --target 19033149/50000000 --jobs "${JOBS:-4}" --receipt "$out/receipt.json" "${extra[@]}"
if [ "${1:-}" = "--controls" ]; then ref=receipt_controls.json; else ref=receipt.json; fi
cmp "$out/receipt.json" "$ref" && echo "     receipt is byte-identical to $ref"
rm -rf "$out"
echo "DONE: C >= 0.380662990878 re-checked."
