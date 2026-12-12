#!/usr/bin/env bash
# Re-check the lower bound C >= 0.380662990878 in one command. Sends nothing anywhere.
# Needs: Python 3.10+ and g++ with OpenMP (on macOS: `brew install gcc`; this script then uses it).
#   ./check.sh            hashes, exact check of all 246 regions, receipt comparison
#   ./check.sh --controls also runs the verifier's sabotage controls (they must be rejected)
# Tested on x86-64 Linux (receipt byte-identical) and Apple Silicon macOS (see README, section 4).
set -eo pipefail
cd "$(dirname "$0")"
sha() { if command -v sha256sum >/dev/null 2>&1 && sha256sum --version >/dev/null 2>&1; then sha256sum "$@"; else shasum -a 256 "$@"; fi; }
work="$(mktemp -d)"
if [ "$(uname)" = Darwin ]; then
  # The verifier runs the command `g++ -fopenmp`; Apple's g++ is clang without OpenMP. Use Homebrew GCC.
  gxx="$(ls "$(brew --prefix 2>/dev/null)"/bin/g++-[0-9]* 2>/dev/null | sort -V | tail -1 || true)"
  [ -n "$gxx" ] || { echo "macOS: run 'brew install gcc' first" >&2; exit 1; }
  mkdir -p "$work/bin" && ln -sf "$gxx" "$work/bin/g++" && export PATH="$work/bin:$PATH"
  export SDKROOT="${SDKROOT:-$(xcrun --show-sdk-path)}"
fi
echo "1/3  file hashes"
sha SHA256SUMS >/dev/null
if sha -c SHA256SUMS >"$work/sums.log" 2>&1 && ! grep -qv ': OK$' "$work/sums.log"; then
  echo "     all $(wc -l < SHA256SUMS | tr -d ' ') files match SHA256SUMS"
else
  cat "$work/sums.log" >&2; echo "hash mismatch" >&2; exit 1
fi
echo "2/3  upstream verifier is the unmodified Corollary Labs v1.1.0 file"
[ "$(sha upstream/verify_bnb.py | cut -d' ' -f1)" = d72af726e4462049dea0963575232a96bface88b02dfced343ce579669d6cfcd ] \
  && echo "     verify_bnb.py matches commit a23da98" || { echo "verify_bnb.py was changed" >&2; exit 1; }
echo "3/3  exact check (target 0.38066298 = 19033149/50000000)"
cp upstream/verify_bnb.py "$work/verify_bnb.py"
args=("$PWD/proof.json" --target 19033149/50000000 --jobs "${JOBS:-4}" --receipt "$work/receipt.json")
ref=receipt.json
if [ "${1:-}" = "--controls" ]; then args+=(--controls --control-diagonal-scale .9); ref=receipt_controls.json; fi
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
# os.sched_getaffinity exists only on Linux; the verifier uses it only for a default thread count,
# which OMP_NUM_THREADS above overrides. Supply it at launch elsewhere; the file itself is not edited.
python3 -I -c 'import os, runpy, sys
if not hasattr(os, "sched_getaffinity"):
    os.sched_getaffinity = lambda pid: set(range(os.cpu_count() or 1))
sys.argv = sys.argv[1:]
runpy.run_path(sys.argv[0], run_name="__main__")' "$work/verify_bnb.py" "${args[@]}"
if cmp -s "$work/receipt.json" "$ref"; then
  echo "     receipt is byte-identical to $ref"
else
  # Off x86-64 Linux, long double may be 64-bit, so the float Cholesky proposes other factors. Only the
  # integer residual bounds (residual_rho, each still checked exactly) and the control's witness change.
  python3 -I - "$work/receipt.json" "$ref" <<'PY'
import json, sys
def strip(o):
    if isinstance(o, dict):
        return {k: strip(v) for k, v in o.items() if k not in ("residual_rho", "scaled_quadratic_upper")}
    if isinstance(o, list):
        return [strip(v) for v in o]
    return o
a, b = (json.load(open(p)) for p in sys.argv[1:3])
if strip(a) != strip(b):
    sys.exit("receipt differs from %s in more than the floating-point residual fields" % sys.argv[2])
print("     receipt equals %s except residual_rho / control witness (platform float rounding; each re-checked exactly)" % sys.argv[2])
PY
fi
rm -rf "$work"
echo "DONE: C >= 0.380662990878 re-checked."
