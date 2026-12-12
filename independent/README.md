# A second, independent exact checker

`xcheck.py` re-checks the whole proof without using Corollary Labs' verifier. It was written from the
mathematics in `upstream/PROOF.md` (sections 1 to 5) and shares no code with `upstream/verify_bnb.py`.
It needs Python 3 and numpy, and takes about 7 minutes on 4 cores:

    python3 -I independent/xcheck.py . --controls

## What it checks, and how it differs

| Step | Corollary Labs' verifier | This checker |
|---|---|---|
| Tree coverage | exact determinants | exact integer determinants of every consecutive ray pair, first ray (1,0), inner rays strictly above the axis, one child per sector |
| Leaf bound (mass, base, diagonal cost, three interpolation losses) | exact rationals, its own log brackets | exact rationals; every logarithm enclosed by its own atanh series with a rigorous tail, rounded outward to 2^-160 |
| Positive semidefiniteness of each even and odd block | float Cholesky proposes an integer factor; residual in 128-bit integers | float64 block with a rigorous entrywise error bound; float Cholesky of (E - sI); the Gram matrix of the factor computed exactly by error-free splitting (three 20-bit slices, all partial sums integers below 2^53); acceptance needs s - rho - n*delta - rounding > 0 |

## Result (12 Dec 2026, run log `xcheck-run-2026-12-12.log`)

- Tree: 49 branch nodes, 246 leaves, coverage exact.
- All 246 leaves accepted. Smallest certified matrix margin: 6.9e-8 (even blocks), 2.8e-7 (odd blocks).
- Minimum leaf bound, exact:
  2403387004784728344070094514254452667710985326303718677254408220394102680783099 /
  6313687073269498861401816588224677796319411361504584165479367157714658525184000
  = 0.380662990878981..., at leaf `ht11_1b_0b_4b_4r_5`. It is 1.45e-37 above the fraction in
  `receipt.json`, because its logarithm brackets are tighter. Both round down to 0.380662990878.
- Controls rejected: a missing child, two rays swapped, the binding-size leaf with its diagonal scaled by 9/10.

## Limits

- It checks the same mathematics. If the reduction in `PROOF.md` were wrong, both checkers would accept
  a wrong bound. Independent code, not an independent proof.
- It was written with the same AI assistance as the certificates and has not been reviewed by an outside
  person. When it was written, only the command-line options and the compile command of `verify_bnb.py`
  had been seen, not its checking code.
- The matrix error bounds use standard floating-point error analysis (IEEE double, round to nearest).
  They are written out in the code (`blocks`, `certify_psd`) for anyone to audit.
