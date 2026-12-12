# How the certificates were found (not needed for checking)

Floating-point search tools. They are evidence of how the certificates were made, not part of the proof:
the proof is the certificate files plus the exact verifier.

- `leafopt.py`: a floating-point model of one region, written from `upstream/PROOF.md` (it does not import
  Corollary Labs code). Reproduces Corollary Labs' published region bounds to 15 significant digits.
  Reads `proof.json`, `leaves/` and `receipt.json` from `PROOF_DIR` (default: the bundle root).
- `barrier2.py LEAF.txt [OUT.npz]`: log-barrier Newton method on the diagonal D and the cut multipliers λ
  of one region, with the shift density w held fixed. Needs numpy and scipy.

Not included: the short script that wrote the optimised values into the `leaves/*.txt` format and added the
margin 2·10⁻⁷/L to D (L = N/2, half the region's mesh size). It was not kept. This does not affect checking: the verifier checks the shipped
certificate files exactly, whatever produced them.

Note: these tools were run on Corollary Labs' original certificates as starting points, so with
`PROOF_DIR` pointing at this bundle they start from the already-improved certificates.
