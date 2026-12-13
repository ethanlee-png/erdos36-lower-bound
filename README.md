# A lower bound for the Erdős minimum overlap constant: C ≥ 0.380662990878

**Status:** computer-assisted proof. Every certificate is accepted by an exact verifier whose final checks
use only rational and integer arithmetic. Not peer-reviewed. Not formalised in Lean. Prepared with AI assistance;
see section 7.

Author: Ethan Nathaniel Lee (who answers for this result). Date found: 12 December 2026.

**In brief.** Split the numbers 1, 2, …, 2n into two sets of n numbers each. Shift one set against the
other; at each shift, count the pairs that line up. Erdős asked how small the largest of these counts can be
made. Divided by n, the answer tends to a constant C, which is known only to lie in a narrow interval.
This note proves the lower bound C ≥ 0.380662990878. It does so by supplying new numerical certificates for
an existing computer-assisted proof by Corollary Labs, and it raises their bound by 1.4494 × 10⁻⁶. Anyone can
re-check the result with one command (section 4): Corollary Labs' own published verifier, run unmodified,
accepts all 246 certificates, and so does a second exact checker written independently.

## 1. Statement

Let C be the Erdős minimum overlap constant, written C_1b in Terence Tao's table of optimisation constants
([constants/1b](https://teorth.github.io/optimizationproblems/constants/1b.html)) and C_5 in the Corollary
Labs release. In the form used here (Corollary Labs `PROOF.md`, section 1): for every Lebesgue-measurable
h : [0,2] → [0,1] with ∫h = 1, put g = 1 − h on [0,2], extend both by zero, and let
M(h) = sup over t of ∫ h(x) g(x+t) dx. Then C = inf over h of M(h). (Shifting [0,2] to [−1,1] gives the
table's definition word for word.) That this continuous constant equals Erdős's discrete limit lim M(n)/n is
known (Tao's 1b page, citing J. K. Haugland, "The minimum overlap problem revisited", arXiv:1609.08000 (2016)).

**Theorem.** For every such h, M(h) ≥ L, where

    L = 82223206029859902499829542701186215388519021359037700586949478536544381
      / 215999999999999940292981639200000000000000000000000000000000000000000000
      = 0.380662990878981135315…

Hence C ≥ 0.380662990878 (rounded down).

## 2. Size of the improvement

| Bound | Source | This result is higher by |
|---|---|---|
| 0.38063623 (Lean-checked) | [Sam2026i] on Tao's table | +2.676 × 10⁻⁵ |
| 0.38063625* | [Du2026-1b] on Tao's table, best listed on 12 Dec 2026 | +2.674 × 10⁻⁵ |
| 0.380661541448 | Corollary Labs v1.1.0 (not on the table) | **+1.4494 × 10⁻⁶** |
| 0.380662990878 | this result | — |

Most of the gain over the table belongs to Corollary Labs. Their 246-region proof already gives
0.380661541448. **This work adds 1.4494 × 10⁻⁶ on top of it.** It is a re-optimisation of their certificates, not a
new method. For comparison, the best upper bound on Tao's table is 0.380854896843841683* [Son2026d], so the
constant now lies in an interval of width about 1.92 × 10⁻⁴.

An asterisk (*) follows the convention of Tao's table: it marks a bound whose verification is currently
minimal (too large to check by hand and available only as a self-archived deposit), until a second party
confirms it (an independent replay, a registered Lean proof, a refereed publication or the maintainer's
sign-off). This result and Corollary Labs' bound would both carry it.

## 3. Method and credit

The proof is that of **Corollary Labs, "Erdős minimum overlap: verified upper and lower bounds for C_5",
release v1.1.0** ([github.com/corollarylabs/erdos-minimum-overlap-c5](https://github.com/corollarylabs/erdos-minimum-overlap-c5),
commit `a23da98`, 3 Dec 2026, MIT licence). The argument (shift averaging, an exhaustive tree of 246 regions
cut by linear moments of h, a positive-semidefinite certificate per region, and an exact interpolation
error budget) is theirs and is written out in `upstream/PROOF.md`, copied unchanged.

What is new here: in every one of the 246 regions, the diagonal D and the cut multipliers λ of the region's
certificate were re-optimised by a log-barrier Newton method in floating point, with the region's tree, cuts
and mesh unchanged and its shift density w held fixed; then a safety margin of 2·10⁻⁷/m, where m = N/2 is half
the region's mesh size, was added to D. The w values in `leaves/` are Corollary Labs' values as re-written by
the author's tools in double precision: the printed digits differ, and each value is within a relative 10⁻¹⁵ of
theirs. The verifier checks the files exactly as shipped, so this does not affect the proof. The new certificates are
in `leaves/`. The floating-point search tools are in `search/` (see its README); they are not needed for checking.

Unchanged from Corollary Labs: `proof.json` (the tree; SHA-256 `bfda15d0…c5e6`, identical to theirs),
`upstream/verify_bnb.py`, `upstream/PROOF.md`. Changed: all 246 files in `leaves/` (same names).

## 4. Check it yourself (one command)

Needs Python 3.10+ and g++ with OpenMP (on macOS: `brew install gcc`, which `check.sh` then uses). About 2
minutes on 4 cores. Nothing is downloaded or sent. Tested on x86-64 Linux and on Apple Silicon macOS.

    ./check.sh              # hashes, then the exact check of all 246 regions, then the receipt comparison
    ./check.sh --controls   # same, plus the verifier's sabotage controls (they must be rejected)

`check.sh` runs Corollary Labs' own verifier, unmodified (its SHA-256 `d72af726…cfcd` is checked against
the file at commit `a23da98`). The verifier re-derives every region's bound from `proof.json` and `leaves/`
in exact rational arithmetic and proves each matrix positive definite with an exact integer residual bound.
It does not read the saved receipts; `check.sh` only compares its fresh receipt with them afterwards.

On x86-64 Linux the fresh receipt is byte-identical to the shipped one. On machines where `long double`
is a plain 64-bit double (for example Apple Silicon), the floating-point Cholesky proposes slightly
different factors, so the integer residual bounds `residual_rho` (each still checked exactly against its
margin) and the sabotage control's witness vector differ; `check.sh` confirms that nothing else does.
Expected last lines:

    VERIFIED: 246 leaves; C_5 >= 0.380662990878 (rounded down); target 19033149/50000000 cleared strictly.
         receipt is byte-identical to receipt.json   (on x86-64 Linux; elsewhere "receipt equals ... except residual_rho")
    DONE: C >= 0.380662990878 re-checked.

A second exact checker, written independently from `PROOF.md` and sharing no code with Corollary Labs'
verifier, is in `independent/` (Python 3 and numpy, about 7 minutes):

    python3 -I independent/xcheck.py . --controls

It accepted all 246 regions on 12 December 2026 (log in `independent/`), with the same bound to 36 digits.

You can also run the verifier from Corollary Labs' own copy: clone their repository at `a23da98`, replace
`lower-bound/leaves/` with ours, and run their documented command with `--target 19033149/50000000`.

## 5. Files

| File | What it is |
|---|---|
| `leaves/*.txt` (246) | The new region certificates (shift density w, diagonal D, multipliers λ) |
| `proof.json` | The region tree and mesh per region, unchanged from Corollary Labs |
| `receipt.json` | Exact per-region numbers from the verifier run (mass, base, losses, residual bounds, bound) |
| `receipt_controls.json` | Same run with sabotage controls: deleted leaves and a 9/10-scaled diagonal are rejected |
| `upstream/verify_bnb.py`, `upstream/PROOF.md` | Corollary Labs files, unchanged |
| `check.sh` | The one-command check |
| `search/` | Floating-point tools used to find the certificates (not needed for checking) |
| `independent/` | A second exact checker written from `PROOF.md`, its README and its run log |
| `SHA256SUMS` | SHA-256 of every file |
| `LICENSE`, `upstream/LICENSE-corollary-MIT.txt` | MIT for the new files; Corollary Labs' MIT licence for theirs |
| `CITATION.cff`, `.zenodo.json` | How to cite this deposit and the work it builds on; Zenodo metadata |

## 6. Limits

- Computer-assisted proof, not peer-reviewed, not in Lean. Its correctness rests on the reduction in
  `upstream/PROOF.md` (Corollary Labs; their repository includes an audit report, `lower-bound/audit/AUDIT.md`, which also describes an exact replay)
  and on the verifier. A mistake in either affects both their bound and this one.
- Two exact checkers that share no code accept the certificates: Corollary Labs' verifier and the one in
  `independent/`. Both check the same mathematics, so neither guards against an error in `PROOF.md` itself.
  The second checker was written with the same AI assistance and has not been reviewed by an outside person.
- The improvement is small (1.4494 × 10⁻⁶) and comes from better-tuned certificates for the same proof.
- A search on 12 December 2026 (Tao's table and its open pull requests, Corollary Labs' repository, arXiv,
  OpenAlex, zbMATH Open and Crossref) found no published lower bound above 0.380661541448. No priority is
  claimed beyond that search.

## 7. Use of AI

The certificate re-optimisation code, the runs, the checks and this text were produced with AI assistance
(Claude, Anthropic), working inside the author's research system, under the author's direction.

Author's review: the author read this text and ran `./check.sh --controls` on the author's own computer
(Apple Silicon Mac) on 12 December 2026 at 3:59 PM PT: VERIFIED, 246 leaves.

## 8. References

- [Sam2026i] J. P. Samar, *A certified lower bound of 0.38063623 for Erdős's minimum overlap problem*, Lean 4
  formalization, [jsamar/erdos36-lower-bound-lean4 @ `6cd3294`](https://github.com/jsamar/erdos36-lower-bound-lean4/tree/6cd32947f50778308988f564845b4fe4eabb715a),
  registered as Palomar entry [PALOMAR-2026-12-07-000006 v1](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-07-000006&version=1), 7 December 2026.
- [Du2026-1b] G. Du, *Unconditional Lean 4.36.0 lower bound (304509/800000 = 0.38063625) for the Erdős minimum
  overlap constant*, December 2026, [formalization @ `e9c87134ed26`](https://github.com/math-optimization-problems/c1b-erdos-minimum-overlap-constant/tree/e9c87134ed396c7d0731979e90988e7e5eb2e4f6/lower-bound-lean).
- [Son2026d] Sonny, *Exact N = 27,392 (D = 2^50) upper bound (C_1b ≤ 0.380854896843841683) for Erdős Problem #36*,
  12 December 2026, [certificate and verifiers @ `d4e153f`](https://github.com/SonnyChecksIn/GoCheckYourself-Releases/tree/d4e153ffb10415de6bde88a9e03e5656d22bace9/collections/erdos36-upper-reclaim-v2).
- Corollary Labs Optimization Swarm, *Erdős minimum overlap: verified upper and lower bounds for C_5*, release
  v1.1.0, 3 December 2026, [github.com/corollarylabs/erdos-minimum-overlap-c5 @ `a23da98`](https://github.com/corollarylabs/erdos-minimum-overlap-c5/tree/a23da9839b1e706f9b3ef8c5906f1968a4d97d83) (MIT).
- J. K. Haugland, *The minimum overlap problem revisited*, [arXiv:1609.08000](https://arxiv.org/abs/1609.08000), 2016.
- T. Tao and contributors, table of optimization constants ([teorth/optimizationproblems](https://github.com/teorth/optimizationproblems)), page [constants/1b](https://teorth.github.io/optimizationproblems/constants/1b.html) (read 12 December 2026, commit `201e014`).

## 9. How to cite

Ethan Nathaniel Lee, "A lower bound C ≥ 0.380662990878 for the Erdős minimum overlap constant (re-optimised
certificates for the Corollary Labs proof)", Zenodo, 2026, [doi:10.5281/zenodo.25139112](https://doi.org/10.5281/zenodo.25139112) (version 1.0.0;
all versions: [10.5281/zenodo.25139111](https://doi.org/10.5281/zenodo.25139111)). Submitted to Tao's table as
[pull request #754](https://github.com/teorth/optimizationproblems/pull/754).
Please also cite Corollary Labs Optimization Swarm, "Erdős minimum overlap: verified upper and lower bounds
for C_5", v1.1.0, 2026, https://github.com/corollarylabs/erdos-minimum-overlap-c5 .
