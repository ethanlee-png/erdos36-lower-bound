#!/usr/bin/env python3
"""Independent exact checker for the 246-region lower-bound proof (Corollary Labs v1.1.0 format).

Written from the mathematics in Corollary Labs' PROOF.md (sections 1-5) only. It shares no code with
their verify_bnb.py and uses a different method for the matrix step:

  * Tree: every branch node's rays are checked with exact integer determinants (coverage of the plane).
  * Leaf bound: mass, base, diagonal cost and the three interpolation losses in exact rationals; every
    logarithm is enclosed by our own atanh series with a rigorous tail, rounded outward to 2^-160.
  * Matrix step: each even and odd block E is built in float64 from exactly computed 1-D tables, with a
    rigorous entrywise error bound delta. A float Cholesky factor of (E_f - s I) is cut to 60 bits per
    column and its Gram matrix T^T T is computed EXACTLY with float64 BLAS by an error-free splitting
    (Ozaki-type, 3 slices of 20 bits, n <= 4096: every partial sum is an integer below 2^53). Then
      lambda_min(E) >= s - rho - n*delta - diag_round,
    where rho bounds the absolute row sums of the residual (E_f - s I) - T^T T. Acceptance needs > 0.

Usage:  python3 -I xcheck.py PROOF_DIR [--target P/Q] [--only LEAF] [--controls]
PROOF_DIR holds proof.json and leaves/. Needs numpy (and nothing else). Prints one line per leaf.
"""
import json, os, sys, time, argparse
from fractions import Fraction as Fr
import numpy as np

PREC = 160                      # outward rounding grid 2^-PREC for log enclosures
U = 2.0 ** -53                  # unit roundoff of IEEE double (round to nearest)


def gamma(k):
    return k * U / (1 - k * U)


def down(x):                    # Fraction rounded down to the 2^-PREC grid
    return Fr((x.numerator << PREC) // x.denominator, 1 << PREC)


def up(x):
    return -down(-x)


# ---------- logarithms: log(1 + 1/i) = 2 atanh(1/(2i+1)) ----------
_LOG1 = {}


def log1p_inv(i):
    """Enclosure [lo, hi] of log(1 + 1/i), i >= 1 integer."""
    if i in _LOG1:
        return _LOG1[i]
    x = Fr(1, 2 * i + 1)
    x2 = x * x
    s, term, k = Fr(0), x, 0
    while True:
        s += term / (2 * k + 1)
        term *= x2
        k += 1
        if term < Fr(1, 1 << (PREC + 8)):
            break
    tail = term / (2 * k + 1) / (1 - x2)          # sum of the remaining positive terms is <= tail
    r = (down(2 * s), up(2 * (s + tail)))
    _LOG1[i] = r
    return r


_LOGN = [None, (Fr(0), Fr(0))]


def log_int(n):
    """Enclosure of log(n) for integer n >= 1 (prefix sums of log(1+1/i))."""
    while len(_LOGN) <= n:
        m = len(_LOGN) - 1          # log(m+1) = log(m) + log(1+1/m)
        lo, hi = log1p_inv(m)
        _LOGN.append((_LOGN[m][0] + lo, _LOGN[m][1] + hi))
    return _LOGN[n]


# ---------- input ----------
def load(proof_dir):
    doc = json.load(open(os.path.join(proof_dir, "proof.json")))
    planes = [([Fr(x) for x in p["a"]], [Fr(x) for x in p["b"]]) for p in doc["planes"]]
    return doc, planes


def check_tree(doc, planes):
    """Exact coverage check. Returns the list of leaves (address, cuts, cert, N, pad)."""
    leaves, nodes = [], 0
    stack = [(doc["tree"], (), ())]
    while stack:
        o, addr, cuts = stack.pop()
        if "cert" in o:
            assert set(o) == {"cert", "N", "pad"}, f"leaf {addr}: unexpected keys {sorted(o)}"
            leaves.append((addr, cuts, o["cert"], int(o["N"]), Fr(o["pad"])))
            continue
        assert set(o) == {"plane", "rays", "children"}, f"node {addr}: unexpected keys {sorted(o)}"
        nodes += 1
        k = o["plane"]
        assert isinstance(k, int) and 0 <= k < len(planes), f"node {addr}: bad plane"
        rays = [(int(r[0]), int(r[1])) for r in o["rays"]]
        assert all(Fr(r[0]) == o["rays"][i][0] and Fr(r[1]) == o["rays"][i][1] for i, r in enumerate(rays))
        u0, v0 = rays[0]
        assert v0 == 0 and u0 > 0, f"node {addr}: first ray must be a positive multiple of (1,0)"
        for (u, v) in rays[1:]:
            assert v > 0, f"node {addr}: inner ray not strictly in the upper half-plane"
        ends = rays + [(-1, 0)]
        for j in range(len(rays)):
            (u, v), (un, vn) = ends[j], ends[j + 1]
            assert u * vn - v * un > 0, f"node {addr}: rays {j},{j+1} not strictly ordered"
        ch = o["children"]
        assert len(ch) == len(rays), f"node {addr}: {len(ch)} children for {len(rays)} sectors"
        for j, c in enumerate(ch):
            assert isinstance(c, dict) and c, f"node {addr}: child {j} missing"
            stack.append((c, addr + (j,), cuts + ((k, ends[j], ends[j + 1]),)))
    return nodes, leaves


def read_cert(path, ncuts):
    t = {"w": {}, "d": {}, "cut": {}}
    for line in open(path):
        f = line.split()
        if not f:
            continue
        assert f[0] in t and len(f) == 3, f"{path}: bad line {line!r}"
        j = int(f[1])
        assert j not in t[f[0]], f"{path}: duplicate {f[0]} {j}"
        t[f[0]][j] = Fr(f[2])
    G = len(t["d"]) - 1
    assert sorted(t["d"]) == list(range(G + 1)), f"{path}: d must list knots 0..G"
    assert all(0 <= j <= G for j in t["w"]), f"{path}: w knot out of range"
    assert sorted(t["cut"]) == list(range(ncuts)) or (not t["cut"] and ncuts == 0) or \
        all(0 <= j < ncuts for j in t["cut"]), f"{path}: cut index out of range"
    # file stores w integrated against the knot hat (value / G): knot value = G * file value
    w = [G * t["w"].get(j, Fr(0)) for j in range(G + 1)]
    D = [t["d"][j] for j in range(G + 1)]
    lam = [t["cut"].get(j, Fr(0)) for j in range(ncuts)]
    return G, w, D, lam


# ---------- one leaf ----------
class LeafCheck:
    def __init__(self, N, pad, cuts, planes, G, w, D, lam):
        assert N % 2 == 0 and N > 0
        self.N, self.L, self.G = N, N // 2, G
        L = self.L
        assert L % G == 0, "mesh must refine the density grid"
        self.q = L // G
        assert all(x >= 0 for x in w), "w must be nonnegative"
        assert w[0] == 0 and w[1] == 0, "w must vanish on the first knot interval"
        assert w[G] == 0, "w must vanish at 1"
        assert all(x >= 0 for x in D), "D must be nonnegative"
        assert all(x >= 0 for x in lam), "cut multipliers must be nonnegative"
        assert pad >= 0
        self.w, self.D, self.lam, self.pad = w, D, lam, pad
        self.cuts, self.planes = cuts, planes

    # exact scalar part --------------------------------------------------
    def scalar_bound(self):
        N, L, G, q, w = self.N, self.L, self.G, self.q, self.w
        d = Fr(1, L)
        mass = sum((w[j] + w[j + 1]) / (2 * G) for j in range(G))
        assert mass > 0
        base = Fr(0)
        for j in range(G):          # integral of w(t)(2-t)/4 over [j/G,(j+1)/G], w linear: Simpson exact
            t0, t1 = Fr(j, G), Fr(j + 1, G)
            f0, f1 = w[j] * (2 - t0) / 4, w[j + 1] * (2 - t1) / 4
            fm = (w[j] + w[j + 1]) / 2 * (2 - (t0 + t1) / 2) / 4
            base += (t1 - t0) * (f0 + 4 * fm + f1) / 6
        # D at nodes 0..L (PL in knots), reflected; b_i = d inside, d/2 at the two ends
        Dk = [x + self.pad for x in self.D]
        Dn = [Dk[i // q] + (Dk[i // q + 1] - Dk[i // q]) * Fr(i % q, q) if i < L else Dk[G] for i in range(L + 1)]
        diag = (2 * (d / 2) * Dn[0] + 2 * d * sum(Dn[1:L]) + d * Dn[L]) / 4
        # loss_A: d^3 sum_k (N-k)|J_k|/48 over density knots k*q (k=1..G; slope 0 beyond 1)
        slope = [G * (w[j + 1] - w[j]) for j in range(G)] + [Fr(0)]
        lossA = sum((N - j * q) * abs(slope[j] - slope[j - 1]) for j in range(1, G + 1)) * d ** 3 / 48
        # loss_B1: sum over cells i>=1 of (i+1) d^2 |c_i| [(i+1/2) log(1+1/i) - 1], c constant per segment
        lossB1 = Fr(0)
        for j in range(G):
            c = (1 + j) * w[j] - j * w[j + 1]          # intercept of w on segment j
            if c == 0:
                continue
            seg = Fr(0)
            for i in range(max(j * q, 1), (j + 1) * q):
                seg += (i + 1) * ((i * 2 + 1) * log1p_inv(i)[1] / 2 - 1)
            lossB1 += abs(c) * seg
        lossB1 *= d * d
        W0 = self.W_enclosure(0)[1]
        lossB2 = d * d * W0 / 24
        bound = (base - diag - lossA - lossB1 - lossB2) / mass
        return bound, dict(mass=mass, base=base, diag=diag, lossA=lossA, lossB1=lossB1, lossB2=lossB2)

    def W_enclosure(self, m):
        """Enclosure of W(m d) = int_{m d}^1 w(t)/t dt, node m in 0..L."""
        if m >= self.L:
            return (Fr(0), Fr(0))
        if not hasattr(self, "_Wcache"):
            self._Wcache = {}
        if m in self._Wcache:
            return self._Wcache[m]
        G, q, L, w = self.G, self.q, self.L, self.w
        lo = hi = Fr(0)
        for j in range(G):
            n0, n1 = max(j * q, m), (j + 1) * q          # node indices of the piece
            if n1 <= n0:
                continue
            slope = G * (w[j + 1] - w[j])                 # w = slope t + c on segment j
            c = (1 + j) * w[j] - j * w[j + 1]
            lin = slope * Fr(n1 - n0, L)
            if c == 0:
                lo += lin; hi += lin
                continue
            assert n0 >= 1, "log at 0 with nonzero intercept"
            a0, b0 = log_int(n0)
            a1, b1 = log_int(n1)
            llo, lhi = a1 - b0, b1 - a0                     # enclosure of log(n1/n0)
            if c > 0:
                lo += lin + c * llo; hi += lin + c * lhi
            else:
                lo += lin + c * lhi; hi += lin + c * llo
        self._Wcache[m] = (lo, hi)
        return lo, hi

    # matrix part ----------------------------------------------------------
    def tables(self):
        """Float tables with rigorous absolute error bounds."""
        N, L, G, q, w = self.N, self.L, self.G, self.q, self.w
        # w at lag k (k = 0..N): exact rational, w = 0 for k >= L
        wl = np.zeros(N + 1); wl_err = 0.0
        for k in range(L + 1):
            j, r = divmod(k, q)
            x = w[j] if j >= G else w[j] + (w[j + 1] - w[j]) * Fr(r, q)
            wl[k] = float(x / 2)
            wl_err = max(wl_err, abs(float(x / 2)) * U)
        # W/2 at node m (0..L)
        Wh = np.zeros(L + 1); Wh_err = 0.0
        for m in range(L + 1):
            lo, hi = self.W_enclosure(m)
            mid = (lo + hi) / 2
            Wh[m] = float(mid / 2)
            Wh_err = max(Wh_err, float((hi - lo) / 4) * (1 + 4 * U) + abs(Wh[m]) * U)
        # D_i / b_i at nodes 0..L
        Dk = [x + self.pad for x in self.D]
        db = np.zeros(L + 1); db_err = 0.0
        for i in range(L + 1):
            Di = Dk[G] if i == L else Dk[i // q] + (Dk[i // q + 1] - Dk[i // q]) * Fr(i % q, q)
            x = Di * (2 * L if i == 0 else L)
            db[i] = float(x)
            db_err = max(db_err, abs(db[i]) * U)
        # cut vectors l_i - l_L, r_i - r_L on nodes 0..L-1
        cv, cv_err = [], 0.0
        for (k, (u, v), (un, vn)) in self.cuts:
            a, b = self.planes[k]
            K = len(a) - 1
            assert L % K == 0, "mesh must refine the feature grid"
            s = L // K
            def feat(f, i):
                j, r = divmod(i, s)
                return f[j] if j >= K else f[j] + (f[j + 1] - f[j]) * Fr(r, s)
            an = [feat(a, i) for i in range(L + 1)]
            bn = [feat(b, i) for i in range(L + 1)]
            l = [u * bn[i] - v * an[i] - (u * bn[L] - v * an[L]) for i in range(L)]
            r = [vn * an[i] - un * bn[i] - (vn * an[L] - un * bn[L]) for i in range(L)]
            lf = np.array([float(x) for x in l]); rf = np.array([float(x) for x in r])
            cv.append((lf, rf))
            cv_err = max(cv_err, float(np.max(np.abs(lf))) * U, float(np.max(np.abs(rf))) * U)
        lamf = np.array([float(x) for x in self.lam])
        lam_err = float(np.max(np.abs(lamf))) * U if len(lamf) else 0.0
        return wl, wl_err, Wh, Wh_err, db, db_err, cv, cv_err, lamf, lam_err

    def blocks(self, diag_scale=1.0):
        N, L = self.N, self.L
        wl, wl_err, Wh, Wh_err, db, db_err, cv, cv_err, lamf, lam_err = self.tables()
        if diag_scale != 1.0:
            db = db * diag_scale
        idx = np.arange(N + 1)
        a = np.minimum(idx, N - idx)
        left = idx < L

        def H(I, J):
            A = np.maximum(a[I][:, None], a[J][None, :])
            sgn = np.where(left[I][:, None] == left[J][None, :], 1.0, -1.0)
            M = -wl[np.abs(I[:, None] - J[None, :])] + sgn * Wh[A]
            M = M + np.where(I[:, None] == J[None, :], db[np.minimum(I, N - I)][:, None], 0.0)
            return M
        i = np.arange(L)
        Hii, HiN = H(i, i), H(i, N - i)
        Hin = H(i, np.array([L]))[:, 0]
        Hnn = H(np.array([L]), np.array([L]))[0, 0]
        Eo = Hii - HiN
        Ee = Hii + HiN - 2 * Hin[:, None] - 2 * Hin[None, :] + 2 * Hnn
        for (lf, rf), x in zip(cv, lamf):
            Ee -= x * (np.outer(lf, rf) + np.outer(rf, lf))
        # rigorous entrywise error bound. Each H entry = -wl + sgn*Wh (+ db): 3 table values, 2 flops.
        # Ee entry = sum of 6 H entries with coefficients 1,1,-2,-2,2 (exact scalings) minus cut terms.
        tab = wl_err + Wh_err + db_err
        hmax = float(np.max(np.abs(wl))) + float(np.max(np.abs(Wh))) + float(np.max(np.abs(db)))
        # H entries: table errors + 2 roundings
        h_err = tab + gamma(3) * hmax
        o_err = 2 * h_err + gamma(1) * 2 * (hmax + h_err)
        e_err = 8 * h_err + gamma(5) * 8 * (hmax + h_err)
        for (lf, rf), x in zip(cv, lamf):
            ml, mr = float(np.max(np.abs(lf))), float(np.max(np.abs(rf)))
            prod = 2 * x * ml * mr
            e_err += 2 * ((x + lam_err) * ((ml + cv_err) * cv_err + mr * cv_err) + lam_err * ml * mr) \
                + gamma(4) * (prod + float(np.max(np.abs(Ee)))) * 1.0
        return (Ee, e_err * (1 + 1e-6)), (Eo, o_err * (1 + 1e-6))


def exact_gram(T, beta=20):
    """Return list of float matrices P whose exact sum is T^T T (error-free splitting)."""
    n = T.shape[0]
    assert n <= 4096
    colmax = np.max(np.abs(T), axis=0)
    colmax[colmax == 0] = 1.0
    e = np.ceil(np.log2(colmax)).astype(int)
    e = np.where(2.0 ** e < colmax, e + 1, e)              # 2^e >= colmax
    S, rem = [], T.copy()
    for k in range(1, 4):
        sc = np.ldexp(1.0, beta * k - e)                    # per-column power of two
        sl = np.rint(rem * sc) / sc
        S.append(sl)
        rem = rem - sl
    # T_used = S1 + S2 + S3 (rem is dropped: the factor we certify is T_used itself)
    P = []
    for x in range(3):
        for y in range(3):
            P.append(S[x].T @ S[y])
    return S, P


def certify_psd(E, delta, name):
    """Prove lambda_min(E_true) > 0 given float E and |E_true - E| <= delta entrywise."""
    n = E.shape[0]
    scale = float(np.max(np.abs(np.diag(E))))
    for k in range(0, 40):                       # s = scale * 1e-3 / 2^k: first Cholesky success
        s = scale * 1e-3 / 2.0 ** k
        A = E - s * np.eye(n)
        try:
            R = np.linalg.cholesky(A)                     # A = R R^T, R lower
        except np.linalg.LinAlgError:
            continue
        T = R.T                                           # A = T^T T, T upper
        S, P = exact_gram(T)
        Res = A.copy()
        for p in P:
            Res -= p
        absum = np.abs(A)
        for p in P:
            absum += np.abs(p)
        resbound = np.abs(Res) + gamma(len(P) + 1) * absum          # |exact residual| entrywise
        rho = float(np.max(np.sum(resbound, axis=1))) * (1 + gamma(n + 1))
        diag_round = float(np.max(np.abs(np.diag(A)))) * U            # rounding of E_ii - s
        margin = s - rho - n * delta - diag_round
        if margin > 0:
            return True, dict(block=name, s=s, rho=rho, ndelta=n * delta, margin=margin)
        return False, dict(block=name, failed=True, s=s, rho=rho, ndelta=n * delta, margin=margin)
    return False, dict(block=name, failed=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("proof_dir")
    ap.add_argument("--target", default="19033149/50000000")
    ap.add_argument("--only")
    ap.add_argument("--controls", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    doc, planes = load(args.proof_dir)
    nodes, leaves = check_tree(doc, planes)
    print(f"tree: {nodes} branch nodes, {len(leaves)} leaves, every sector strictly ordered, coverage exact")
    certs = [lf[2] for lf in leaves]
    assert len(set(certs)) == len(certs), "a certificate file is used twice"
    target = Fr(args.target)
    best, worst = None, None
    for (addr, cuts, cert, N, pad) in sorted(leaves):
        if args.only and not cert.endswith(args.only):
            continue
        assert not os.path.isabs(cert) and ".." not in cert.split("/")
        G, w, D, lam = read_cert(os.path.join(args.proof_dir, cert), len(cuts))
        X = LeafCheck(N, pad, cuts, planes, G, w, D, lam)
        b, parts = X.scalar_bound()
        (Ee, de), (Eo, do) = X.blocks()
        ok1, i1 = certify_psd(Ee, de, "even")
        ok2, i2 = certify_psd(Eo, do, "odd")
        ok = ok1 and ok2 and b > target
        print(f"{'OK  ' if ok else 'FAIL'} {cert} N={N} G={G} cuts={len(cuts)} bound={float(b):.15f} "
              f"even_margin={i1.get('margin', 'none')} odd_margin={i2.get('margin', 'none')}", flush=True)
        if not ok:
            sys.exit(f"REJECTED at {cert}")
        if best is None or b < best:
            best, worst = b, cert
    if args.controls:
        controls(args.proof_dir, doc, planes, leaves, target)
    print(f"ALL {len(leaves) if not args.only else 1} LEAVES ACCEPTED. min bound = {best} "
          f"= {float(best):.15f} at {worst}; target {target} = {float(target)} cleared strictly. "
          f"{time.time() - t0:.0f} s")


def controls(proof_dir, doc, planes, leaves, target):
    """Sabotage controls: each must be rejected."""
    import copy
    # 1. a missing child
    bad = copy.deepcopy(doc); bad["tree"]["children"].pop()
    try:
        check_tree(bad, planes); print("CONTROL FAILED: missing child accepted"); sys.exit(1)
    except AssertionError:
        print("control: missing child rejected")
    # 2. a ray out of order
    bad = copy.deepcopy(doc); r = bad["tree"]["rays"]; r[1], r[2] = r[2], r[1]
    try:
        check_tree(bad, planes); print("CONTROL FAILED: misordered rays accepted"); sys.exit(1)
    except AssertionError:
        print("control: misordered rays rejected")
    # 3. the binding leaf with its diagonal scaled by 9/10 must fail the matrix test
    addr, cuts, cert, N, pad = min(leaves, key=lambda x: x[3])
    G, w, D, lam = read_cert(os.path.join(proof_dir, cert), len(cuts))
    X = LeafCheck(N, pad, cuts, planes, G, w, D, lam)
    (Ee, de), (Eo, do) = X.blocks(diag_scale=0.9)
    ok1, _ = certify_psd(Ee, de, "even"); ok2, _ = certify_psd(Eo, do, "odd")
    if ok1 and ok2:
        print("CONTROL FAILED: 9/10 diagonal accepted"); sys.exit(1)
    lo = min(np.linalg.eigvalsh(Ee)[0], np.linalg.eigvalsh(Eo)[0])
    print(f"control: {cert} with diagonal x 9/10 rejected (float lambda_min {lo:.3e})")
    # 4. a target above the bound must not be cleared (checked by caller's comparison)
    print("control: target comparison is strict (bound > target)")


if __name__ == "__main__":
    main()
