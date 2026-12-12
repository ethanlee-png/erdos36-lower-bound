"""Re-optimise one leaf certificate (float) with the shift density w held fixed: log-barrier Newton on
the diagonal D (knot values) and the cut multipliers lam. Uses closed forms with S = E^-1, so it scales
to the largest leaves (L = 4000). python barrier2.py LEAFFILE [OUT.npz]"""
import sys, time
import numpy as np
import scipy.linalg as sl
from leafopt import find

name = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else None
lf, X, om, de0, lam0 = find(name)
G, K, L = X.G, len(lam0), X.L
om = om / (X.mass @ om)
scale = X.mass @ om
nde = G + 1
P = X.P
sc = np.full(L, float(L)); sc[0] = 2.0 * L
a_cols = sc[:, None] * P[:L, :]               # D_j's diagonal on the half block (nodes 0..L-1)
alpha = 2.0 * L * P[L, :]                      # even block: + 2 d_L on every entry
lr = [(l, r) for (l, r) in X.cutvec]
Ew = X.blocks(om, np.zeros(nde), np.zeros(K))  # w part only (pad excluded here: pad=0 below)
pad = X.pad
X.pad = 0.0
Ew = X.blocks(om, np.zeros(nde), np.zeros(K))
cw = X.base @ om - X.parts(om, np.zeros(nde))["lA"] - X.parts(om, np.zeros(nde))["lB1"] - X.lossB2 @ om
cdiag = X.diag                                   # objective: cw - cdiag.(de + pad)


def mats(de, lam):
    d = a_cols @ de
    Ee = Ew[0] + np.diag(d) + (alpha @ de)
    for (l, r), x in zip(lr, lam):
        Ee = Ee - x * (np.outer(l, r) + np.outer(r, l))
    Eo = Ew[1] + np.diag(d)
    return Ee, Eo


def bound(de):
    return (cw - cdiag @ (de + pad)) / (X.mass @ om)


def phi(de, lam, mu):
    if de.min() <= 0 or (K and lam.min() <= 0):
        return -np.inf
    v = -cdiag @ de + mu * (np.log(de).sum() + (np.log(lam).sum() if K else 0))
    for E in mats(de, lam):
        try:
            C = sl.cholesky(E, lower=True, check_finite=False)
        except np.linalg.LinAlgError:
            return -np.inf
        v += mu * 2 * np.log(np.diag(C)).sum()
    return v


de = np.maximum(de0 + pad, 1e-9) - 0.0
lam = np.maximum(lam0, 1e-9)
# the certificate's D already includes pad in the matrix; we optimise D' = D + pad directly
de = de0 + pad
de = np.maximum(de, 1e-9)
pad = 0.0
print(f"N {lf.N} G {G} cuts {K} start {bound(de):.12f}", flush=True)
t0 = time.time()
mu = 1e-7
best = (bound(de), de.copy(), lam.copy())
while mu > 1e-13:
    for it in range(30):
        n = nde + K
        g = np.zeros(n); H = np.zeros((n, n))
        g[:nde] = -cdiag + mu / de
        H[:nde, :nde] -= np.diag(mu / de ** 2)
        if K:
            g[nde:] = mu / lam
            H[nde:, nde:] -= np.diag(mu / lam ** 2)
        for k, E in enumerate(mats(de, lam)):
            S = sl.inv(E, check_finite=False)
            S = (S + S.T) / 2
            dS = np.diag(S)
            Q = S * S
            if k == 0:
                s1 = S.sum(1); sig = s1.sum(); al = alpha
            else:
                s1 = np.zeros(L); sig = 0.0; al = np.zeros(nde)
            g[:nde] += mu * (a_cols.T @ dS + al * sig)
            AQ = a_cols.T @ Q @ a_cols
            t = a_cols.T @ (s1 ** 2)
            H[:nde, :nde] -= mu * (AQ + np.outer(t, al) + np.outer(al, t) + np.outer(al, al) * sig ** 2)
            if k == 0 and K:
                Sl = [S @ l for l, r in lr]; Sr = [S @ r for l, r in lr]
                for i, (l, r) in enumerate(lr):
                    g[nde + i] += mu * (-2 * l @ Sr[i])
                    cr = -2 * (a_cols.T @ (Sl[i] * Sr[i])) - 2 * al * (s1 @ l) * (s1 @ r)
                    H[:nde, nde + i] -= mu * cr; H[nde + i, :nde] -= mu * cr
                    for j, (l2, r2) in enumerate(lr):
                        v = 2 * ((l @ Sl[j]) * (r @ Sr[j]) + (l @ Sr[j]) * (r @ Sl[j]))
                        H[nde + i, nde + j] -= mu * v
        d = np.linalg.solve(H, -g)
        dec = -g @ d
        f0 = phi(de, lam, mu); t = 1.0
        while phi(de + t * d[:nde], lam + t * d[nde:], mu) < f0 + 0.25 * t * (g @ d) and t > 1e-12:
            t *= 0.5
        de = de + t * d[:nde]; lam = lam + t * d[nde:]
        if bound(de) > best[0]:
            best = (bound(de), de.copy(), lam.copy())
        if dec < 1e-3 * mu:
            break
    print(f"mu {mu:.1e} bound {bound(de):.12f} t {time.time()-t0:.0f}s", flush=True)
    mu /= 4
if out:
    np.savez(out, bound=best[0], de=best[1], lam=best[2], om=om)
print("final", f"{best[0]:.12f}")
