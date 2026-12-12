"""Float model of one leaf of the published lower-bound proof (Corollary Labs v1.1.0 data format).
Builds the even/odd blocks E(w, D, lam) and the leaf bound, to re-optimise certificates.
Reads proof.json and leaf files as data only (own parser, following PROOF.md). Floating point:
any certificate it proposes must still pass an exact check."""
import json, sys, os
from types import SimpleNamespace
from fractions import Fraction as Fr
import numpy as np

PROOF = os.environ.get("PROOF_DIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))


def load_leaves():
    doc = json.load(open(os.path.join(PROOF, "proof.json")))
    planes = [(tuple(float(Fr(x)) for x in p["a"]), tuple(float(Fr(x)) for x in p["b"])) for p in doc["planes"]]
    leaves, todo = [], [(doc["tree"], (), ())]
    while todo:
        o, addr, cuts = todo.pop()
        if "cert" in o:
            leaves.append(SimpleNamespace(address=addr, cuts=cuts, cert=o["cert"], N=o["N"], pad=Fr(o["pad"])))
            continue
        ends = [tuple(r) for r in o["rays"]] + [(-1, 0)]
        for j, c in enumerate(o["children"]):
            todo.append((c, addr + (j,), cuts + ((o["plane"], ends[j], ends[j + 1]),)))
    return planes, leaves


def read_cert(path, ncuts):
    t = {"w": {}, "d": {}, "cut": {}}
    for line in open(path):
        f = line.split()
        if f:
            t[f[0]][int(f[1])] = float(Fr(f[2]))
    G = len(t["d"]) - 1
    om = np.array([G * t["w"].get(j, 0.0) for j in range(G + 1)])
    de = np.array([t["d"][j] for j in range(G + 1)])
    lam = np.array([t["cut"].get(j, 0.0) for j in range(ncuts)])
    return om, de, lam


def interp_matrix(G, L):
    q = L // G
    M = np.zeros((L + 1, G + 1))
    for j in range(G):
        for r in range(q):
            M[j * q + r, j] = (q - r) / q
            M[j * q + r, j + 1] = r / q
    M[L, G] = 1.0
    return M


class Leaf:
    def __init__(self, N, G, cuts, planes, pad=0.0):
        self.N, self.L, self.G, self.pad = N, N // 2, G, pad
        L = self.L
        self.h = h = 1.0 / L
        self.P = interp_matrix(G, L)
        # W at node k from node values wf: cell k has w = m t + c, m h = wf[k+1]-wf[k], c = wf[k] - k (wf[k+1]-wf[k]);
        # integral of w/t over the cell = m h + c log((k+1)/k).
        Wm = np.zeros((L + 1, L + 1))
        for k in range(L - 1, -1, -1):
            row = np.zeros(L + 1)
            row[k + 1] += 1; row[k] -= 1
            if k > 0:
                lg = np.log1p(1.0 / k)
                row[k] += lg * (1 + k); row[k + 1] -= lg * k
            Wm[k] = Wm[k + 1] + row
        self.Wk = Wm @ self.P
        self.mass = np.zeros(G + 1); self.base = np.zeros(G + 1)
        for j in range(G):
            t0, t1 = j / G, (j + 1) / G
            self.mass[j] += 1 / (2 * G); self.mass[j + 1] += 1 / (2 * G)
            self.base[j] += ((2 - t0) + (4 - t0 - t1)) / (24 * G)
            self.base[j + 1] += ((4 - t0 - t1) + (2 - t1)) / (24 * G)
        hb = np.full(L + 1, 2 * h); hb[0] = h; hb[L] = h      # half node i<L counts twice (i and N-i)
        self.diag = (hb @ self.P) / 4
        q = L // G
        self.lossA_coef = np.array([h ** 3 / 48 * (N - j * q) for j in range(1, G + 1)])
        self.B1seg = np.zeros(G)
        for j in range(G):
            for r in range(q):
                k = j * q + r
                if k > 0:
                    self.B1seg[j] += (k + 1) * h * h * ((k + 0.5) * np.log1p(1 / k) - 1)
        self.cseg = np.zeros((G, G + 1))
        for j in range(G):
            self.cseg[j, j] += 1 + j; self.cseg[j, j + 1] -= j
        self.lossB2 = h * h / 24 * self.Wk[0]
        self.cutvec = []
        for (k, (u, v), (un, vn)) in cuts:
            a = np.array(planes[k][0]); b = np.array(planes[k][1])
            Pk = interp_matrix(len(a) - 1, L)
            an, bn = Pk @ a, Pk @ b
            da, db = an[:L] - an[L], bn[:L] - bn[L]
            self.cutvec.append((u * db - v * da, vn * da - un * db))

    def parts(self, om, de):
        sig = np.r_[self.G * np.diff(om), 0.0]
        lA = np.sum(self.lossA_coef * np.abs(sig[1:] - sig[:-1]))
        lB1 = np.sum(self.B1seg * np.abs(self.cseg @ om))
        lB2 = self.lossB2 @ om
        return dict(base=self.base @ om, diag=self.diag @ (de + self.pad), lA=lA, lB1=lB1, lB2=lB2, mass=self.mass @ om)

    def bound(self, om, de):
        p = self.parts(om, de)
        return (p["base"] - p["diag"] - p["lA"] - p["lB1"] - p["lB2"]) / p["mass"]

    def blocks(self, om, de, lam):
        L, N = self.L, self.N
        wf = self.P @ om
        Wn = self.Wk @ om
        Dh = self.P @ (de + self.pad)
        dnode = np.r_[Dh[:1] * 2 * L, Dh[1:] * L]
        dfull = np.r_[dnode, dnode[-2::-1]]
        wlag = np.r_[wf / 2, np.zeros(L)]
        Whalf = Wn / 2
        idx = np.arange(N + 1)
        side = idx < L
        a = np.minimum(idx, N - idx)

        def H(I, J):
            A = np.maximum(a[I][:, None], a[J][None, :])
            same = side[I][:, None] == side[J][None, :]
            M = -wlag[np.abs(I[:, None] - J[None, :])] + np.where(same, Whalf[A], -Whalf[A])
            M = M + np.where(I[:, None] == J[None, :], dfull[I][:, None], 0.0)
            return M
        i = np.arange(L)
        Hii = H(i, i); HiN = H(i, N - i)
        Hin = H(i, np.array([L]))[:, 0]; Hnn = H(np.array([L]), np.array([L]))[0, 0]
        Eo = Hii - HiN
        Ee = Hii + HiN - 2 * Hin[:, None] - 2 * Hin[None, :] + 2 * Hnn
        for (l, r), x in zip(self.cutvec, lam):
            Ee -= x * (np.outer(l, r) + np.outer(r, l))
        return Ee, Eo


def find(name):
    planes, leaves = load_leaves()
    lf = next(l for l in leaves if l.cert.endswith(name))
    om, de, lam = read_cert(os.path.join(PROOF, lf.cert), len(lf.cuts))
    X = Leaf(lf.N, len(de) - 1, lf.cuts, planes, float(lf.pad))
    return lf, X, om, de, lam


if __name__ == "__main__":
    import scipy.linalg as sl
    lf, X, om, de, lam = find(sys.argv[1])
    rec = {tuple(l["path"]): l for l in json.load(open(os.path.join(PROOF, "receipt.json")))["leaves"]}
    print("N", lf.N, "G", X.G, "cuts", len(lf.cuts), "bound", X.bound(om, de), "receipt", float(Fr(rec[lf.address]["bound"])))
    print(X.parts(om, de)); print({k: float(Fr(v)) for k, v in rec[lf.address]["arithmetic"].items()})
    Ee, Eo = X.blocks(om, de, lam)
    for nm, E in (("even", Ee), ("odd", Eo)):
        print(nm, sl.eigh(E, eigvals_only=True, subset_by_index=[0, 2]))
