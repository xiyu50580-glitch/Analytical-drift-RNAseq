"""Supplementary File 3b - robust = TRUE check.

Usage: python3 -I Supplementary_File_3b_robust_check.py pseudobulk_<CELLTYPE>.csv multiome_metadata_type.csv [CELLTYPE]
(CELLTYPE = ASC (default), ODC or OPC; expected DEGs robust=FALSE/TRUE: ASC 280/267, ODC 55/43, OPC 7/11)

Sheffield astrocytes, ALS vs Control, sex + age, non-zero in >= 20% of samples.
limma-trend with eBayes(trend=TRUE, robust=FALSE) and robust=TRUE.
robust=TRUE follows limma's fitFDistRobustly (winsorised moments, loess trend span 0.4,
per-gene outlier df shrinkage); it is a Python re-implementation that could not be checked against R."""
import sys
import numpy as np, pandas as pd
from scipy import special, stats, optimize

x = pd.read_csv(sys.argv[1], index_col=0)
CT = sys.argv[3] if len(sys.argv) > 3 else "ASC"
x.index = x.index.str.replace("|" + CT, "", regex=False)
meta = pd.read_csv(sys.argv[2], header=None).iloc[:, :6]
meta.columns = ["donor", "diagnosis", "subtype", "sex", "clin5", "age"]
meta["sex"] = meta["sex"].str.strip().str.capitalize()
meta = meta[meta.donor.isin(x.index) & meta.diagnosis.isin(["ALS", "Control"])].dropna(subset=["sex", "age"]).set_index("donor")
print("samples", len(meta), meta.diagnosis.value_counts().to_dict())
Y0 = x.loc[meta.index].T
X = np.column_stack([np.ones(len(meta)), (meta.diagnosis == "ALS").astype(float),
                     (meta.sex == "Male").astype(float), meta.age.astype(float)])
keep = ((Y0 > 0).mean(axis=1) >= 0.20) & (Y0.var(axis=1) > 0)
Y = Y0[keep].values; G = Y.shape[0]
n, p = X.shape; df1 = n - p
XtX = np.linalg.inv(X.T @ X); B = Y @ X @ XtX
s2 = ((Y - B @ X.T) ** 2).sum(1) / df1
A = Y.mean(1); su = np.sqrt(XtX[1, 1]); logfc = B[:, 1]


# R lowess (port of clowess), used by limma::loessFit inside fitFDistRobustly
def r_lowess(x, y, f=2/3, nsteps=3):
    o = np.argsort(x, kind="mergesort")
    x = np.asarray(x, float)[o]; y = np.asarray(y, float)[o]
    N = len(x)
    delta = 0.01 * (x[-1] - x[0])
    ns = max(2, min(N, int(f * N + 1e-7)))
    ys = np.zeros(N); rw = np.ones(N); res = np.zeros(N)
    rng = x[-1] - x[0]

    def lowest(i, nleft, nright, userw):          # 0-based indices
        xs = x[i]
        h = max(xs - x[nleft], x[nright] - xs)
        h9, h1 = 0.999 * h, 0.001 * h
        idx = np.arange(nleft, N)
        r = np.abs(x[idx] - xs)
        stop = (r > h9) & (x[idx] > xs)
        nrt = idx[np.argmax(stop)] - 1 if stop.any() else N - 1
        idx = np.arange(nleft, nrt + 1)
        r = np.abs(x[idx] - xs)
        w = np.where(r <= h9, np.where(r <= h1, 1.0, (1 - (r / h) ** 3) ** 3), 0.0)
        if userw:
            w = w * rw[idx]
        a = w.sum()
        if a <= 0:
            return None
        w = w / a
        if h > 0:
            a = np.sum(w * x[idx])
            b = xs - a
            c = np.sum(w * (x[idx] - a) ** 2)
            if np.sqrt(c) > 0.001 * rng:
                w = w * (b / c * (x[idx] - a) + 1.0)
        return np.sum(w * y[idx])

    it = 1
    while it <= nsteps + 1:
        nleft, nright, last, i = 0, ns - 1, -1, 0
        while True:
            if nright < N - 1:
                if x[i] - x[nleft] > x[nright + 1] - x[i]:
                    nleft += 1; nright += 1
                    continue
            val = lowest(i, nleft, nright, it > 1)
            ys[i] = y[i] if val is None else val
            if last < i - 1:
                denom = x[i] - x[last]
                for j in range(last + 1, i):
                    alpha = (x[j] - x[last]) / denom
                    ys[j] = alpha * ys[i] + (1 - alpha) * ys[last]
            last = i
            cut = x[last] + delta
            i = last + 1
            while i < N:
                if x[i] > cut:
                    break
                if x[i] == x[last]:
                    ys[i] = ys[last]; last = i
                i += 1
            i = max(last + 1, i - 1)
            if last >= N - 1:
                break
        res = y - ys
        sc = np.mean(np.abs(res))
        if it > nsteps:
            break
        cmad = 6 * np.median(np.abs(res))
        if cmad < 1e-7 * sc:
            break
        c9, c1 = 0.999 * cmad, 0.001 * cmad
        r = np.abs(res)
        rw = np.where(r <= c1, 1.0, np.where(r <= c9, (1 - (r / cmad) ** 2) ** 2, 0.0))
        it += 1
    return x, ys


def bh(pv):
    m = len(pv); o = np.argsort(pv)[::-1]
    q = np.minimum.accumulate(pv[o] * m / np.arange(m, 0, -1)); r = np.empty(m); r[o] = np.minimum(q, 1); return r


def trigamma_inverse(v):
    y = 0.5 + 1 / v
    for _ in range(50):
        t = special.polygamma(1, y); d = t * (1 - t / v) / special.polygamma(2, y); y += d
        if -d / y < 1e-8: break
    return y


def ns_basis(a, df):
    inner = np.quantile(a, np.linspace(0, 1, df)[1:-1])
    k = np.concatenate([[a.min()], inner, [a.max()]]); K = len(k)
    d = lambda i: (np.clip(a - k[i], 0, None) ** 3 - np.clip(a - k[-1], 0, None) ** 3) / (k[-1] - k[i])
    return np.column_stack([np.ones_like(a), a] + [d(i) - d(K - 2) for i in range(K - 2)])


def fit_fdist(v, d1, cov):
    xs = np.maximum(v, 1e-5 * np.median(v))
    e = np.log(xs) - special.digamma(d1 / 2) + np.log(d1 / 2)
    D = ns_basis(cov, 4); b, *_ = np.linalg.lstsq(D, e, rcond=None); em = D @ b
    ev = ((e - em) ** 2).sum() / (len(e) - 4) - special.polygamma(1, d1 / 2)
    d0 = 2 * trigamma_inverse(ev)
    return np.exp(em + special.digamma(d0 / 2) - np.log(d0 / 2)), d0


def fit_fdist_robustly(v, d1, cov, wtp=(0.05, 0.1)):
    N = len(v)
    s20_nr, d0_nr = fit_fdist(v, d1, cov)
    z = np.log(v)
    xs, ys = r_lowess(cov, z, f=0.4, nsteps=3)
    o = np.argsort(cov, kind="mergesort"); ztrend = np.empty(N); ztrend[o] = ys
    zresid = z - ztrend
    q = np.quantile(zresid, [wtp[0], 1 - wtp[1]])
    zw = np.clip(zresid, q[0], q[1]); zwmean = zw.mean(); zwvar = np.mean((zw - zwmean) ** 2) * N / (N - 1)
    nodes, weights = np.polynomial.legendre.leggauss(128); nodes = (nodes + 1) / 2; weights = weights / 2
    link = lambda t: t / (1 + t); linkinv = lambda t: t / (1 - t)

    def wmom(d2):
        if np.isinf(d2):
            fq = stats.chi2.ppf([wtp[0], 1 - wtp[1]], d1) / d1
            dens = lambda f: stats.chi2.pdf(f * d1, d1) * d1
        else:
            fq = stats.f.ppf([wtp[0], 1 - wtp[1]], d1, d2)
            dens = lambda f: stats.f.pdf(f, d1, d2)
        zq = np.log(fq); qq = link(fq)
        nd = qq[0] + (qq[1] - qq[0]) * nodes; fn = linkinv(nd); zn = np.log(fn)
        f = dens(fn) / (1 - nd) ** 2; q21 = qq[1] - qq[0]
        m = q21 * np.sum(weights * f * zn) + np.sum(zq * np.array(wtp))
        vv = q21 * np.sum(weights * f * (zn - m) ** 2) + np.sum((zq - m) ** 2 * np.array(wtp))
        return m, vv

    mInf, vInf = wmom(np.inf)
    if np.log(zwvar / vInf) <= 0:
        return np.exp(ztrend + zwmean - mInf), np.full(N, np.inf), np.inf
    fun = lambda t: np.log(zwvar / wmom(linkinv(t))[1])
    lo, hi = link(0.5), link(1e6)
    root = optimize.brentq(fun, lo, hi, xtol=1e-10)
    d2 = linkinv(root)
    m, _ = wmom(d2)
    zc = ztrend + zwmean - m; s20 = np.exp(zc)
    F = np.exp(z - zc)
    logTail = stats.f.logsf(F, d1, d2)
    r = stats.rankdata(F)
    logEmp = np.log(N - r + 0.5) - np.log(N)
    logPNO = np.minimum(logTail - logEmp, 0)
    PNO = np.exp(logPNO); PO = -np.expm1(logPNO)
    if np.any(logPNO < 0):
        minLT = logTail.min()
        d2out = np.log(0.5) / minLT * d2
        newLT = stats.f.logsf(F.max(), d1, d2out)
        d2out = np.log(0.5) / newLT * d2out
        shr = PNO * d2 + PO * d2out
        oo = np.argsort(logTail, kind="mergesort"); so = shr[oo]
        mm = np.cumsum(so) / np.arange(1, N + 1); imin = np.argmin(mm)
        so[: imin + 1] = mm[imin]; shr[oo] = np.maximum.accumulate(so)
    else:
        shr = np.full(N, d2)
    return s20, shr, d2


def degs(s0, d0):
    post = (d0 * s0 + df1 * s2) / (d0 + df1)
    dft = np.minimum(df1 + d0, df1 * G)
    t = logfc / (su * np.sqrt(post)); pv = 2 * stats.t.sf(np.abs(t), dft)
    q = bh(pv); sig = q < 0.05
    return sig.sum(), (sig & (logfc > 0)).sum(), sig

s0, d0 = fit_fdist(s2, df1, A)
n0, u0, sig0 = degs(s0, d0)
print(f"genes {G}; robust=FALSE: df.prior {d0:.3f}, DEGs {n0} (up {u0})")
s0r, d0r, d2 = fit_fdist_robustly(s2, df1, A)
n1, u1, sig1 = degs(s0r, d0r)
print(f"robust=TRUE: df2 {d2:.3f}, df.prior range {np.min(d0r):.3f}-{np.max(d0r):.3f}, genes shrunk {np.sum(d0r < d2 - 1e-9)}, DEGs {n1} (up {u1})")
print("overlap", (sig0 & sig1).sum(), "Jaccard", round((sig0 & sig1).sum() / (sig0 | sig1).sum(), 3))
