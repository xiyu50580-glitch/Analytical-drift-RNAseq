"""Supplementary File 3 - agent-independent reference analysis.

Sheffield snRNA-seq pseudo-bulk, astrocytes (ASC), ALS vs Control, covariates sex + age.
Expression values are ln(counts per 10,000 + 1) and are analysed on that scale.

Two tests are reported for each gene filter:
  * OLS + BH      : per-gene ordinary least squares t-test, Benjamini-Hochberg FDR
  * limma-trend   : numpy/scipy re-implementation of limma lmFit + eBayes(trend=TRUE, robust=FALSE)
                    (squeezeVar/fitFDist with a natural-spline trend in average expression, splines::ns df=4)

Validation: with the filter "non-zero in >= 23 samples" this re-implementation returns the
same 308 DEGs as Bioconductor limma 3.99.0 (session v2.4-02).

Usage: python3 -I Supplementary_File_3_reference_analysis.py pseudobulk_ASC_ODC_OPC.csv multiome_metadata_type.csv out_dir
Requires numpy, scipy, pandas.
"""
import sys
import numpy as np
import pandas as pd
from scipy import special, stats

FDR_THRESHOLD = 0.05
CELL_TYPE = "ASC"
expr_path, meta_path, out_dir = sys.argv[1:4]

# ---------------------------------------------------------------- data
x = pd.read_csv(expr_path, index_col=0)
x = x[x.index.str.endswith("|" + CELL_TYPE)]
x.index = x.index.str.replace("|" + CELL_TYPE, "", regex=False)
meta = pd.read_csv(meta_path, header=None).iloc[:, :6]
meta.columns = ["donor", "diagnosis", "subtype", "sex", "clin5", "age"]
meta["sex"] = meta["sex"].str.strip().str.capitalize()           # "male" -> "Male"
meta = meta[meta.donor.isin(x.index) & meta.diagnosis.isin(["ALS", "Control"])]
meta = meta.dropna(subset=["sex", "age"]).set_index("donor")
assert len(meta) == 68
Y0 = x.loc[meta.index].T                                          # genes x samples
X = np.column_stack([np.ones(len(meta)),
                     (meta.diagnosis == "ALS").astype(float),
                     (meta.sex == "Male").astype(float),
                     meta.age.astype(float)])

# ---------------------------------------------------------------- helpers
def bh(p):
    n = len(p); o = np.argsort(p)[::-1]
    q = np.minimum.accumulate(p[o] * n / np.arange(n, 0, -1))
    out = np.empty(n); out[o] = np.minimum(q, 1); return out

def trigamma_inverse(v):
    y = 0.5 + 1 / v
    for _ in range(50):
        t = special.polygamma(1, y)
        d = t * (1 - t / v) / special.polygamma(2, y)
        y += d
        if -d / y < 1e-8:
            break
    return y

def ns_basis(a, df):
    """Spans the same space as splines::ns(a, df, intercept=TRUE)."""
    inner = np.quantile(a, np.linspace(0, 1, df)[1:-1])
    k = np.concatenate([[a.min()], inner, [a.max()]]); K = len(k)
    d = lambda i: (np.clip(a - k[i], 0, None) ** 3 - np.clip(a - k[-1], 0, None) ** 3) / (k[-1] - k[i])
    return np.column_stack([np.ones_like(a), a] + [d(i) - d(K - 2) for i in range(K - 2)])

def analyse(keep, label):
    Y = Y0[keep].values
    n, p = X.shape
    XtX = np.linalg.inv(X.T @ X)
    B = Y @ X @ XtX
    df = n - p
    s2 = ((Y - B @ X.T) ** 2).sum(1) / df
    su = np.sqrt(np.diag(XtX))
    A = Y.mean(1)
    # OLS
    t_ols = B[:, 1] / (su[1] * np.sqrt(s2))
    p_ols = 2 * stats.t.sf(np.abs(t_ols), df)
    # limma-trend: fitFDist with covariate = Amean
    xs = np.maximum(s2, 1e-5 * np.median(s2))
    e = np.log(xs) - special.digamma(df / 2) + np.log(df / 2)
    splinedf = 4
    D = ns_basis(A, splinedf)
    b, *_ = np.linalg.lstsq(D, e, rcond=None)
    em = D @ b
    ev = ((e - em) ** 2).sum() / (len(e) - splinedf) - special.polygamma(1, df / 2)
    d0 = 2 * trigamma_inverse(ev)
    s0 = np.exp(em + special.digamma(d0 / 2) - np.log(d0 / 2))
    post = (d0 * s0 + df * s2) / (d0 + df)
    t_l = B[:, 1] / (su[1] * np.sqrt(post))
    p_l = 2 * stats.t.sf(np.abs(t_l), df + d0)
    res = pd.DataFrame({"gene": Y0.index[keep], "logFC_ln": B[:, 1], "log2FC": B[:, 1] / np.log(2),
                        "AveExpr": A, "t_OLS": t_ols, "P_OLS": p_ols, "FDR_OLS": bh(p_ols),
                        "t_limma_trend": t_l, "P_limma_trend": p_l, "FDR_limma_trend": bh(p_l)})
    res = res.sort_values("P_limma_trend")
    res.to_csv(f"{out_dir}/reference_ASC_{label}.csv", index=False)
    so, sl = res.FDR_OLS < FDR_THRESHOLD, res.FDR_limma_trend < FDR_THRESHOLD
    j = (so & sl).sum() / (so | sl).sum()
    print(f"[{label}] genes tested {len(res):,}; df.prior {d0:.3f}; "
          f"DEGs OLS+BH {so.sum()} (up {(so & (res.logFC_ln > 0)).sum()}); "
          f"DEGs limma-trend {sl.sum()} (up {(sl & (res.logFC_ln > 0)).sum()}); Jaccard {j:.3f}")

nonzero_var = Y0.var(axis=1) > 0
analyse(((Y0 > 0).mean(axis=1) >= 0.20) & nonzero_var, "filter_nonzero_20pct")
analyse(((Y0 > 0).sum(axis=1) >= 23) & nonzero_var, "filter_nonzero_23samples")
