"""DeconvHisto: numerical engine.

Mirrors, step by step, the JavaScript engine of the web app (docs/app/index.html):
cell fractions, batch correction, per-sample permutation p-value, signature
building from single-cell data, cell-type-specific expression at group and
sample level, differential testing, and reliability classes.

Matrices use genes in rows. Expression is on the linear scale (TPM or CPM).
"""
from __future__ import annotations

import numpy as np
from scipy import stats
from scipy.optimize import nnls as _nnls

# Reliability thresholds: half-width of the 95% CI relative to the estimate itself.
# Above 1 the interval includes zero: expression is not detected in that population.
RELIABLE, UNCERTAIN = 0.5, 1.0
CLASS_NAMES = ("reliable", "uncertain", "not detected", "not assessable")
R2_RESOLVED = 0.5


# ---------------------------------------------------------------- utilities
def weighted_nnls(X, y, w=None):
    """argmin_b sum_i w_i (y_i - X_i b)^2 subject to b >= 0."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    if w is not None:
        sw = np.sqrt(np.clip(np.asarray(w, float), 0, None))
        X, y = X * sw[:, None], y * sw
    return _nnls(X, y, maxiter=50 * X.shape[1] + 100)[0]


def bh(p):
    """Benjamini-Hochberg q-values; NaN entries are ignored and stay NaN."""
    p = np.asarray(p, float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return q
    order = np.argsort(p[ok])
    ranked = p[ok][order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def to_linear(values):
    """Undo log2(x+1) when the matrix looks log-transformed (max below 50)."""
    values = np.asarray(values, float)
    mx = np.nanmax(values) if values.size else 0.0
    if 0 < mx < 50:
        return np.clip(2.0 ** values - 1.0, 0, None), True
    return values, False


# ---------------------------------------------------------------- fractions
def fractions_one(S, y):
    """Fractions of one sample: iteratively reweighted non-negative least squares.

    Weights are the inverse of the expected expression (so highly expressed
    genes do not dominate) times a Huber weight (against outlier genes).
    Returns (fractions summing to 1, unnormalised coefficients, Pearson r of the fit).
    """
    S = np.asarray(S, float)
    y = np.asarray(y, float)
    ms = S.mean(axis=1)
    w = 1.0 / (ms + 0.05 * np.median(ms) + 1e-9)
    f = weighted_nnls(S, y, w)
    for _ in range(5):
        pred = S @ f
        eps = 0.05 * np.median(pred) + 1e-9
        u = (y - pred) / np.sqrt(pred + eps)
        au = np.abs(u)
        sc = 1.4826 * np.median(au) + 1e-12
        hub = np.where(au > 1.345 * sc, 1.345 * sc / np.maximum(au, 1e-300), 1.0)
        w = hub / (pred + eps)
        f = weighted_nnls(S, y, w)
    pred = S @ f
    tot = f.sum()
    sy, sp = y - y.mean(), pred - pred.mean()
    den = np.sqrt((sy @ sy) * (sp @ sp))
    r = float(sy @ sp / den) if den > 0 else np.nan
    return (f / tot if tot > 0 else np.full_like(f, np.nan)), f, r


def batch_correct(S, B, n_iter=3):
    """Gene-wise multiplicative factor between reference and mixture.

    For each signature gene the factor is the median, across samples, of the
    log ratio between observed and reconstructed expression. Factors are
    centred within the marker genes of each cell type: a factor shared by all
    markers of one type is indistinguishable from a change in its fraction.
    Returns (corrected signature, log factors).
    """
    S = np.asarray(S, float)
    B = np.asarray(B, float)
    M, K = S.shape
    n = B.shape[1]
    own = S.argmax(axis=1)
    la = np.zeros(M)
    cur = S.copy()
    lim = np.log(8.0)
    for _ in range(n_iter):
        raw = np.array([fractions_one(cur, B[:, s])[1] for s in range(n)])  # n x K
        pred = cur @ raw.T  # M x n
        eps = 0.05 * (B.mean(axis=1) + pred.mean(axis=1)) + 1e-9
        d = np.median(np.log((B + eps[:, None]) / (pred + eps[:, None])), axis=1)
        overall = np.median(d)
        centre = np.zeros(M)
        for k in range(K):
            idx = own == k
            if idx.any():
                centre[idx] = np.median(d[idx]) if idx.sum() >= 3 else overall
        d = d - centre
        la = np.clip(la + d * n / (n + 3.0), -lim, lim)
        cur = S * np.exp(la)[:, None]
    return cur, la


NONREF = "Non-reference"


def non_reference(total, mode="off", known=None):
    """Content not covered by the reference, from the share of each sample
    that the reference populations explain.

    total: per sample, the sum of the unnormalised coefficients after scaling
    the sample to one million. mode: "off"; "relative" (shortfall against the
    95th percentile of the samples: any platform, a minimum estimate);
    "absolute" (1 - total: mixture and reference on the same TPM/CPM scale);
    "known" (values supplied in `known`, between 0 and 1).
    """
    total = np.asarray(total, float)
    ok = np.sort(total[np.isfinite(total)])
    c = float(np.quantile(ok, 0.95)) if ok.size else np.nan
    rel = np.clip(1 - total / c, 0, 1) if c > 0 else np.full(total.size, np.nan)
    o = {"mode": mode, "total": total, "scale": c, "other": None, "skipped": None,
         "spread": float(np.nanmedian(rel)) if ok.size else np.nan,
         "abs_median": float(np.median(ok)) if ok.size else np.nan}
    if mode == "absolute":
        o["other"] = np.clip(1 - total, 0, 1)
    elif mode == "relative":
        if total.size < 8:
            o["skipped"] = "at least 8 samples are needed to estimate it relative to the fullest sample"
        else:
            o["other"] = rel
    elif mode == "known":
        k = None if known is None else np.asarray(known, float)
        if k is None or not np.isfinite(k).all():
            o["skipped"] = "the metadata column is missing or has no value for some samples"
        else:
            o["other"] = np.clip(k, 0, 1)
    elif mode != "off":
        raise ValueError("mode must be off, relative, absolute or known")
    if o["other"] is not None and not np.isfinite(o["other"]).all():
        o["other"], o["skipped"] = None, "the mixture has samples without signal"
    return o


def deconvolve(bulk, signature, batch=False, perm=0, seed=1, nonref="off", known=None):
    """Cell fractions for every sample of a bulk mixture.

    bulk, signature: pandas DataFrames, genes in rows. Returns a dict with
    F (samples x types), fit (Pearson r), pval (permutation, or None),
    used/total signature genes, and batch information.
    """
    import pandas as pd

    bidx = {str(g).upper(): i for i, g in reversed(list(enumerate(bulk.index)))}
    bdash = {str(g).upper().replace(".", "-"): i for i, g in reversed(list(enumerate(bulk.index)))}
    rows_s, rows_b = [], []
    for i, g in enumerate(signature.index):
        u = str(g).upper()
        j = bidx.get(u)
        if j is None:  # tolerate "." written for "-" in gene symbols
            j = bdash.get(u.replace(".", "-"))
        if j is not None:
            rows_s.append(i)
            rows_b.append(j)
    K = signature.shape[1]
    if len(rows_s) < K + 2:
        raise ValueError(
            f"Only {len(rows_s)} signature genes are present in the mixture: "
            "check that both files use the same gene symbols."
        )
    S = signature.to_numpy(float)[rows_s]
    Bfull = bulk.to_numpy(float)
    B = Bfull[rows_b]
    n = B.shape[1]
    info = {"applied": False, "skipped": bool(batch)}
    if batch and n >= 6:
        S, la = batch_correct(S, B)
        info = {"applied": True, "skipped": False, "log_factor": la}
    F = np.empty((n, K))
    fit = np.empty(n)
    tot = np.empty(n)
    cs = np.where(Bfull > 0, Bfull, 0).sum(axis=0)
    for s in range(n):
        F[s], raw, fit[s] = fractions_one(S, B[:, s])
        tot[s] = raw.sum() * 1e6 / cs[s] if cs[s] > 0 else np.nan
    nr = non_reference(tot, nonref, known)
    cols = list(signature.columns)
    if nr["other"] is not None:
        F = np.column_stack([F * (1 - nr["other"])[:, None], nr["other"]])
        cols.append(NONREF)
    pval = None
    if perm and perm > 0:
        rng = np.random.default_rng(seed)
        null = np.empty(perm)
        for i in range(perm):
            y = Bfull[rng.integers(0, Bfull.shape[0], S.shape[0]), rng.integers(0, n, S.shape[0])]
            r = fractions_one(S, y)[2]
            null[i] = r if np.isfinite(r) else -1.0
        pval = np.array([((null >= r).sum() + 1) / (perm + 1) for r in fit])
    return {
        "F": pd.DataFrame(F, index=bulk.columns, columns=cols),
        "nonref": nr,
        "fit": pd.Series(fit, index=bulk.columns),
        "pval": None if pval is None else pd.Series(pval, index=bulk.columns),
        "used": len(rows_s),
        "total": signature.shape[0],
        "batch": info,
    }


def cond_number(S):
    ev = np.linalg.eigvalsh(S.T @ S)
    return float(np.sqrt(ev.max() / ev.min())) if ev.min() > ev.max() * 1e-14 else np.inf


def build_signature(sc, grid=(200,)):
    """Signature matrix from an annotated single-cell matrix.

    sc: DataFrame, genes in rows, one column per cell, column label = cell type.
    Cells are normalised to CPM and averaged by type. Marker genes are ranked by
    the log2 ratio to the second-highest type; up to 200 markers are kept per type
    (`grid` lists the numbers tried; with several, the one with the lowest
    condition number is kept).
    """
    import pandas as pd

    labels = pd.Index([str(c) for c in sc.columns])
    types = list(dict.fromkeys(labels))
    K = len(types)
    if K < 2:
        raise ValueError("The single-cell reference needs at least two cell types in its header.")
    X = sc.to_numpy(float)
    lib = X.sum(axis=0)
    cpm = np.divide(X, lib, out=np.zeros_like(X), where=lib > 0) * 1e6
    lab = np.array([types.index(l) for l in labels])
    cnt = np.array([(lab == k).sum() for k in range(K)])
    mu = np.stack([cpm[:, lab == k].mean(axis=1) for k in range(K)], axis=1)
    expr = np.stack([((X[:, lab == k] > 0) & (lib[lab == k] > 0)).mean(axis=1) for k in range(K)], axis=1)
    order = np.argsort(-mu, axis=1, kind="stable")
    b1 = order[:, 0]
    v1 = mu[np.arange(len(mu)), b1]
    v2 = mu[np.arange(len(mu)), order[:, 1]]
    fc = np.log2((v1 + 1) / (v2 + 1))
    ok = (expr[np.arange(len(mu)), b1] >= 0.25) & (v1 >= 5) & (fc >= 0.5)
    cand = []
    for k in range(K):
        idx = np.where(ok & (b1 == k))[0]
        cand.append(idx[np.argsort(-fc[idx], kind="stable")])
    best = None
    for G in grid:
        sel = np.concatenate([c[:G] for c in cand]) if cand else np.array([], int)
        if len(sel) < K + 2:
            continue
        kp = cond_number(mu[sel])
        if best is None or kp < best[1]:
            best = (G, kp, sel)
    if best is None:
        raise ValueError("Not enough marker genes found in the single-cell reference.")
    G, kp, sel = best
    sig = pd.DataFrame(mu[sel], index=sc.index[sel], columns=types)
    info = {"per_type": G, "kappa": kp, "cells": dict(zip(types, cnt.tolist())),
            "weak": [t for t, c in zip(types, cand) if len(c) < 5]}
    return sig, info


def collapse(F, top_n=7, other_name="Other populations", pin=NONREF):
    """Keep the top_n most abundant types; merge the rest into one column.
    The column named `pin` is never merged."""
    order = F.mean(axis=0).sort_values(ascending=False, kind="stable").index
    if F.shape[1] <= top_n:
        return F[order], []
    keep, rest = list(order[: top_n - 1]), list(order[top_n - 1:])
    if pin in rest:
        rest.remove(pin)
        rest.insert(0, keep.pop())
        keep.append(pin)
    out = F[keep].copy()
    out[other_name] = F[rest].sum(axis=1)
    return out, rest


# ------------------------------------------------- cell-type expression, tests
def expr_model(x, F, grp, G, subj=None, ca=0, cb=1):
    """Cell-type-specific expression of one gene, by group, with tests.

    x: bulk expression (n). F: fractions (n x K). grp: group index per sample.
    subj: subject label per sample for paired designs, or None.
    Contrast: group cb versus group ca.

    Returns a dict: mu (G x K, weighted NNLS), se and hw (95% half-width) from
    the unconstrained weighted fit, cls (0 reliable, 1 uncertain, 2 not detected,
    3 not assessable), lfc, t, p,
    p_global (F-test when G > 2), pairs (t, p and lfc for every pair of groups,
    group b versus group a), df, reason (why tests are missing, or None).
    """
    x = np.asarray(x, float)
    F = np.asarray(F, float)
    grp = np.asarray(grp, int)
    n, K = F.shape
    mx = x.mean()
    floor = (0.05 * mx) ** 2 + 1e-12
    w = np.ones(n)
    mu = np.full((G, K), np.nan)
    for _ in range(3):  # multiplicative noise: weights 1 / fitted^2
        for g in range(G):
            i = grp == g
            if i.any():
                mu[g] = weighted_nnls(F[i], x[i], w[i])
        fitted = np.einsum("ik,ik->i", F, np.nan_to_num(mu)[grp])
        w = 1.0 / (fitted ** 2 + floor)

    out = {"mu": mu, "xbar": mx, "t": np.full(K, np.nan), "p": np.full(K, np.nan),
           "p_global": np.full(K, np.nan), "lfc": np.full(K, np.nan), "df": np.nan, "reason": None,
           "se": np.full((G, K), np.nan), "hw": np.full((G, K), np.nan), "cls": np.full((G, K), 3, int)}

    def fit(levels):
        n_s = 0 if levels is None else int(levels.max())
        p = K * G + n_s
        df = n - p
        if df < 1:
            return f"too few samples: {n} samples for {p} parameters"
        R = np.zeros((n, p))
        for i in range(n):
            R[i, grp[i] * K: grp[i] * K + K] = F[i]
            if levels is not None and levels[i] > 0:
                R[i, K * G + levels[i] - 1] = 1.0
        XtX = (R * w[:, None]).T @ R
        d = np.diag(XtX)
        if np.any(d <= 0):
            return "model not estimable: a population is absent or constant in one group"
        sd = np.sqrt(d)
        scaled = XtX / np.outer(sd, sd)
        if np.linalg.cond(scaled) > 1e9:
            return "model not estimable: a population is absent or constant in one group"
        inv = np.linalg.inv(scaled) / np.outer(sd, sd)
        beta = inv @ ((R * w[:, None]).T @ x)
        rss = float(w @ (x - R @ beta) ** 2)
        return inv, beta, rss / df, df

    f0 = fit(None)
    if not isinstance(f0, str):
        inv, _, s2, df0 = f0
        tq = stats.t.ppf(0.975, df0)
        var = np.diag(inv)[: K * G].reshape(G, K)
        se = np.sqrt(np.clip(s2 * var, 0, None))
        hw = tq * se
        est = np.nan_to_num(mu)
        ratio = np.where(est > 0, hw / np.where(est > 0, est, 1.0), np.inf)  # interval relative to the estimate itself
        out["se"], out["hw"] = se, hw
        out["cls"] = np.where(ratio <= RELIABLE, 0, np.where(ratio <= UNCERTAIN, 1, 2))
    out["pairs"] = []
    if G > 1:
        pc = 0.1 * mx + 1e-9
        out["lfc"] = np.log2((mu[cb] + pc) / (mu[ca] + pc))
        for a in range(G):
            for b in range(a + 1, G):
                out["pairs"].append({"a": a, "b": b, "t": np.full(K, np.nan), "p": np.full(K, np.nan),
                                     "lfc": np.log2((mu[b] + pc) / (mu[a] + pc))})
    if G < 2:
        out["reason"] = "single group"
        return out
    levels = None
    if subj is not None:
        seen = {}
        levels = np.array([seen.setdefault(s, len(seen)) for s in subj])
    ft = fit(levels) if subj is not None else f0
    if isinstance(ft, str):
        out["reason"] = ft
        return out
    inv, beta, s2, df = ft
    out["df"] = df
    for pr in out["pairs"]:  # every pair of groups, from the same fit
        for k in range(K):
            ia, ib = pr["a"] * K + k, pr["b"] * K + k
            v = inv[ia, ia] + inv[ib, ib] - 2 * inv[ia, ib]
            if v > 0 and s2 > 0:
                pr["t"][k] = (beta[ib] - beta[ia]) / np.sqrt(s2 * v)
                pr["p"][k] = 2 * stats.t.sf(abs(pr["t"][k]), df)
    for k in range(K):
        a, b = ca * K + k, cb * K + k
        v = inv[a, a] + inv[b, b] - 2 * inv[a, b]
        if v > 0 and s2 > 0:
            out["t"][k] = (beta[b] - beta[a]) / np.sqrt(s2 * v)
            out["p"][k] = 2 * stats.t.sf(abs(out["t"][k]), df)
        if G > 2 and s2 > 0:
            idx = [g * K + k for g in range(1, G)]
            L = np.zeros((G - 1, len(beta)))
            for r, j in enumerate(idx):
                L[r, j], L[r, k] = 1.0, -1.0
            d = L @ beta
            try:
                qf = float(d @ np.linalg.solve(L @ inv @ L.T, d))
                out["p_global"][k] = stats.f.sf(qf / ((G - 1) * s2), G - 1, df)
            except np.linalg.LinAlgError:
                pass
    return out


def hires(x, F, grp, mu):
    """Sample-level cell-type expression: conditional expectation in a
    hierarchical Gaussian model. Returns (Z: n x K, r2: share of individual
    variation resolved per cell type)."""
    x = np.asarray(x, float)
    F = np.asarray(F, float)
    grp = np.asarray(grp, int)
    n, K = F.shape
    m = np.nan_to_num(mu)
    r = x - np.einsum("ik,ik->i", F, m[grp])
    A = np.hstack([F ** 2, np.ones((n, 1))])
    v = weighted_nnls(A, r ** 2)
    mbar = np.nanmean(np.where(np.isfinite(mu), mu, np.nan), axis=0)
    mbar = np.nan_to_num(mbar)
    var = np.maximum(v[:K], 0.01 * mbar ** 2 + 1e-12)
    tau = max(v[K], 0.01 * float(np.mean(r ** 2)) + 1e-9)
    den = (F ** 2) @ var + tau
    Z = np.clip(m[grp] + var[None, :] * F * (r / den)[:, None], 0, None)
    r2 = ((F ** 2) * var[None, :] / den[:, None]).mean(axis=0)
    return Z, r2


def learn_programmes(sc, genes, names=None, r_max=8, smooth=10, min_cells=40):
    """Expression programmes of each population, learned from annotated single cells.

    sc: DataFrame, genes in rows, one column per cell, column label = cell type.
    genes: the genes for which loadings are returned (absent genes get zeros).
    Cells are normalised to CPM; each cell is averaged with its `smooth` nearest
    cells of the same type; the principal components of the log profiles are the
    programmes. Returns {type: array (len(genes), r)}; types with fewer than
    min_cells cells are left out.
    """
    labels = np.array([str(c) for c in sc.columns])
    C = sc.to_numpy(float)
    C = C / np.maximum(C.sum(axis=0, keepdims=True), 1e-12) * 1e6
    pos = {str(g): i for i, g in reversed(list(enumerate(sc.index)))}
    have = np.array([str(g) in pos for g in genes])
    gi = np.array([pos[str(g)] for g, h in zip(genes, have) if h], int)
    out = {}
    for t in (names if names is not None else list(dict.fromkeys(labels))):
        ix = np.where(labels == str(t))[0]
        r = int(min(r_max, len(ix) // 8))
        if len(ix) < min_cells or r < 1 or not len(gi):
            continue
        L = np.log1p(C[:, ix])
        hv = np.argsort(-L.var(axis=1), kind="stable")[:2000]
        S = np.corrcoef((L[hv] - L[hv].mean(axis=1, keepdims=True)).T)
        nb = np.argsort(-np.nan_to_num(S, nan=-1.0), axis=1, kind="stable")[:, : min(smooth, len(ix))]
        M = np.log1p(C[gi][:, ix][:, nb].mean(axis=2))
        M = M - M.mean(axis=1, keepdims=True)
        U, sv, _ = np.linalg.svd(M, full_matrices=False)
        load = np.zeros((len(genes), r))
        load[have] = U[:, :r] * (sv[:r] / np.sqrt(len(ix)))[None, :]
        out[str(t)] = load
    return out


def fit_programmes(X, F, MU, grp, L, names, min_fraction=0.10):
    """Activity of the programmes in every sample, estimated on many genes jointly.

    X: genes x samples (bulk, linear); F: samples x K; MU: genes x groups x K
    (group estimates of the expression model); L: {population: genes x r}
    from learn_programmes, rows aligned with X; names: the K populations.
    A population receives programmes only if they improve the prediction of
    genes left out of the fit. Returns None when no population qualifies.
    """
    X = np.asarray(X, float)
    F = np.asarray(F, float)
    grp = np.asarray(grp, int)
    MU = np.nan_to_num(np.asarray(MU, float))
    G, n = X.shape
    Ms = MU[:, grp, :]                                    # genes x samples x K
    fit = np.einsum("gsk,sk->gs", Ms, F) + 1e-9
    W = 1.0 / (fit + 0.1 * X.mean(axis=1, keepdims=True) + 1e-9) ** 2
    R = X - fit
    a_rows, b_rows = np.arange(0, G, 2), np.arange(1, G, 2)
    base = float((W[b_rows] * R[b_rows] ** 2).sum())

    def solve(spec, rows):
        owner = np.concatenate([np.full(r, k) for k, r, _ in spec]).astype(int)
        lam = np.concatenate([np.full(r, l) for _, r, l in spec])
        Lcat = np.hstack([L[names[k]][:, :r] for k, r, _ in spec])
        A = np.zeros((n, len(owner)))
        for s in range(n):
            B = Lcat * (Ms[:, s, :][:, owner] * F[s, owner][None, :])
            Bw = B[rows] * W[rows, s][:, None]
            A[s] = np.linalg.solve(B[rows].T @ Bw + np.diag(lam), Bw.T @ R[rows, s])
        return A, owner, Lcat

    def held_out(spec):
        A, owner, Lcat = solve(spec, a_rows)
        err = 0.0
        for s in range(n):
            B = Lcat[b_rows] * (Ms[b_rows, s, :][:, owner] * F[s, owner][None, :])
            err += float((W[b_rows, s] * (R[b_rows, s] - B @ A[s]) ** 2).sum())
        return err

    spec, gains = [], {}
    for k, nm in enumerate(names):
        if nm not in L or F[:, k].mean() < min_fraction or base <= 0:
            continue
        avail = L[nm].shape[1]
        best = None
        for r in sorted({min(4, avail), min(8, avail)}):
            for lam in (0.1, 1.0):
                e = held_out([(k, r, lam)])
                if best is None or e < best[0]:
                    best = (e, r, lam)
        gains[nm] = 1 - best[0] / base
        if best[0] < 0.98 * base:
            spec.append((k, best[1], best[2]))
    if not spec:
        return None
    A, owner, _ = solve(spec, np.arange(G))
    return {"A": A, "owner": owner, "spec": spec, "chosen": {names[k]: r for k, r, _ in spec},
            "held_out": held_out(spec) / base, "gains": gains}


def hires_programmes(x, F, grp, mu, loadings, prog):
    """Sample-level expression with programmes: the programme part first, then
    the remainder distributed by `hires`. loadings: {population: vector} for
    this gene. Same return values as `hires`."""
    x = np.asarray(x, float)
    F = np.asarray(F, float)
    grp = np.asarray(grp, int)
    m = np.nan_to_num(mu)[grp]
    Zp = m.copy()
    c0 = 0
    for k, r, _ in prog["spec"]:
        Zp[:, k] = m[:, k] * (1 + prog["A"][:, c0:c0 + r] @ np.asarray(loadings[k])[:r])
        c0 += r
    Zp = np.clip(Zp, 0, None)
    Zc, r2 = hires(x - (F * Zp).sum(axis=1) + (F * m).sum(axis=1), F, grp, mu)
    return np.clip(Zp + Zc - m, 0, None), r2


def frac_tests(F, grp, G, subj=None, ca=0, cb=1):
    """Group means of the fractions and tests: Welch t, paired t, one-way ANOVA."""
    F = np.asarray(F, float)
    grp = np.asarray(grp, int)
    K = F.shape[1]
    means = np.array([F[grp == g].mean(axis=0) if (grp == g).any() else np.full(K, np.nan) for g in range(G)])
    p = np.full(K, np.nan)
    pg = np.full(K, np.nan)
    if G < 2:
        return means, p, pg
    for k in range(K):
        a, b = F[grp == ca, k], F[grp == cb, k]
        if subj is not None:
            sa = {s: v for s, v, g in zip(subj, F[:, k], grp) if g == ca}
            sb = {s: v for s, v, g in zip(subj, F[:, k], grp) if g == cb}
            d = np.array([sb[s] - sa[s] for s in sa if s in sb])
            if len(d) >= 2 and d.std(ddof=1) > 0:
                p[k] = stats.ttest_1samp(d, 0.0).pvalue
        elif len(a) >= 2 and len(b) >= 2 and (a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b)) > 0:
            p[k] = stats.ttest_ind(b, a, equal_var=False).pvalue
        if G > 2:
            groups = [F[grp == g, k] for g in range(G) if (grp == g).any()]
            if sum(len(g) for g in groups) - len(groups) >= 1:
                pg[k] = stats.f_oneway(*groups).pvalue
    return means, p, pg


def frac_pairs(F, grp, G, subj=None):
    """Differential abundance for every pair of groups (b versus a): Welch t-test,
    or paired t-test when subj is given. Returns a list of dicts with a, b,
    diff (mean difference) and p, one value per population."""
    F = np.asarray(F, float)
    grp = np.asarray(grp, int)
    out = []
    for a in range(G):
        for b in range(a + 1, G):
            means, p, _ = frac_tests(F, np.where(grp == a, 0, np.where(grp == b, 1, 2)), 3 if G > 2 else 2, subj, 0, 1) \
                if G > 2 else frac_tests(F, grp, 2, subj, 0, 1)
            out.append({"a": a, "b": b, "diff": means[1] - means[0], "p": p})
    return out
