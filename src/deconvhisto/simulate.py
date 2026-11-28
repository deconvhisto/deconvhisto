"""Simulated bulk mixtures with known composition and known cell-type expression.

Same design as the demo dataset of the web app: six cell types, two groups,
300 signature genes (50 markers per type) and six genes of interest with
planted cell-type-specific effects. Used by the tests and the benchmark.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

TYPES = ["Tumour cells", "Fibroblasts", "T cells", "Macrophages", "Endothelial cells", "B cells"]
GROUPS = ["Control", "Treated"]
BASE = np.array([[0.46, 0.22, 0.08, 0.11, 0.08, 0.05], [0.33, 0.20, 0.20, 0.14, 0.08, 0.05]])
# gene -> expression per cell type in [control, treated]
GOI = {
    "PDCD1": [[2, 1, 40, 3, 1, 6], [2, 1, 115, 3, 1, 6]],
    "GZMB": [[1, 1, 30, 4, 1, 2], [1, 1, 95, 4, 1, 2]],
    "CD274": [[30, 5, 8, 60, 6, 4], [30, 5, 8, 150, 6, 4]],
    "COL1A1": [[12, 900, 3, 8, 25, 2], [12, 450, 3, 8, 25, 2]],
    "MKI67": [[120, 10, 14, 6, 8, 12], [55, 10, 14, 6, 8, 12]],
    "VEGFA": [[200, 80, 6, 35, 40, 5], [200, 80, 6, 35, 40, 5]],
}


def simulate(seed=7, n=40, paired=False, ref_noise=0.15, cell_cv=0.22, bulk_noise=0.06):
    """Return dict(bulk, signature, meta, goi, truth)."""
    rng = np.random.default_rng(seed)
    K = len(TYPES)
    sig_true = np.empty((K * 50, K))
    for k in range(K):
        for i in range(50):
            hi = np.exp(5.5 + 1.1 * rng.standard_normal())
            row = hi * np.exp(-3.2 + 0.9 * rng.standard_normal(K))
            row[k] = hi
            sig_true[k * 50 + i] = row
    sig_genes = [f"SIG{i + 1:03d}" for i in range(K * 50)]
    grp = np.array([0 if i < n // 2 else 1 for i in range(n)])
    F = BASE[grp] * np.exp(0.38 * rng.standard_normal((n, K)))
    F /= F.sum(axis=1, keepdims=True)
    half = n // 2
    samples = [("TRT_" if g else "CTR_") + f"{(i % half) + 1:02d}" for i, g in enumerate(grp)]
    subjects = [f"S{(i % half) + 1:02d}" for i in range(n)]

    def mix(mu_by_group):
        Z = np.asarray(mu_by_group, float)[grp] * np.exp(cell_cv * rng.standard_normal((n, K)))
        x = (F * Z).sum(axis=1) * np.exp(bulk_noise * rng.standard_normal(n))
        return x, Z

    rows, names, Ztrue = [], [], {}
    for g, r in zip(sig_genes, sig_true):
        rows.append(mix([r, r])[0])
        names.append(g)
    for g, m in GOI.items():
        x, Z = mix(m)
        rows.append(x)
        names.append(g)
        Ztrue[g] = Z
    bulk = pd.DataFrame(np.array(rows), index=names, columns=samples)
    signature = pd.DataFrame(sig_true * np.exp(ref_noise * rng.standard_normal(sig_true.shape)),
                             index=sig_genes, columns=TYPES)
    meta = pd.DataFrame({"group": [GROUPS[g] for g in grp]}, index=samples)
    if paired:
        meta["subject"] = subjects
    return {"bulk": bulk, "signature": signature, "meta": meta, "goi": list(GOI),
            "truth": {"F": pd.DataFrame(F, index=samples, columns=TYPES), "grp": grp,
                      "goi": {g: np.asarray(m, float) for g, m in GOI.items()}, "Z": Ztrue}}
