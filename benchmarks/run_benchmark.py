"""Reproducible simulation benchmark for the application note.

Run:  python benchmarks/run_benchmark.py            (needs scikit-learn for the nu-SVR comparison)
Writes benchmarks/results.json and benchmarks/results.md.
"""
import json
import os
import sys
import warnings
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import deconvhisto as dh  # noqa: E402
from deconvhisto import core  # noqa: E402

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
REPS_FRACTIONS, REPS_TESTS = 40, 200


def nu_svr_fractions(S, y):
    """Baseline: nu-support vector regression on globally standardised data, linear kernel,
    nu in {0.25, 0.5, 0.75}, lowest RMSE retained, negative weights set to zero."""
    from sklearn.svm import NuSVR
    X = (S - S.mean()) / S.std()
    yy = (y - y.mean()) / y.std()
    best = None
    for nu in (0.25, 0.5, 0.75):
        w = np.clip(NuSVR(kernel="linear", nu=nu, C=1.0).fit(X, yy).coef_.ravel(), 0, None)
        if w.sum() <= 0:
            continue
        w = w / w.sum()
        rm = np.sqrt(np.mean((X @ w - yy) ** 2))
        if best is None or rm < best[0]:
            best = (rm, w)
    return best[1]


def fractions_job(args):
    scenario, seed = args
    s = dh.simulate(seed=seed)
    rng = np.random.default_rng(seed * 7 + 1)
    bulk, sig = s["bulk"].copy(), s["signature"].copy()
    if scenario == "noisy reference":
        sig = sig * np.exp(0.5 * rng.standard_normal(sig.shape))
    elif scenario == "outlier genes":
        hit = rng.random(300) < 0.05
        fac = np.where(rng.random(300) < 0.5, 6.0, 1 / 6.0)
        bulk.iloc[:300] = bulk.iloc[:300].to_numpy() * np.where(hit, fac, 1.0)[:, None]
    elif scenario == "platform shift":
        sig = sig * np.exp(1.0 * rng.standard_normal((sig.shape[0], 1)))
    T = s["truth"]["F"].to_numpy()
    S, B = sig.to_numpy(), bulk.loc[sig.index].to_numpy()
    est = {"this method": dh.deconvolve(bulk, sig)["F"].to_numpy(),
           "this method + batch correction": dh.deconvolve(bulk, sig, batch=True)["F"].to_numpy(),
           "nu-SVR": np.array([nu_svr_fractions(S, B[:, i]) for i in range(B.shape[1])]),
           "plain NNLS": np.array([(lambda f: f / f.sum())(core.weighted_nnls(S, B[:, i])) for i in range(B.shape[1])])}
    out = {}
    for name, E in est.items():
        out[name] = {"rmse": float(np.sqrt(np.mean((E - T) ** 2))), "r": float(np.corrcoef(E.ravel(), T.ravel())[0, 1]),
                     "rare_r": float(np.corrcoef(E[:, 5], T[:, 5])[0, 1])}
    return scenario, out


def tests_job(args):
    n, seed = args
    s = dh.simulate(seed=seed, n=n)
    dec = dh.deconvolve(s["bulk"], s["signature"])
    F = dec["F"].to_numpy()
    grp, K = s["truth"]["grp"], F.shape[1]
    rec = {"null_p": [], "alt_p": [], "cls": [], "logerr": [], "cover": [], "r2": [], "within_r": [], "disc": [0, 0]}
    ps, truth_diff = [], []
    for g in s["goi"]:
        x = s["bulk"].loc[g].to_numpy()
        m = dh.expr_model(x, F, grp, 2)
        Z, r2 = dh.hires(x, F, grp, m["mu"])
        tr = s["truth"]["goi"][g]
        pc = 0.1 * m["xbar"]
        for k in range(K):
            diff = tr[0, k] != tr[1, k]
            (rec["alt_p"] if diff else rec["null_p"]).append(float(m["p"][k]))
            ps.append(m["p"][k]); truth_diff.append(diff)
            for q in range(2):
                rec["cls"].append(int(m["cls"][q, k]))
                rec["logerr"].append(float(abs(np.log2((m["mu"][q, k] + pc) / (tr[q, k] + pc)))))
                rec["cover"].append(bool(abs(m["mu"][q, k] - tr[q, k]) <= m["hw"][q, k]))
            a = Z[:, k] - m["mu"][grp, k]
            b = s["truth"]["Z"][g][:, k] - tr[grp, k]
            if a.std() > 0:
                rec["r2"].append(float(r2[k])); rec["within_r"].append(float(np.corrcoef(a, b)[0, 1]))
    q = core.bh(ps)
    sig = q < 0.05
    rec["disc"] = [int(sig.sum()), int((sig & ~np.array(truth_diff)).sum())]
    return n, rec


def main():
    res = {"fractions": {}, "tests": {}}
    scenarios = ["base", "noisy reference", "outlier genes", "platform shift"]
    with Pool(min(8, os.cpu_count() or 1)) as pool:
        for scenario, out in pool.imap_unordered(fractions_job, [(sc, 500 + i) for sc in scenarios for i in range(REPS_FRACTIONS)]):
            for name, v in out.items():
                acc = res["fractions"].setdefault(scenario, {}).setdefault(name, {"rmse": [], "r": [], "rare_r": []})
                for key in v:
                    acc[key].append(v[key])
        raw = {}
        for n, rec in pool.imap_unordered(tests_job, [(n, 100 + i) for n in (24, 40, 80) for i in range(REPS_TESTS)]):
            acc = raw.setdefault(n, {k: [] for k in rec})
            for k, v in rec.items():
                acc[k].append(v) if k == "disc" else acc[k].extend(v)
    for sc in res["fractions"]:
        for name, acc in res["fractions"][sc].items():
            res["fractions"][sc][name] = {k: float(np.nanmean(v)) for k, v in acc.items()}
    for n, acc in raw.items():
        cls, le = np.array(acc["cls"]), np.array(acc["logerr"])
        r2, wr = np.array(acc["r2"]), np.array(acc["within_r"])
        disc = np.array(acc["disc"])
        res["tests"][n] = {
            "false_positive_rate": float(np.mean(np.array(acc["null_p"]) < 0.05)),
            "power": float(np.mean(np.array(acc["alt_p"]) < 0.05)),
            "empirical_fdr_at_q05": float(disc[:, 1].sum() / max(1, disc[:, 0].sum())),
            "ci_coverage": float(np.mean(acc["cover"])),
            "class_share": [float(np.mean(cls == c)) for c in range(3)],
            "class_median_abs_log2_error": [float(np.median(le[cls == c])) if (cls == c).any() else None for c in range(3)],
            "within_group_r_resolved": float(np.median(wr[r2 >= core.R2_RESOLVED])),
            "within_group_r_unresolved": float(np.median(wr[r2 < core.R2_RESOLVED])),
            "share_resolved": float(np.mean(r2 >= core.R2_RESOLVED)),
        }
    json.dump(res, open(os.path.join(HERE, "results.json"), "w"), indent=1)
    md = ["# Simulation benchmark", "", f"Fractions: {REPS_FRACTIONS} datasets per scenario, 40 samples, 6 cell types, 300 signature genes.",
          "RMSE in percentage points of fraction; r = Pearson correlation with the true fractions.", "",
          "| Scenario | Method | RMSE | r | r, rarest type |", "|---|---|---|---|---|"]
    for sc in scenarios:
        for name in ("this method", "this method + batch correction", "nu-SVR", "plain NNLS"):
            v = res["fractions"][sc][name]
            md.append(f"| {sc} | {name} | {100 * v['rmse']:.2f} | {v['r']:.3f} | {v['rare_r']:.3f} |")
    md += ["", f"Tests and reliability: {REPS_TESTS} datasets per sample size, 6 genes x 6 cell types each.", "",
           "| Samples | False positives at p<0.05 | Power | Empirical FDR at q<0.05 | 95% CI coverage | Share reliable / uncertain / not detected | Median abs log2 error by class | Within-group r, resolved / unresolved | Share resolved |",
           "|---|---|---|---|---|---|---|---|---|"]
    for n in sorted(res["tests"]):
        t = res["tests"][n]
        md.append(f"| {n} | {100 * t['false_positive_rate']:.1f}% | {100 * t['power']:.0f}% | {100 * t['empirical_fdr_at_q05']:.1f}% | {100 * t['ci_coverage']:.1f}% | "
                  + " / ".join(f"{100 * v:.0f}%" for v in t["class_share"]) + " | "
                  + " / ".join(f"{v:.2f}" for v in t["class_median_abs_log2_error"]) + f" | {t['within_group_r_resolved']:.2f} / {t['within_group_r_unresolved']:.2f} | {100 * t['share_resolved']:.0f}% |")
    open(os.path.join(HERE, "results.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
