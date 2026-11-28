import numpy as np
import pandas as pd
import pytest

import deconvhisto as dh
from deconvhisto import core
from deconvhisto.cli import main


@pytest.fixture(scope="module")
def sim():
    return dh.simulate(seed=7)


def test_bh_matches_known_values():
    q = core.bh([0.01, 0.04, 0.03, np.nan, 0.5])
    assert np.allclose(q[[0, 1, 2, 4]], [0.04, 0.04 * 4 / 3, 0.04 * 4 / 3, 0.5])
    assert np.isnan(q[3])


def test_fractions_recover_truth(sim):
    dec = dh.deconvolve(sim["bulk"], sim["signature"])
    err = (dec["F"] - sim["truth"]["F"]).abs().to_numpy()
    assert err.max() < 0.08
    assert np.sqrt((err ** 2).mean()) < 0.02
    assert np.allclose(dec["F"].sum(axis=1), 1.0)


def test_permutation_pvalue_separates_noise(sim):
    rng = np.random.default_rng(0)
    bulk = sim["bulk"].copy()
    background = pd.DataFrame(np.exp(3 + 1.5 * rng.standard_normal((1500, 1))) * np.exp(0.3 * rng.standard_normal((1500, bulk.shape[1]))),
                              index=[f"BG{i}" for i in range(1500)], columns=bulk.columns)
    bulk = pd.concat([bulk, background])
    bulk["NOISE"] = rng.permutation(bulk.iloc[:, 0].to_numpy())
    dec = dh.deconvolve(bulk, sim["signature"], perm=200, seed=3)
    assert dec["pval"].drop("NOISE").max() < 0.05
    assert dec["pval"]["NOISE"] > 0.05


def test_batch_correction_does_not_hurt_and_helps_with_platform_shift():
    base, shifted_raw, shifted_fix = [], [], []
    for seed in range(8):
        s = dh.simulate(seed=100 + seed)
        T = s["truth"]["F"].to_numpy()
        rm = lambda F: np.sqrt(((F.to_numpy() - T) ** 2).mean())
        base.append(rm(dh.deconvolve(s["bulk"], s["signature"], batch=True)["F"]) - rm(dh.deconvolve(s["bulk"], s["signature"])["F"]))
        rng = np.random.default_rng(seed)
        sig = s["signature"] * np.exp(1.0 * rng.standard_normal((s["signature"].shape[0], 1)))
        shifted_raw.append(rm(dh.deconvolve(s["bulk"], sig)["F"]))
        shifted_fix.append(rm(dh.deconvolve(s["bulk"], sig, batch=True)["F"]))
    assert np.mean(base) < 0.002
    assert np.mean(shifted_fix) < np.mean(shifted_raw)


def test_expression_model_finds_planted_effect(sim):
    dec = dh.deconvolve(sim["bulk"], sim["signature"])
    F, _ = dh.collapse(dec["F"], 7)
    k = list(F.columns).index("T cells")
    m = dh.expr_model(sim["bulk"].loc["GZMB"].to_numpy(), F.to_numpy(), sim["truth"]["grp"], 2)
    assert m["p"][k] < 0.01 and m["t"][k] > 0
    assert m["cls"][1, k] == 0
    assert abs(m["mu"][1, k] - 95) <= m["hw"][1, k]
    null = dh.expr_model(sim["bulk"].loc["VEGFA"].to_numpy(), F.to_numpy(), sim["truth"]["grp"], 2)
    assert np.nanmin(null["p"]) > 0.001


def test_paired_and_multigroup_designs_run(sim):
    s = dh.simulate(seed=9, paired=True)
    dec = dh.deconvolve(s["bulk"], s["signature"])
    F, _ = dh.collapse(dec["F"], 4)
    grp = s["truth"]["grp"]
    m = dh.expr_model(s["bulk"].loc["PDCD1"].to_numpy(), F.to_numpy(), grp, 2, subj=list(s["meta"]["subject"]))
    assert m["reason"] is None and np.isfinite(m["p"]).all()
    grp3 = np.arange(len(grp)) % 3
    m3 = dh.expr_model(s["bulk"].loc["PDCD1"].to_numpy(), F.to_numpy(), grp3, 3, ca=0, cb=2)
    assert np.isfinite(m3["p_global"]).all()


def test_too_few_samples_is_reported(sim):
    F = sim["truth"]["F"].to_numpy()[:10]
    grp = np.array([0] * 5 + [1] * 5)
    m = dh.expr_model(sim["bulk"].loc["PDCD1"].to_numpy()[:10], F, grp, 2)
    assert "too few samples" in m["reason"] and np.isnan(m["p"]).all()


def test_signature_from_single_cells():
    rng = np.random.default_rng(3)
    lab = [["A", "B", "C"][c % 3] for c in range(150)]
    X = np.empty((400, 150))
    for g in range(400):
        lam = np.where(np.arange(150) % 3 == (g % 3 if g < 240 else -1), 30.0, 2.0)
        X[g] = rng.poisson(lam)
    sc = pd.DataFrame(X, index=[f"G{g}" for g in range(400)], columns=lab)
    sig, info = dh.build_signature(sc)
    assert list(sig.columns) == ["A", "B", "C"]
    assert sum(int(g[1:]) >= 240 for g in sig.index) <= 0.02 * len(sig)
    assert info["kappa"] < 3


def test_cli_end_to_end(tmp_path, sim):
    sim["bulk"].to_csv(tmp_path / "bulk.tsv", sep="\t")
    sim["signature"].to_csv(tmp_path / "sig.tsv", sep="\t")
    sim["meta"].to_csv(tmp_path / "meta.tsv", sep="\t")
    out = tmp_path / "res"
    main(["--mixture", str(tmp_path / "bulk.tsv"), "--signature", str(tmp_path / "sig.tsv"), "--meta", str(tmp_path / "meta.tsv"),
          "--genes", "PDCD1,GZMB,NOTAGENE", "--out", str(out), "--perm", "50", "--batch-correct"])
    stat = pd.read_csv(out / "statistics.csv")
    assert {"q_BH", "log2FC", "comparison", "reliability_reference_group"} <= set(stat.columns)
    fstat = pd.read_csv(out / "fraction_statistics.csv")
    assert set(fstat["comparison"]) == {"Treated vs Control"} and fstat.loc[fstat["population"] == "T cells", "q_BH"].iloc[0] < 0.05
    assert (out / "tissue_PDCD1.svg").read_text().startswith("<svg")
    bubble = (out / "bubble_chart.svg").read_text()
    assert bubble.startswith("<svg") and "GZMB" in bubble and "***" in bubble and "not detected" in bubble
    assert pd.read_csv(out / "fractions.csv")["p_permutation"].max() < 0.05
    main(["--mixture", str(tmp_path / "bulk.tsv"), "--signature", str(tmp_path / "sig.tsv"), "--meta", str(tmp_path / "meta.tsv"),
          "--all-genes", "--out", str(out), "--perm", "0"])
    assert pd.read_csv(out / "statistics.csv")["gene"].nunique() == 306


def test_all_pairs_and_builtin_references(sim):
    assert {k: dh.load_reference(k).shape[1] for k in dh.REFERENCES} == {"tme_hnscc": 9, "tme_melanoma": 7, "blood": 11, "brain_cortex": 7, "tme_colorectal": 13, "tme_lung": 13, "lung_tissue": 13, "tme_glioblastoma": 4, "tme_breast": 12}
    F = dh.deconvolve(sim["bulk"], sim["signature"])["F"].to_numpy()
    grp = sim["truth"]["grp"]
    g3 = np.where(np.arange(len(grp)) % 2 == 0, grp, 2)  # split each group: a third group mixing both
    m = dh.expr_model(sim["bulk"].loc["GZMB"].to_numpy(), F, g3, 3)
    pairs = {(p["a"], p["b"]): p for p in m["pairs"]}
    assert set(pairs) == {(0, 1), (0, 2), (1, 2)}
    two = dh.expr_model(sim["bulk"].loc["GZMB"].to_numpy(), F, g3, 3, ca=0, cb=1)
    assert np.allclose(pairs[(0, 1)]["p"], two["p"], equal_nan=True)
    fp = dh.frac_pairs(F, g3, 3)
    assert len(fp) == 3 and np.allclose(fp[0]["p"], dh.frac_tests(F, g3, 3, None, 0, 1)[1], equal_nan=True)


def test_non_reference_modes(sim):
    sig = sim["signature"].iloc[:, 1:]  # drop one population: its content is no longer described
    off = dh.deconvolve(sim["bulk"], sig)
    assert "Non-reference" not in off["F"].columns
    rel = dh.deconvolve(sim["bulk"], sig, nonref="relative")
    F = rel["F"]
    assert F.columns[-1] == "Non-reference" and np.allclose(F.sum(axis=1), 1)
    assert ((F["Non-reference"] >= 0) & (F["Non-reference"] <= 1)).all()
    known = np.full(F.shape[0], 0.25)
    kn = dh.deconvolve(sim["bulk"], sig, nonref="known", known=known)["F"]
    assert np.allclose(kn["Non-reference"], 0.25)
    assert np.allclose(kn.iloc[:, :-1].to_numpy(), off["F"].to_numpy() * 0.75)
    few = dh.deconvolve(sim["bulk"].iloc[:, :5], sig, nonref="relative")
    assert few["nonref"]["skipped"] and "Non-reference" not in few["F"].columns


def test_non_reference_is_never_merged(sim):
    sig = sim["signature"].iloc[:, 1:]
    known = np.full(sim["bulk"].shape[1], 0.01)
    F = dh.deconvolve(sim["bulk"], sig, nonref="known", known=known)["F"]
    Fc, merged = core.collapse(F, 3, "Other")
    assert "Non-reference" in Fc.columns and "Non-reference" not in merged
    assert np.allclose(Fc.sum(axis=1), 1)


def test_gene_identifiers_are_reduced_to_symbols():
    from deconvhisto.cli import clean_gene
    assert [clean_gene(g) for g in ("TP53|7157", "?|100130426", "ENSG00000141510.16_TP53", "HLA-DRA")] == ["TP53", "?|100130426", "TP53", "HLA-DRA"]


def test_sample_level_programmes():
    import pandas as pd
    rng = np.random.default_rng(3)
    G, K, cells, n = 400, 3, 80, 30
    base = rng.gamma(2.0, 50.0, (G, K))
    prog = rng.normal(0, 0.8, G)                      # one programme, in population 0 only
    cols, mats = [], []
    for k in range(K):
        act = rng.normal(0, 1, cells) if k == 0 else np.zeros(cells)
        mats.append(rng.poisson(base[:, [k]] * np.exp(prog[:, None] * act[None, :])))
        cols += [f"T{k}"] * cells
    sc = pd.DataFrame(np.hstack(mats).astype(float), index=[f"g{i}" for i in range(G)], columns=cols)
    names = ["T0", "T1", "T2"]
    F = rng.dirichlet([4, 3, 3], n)
    a = rng.normal(0, 1, n)
    truth0 = base[:, [0]] * np.exp(prog[:, None] * a[None, :])
    X = truth0 * F[:, 0] + base[:, [1]] * F[:, 1] + base[:, [2]] * F[:, 2]
    X = X * np.exp(rng.normal(0, 0.05, X.shape))
    grp = np.zeros(n, int)
    genes = list(sc.index)
    L = core.learn_programmes(sc, genes + ["absent"], names=names)
    assert set(L) == set(names) and L["T0"].shape[0] == G + 1 and not L["T0"][-1].any()
    MU = np.array([core.expr_model(X[i], F, grp, 1)["mu"] for i in range(G)])
    fit = core.fit_programmes(X, F, MU, grp, {t: v[:G] for t, v in L.items()}, names)
    assert fit is not None and "T0" in fit["chosen"] and fit["held_out"] < 0.98
    better = 0
    top = np.argsort(-np.abs(prog))[:40]
    for i in top:
        ld = {k: L[names[k]][i] for k, _, _ in fit["spec"]}
        Zn, _ = core.hires_programmes(X[i], F, grp, MU[i], ld, fit)
        Zo, _ = core.hires(X[i], F, grp, MU[i])
        assert Zn.shape == (n, K) and (Zn >= 0).all()
        better += np.corrcoef(Zn[:, 0], truth0[i])[0, 1] > np.corrcoef(Zo[:, 0], truth0[i])[0, 1]
    assert better >= 30
    assert core.fit_programmes(X, F, MU, grp, {}, names) is None


def test_ensembl_identifiers_are_converted():
    import pandas as pd
    from deconvhisto.cli import ensembl_to_symbols
    df = pd.DataFrame({"s1": [1.0, 2.0, 3.0]}, index=["ENSG00000141510.16", "ENSG00000010610", "ENSG99999999999"])
    out = ensembl_to_symbols(df)
    assert list(out.index) == ["TP53", "CD4"] and list(out["s1"]) == [1.0, 2.0]
    same = pd.DataFrame({"s1": [1.0]}, index=["TP53"])
    assert ensembl_to_symbols(same) is same
