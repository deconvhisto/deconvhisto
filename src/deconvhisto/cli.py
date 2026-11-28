"""Command line: python -m deconvhisto --mixture bulk.tsv --signature sig.tsv --meta meta.tsv --genes PDCD1,GZMB --out results

Any number of groups: fractions and expression are tested for every pair of groups."""
from __future__ import annotations

import argparse
import os
import re
import sys

import numpy as np
import pandas as pd

from . import core
from .figure import bubble_svg, tissue_svg
from .references import REFERENCES, load_reference

OTHER = "Other populations"


_TCGA = re.compile(r"^([^|?]+)\|\d+$")
_RSEM = re.compile(r"^ENS[A-Z]*G\d+(?:\.\d+)?_(.+)$")


def clean_gene(g):
    """'TP53|7157' (TCGA RSEM) and 'ENSG00000141510.16_TP53' (RSEM with appended names) become 'TP53'."""
    g = str(g).strip()
    m = _TCGA.match(g) or _RSEM.match(g)
    return m.group(1) if m else g


_ENS = re.compile(r"^ENSG(\d{11})(?:\.\d+)?$")
_ens_map = None


def ensembl_to_symbols(df):
    """Rows named by Ensembl gene identifiers are renamed to HGNC symbols (protein-coding genes,
    bundled table); rows without a symbol are dropped. Tables that already use symbols are untouched."""
    global _ens_map
    hits = [_ENS.match(str(g)) for g in df.index]
    if sum(h is not None for h in hits) < 0.5 * max(len(hits), 1):
        return df
    if _ens_map is None:
        p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "references", "ensembl_symbols.tsv")
        _ens_map = dict((int(a), b) for a, b in (l.rstrip("\n").split("\t") for l in open(p, encoding="utf8") if l.strip()))
    sym = [_ens_map.get(int(h.group(1))) if h else None for h in hits]
    keep = [s is not None for s in sym]
    out = df[keep].copy()
    out.index = [s for s in sym if s is not None]
    print(f"Ensembl identifiers converted to gene symbols: {len(out)} of {len(df)} rows kept (protein-coding genes).", file=sys.stderr)
    return out


def read_table(path):
    """Genes in rows, first column = gene symbol. Tab, comma or semicolon separated."""
    df = pd.read_csv(path, sep=None, engine="python", index_col=0, header=0)
    if df.dtypes.eq(object).any():  # decimal commas
        df = df.apply(lambda c: pd.to_numeric(c.astype(str).str.replace(",", ".", regex=False), errors="coerce"))
    df = df.fillna(0.0)
    df.index = [clean_gene(g) for g in df.index]
    df = ensembl_to_symbols(df)
    df = df[~df.index.duplicated(keep="first")]
    values, was_log = core.to_linear(df.to_numpy(float))
    return pd.DataFrame(values, index=df.index.astype(str), columns=df.columns), was_log


def read_sc_reference(path):
    """Single-cell reference: genes in rows, one column per cell, header = cell type (repeated labels)."""
    raw = pd.read_csv(path, sep=None, engine="python", header=None, index_col=0)
    labels = [str(v) for v in raw.iloc[0]]
    df = raw.iloc[1:].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    df.columns = labels
    values, _ = core.to_linear(df.to_numpy(float))
    return pd.DataFrame(values, index=df.index.astype(str), columns=labels)


def read_meta(path):
    m = pd.read_csv(path, sep=None, engine="python", index_col=0, dtype=str)
    low = {c: c.lower() for c in m.columns}
    skip = ("non_ref", "nonref", "non-ref", "purity", "purezza", "unknown")
    gcol = next((c for c in m.columns if any(k in low[c] for k in ("grou", "grup", "cond", "class", "tratt", "treat"))), None)
    scol = next((c for c in m.columns if any(k in low[c] for k in ("subj", "sogg", "patient", "pazient", "pair", "coppia", "donor"))), None)
    if gcol is None:
        gcol = next((c for c in m.columns if c != scol and not any(k in low[c] for k in skip)), None)
    if gcol is None:
        raise ValueError("The metadata file has no group column.")
    return m[gcol].astype(str), (m[scol].astype(str) if scol else None)


def read_known(path, samples):
    """Non-reference content per sample from a metadata column named
    non_reference, purity, tumour content or similar; fractions or percentages."""
    m = pd.read_csv(path, sep=None, engine="python", index_col=0, dtype=str)
    m.index = m.index.astype(str)
    col = next((c for c in m.columns if any(k in c.lower() for k in ("non_ref", "nonref", "non-ref", "purity", "purezza", "unknown"))
                or ("tum" in c.lower() and ("cont" in c.lower() or "frac" in c.lower()))), None)
    if col is None:
        return None
    v = pd.to_numeric(m[col].str.replace("%", "").str.replace(",", "."), errors="coerce")
    if v.max() > 1.5:
        v = v / 100
    return v.reindex([str(x) for x in samples]).to_numpy(float)


def run(args):
    os.makedirs(args.out, exist_ok=True)
    log = lambda *a: print(*a, file=sys.stderr)
    bulk, was_log = read_table(args.mixture)
    if was_log:
        log("Mixture looked log2-transformed and was converted to the linear scale.")
    sc = None
    if args.sc_reference:
        sc = read_sc_reference(args.sc_reference)
        sig, info = core.build_signature(sc)
        log(f"Signature built from single cells: {sig.shape[0]} marker genes, condition number {info['kappa']:.1f}.")
        sig.to_csv(os.path.join(args.out, "signature.csv"))
    elif args.reference:
        sig = load_reference(args.reference)
        log("Built-in reference: " + REFERENCES[args.reference])
    else:
        sig, _ = read_table(args.signature)
    known = read_known(args.meta, bulk.columns) if (args.meta and args.non_reference == "known") else None
    dec = core.deconvolve(bulk, sig, batch=args.batch_correct, perm=args.perm, seed=args.seed,
                          nonref=args.non_reference, known=known)
    nr = dec["nonref"]
    if nr["other"] is not None:
        log(f"Non-reference content ({args.non_reference}): mean {100 * nr['other'].mean():.1f}%, range "
            f"{100 * nr['other'].min():.1f}-{100 * nr['other'].max():.1f}%. It is a share of RNA, not of cells."
            + (" It is a minimum: it assumes the fullest samples contain almost nothing outside the reference."
               if args.non_reference == "relative" else ""))
        if args.non_reference == "absolute" and nr["abs_median"] > 1.3:
            log("The reference explains more than the whole sample: mixture and reference are probably not on the same scale. Use --non-reference relative.")
    elif nr["skipped"]:
        log("Non-reference content not estimated: " + nr["skipped"] + ".")
    log(f"{bulk.shape[1]} samples, {sig.shape[1]} populations, {dec['used']} of {dec['total']} signature genes found, "
        f"mean fit r = {dec['fit'].mean():.3f}.")
    if args.batch_correct and not dec["batch"]["applied"]:
        log("Batch correction not applied: at least 6 samples are needed.")

    samples = list(bulk.columns)
    if args.meta:
        gser, sser = read_meta(args.meta)
        group = [gser.get(s, "Unassigned") for s in samples]
    else:
        sser, group = None, ["All samples"] * len(samples)
    groups = list(dict.fromkeys(group))
    grp = np.array([groups.index(g) for g in group])
    G = len(groups)
    subj = None
    if args.paired:
        if sser is None:
            raise ValueError("--paired needs a subject column in the metadata.")
        subj = [sser.get(s, f"__{i}") for i, s in enumerate(samples)]

    fr = dec["F"].copy()
    fr.insert(0, "group", group)
    fr.insert(1, "fit_r", dec["fit"])
    if dec["pval"] is not None:
        fr.insert(2, "p_permutation", dec["pval"])
    fr.to_csv(os.path.join(args.out, "fractions.csv"))

    # differential abundance: every population of the reference, every pair of groups
    Fall = dec["F"].to_numpy(float)
    amean, _, aglobal = core.frac_tests(Fall, grp, G, subj, 0, min(1, G - 1))
    rows = []
    for pr in core.frac_pairs(Fall, grp, G, subj):
        for k, nm in enumerate(dec["F"].columns):
            rows.append({"population": nm, "comparison": f"{groups[pr['b']]} vs {groups[pr['a']]}",
                         "mean_reference_group": amean[pr["a"], k], "mean_compared_group": amean[pr["b"], k],
                         "difference": pr["diff"][k], "p": pr["p"][k], "p_all_groups": aglobal[k]})
    if rows:
        fs = pd.DataFrame(rows)
        fs.insert(6, "q_BH", core.bh(fs["p"].to_numpy()))  # across populations and pairs
        fs.to_csv(os.path.join(args.out, "fraction_statistics.csv"), index=False)

    Fc, merged = core.collapse(dec["F"], args.top, OTHER)
    names = list(Fc.columns)
    Fm = Fc.to_numpy(float)
    fmeans, _, _ = core.frac_tests(Fm, grp, G, subj, 0, min(1, G - 1))

    if args.all_genes:
        expressed = (bulk.to_numpy() > 0).sum(axis=1) >= bulk.shape[1] / 2
        genes = list(bulk.index[expressed])
    else:
        want = [g.strip() for g in (args.genes or "").replace(";", ",").split(",") if g.strip()]
        up = {str(g).upper(): g for g in reversed(bulk.index)}
        genes = [up[g.upper()] for g in want if g.upper() in up]
        missing = [g for g in want if g.upper() not in up]
        if missing:
            log("Genes not found in the mixture: " + ", ".join(missing))

    # sample-level estimates: with a single-cell reference, expression programmes of the abundant
    # populations are learned from the cells and their activity is fitted in every sample
    prog, loads = None, {}
    if args.programmes and sc is not None and genes and not args.all_genes and len(samples) >= 20:
        mean = bulk.mean(axis=1)
        pool = bulk.index[(mean >= mean[mean > 0].median()) & ~bulk.index.isin(sig.index) & bulk.index.isin(sc.index)]
        fitg = list(np.random.default_rng(args.seed).permutation(np.array(pool, dtype=object))[:2000])
        if len(fitg) >= 200:
            allg = fitg + [g for g in genes if g not in set(fitg)]
            L = core.learn_programmes(sc, allg, names=[nm for nm in names if nm in set(map(str, sc.columns))])
            if L:
                Xf = bulk.loc[fitg].to_numpy(float)
                MUf = np.array([core.expr_model(Xf[i], Fm, grp, G, subj)["mu"] for i in range(len(fitg))])
                prog = core.fit_programmes(Xf, Fm, MUf, grp, {t: v[:len(fitg)] for t, v in L.items()}, names)
                if prog:
                    row = {g: i for i, g in enumerate(allg)}
                    loads = {g: {k: L[names[k]][row[g]] for k, _, _ in prog["spec"]} for g in genes}
                    log("Sample-level estimates use expression programmes learned from the single cells for: "
                        + ", ".join(f"{nm} ({r})" for nm, r in prog["chosen"].items())
                        + f"; they predict left-out genes {100 * (1 - prog['held_out']):.1f}% better than the group model.")
                else:
                    log("Sample-level estimates: programmes from the single cells did not improve the prediction of "
                        "left-out genes for any population; the standard rule is used.")

    stat_rows, expr_rows, models = [], [], {}
    for g in genes:
        x = bulk.loc[g].to_numpy(float)
        m = core.expr_model(x, Fm, grp, G, subj)
        models[g] = m
        cls = lambda gi, k: core.CLASS_NAMES[m["cls"][gi, k]]
        if G < 2:
            for k, nm in enumerate(names):
                stat_rows.append({"gene": g, "population": nm, "comparison": "", "expression_reference_group": m["mu"][0, k],
                                  "ci95_halfwidth_reference_group": m["hw"][0, k], "reliability_reference_group": cls(0, k)})
        for pr in m["pairs"]:  # every pair of groups: b versus a
            a, b = pr["a"], pr["b"]
            for k, nm in enumerate(names):
                undetected = min(m["cls"][a, k], m["cls"][b, k]) >= 2  # detected in neither group
                stat_rows.append({"gene": g, "population": nm, "comparison": f"{groups[b]} vs {groups[a]}",
                                  "expression_reference_group": m["mu"][a, k], "ci95_halfwidth_reference_group": m["hw"][a, k],
                                  "reliability_reference_group": cls(a, k),
                                  "expression_compared_group": m["mu"][b, k], "ci95_halfwidth_compared_group": m["hw"][b, k],
                                  "reliability_compared_group": cls(b, k),
                                  "log2FC": np.nan if undetected else pr["lfc"][k], "t": pr["t"][k], "df": m["df"],
                                  "p": pr["p"][k], "p_all_groups": m["p_global"][k]})
        if not args.all_genes:
            if prog:
                Z, r2 = core.hires_programmes(x, Fm, grp, m["mu"], loads[g], prog)
            else:
                Z, r2 = core.hires(x, Fm, grp, m["mu"])
            for i, s in enumerate(samples):
                for k, nm in enumerate(names):
                    expr_rows.append({"gene": g, "sample": s, "group": group[i], "population": nm, "fraction": Fm[i, k],
                                      "expression": Z[i, k], "group_estimate_reliability": cls(grp[i], k),
                                      "individual_variation_resolved": r2[k],
                                      "programmes_used": bool(prog and nm in prog["chosen"])})
    stat = pd.DataFrame(stat_rows)
    if len(stat):
        if G > 1:
            if args.all_genes:  # BH per population and pair, across genes
                stat["q_BH"] = stat.groupby(["population", "comparison"])["p"].transform(lambda p: core.bh(p.to_numpy()))
            else:  # BH across all genes of interest, populations and pairs
                stat["q_BH"] = core.bh(stat["p"].to_numpy())
        stat.to_csv(os.path.join(args.out, "statistics.csv"), index=False)
    if expr_rows:
        pd.DataFrame(expr_rows).to_csv(os.path.join(args.out, "expression_by_sample.csv"), index=False)
    n_g = [int((grp == gi).sum()) for gi in range(G)]
    with open(os.path.join(args.out, "tissue_cell_fractions.svg"), "w", encoding="utf8") as fh:  # composition only
        fh.write(tissue_svg([{"title": gn, "sub": f"{n_g[gi]} samples, mean", "fractions": fmeans[gi], "expression": None}
                             for gi, gn in enumerate(groups)], names, gene=None, other_name=OTHER))
    if not args.all_genes:
        for g in genes:
            m = models[g]
            panels = [{"title": gn, "sub": f"{n_g[gi]} samples, mean", "fractions": fmeans[gi],
                       "expression": m["mu"][gi], "cls": m["cls"][gi]} for gi, gn in enumerate(groups)]
            safe = "".join(c for c in g if c.isalnum() or c in "-_")
            with open(os.path.join(args.out, f"tissue_{safe}.svg"), "w", encoding="utf8") as fh:
                fh.write(tissue_svg(panels, names, gene=g, other_name=OTHER))
        if genes:  # bubble chart: fractions and expression of every gene of interest, symbols for every pair of groups
            fpairs = core.frac_pairs(Fm, grp, G, subj)
            fq = core.bh(np.concatenate([pr["p"] for pr in fpairs])) if fpairs else np.array([])
            frac_q = {(pr["a"], pr["b"]): fq[i * len(names):(i + 1) * len(names)] for i, pr in enumerate(fpairs)}
            qcol = stat["q_BH"].to_numpy() if len(stat) and "q_BH" in stat else None
            gdict, pos = {}, 0
            for g in genes[:12]:
                m, gq = models[g], {}
                for pr in m["pairs"]:  # same order as the rows of the statistics table
                    if qcol is not None:
                        gq[(pr["a"], pr["b"])] = qcol[pos:pos + len(names)]
                    pos += len(names)
                gdict[g] = {"mu": m["mu"], "cls": m["cls"], "q": gq or None}
            with open(os.path.join(args.out, "bubble_chart.svg"), "w", encoding="utf8") as fh:
                fh.write(bubble_svg(names, groups, fmeans, gdict, frac_q or None, 0, OTHER))
    if merged:
        log(f"{len(merged)} less abundant populations merged into '{OTHER}' for expression: " + ", ".join(map(str, merged)))
    if genes and G > 1 and not models[genes[0]]["reason"] and models[genes[0]]["df"] < 30:
        log(f"Only {models[genes[0]]['df']} residual degrees of freedom: false-discovery control is less accurate "
            "(in simulations the empirical FDR at q<0.05 exceeds 5% below about 40 samples).")
    if genes and models[genes[0]]["reason"] and G > 1:
        log("Expression tests not available: " + models[genes[0]]["reason"])
    log(f"Results written to {args.out}/")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="deconvhisto", description="DeconvHisto: computational tissue sections from bulk transcriptomes.")
    ap.add_argument("--mixture", required=True, help="bulk matrix, genes in rows, samples in columns (RNA-seq such as TPM, CPM or RSEM values, or normalised microarrays)")
    ref = ap.add_mutually_exclusive_group(required=True)
    ref.add_argument("--signature", help="signature matrix, genes in rows, cell types in columns")
    ref.add_argument("--sc-reference", help="annotated single-cell matrix; column header = cell type")
    ref.add_argument("--reference", choices=sorted(REFERENCES), help="built-in signature matrix")
    ap.add_argument("--meta", help="sample metadata: sample, group and (optional) subject")
    sel = ap.add_mutually_exclusive_group(required=True)
    sel.add_argument("--genes", help="comma-separated genes of interest")
    sel.add_argument("--all-genes", action="store_true", help="test every gene expressed in at least half the samples")
    ap.add_argument("--out", default="deconvhisto_results")
    ap.add_argument("--top", type=int, default=7, help="number of populations modelled; the rest are merged")
    ap.add_argument("--paired", action="store_true", help="paired design; needs a subject column")
    ap.add_argument("--batch-correct", action="store_true", help="gene-wise batch correction between reference and mixture")
    ap.add_argument("--programmes", action="store_true",
                    help="experimental: with --sc-reference and 20 samples or more, use expression programmes learned "
                         "from the single cells for sample-level estimates (not supported by tests on unseen patients)")
    ap.add_argument("--non-reference", choices=["off", "relative", "absolute", "known"], default="off",
                    help="content not covered by the reference: relative to the fullest samples (any platform), "
                         "absolute (RNA-seq mixture and reference both in TPM/CPM), or known (metadata column "
                         "non_reference or purity)")
    ap.add_argument("--perm", type=int, default=100, help="permutations for the per-sample p-value (0 disables)")
    ap.add_argument("--seed", type=int, default=1)
    run(ap.parse_args(argv))


if __name__ == "__main__":
    main()
