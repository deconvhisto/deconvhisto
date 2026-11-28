# DeconvHisto

**Computational tissue sections from bulk transcriptomes.**

DeconvHisto is deconvolution-based histology: cell fractions, cell-type-specific expression of genes
of interest (or of the whole transcriptome), differential statistics for both, and two charts that
show them: a virtual tissue section and a bubble chart.

Two implementations share one engine and give the same numbers (agreement to 1e-11 on the test data):

- `docs/app/index.html`: a single-file web app. Open it in a browser; data never leave the computer.
- `deconvhisto`: a Python package with a command line.

`docs/` is a ready-made website (landing page, the app, the logo). See `DEPLOY.md` to put it online for free.

**Status.** Tested on simulated data (see `benchmarks/`) and on public datasets with known
composition or sorted populations; see the accompanying manuscript for results and limits.

## Install

```
pip install .            # numpy, scipy, pandas
pip install .[benchmark] # adds scikit-learn for the baseline in the benchmark
```

## Command line

```
deconvhisto --mixture bulk.tsv --reference tme_melanoma --meta meta.tsv \
            --genes PDCD1,GZMB,CD274 --out results
```

| Option | Meaning |
|---|---|
| `--mixture` | bulk matrix: tab-delimited, genes in rows, samples in columns, RNA-seq (TPM, FPKM, CPM, RSEM values) or normalised microarrays; gene symbols; `TP53|7157` and `ENSG…_TP53` identifiers are reduced to the symbol and Ensembl gene identifiers of protein-coding genes are converted with the bundled HGNC table (log2 values are detected and converted) |
| `--reference` | a built-in signature matrix: `tme_hnscc`, `tme_melanoma`, `tme_colorectal`, `tme_lung`, `tme_breast`, `tme_glioblastoma`, `lung_tissue`, `blood` or `brain_cortex` (see below) |
| `--signature` | your own signature matrix: tab-delimited, genes in rows, cell types in columns |
| `--sc-reference` | an annotated single-cell matrix, one column per cell, header = cell type |
| `--meta` | sample, group and, for paired designs, subject; any number of groups |
| `--genes` / `--all-genes` | genes of interest, or every gene expressed in at least half the samples |
| `--top` | number of populations modelled for expression (default 7); the rest are merged |
| `--paired` | paired design with subject as a fixed effect |
| `--batch-correct` | gene-wise batch correction between reference and mixture (needs 6 samples or more) |
| `--non-reference` | content not covered by the reference: `off` (default), `relative`, `absolute` or `known` (see below) |
| `--perm` | permutations for the per-sample p-value (default 100, 0 disables) |

Output files:

- `fractions.csv`: fractions per sample, fit correlation and permutation p-value.
- `fraction_statistics.csv`: differential abundance of every population, for every pair of groups.
- `statistics.csv`: cell-type-specific expression and differential expression, for every pair of groups.
- `expression_by_sample.csv`, `tissue_cell_fractions.svg` (tissue section with cell fractions only), one `tissue_<gene>.svg` per gene of interest, and `bubble_chart.svg`
  (circle area = cell fraction, fill = expression, outline = reliability; symbols inside the circles
  mark significance: asterisks against the first group, a different symbol for each other group).
- `signature.csv` when the signature is built from single cells.

## Built-in references

| Name | Tissue | Cell types | Genes | Built from |
|---|---|---|---|---|
| `tme_hnscc` | tumour microenvironment, head and neck carcinoma | 9 | 1,800 | single cells of Puram et al., 2017 (GEO GSE103322, 18 patients) |
| `tme_melanoma` | tumour microenvironment, melanoma | 7 | 1,389 | single cells of Tirosh et al., 2016 (GEO GSE72056, 19 tumours) |
| `tme_colorectal` | tumour microenvironment, colorectal carcinoma | 13 | 1,450 | single cells of Lee et al., 2020 (GEO GSE132465, 23 patients) |
| `tme_lung` | tumour microenvironment, lung adenocarcinoma | 13 | 1,392 | single cells of Kim et al., 2020 (GEO GSE131907) |
| `tme_breast` | tumour microenvironment, breast carcinoma | 12 | 1,281 | single cells of Wu et al., 2021 (GEO GSE176078, 26 tumours) |
| `tme_glioblastoma` | tumour microenvironment, glioblastoma: malignant cells, macrophages and microglia, oligodendrocytes, T cells | 4 | 800 | Smart-seq2 single cells of Neftel et al., 2019 (GEO GSE131928, 28 tumours); cell types assigned by this project from marker genes and copy-number signal |
| `lung_tissue` | lung tissue: alveolar and airway epithelium, immune and stromal cells, no malignant cells | 13 | 1,396 | single cells of Kim et al., 2020 (GEO GSE131907) |
| `blood` | blood: T CD4, T CD8 and innate-like, B, plasmablasts, monocytes, NK, myeloid and plasmacytoid dendritic cells, basophils, neutrophils, progenitors | 11 | 1,039 | sorted populations of Monaco et al., 2019 (GEO GSE107011, 4 donors) |
| `brain_cortex` | human cerebral cortex: excitatory and inhibitory neurons, astrocytes, oligodendrocytes, their precursors, microglia, vascular cells | 7 | 1,361 | single nuclei, Allen Institute Human Multiple Cortical Areas SMART-seq (three donors); research and non-commercial use under the Allen Institute terms; not yet tested on bulk brain data |

They were built with `build_signature` from published single-cell datasets. They come from
single-cell platforms: with bulk RNA-seq or arrays, use `--batch-correct` and check the fit
correlation. Any other signature matrix can be loaded with `--signature`.
**Before making the repository public, check that the terms of the source data allow redistributing these matrices.**

## Tissues with cells outside the reference

A reference rarely lists every cell of a tissue: an immune reference applied to a tumour ignores tumour and stromal cells, and the same happens in any tissue when a cell type is missing. Fractions are then overestimated and genes of the missing cells are attributed to the populations that are present. `--non-reference` adds a "Non-reference" population to fractions, statistics, charts and the expression model.

| Mode | Works on | What it assumes |
|---|---|---|
| `relative` | any platform, microarrays included; 8 samples or more | the fullest samples (95th percentile) contain almost nothing outside the reference, so the value is a minimum |
| `absolute` | RNA-seq mixture and reference both in TPM or CPM | the two are on the same scale; not valid on microarrays |
| `known` | any platform | a metadata column named `non_reference` or `purity`, as fractions or percentages |

The estimate is a share of RNA, not of cells. What has been checked: with malignant cells removed from the two tumour references, the estimate followed the true malignant fraction (r 0.95 and 0.90; error 12 to 18 points) and the error on the other fractions fell from 11-13 to about 5 points; on 26 lung tumours with the epithelial population removed from the reference, genes specific to epithelial cells were wrongly assigned at more than four times their true level to endothelial cells in 52% of cases instead of 77%, against 16% with the complete reference. The correction is therefore partial. With a reference that already covers the tissue, leave the option off: the relative estimate returned 10-36% of spurious content on such data. The option detects missing cells that are abundant and unlike the reference populations: when single populations were removed from the two tumour references in turn, the estimate followed the missing content for malignant cells (r 0.90-0.95) and fibroblasts (r 0.54-0.68) but not for immune populations, T cells included (r between -0.3 and 0.4), which the remaining similar populations absorb.

## Sample-level estimates

`expression_by_sample.csv` gives one value per gene, population and sample: the group estimate plus a share of what the model leaves unexplained in that sample. These estimates are noisy.

What has been checked. In mixtures built from the per-patient profiles of real head and neck tumours, with the reference built from other patients (four runs, 60 samples each), the correlation with the true value across samples was 0.45 for fibroblasts, 0.38 for T cells and 0.42 for malignant cells, against 0.40, 0.37 and 0.43 for the bulk value itself: a small gain for stromal and immune cells, none for malignant cells. In melanoma, with the same design, it was 0.50 for T cells, 0.34 for B cells and 0.45 for malignant cells, against 0.46, 0.30 and 0.44. Populations below about 5% of the sample were not resolved.

`--programmes` (experimental, off by default; needs `--sc-reference` and 20 samples) learns expression programmes of each abundant population from the single cells and fits their activity in every sample (column `programmes_used`). It raised malignant-cell estimates when mixtures were built from cells of the same patients as the reference, but lowered them with unseen patients (0.38 against 0.42 for the standard rule), which is the realistic case.

## Python

```python
import deconvhisto as dh

sim = dh.simulate(seed=7)                       # or your own DataFrames
dec = dh.deconvolve(sim["bulk"], sim["signature"], batch=False, perm=100)
F, merged = dh.collapse(dec["F"], top_n=7)
m = dh.expr_model(sim["bulk"].loc["GZMB"].to_numpy(), F.to_numpy(), sim["truth"]["grp"], G=2)
m["mu"], m["hw"], m["cls"], m["p"]              # estimates, 95% half-width, reliability class, p-values
Z, r2 = dh.hires(sim["bulk"].loc["GZMB"].to_numpy(), F.to_numpy(), sim["truth"]["grp"], m["mu"])
```

## Method in brief

1. **Fractions.** Non-negative least squares, iteratively reweighted: weights inverse to the expected
   expression, times a Huber weight against outlier genes. Fractions sum to 1.
2. **Batch correction (optional).** A multiplicative factor per signature gene, estimated across
   samples and centred within the markers of each cell type.
3. **Per-sample p-value.** Fit correlation against a null of mixtures drawn at random from the bulk matrix.
4. **Cell-type expression.** For each gene, `bulk = sum(fraction x expression)` solved per group by
   weighted NNLS. Sample-level values are conditional expectations in a hierarchical Gaussian model.
5. **Differential tests.** Fractions: Welch or paired t-test for every pair of groups, one-way ANOVA across
   groups. Expression: weighted linear model with a fraction x group interaction, fitted on the bulk data;
   t-test for every pair of groups, F-test across groups, subject as fixed effect when paired.
6. **Reliability.** Each group estimate has a 95% half-width, compared with the estimate itself:
   reliable (up to half the estimate), uncertain (up to the estimate), not detected (the interval
   includes zero). Populations in which a gene is not detected are not coloured in the tissue section;
   the log2 fold change is reported when the gene is detected in at least one of the two groups.

## Known limits

- More samples than parameters are needed (populations x groups, plus subjects when paired).
- With fewer than about 40 samples the false-discovery rate at q < 0.05 exceeded 5% in simulations.
- A platform factor common to all markers of one cell type cannot be separated from its fraction.
- Sample-level variation is resolved only for populations that dominate a gene's signal.
- Cell positions in the tissue section are a drawing convention, not spatial data.

## Tests and benchmark

```
pytest
python benchmarks/run_benchmark.py   # writes benchmarks/results.md and results.json
```

## Licence

The source code is released under the MIT licence (`LICENSE`).

The built-in reference matrices are derived from third-party datasets and are not covered by the MIT licence: sources, citations and terms are listed in `DATA_LICENSE.md`. In particular, the cerebral cortex matrix derives from Allen Institute data and is limited to research and other non-commercial use.
