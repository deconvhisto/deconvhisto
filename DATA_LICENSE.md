# Terms for the reference data distributed with DeconvHisto

The MIT licence in `LICENSE` covers the source code only. The files listed below are
derived from datasets published by other groups. They are redistributed here for
research use, in processed form (mean expression per cell type for selected marker
genes), and remain subject to the terms of the original data providers. If you use a
built-in matrix, cite the study it comes from.

The same data are embedded in the web application (`docs/app/index.html`).

| File (`src/deconvhisto/references/`) | Source | Citation | Terms |
|---|---|---|---|
| `tme_hnscc.tsv` | GEO GSE103322 | Puram et al., Cell 2017, 171:1611 | Public GEO record; see note 1 |
| `tme_melanoma.tsv` | GEO GSE72056 | Tirosh et al., Science 2016, 352:189 | Public GEO record; see note 1 |
| `tme_colorectal.tsv` | GEO GSE132465 | Lee et al., Nat Genet 2020, 52:594 | Public GEO record; see note 1 |
| `tme_lung.tsv`, `lung_tissue.tsv` | GEO GSE131907 | Kim et al., Nat Commun 2020, 11:2285 | Public GEO record; see note 1 |
| `tme_breast.tsv` | GEO GSE176078 | Wu et al., Nat Genet 2021, 53:1334 | Public GEO record; see note 1 |
| `tme_glioblastoma.tsv` | GEO GSE131928 | Neftel et al., Cell 2019, 178:835 | Public GEO record; see note 1 |
| `blood.tsv` | GEO GSE107011 | Monaco et al., Cell Rep 2019, 26:1627 | Public GEO record; see note 1 |
| `brain_cortex.tsv` | Allen Institute for Brain Science, Human Multiple Cortical Areas SMART-seq | Allen Institute citation policy | **Research and other non-commercial use only**; see note 2 |
| `ensembl_symbols.tsv` | HGNC complete set (genenames.org) | Seal et al., Nucleic Acids Res 2023, 51:D1003 | CC0 (public domain) |

## Notes

1. **Gene Expression Omnibus.** NCBI places no restrictions on the use or distribution of
   GEO data, but states that some submitters may claim patent, copyright or other
   intellectual property rights in the data they submitted. The matrices here are
   summaries computed from the public records; the original studies must be cited.

2. **Allen Institute.** The cerebral cortex matrix is a derivative of Allen Institute
   content. Under the Allen Institute Terms of Use (https://alleninstitute.org/terms-of-use/),
   use of the content, including derivative works, must be for research or other
   non-commercial purposes unless agreed in writing with the Allen Institute, and the
   Citation Policy (https://alleninstitute.org/citation-policy/) must be followed.
   This restriction applies to `brain_cortex.tsv` and to the copy of it embedded in the
   web application, regardless of the licence of the source code.

## No warranty

The reference data are provided as they are, without warranty of any kind. The
annotation of the glioblastoma cells was made for this work and has not been checked by
the authors of the original study.

## Removing a matrix

Anyone who needs to use DeconvHisto under terms that a data provider does not allow can
delete the corresponding file and supply their own signature matrix or annotated
single-cell reference; the software does not depend on any built-in matrix.
