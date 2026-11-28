"""Built-in signature matrices, built by this software from published single-cell data.

They come from single-cell platforms: with bulk RNA-seq or arrays, use batch
correction and check the fit correlation. Cite the original study when using one.
"""
from __future__ import annotations

import os

REFERENCES = {
    "tme_hnscc": "Tumour microenvironment, head and neck carcinoma: 9 cell types, 1,800 genes (single cells of Puram et al., 2017, GEO GSE103322)",
    "tme_melanoma": "Tumour microenvironment, melanoma: 7 cell types, 1,389 genes (single cells of Tirosh et al., 2016, GEO GSE72056)",
    "blood": "Blood: 11 cell types including neutrophils and basophils, 1,039 genes (sorted populations of Monaco et al., 2019, GEO GSE107011)",
    "tme_colorectal": "Tumour microenvironment, colorectal carcinoma: 13 cell types, 1,450 genes (single cells of Lee et al., 2020, GEO GSE132465)",
    "tme_lung": "Tumour microenvironment, lung adenocarcinoma: 13 cell types, 1,392 genes (single cells of Kim et al., 2020, GEO GSE131907)",
    "tme_breast": "Tumour microenvironment, breast carcinoma: 12 cell types, 1,281 genes (single cells of Wu et al., 2021, GEO GSE176078)",
    "tme_glioblastoma": "Tumour microenvironment, glioblastoma: 4 cell types, 800 genes (Smart-seq2 single cells of Neftel et al., 2019, GEO GSE131928; cell types assigned by this project from markers and copy number)",
    "lung_tissue": "Lung tissue without malignant cells: 13 cell types, 1,396 genes (single cells of Kim et al., 2020, GEO GSE131907)",
    "brain_cortex": "Human cerebral cortex: 7 cell classes, 1,361 genes (single nuclei of the Allen Institute Human Multiple Cortical Areas SMART-seq dataset; research and non-commercial use under the Allen Institute terms; not yet tested on bulk brain data)",
}


def load_reference(name):
    """Return a built-in signature matrix as a DataFrame (genes x cell types)."""
    import pandas as pd

    if name not in REFERENCES:
        raise ValueError(f"Unknown reference '{name}'. Available: {', '.join(REFERENCES)}")
    return pd.read_csv(os.path.join(os.path.dirname(__file__), name + ".tsv"), sep="\t", index_col=0)
