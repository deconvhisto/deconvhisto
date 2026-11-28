"""DeconvHisto: computational tissue sections from bulk transcriptomes (deconvolution-based histology)."""
from .core import (CLASS_NAMES, batch_correct, bh, build_signature, collapse, deconvolve,
                   expr_model, frac_pairs, frac_tests, fractions_one, hires)
from .references import REFERENCES, load_reference
from .figure import bubble_svg, tissue_svg
from .simulate import simulate

__version__ = "0.1.0"
__all__ = ["CLASS_NAMES", "batch_correct", "bh", "build_signature", "collapse", "deconvolve", "expr_model",
           "frac_pairs", "frac_tests", "fractions_one", "hires", "tissue_svg", "bubble_svg", "simulate", "REFERENCES",
           "load_reference", "__version__"]
