"""
MCE is not shipped. README.md in this folder says where the authors publish it and why.

The registered scripts still say `import mce` and are unchanged, so this module takes the
import and stops at the first use of the solver.
"""

MESSAGE = (
    "MCE is not shipped with own-baseline. Its authors publish their implementation, MCE.m, in the supplementary "
    "data of Shi et al. 2020 (bby093_supp.zip, https://doi.org/10.1093/bib/bby093). The file carries no licence, so "
    "the Python port this repository used until 0.2.4 was removed. Run MCE.m itself, in MATLAB or GNU Octave; "
    "scores/mce/README.md has the steps. The stored MCE scores and everything that reads them are unaffected."
)


def __getattr__(name):
    if name.startswith("__"):
        raise AttributeError(name)
    raise ImportError(MESSAGE)
