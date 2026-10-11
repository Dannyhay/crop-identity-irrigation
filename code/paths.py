"""Every file-system location used by the analysis, in one place.

Defaults are relative to the repository root. Any root can be overridden with the environment variable named
in brackets, e.g. `MEAD_FLUXNET=/data/ameriflux python code/surface/r1_prep.py`.
"""
import os as _os

ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))


def _p(env, *parts):
    return _os.environ.get(env, _os.path.join(ROOT, *parts))


# --- downloaded inputs (not tracked in git; see data/README.md) ---
FLUXNET = _p("MEAD_FLUXNET", "data", "raw", "fluxnet")        # unzipped AMF_US-Ne{1,2,3}_FLUXNET_*_v1.3_r1 files
MODIS = _p("MEAD_MODIS", "data", "raw", "modis")              # ORNL DAAC MOD13Q1 site subsets, one folder per site
NACP = _p("MEAD_NACP", "data", "raw", "ornl_daac_1217")       # NACP MCI crop dataset (Gitelson et al.)
IGRA = _p("MEAD_IGRA", "data", "raw", "igra")                 # IGRA v2 station file USM00072558-data.txt
CLASS4GL = _p("CLASS4GL_ROOT", "vendor", "class4gl")          # hendrikwout/class4gl at commit 324f7671

# --- intermediate files: small ones are shipped, large ones are regenerated ---
WORK = _p("MEAD_WORK", "data", "intermediate")
V1REF = _os.path.join(WORK, "v1ref")

# --- results (shipped) and generated outputs ---
RESULTS = _p("MEAD_RESULTS", "results")
RES_PCMCI = _os.path.join(RESULTS, "pcmci")
RES_LAI = _os.path.join(RESULTS, "leaf_area")
FIGURES = _p("MEAD_FIGURES", "output", "figures")
FIG_AUX = _os.path.join(FIGURES, "aux")
TABLES = _p("MEAD_TABLES", "output", "tables")
MANUSCRIPT = _p("MEAD_MANUSCRIPT", "manuscript.tex")           # only used by f_textcheck.py

CODE = _os.path.dirname(_os.path.abspath(__file__))
CODE_SURFACE = _os.path.join(CODE, "surface")

for _d in (WORK, RESULTS, RES_PCMCI, RES_LAI, FIGURES, FIG_AUX, TABLES):
    _os.makedirs(_d, exist_ok=True)

__all__ = ["ROOT", "FLUXNET", "MODIS", "NACP", "IGRA", "CLASS4GL", "WORK", "V1REF", "RESULTS", "RES_PCMCI", "RES_LAI",
           "FIGURES", "FIG_AUX", "TABLES", "MANUSCRIPT", "CODE", "CODE_SURFACE"]
