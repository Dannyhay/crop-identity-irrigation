"""Supplementary Table S1: PCMCI+ key links by crop-treatment class (July-August) and network similarity, from panel_JA.json."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *  # all roots: code/paths.py
import json, sys, os
SRC = sys.argv[1]; OUT = sys.argv[2]
P = json.load(open(SRC)); L = P["link_contrasts"]; S = P["similarity"]
def f(x): return "%+.2f" % x
def ci(v): return "$%s$ \\ci{%s}{%s}" % (f(v[0]), f(v[1]), f(v[2]))
ROWS = [("Rg>LE@0", "$R_g$ -- $LE$"), ("VPD>LE@0", "VPD -- $LE$"), ("Ta>LE@0", "$T_a$ -- $LE$"), ("Rg>H@0", "$R_g$ -- $H$"),
        ("Ta>H@0", "$T_a$ -- $H$"), ("LE>NEE@0", "$LE$ -- NEE"), ("LE>SWC@0", "$LE$ -- $S$"),
        ("SWC>LE@1", "$S \\rightarrow LE$ (1 d)"), ("LE>SWC@1", "$LE \\rightarrow S$ (1 d)")]
out = ["\\begin{tabular}{lccccc}", "\\toprule", "Link & irrigated maize & rainfed maize & irrigated soybean & rainfed soybean & interaction \\\\", "\\midrule"]
for k, lab in ROWS:
    d = L[k]
    out.append("%s & %s & %s & %s & %s & %s \\\\" % (lab, ci(d["maize"]["irr"]), ci(d["maize"]["rain"]), ci(d["soy"]["irr"]), ci(d["soy"]["rain"]), ci(d["interaction"])))
out += ["\\midrule", "\\multicolumn{6}{l}{\\textit{Network similarity, Pearson $r$ of partial-correlation vectors (Jaccard of FDR links)}} \\\\"]
for key, lab in (("irr_maize|rain_maize", "irrigated vs rainfed maize"), ("irr_soy|rain_soy", "irrigated vs rainfed soybean"),
                 ("irr_maize|irr_maize_Ne1", "two irrigated maize fields (US-Ne2, US-Ne1)"), ("irr_maize|irr_soy", "maize vs soybean, irrigated"),
                 ("rain_maize|rain_soy", "maize vs soybean, rainfed")):
    out.append("\\quad %s & \\multicolumn{5}{l}{%.2f (%.2f)} \\\\" % (lab, S["pearson"][key], S["jaccard"][key]))
out += ["\\bottomrule", "\\end{tabular}"]
open(OUT, "w").write("\n".join(out) + "\n")
