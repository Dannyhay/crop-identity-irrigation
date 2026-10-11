"""Clean the NACP MCI crop dataset (Gitelson et al., ORNL DAAC, doi:10.3334/ORNLDAAC/1217) into results/leaf_area/nacp_mci_clean.csv.
The data file carries a 38-line column dictionary above the table; this keeps the table only and drops empty columns."""
import sys as _sys, os as _os; _here = _os.path.dirname(_os.path.abspath(__file__)); _sys.path[:0] = [_here, _os.path.join(_here, "..")]
from paths import *
import io, pandas as pd
src = _os.path.join(NACP, "data", "NACP_Crop_GPP_Reflectance_2001_2008.csv")
lines = open(src, encoding="latin-1").read().splitlines()
start = next(k for k, l in enumerate(lines) if l.startswith("Year,Date,Field"))
d = pd.read_csv(io.StringIO("\n".join(lines[start:])))
d = d.loc[:, ~d.columns.str.startswith("Unnamed")].replace(-9999, pd.NA)
d.to_csv(_os.path.join(RES_LAI, "nacp_mci_clean.csv"), index=False)
print("rows", len(d), "->", _os.path.join(RES_LAI, "nacp_mci_clean.csv"))
