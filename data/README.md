# Data

Two kinds of data live here. **Inputs** (`raw/`) are public datasets that are not redistributed; download them as described below. **Intermediate files** (`intermediate/`) are produced by the analysis and are shipped, so the tables and figures can be regenerated without the inputs and the model runs.

## Inputs to download (into `data/raw/`)

Each location can also be set with the environment variable in brackets (see `code/paths.py`).

| Dataset | Where | Put here | MD5 of the files used |
|---|---|---|---|
| AmeriFlux FLUXNET-1F v1.3_r1, US-Ne1, US-Ne2, US-Ne3 (doi:10.17190/AMF/1871140, 10.17190/AMF/2574638, 10.17190/AMF/3028954) | ameriflux.lbl.gov → Data → Download → FLUXNET product | `raw/fluxnet/` (unzipped) [`MEAD_FLUXNET`] | `AMF_US-Ne1_FLUXNET_FLUXMET_HR_2001-2024_v1.3_r1.csv` dae520f8d32348f4a809dd4571f93d65 · `…US-Ne2…` 1c63a48e9b0e0e0bb9ff0fb77a0c5ebb · `…US-Ne3…` e3f50c2246978f091de7e6a1efbf809d |
| NACP MCI crop GPP and reflectance, Mead, 2001–2008 (Gitelson et al.; doi:10.3334/ORNLDAAC/1217) | daac.ornl.gov (dataset 1217) | `raw/ornl_daac_1217/data/` [`MEAD_NACP`] | `NACP_Crop_GPP_Reflectance_2001_2008.csv` 956f2320f705ce83a662e04cdd2108b8 |
| MODIS MOD13Q1 (collection 6) site subsets, all bands, JSON | ORNL DAAC fixed-site subsetting tool, network AMERIFLUX, sites US-Ne1, US-Ne2, US-Ne3 | `raw/modis/US-Ne1/`, `US-Ne2/`, `US-Ne3/` (one `MOD13Q1*.json` each) [`MEAD_MODIS`] | US-Ne1 d96213649864c60a692348a9b5203afa · US-Ne2 601c7c52a3a2dfb54a1dccc540b6db08 · US-Ne3 478e12c5f5ec6c14ab9310bc4d19caa2 |
| Integrated Global Radiosonde Archive v2, station USM00072558 (Omaha/Valley) (Durre et al. 2018) | ncei.noaa.gov → IGRA v2 → data-por → `USM00072558-data.txt.zip` | `raw/igra/USM00072558-data.txt` [`MEAD_IGRA`] | a later download contains newer soundings; only June–August 2001–2024 is read |
| CLASS4GL numerical core (Wouters et al. 2019), commit 324f7671 | `./setup_class4gl.sh` | `vendor/class4gl/` [`CLASS4GL_ROOT`] | pinned by commit |

Only the mixed-layer stage needs IGRA and CLASS4GL; only the leaf-area stage needs the ORNL and MODIS files.

The data release has no measured precipitation (`P_F` equals `P_ERA`) and no ground heat flux or energy-balance-corrected fluxes (`G_F_MDS`, `LE_CORR`, `H_CORR` are empty). How each variable is used and masked is listed in `variable_dictionary.csv`.

## Intermediate files (shipped, in `data/intermediate/`)

| File | Produced by | Contents |
|---|---|---|
| `crop_manifest.csv` | `surface/r1_crops.py` | crop, source and basis for every site-year 2001–2024 (documented, canopy height, or rotation rule) |
| `crop_features.csv`, `crop_check.csv`, `crop_check.json` | `surface/r1_cropcheck.py` | flux-classifier consistency check; never used to assign labels |
| `heightc_US-Ne*.csv` | AmeriFlux BADM (BIF file, group HEIGHTC) | measured canopy heights used for the 2017–2018 US-Ne2 labels |
| `class4gl_manifest.csv` | `boundary_layer/manifest.py` | every June–August day with flux, soil, clear-sky and sounding screens, including the clearness index `kt` |
| `igra_profiles.pkl` | `boundary_layer/igra_parse.py` → `make_profiles.py` | morning mixed-layer initial states at Ri = 0.24, 0.31, 0.39 |
| `r1_manifest.csv` | `boundary_layer/r1_bl_manifest.py` | model-day selection with inclusion flags |
| `r1_campaign.csv` | `boundary_layer/r1_bl_runs.py` | every paired run: day × configuration × field |
| `r1_replay.csv`, `r1_calibration.csv` | `r1_bl_replay.py`, `r1_bl_calib.py` | common-sounding replay; entrainment–subsidence grid |
| `screened_runs.csv`, `failed_runs.csv` | the physical-state screen of `r1_bl_analysis.py`, exported as lists | runs removed by the physical-state screen (221 across 11 configurations) and the one failed day |
| `v1ref/validation_evening.csv`, `v1ref/reference_test.csv` | `boundary_layer/validate.py`, `ref_test.py` | 00 UTC sounding and tower references for the evaluation of absolute states |

Large regenerated files (hourly site pickles, model forcing in `inputs/`, parsed soundings) are written here too but are not tracked.
