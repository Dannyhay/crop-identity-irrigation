# Crop identity sets the surface and boundary-layer response to irrigation

Code, derived data and results for

> Hagan, D.F.T. and Miralles, D.G. (2026). *Crop identity sets the surface and boundary-layer response to irrigation.* Manuscript submitted to *Agricultural and Forest Meteorology*.

Repository: https://github.com/Dannyhay/crop-identity-irrigation · A versioned archive with a DOI will be created when the article is accepted · Code licence: MIT · Derived data and results: CC BY 4.0

The study uses 24 years (2001–2024) of eddy-covariance records at the three Mead, Nebraska AmeriFlux sites (US-Ne1, US-Ne2, US-Ne3), where a maize–soybean rotation switches the crop between years while irrigated and rainfed management stay fixed. It estimates the crop × irrigation interaction in surface energy partitioning, tests explanations for it (aerodynamic coupling, demand response, water relief, measured and satellite-derived leaf area), resolves it by heat and dryness, and imposes the measured fluxes on the CLASS mixed-layer model under shared morning soundings.

Every number in the paper's text, tables and figures is read from the result files in `results/`. The tables and figures are generated from those files by script, and a text check confirms that the 183 headline values in the manuscript match the files.

## Quick start: regenerate the tables and figures (no downloads)

```bash
pip install -r requirements.txt
./run_all.sh outputs
```

This writes the 15 LaTeX tables to `output/tables/` and the 13 figures (6 main, 7 supplementary) to `output/figures/` in about two minutes. They are identical to the versions in the paper: every table matches byte for byte and every figure pixel for pixel (`output/reference/tables/` holds the paper's tables for comparison).

## Full rerun from the public data

1. Download the inputs listed in [`data/README.md`](data/README.md) into `data/raw/` (or point the `MEAD_*` environment variables in `code/paths.py` at existing copies).
2. For the mixed-layer experiment only: `./setup_class4gl.sh` (fetches the CLASS4GL core at the pinned commit).
3. Run the stages in order, or `./run_all.sh all`:

| Stage | Command | Writes | Paper |
|---|---|---|---|
| Surface analyses | `./run_all.sh surface` | `results/surface.json`, `results/*.csv`, `data/intermediate/crop_*` | Sections 3.1–3.4, Tables 1, S2–S9 |
| Leaf area | `./run_all.sh leaf` | `results/leaf_area/`, `surface.json['leaf_area']`, `['compound_gradient']` | Section 3.3, Fig. 3, S6, Table S8 |
| Mixed-layer experiment | `./run_all.sh bl` | `data/intermediate/r1_*.csv`, `results/bl.json`, `results/bl_sample_flow.json`, `results/clearsky_sensitivity.csv` | Section 3.5, Fig. 5, S7, Tables S3, S10–S13 |
| Dependence networks | `./run_all.sh networks` | `results/pcmci/` | Supplementary Section S1, Fig. S1, Table S1 |
| Tables and figures | `./run_all.sh outputs` | `output/` | all |

The mixed-layer campaign is 6 490 paired runs (590 days × 11 configurations, each run covering both fields); `data/intermediate/r1_campaign.csv` holds every one, so the boundary-layer statistics can be recomputed without rerunning the model.

## Repository layout

```
code/
  paths.py            every file-system location; override with MEAD_* environment variables
  surface/            data preparation, crop manifest, surface contrasts and diagnostics
  leaf_area/          ORNL DAAC leaf area, MODIS WDRVI calibration and extension
  boundary_layer/     IGRA soundings, day selection, paired prescribed-flux CLASS runs, statistics
  networks/           PCMCI+ dependence networks (Supplementary Section S1)
  outputs/            table and figure scripts; f_textcheck.py checks the manuscript numbers
data/
  README.md           what to download, from where, with checksums
  variable_dictionary.csv   every FLUXNET variable used, its role and its quality mask
  intermediate/       crop manifest with sources, classifier check, canopy heights, IGRA morning profiles,
                      model-day manifest, every model run, run-level screen and failures
results/              surface.json, bl.json and the CSV/JSON files that every table and figure is drawn from
output/reference/     the paper's tables, for comparison
```

## Where each table and figure comes from

| Item | Script | Reads |
|---|---|---|
| Table 1 (surface contrasts) | `outputs/r2_tables.py` | `surface.json['table1']` |
| Tables S2–S7, S9–S12 | `outputs/r2_tables.py` | `surface.json`, `bl.json`, `bl_sample_flow.json` |
| Tables S8 (leaf area), S9 lower block (dryness gradient) | `outputs/f_tables.py` | `surface.json['leaf_area']`, `['compound_gradient']` |
| Table S1 (networks) | `outputs/tab_S1_pcmci.py` | `results/pcmci/panel_JA.json` |
| Table S13 (clear-sky sensitivity) | `outputs/tab_S13_clearsky.py` | `results/clearsky_sensitivity.csv` (from `boundary_layer/clearsky_test.py`) |
| Figs. 1–5, S1–S7 | `outputs/f_figs.py` | result files above, `data/intermediate/r1_campaign.csv`, `results/leaf_area/` |
| Fig. 6 (conceptual summary) | `outputs/f_fig6.py` | `surface.json`, `bl.json` |
| Text check | `outputs/f_textcheck.py manuscript.tex` | all result files |

## Design choices that matter for reproduction

- **Crop labels come from documents**, not from the fluxes: published site records for 2001–2016, Morris et al. (2024) for 2019–2023, AmeriFlux canopy height for US-Ne2 in 2017–2018, and an odd/even rotation rule for the seven remaining site-years. `data/intermediate/crop_manifest.csv` gives the label, source and basis for every site-year; the flux classifier in `r1_cropcheck.py` is a consistency check only.
- **Measured fluxes only.** Gap-filled hours are excluded (quality flag 0 for both LE and H), because gap-filling is a function of the meteorology and would make the two fields look alike. See `data/variable_dictionary.csv`.
- **Years are the unit of replication.** Uncertainty comes from resampling years (5 000 draws, 95 % percentile intervals). Seeds are fixed in the scripts (`numpy.random.default_rng(20261005)` for the surface analyses, `default_rng(7)` for the boundary-layer statistics; random flux-error members are seeded by date). Each script runs in its own process, so reruns reproduce the shipped numbers given the same input release.
- **The mixed-layer runs prescribe the measured fluxes.** Land-surface, radiation and surface-layer schemes are off; only paired contrasts (irrigated minus rainfed under the same sounding) are interpreted. The screen that removes physically implausible runs, and the one failed day, are listed in `data/intermediate/screened_runs.csv` and `failed_runs.csv`.

## Data sources and licences

The analysis code is released under the MIT licence (`LICENSE`). The derived data and results in `data/intermediate/` and `results/` are released under CC BY 4.0 (`LICENSE-DATA`). The input data are not redistributed here; please cite them as listed in `data/README.md`:

- AmeriFlux FLUXNET-1F v1.3_r1: US-Ne1 (doi:10.17190/AMF/1871140), US-Ne2 (doi:10.17190/AMF/2574638), US-Ne3 (doi:10.17190/AMF/3028954).
- Gitelson, A.A. et al. NACP MCI crop GPP and reflectance, Mead, Nebraska, 2001–2008. ORNL DAAC, doi:10.3334/ORNLDAAC/1217.
- MODIS MOD13Q1 (collection 6) subsets, ORNL DAAC fixed-site subsetting service.
- NOAA Integrated Global Radiosonde Archive v2, station USM00072558 (Omaha/Valley).
- CLASS4GL (Wouters et al. 2019), github.com/hendrikwout/class4gl, commit 324f7671.

## Contact

Daniel F.T. Hagan, Hydro-Climate Extremes Lab, Ghent University · daniel.hagan@ugent.be
