#!/usr/bin/env bash
# Reproduce the analysis behind "Crop identity sets the surface and boundary-layer response to irrigation".
#
#   ./run_all.sh outputs   tables and figures from the shipped results (no downloads; ~2 min)
#   ./run_all.sh surface   surface analyses from the FLUXNET-1F files      -> results/surface.json + CSVs
#   ./run_all.sh leaf      leaf-area analyses from ORNL DAAC + MODIS       -> results/leaf_area/
#   ./run_all.sh bl        mixed-layer experiment (needs CLASS4GL + IGRA)  -> results/bl.json
#   ./run_all.sh networks  PCMCI+ networks (Supplementary Section S1)      -> results/pcmci/
#   ./run_all.sh all       everything above, in dependency order
#
# Each stage overwrites its own result files. Bootstrap seeds are fixed inside the scripts, and every script runs in
# its own process, so a rerun reproduces the shipped numbers when the inputs are the same release (FLUXNET-1F v1.3_r1).
set -euo pipefail
cd "$(dirname "$0")"
export MPLBACKEND=Agg
py() { echo "--- $1"; python3 "code/$1.py" "${@:2}"; }

stage_surface() {
  py surface/r1_prep            # FLUXNET hourly files -> data/intermediate/US-Ne*.pkl and model forcing
  py surface/r1_crops           # documentary crop manifest
  py surface/r1_cropcheck       # flux-classifier consistency check (never assigns labels)
  py surface/r1_surface_a       # primary contrasts and robustness
  py surface/r1_surface_b       # demand response, wetness classes, hot days
  py surface/r1_vpd_specs       # demand-response specification checks
  py surface/r1_documented_checks
  py surface/r1_selection
  py surface/phenology_check   # de-seasonalising rationale; storage autocorrelation (S1)
  py surface/r1_surface_c       # crop difference by field, GPP per unit conductance, compound days
  py surface/r2_extra           # common support, compound-day cells, configuration comparison
}
stage_leaf() {
  py leaf_area/nacp_clean       # ORNL DAAC 1217 measured green LAI
  py leaf_area/build_cubes      # MODIS MOD13Q1 site subsets -> cubes
  py leaf_area/purity_map       # pixel purity (rotation signal)
  py leaf_area/canopy_years
  py leaf_area/canopy_stats
  py leaf_area/lai_measured     # WDRVI -> LAI calibration on measured years
  py leaf_area/lai_extend       # all 21 crop-matched years
  py surface/f_extra            # dryness gradient + leaf-area results into surface.json
}
stage_bl() {
  [ -d "${CLASS4GL_ROOT:-vendor/class4gl}" ] || { echo "run ./setup_class4gl.sh first"; exit 1; }
  py boundary_layer/igra_parse "${MEAD_IGRA:-data/raw/igra}/USM00072558-data.txt" data/intermediate/igra_soundings.pkl
  py boundary_layer/make_profiles
  py boundary_layer/r1_bl_manifest
  py boundary_layer/r1_bl_runs
  py boundary_layer/r1_bl_replay
  py boundary_layer/r1_bl_calib
  py boundary_layer/r1_bl_analysis
  py boundary_layer/clearsky_test     # Table S13
  py surface/r2_extra                 # re-adds bl.json['sensitivity_commondate'], which r1_bl_analysis rewrites
}
stage_networks() {
  PCMCI_TAG=JA PCMCI_MONTHS=7,8 py networks/r1_pcmci
  for r in dry wet; do PCMCI_TAG=JA$r PCMCI_MONTHS=7,8 PCMCI_REGIME=$r py networks/r1_pcmci; done
  PCMCI_TAG=JA py networks/r1_pcmci_panel
}
stage_outputs() {
  py outputs/r2_tables
  py outputs/f_tables
  python3 code/outputs/tab_S1_pcmci.py results/pcmci/panel_JA.json output/tables/tab_S1_pcmci.tex
  py outputs/tab_S13_clearsky
  py networks/r1_pcmci_fig
  py outputs/f_figs
  py outputs/f_fig6
  echo "tables -> output/tables, figures -> output/figures"
}

case "${1:-outputs}" in
  outputs)  stage_outputs ;;
  surface)  stage_surface ;;
  leaf)     stage_leaf ;;
  bl)       stage_bl ;;
  networks) stage_networks ;;
  all)      stage_surface; stage_leaf; stage_bl; stage_networks; stage_outputs ;;
  *) echo "usage: $0 {outputs|surface|leaf|bl|networks|all}"; exit 1 ;;
esac
