#!/usr/bin/env bash
# Reproduce all results and figures from the Zenodo data (stages 03-05 and figures).
# Stages 01 (cloud CMIP6) and 02 (cyclone engine) regenerate data/derived and are optional.
set -euo pipefail
cd "$(dirname "$0")"
run() { echo "== $1"; python "$1"; }

if [[ "${REBUILD_PLACEBOS:-0}" == "1" ]]; then
  run pipeline/01_climate_placebos/build_enso_picontrol.py
  run pipeline/01_climate_placebos/build_gmst_picontrol.py
  run pipeline/01_climate_placebos/reconstruct_enso_1871_2019.py
fi

# 03 case studies: reproductions and placebo tests
run pipeline/03_case_studies/callahan_mankin.py
run pipeline/03_case_studies/bilal_kanzig.py
run pipeline/03_case_studies/krichene.py
run pipeline/03_case_studies/young_hsiang.py
run pipeline/03_case_studies/burke_hsiang_miguel_repro.py
python pipeline/03_case_studies/krichene_meboot_placebo.py 151

if [[ "${REBUILD_PLACEBOS:-0}" == "1" ]]; then          # need the control-run fidelity results from stage 03
  run pipeline/01_climate_placebos/build_country_tas_picontrol.py
  run pipeline/01_climate_placebos/build_historical_runs.py
  run pipeline/01_climate_placebos/build_historical_ssp245_forcing.py
  run pipeline/01_climate_placebos/build_country_tas_historical.py
fi

# 04 inference: corrections, calibration and power
for s in remedies physics_null_calibration_power fixedb_check cyclone_tiebreak_sensitivity collect_null_distributions \
         horizons_calibrated_intervals burke_hsiang_miguel_placebo bhm_twoway_studentized_intervals \
         bhm_comovement_diagnostics bhm_fpr_by_model studentized_negcontrols_multiplicity noaa_negcontrol_familywise; do
  run pipeline/04_inference_audit/$s.py
done

# 05 robustness checks
for s in plan14_enso_globaltemp plan14_local_panel plan14_cyclones_growth plan14_hurricane_mortality \
         plan15_forced_validation_persistence plan15_local_panel_cyclones plan16_stepfree_actual_forcing \
         plan17_fidelity_matching_resolution plan17_posthoc_globaltemp_diagnostics plan17_posthoc_enso_model_resampling plan17_posthoc_enso_exact_window_sets \
         plan17_studentized_pcurve plan17_projection_consequences plan18_projection_ensemble_weights \
         plan19_out_of_sample_1900_1959 plan19_posthoc_enso_excluding_war_years plan19_posthoc_enso_median_teleconnection \
         enso_study_bootstrap global_temperature_1860_2019 global_temperature_identical_processing detrending_checks \
         enso_same_countries local_panel_forced_check global_temperature_panel_scc detectable_effects \
         distinguishing_tests influential_years exaggeration record_length multiplicity_sensitivity \
         local_temperature_persistence world_wars_other_data leave_out_years cost_of_carbon_update; do
  run pipeline/05_robustness/$s.py
done

# figures
for s in fig1_fig2_main fig2 fig5 fig3 fig1_fig4 extended_data_1_2_5_7 extended_data_3_4_6; do run figures/scripts/$s.py; done
echo "done: results/ and figures/output/"
