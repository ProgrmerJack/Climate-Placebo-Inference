# Reported numbers and their source files

Result files are in `results/` (archived on Zenodo in `precomputed_results/`). Every table row gives numbers that the paper reports, with the file and key they come from. The Supplementary Tables hold the complete results; the README lists the script and result file behind each figure and table.

In file names, plan12 to plan19 are labels of analysis stages. In keys, CM is Callahan & Mankin (El Niño and growth), BK Bilal & Känzig (global temperature and output), KR Krichene et al. (cyclones and growth), YH Young & Hsiang (hurricanes and mortality) and BHM Burke, Hsiang & Miguel (local temperature and growth). FPR is a false-alarm rate, `gate` a fidelity criterion for climate models, `registered` the window set of the main analysis, and `phys` the simulation-based test. S and L are the records 1960–2019 and 1860–2019, F adds the historical forcing to every simulated climate (`with_actual_forcing` in keys), and W leaves out the war years.

`pi_bk_power_fix.json` in the archive is an early check that `plan14_cmbk.json` and `detectable_effects.json` replace. Corrections made during the work, with the values before and after, are in Supplementary Table 1 of the paper.

## False alarms (Fig. 1, Table 1, Extended Data Table 1)

| Quantity | Value | Source |
|---|---|---|
| Hurricanes and mortality: the study's test | 68% | `plan14_yh.json: FPR_iid_yobs` |
| El Niño and growth: the study's bootstrap | 52% | `enso_study_bootstrap.json: FPR.country` |
| Cyclones and growth: the study's bootstrap | 50% | `kr_meboot_placebo.csv: rej_meboot` |
| Global temperature: world output 1960–2019, 1860–2019; country panels 1960–2019, 1860–2019 | 15%, 12%; 22%, 13% | `plan13.json: BK.FPR_check_h6`; `bk_1860_2019.json: FPR_by_h.6`; `bk_panel_scc.json: FPR_by_h.6` |
| Global temperature, world output 1860–2019, all six ways of dividing the simulations pooled | 9% | `bk_1860_2019.json: FPR_h6_pooled_six_sets` |
| Local temperature: squared term; cumulative effect at 25 °C | 9%; 5% | `plan12_bhm.json: FPR.S2b_temp2, S3_cum25` |
| The same with the published effects removed, four studies of lasting effects | 12–56% | `plan14_yh.json: FPR_iid_nullimposed`; `plan14_cmbk.json: nullimposed_FPR.1`; `plan14_kr.json: FPR_meboot_nullimposed`; `bk_1860_2019.json: FPR_effect_removed`; `bk_panel_scc.json: FPR_effect_removed_h6` |
| Best correction: hurricanes; El Niño; global temperature | 22%; 25%; 10–11% | `pi_yh.json`; `pi_remedies.json`; `plan13.json`, `bk_1860_2019.json` |
| Full pattern of the global-temperature study (significant in every year from two to eight) | 2–3% | `bk_identical_processing.json: control_only_significant_in_all_years_2_to_8`; `bk_panel_scc.json, bk_1860_2019.json: FPR_all_years_2_to_8` |

## Which effects stand out from chance (Extended Data Fig. 5, Table 1)

| Quantity | Value | Source |
|---|---|---|
| Same-year effect of local temperature: p; across the six main tests | 0.003; 0.020 | `plan12_bhm.json: p_phys.S2`; `plan17_dense.json: holm.registered_six` |
| The same with linear or cubic country trends, in each half of the data, without six country-years; without country trends; in 1990–2010 | 0.002–0.046; 0.29; 0.13 | `bhm_forced_check.json: other_trends_and_periods` |
| El Niño, five years: p adjusted for two statistics; for six tests; range over six window sets; raw statistic alone | 0.016; 0.078; 0.015–0.078; 0.044 | `plan17_exact_offsets.json: sets`; `plan13.json: Holm` |
| Global temperature, six years, world output 1960–2019: p adjusted for two statistics; for six tests | 0.045; 0.18 | `plan14_cmbk.json: BK.WY`; `plan17_dense.json: holm.registered_six` |
| Power at the published size: El Niño; world output 1960–2019, 1860–2019; country panels; cyclones; local temperature, five lags | 90%; 35%, 57%; 20%, 40%; 23%; 12% | `detectable_effects.json: power` |
| Positive control: warming of the globe in El Niño years, p | 0.020 | `pi_cm.json: PC_B` |
| Historical simulations in place of observations, studentized: El Niño; global temperature | 6%; 4–5% | `plan15_cmbk.json: validation`; `plan16.json: CM_stepfree, BK_stepfree` |

## The cost of carbon (Fig. 2)

| Quantity | Value | Source |
|---|---|---|
| Published values, country panel: 1960–2019; 1860–2019 | US$1,207 (399–2,015); US$1,520 | `bk_panel_scc.json: scc_check, scc_interval_study_method` |
| If US$185 were true: climates with significant damage, 1960–2019 (with historical forcing); 1860–2019 | 18% (25%); 14% (34%) | `exaggeration.json: by_truth.185.year_6.significant_damage` |
| The same for the mean over years two to six; for a significant effect in every year from two to eight, 1960–2019 | 14% (16%); 2–3% | `exaggeration.json: by_truth.185.years_2_to_6, significant_every_year_2_to_8` |
| Size of these estimates relative to the published one: 1960–2019; both records | 0.92–1.05; 0.84–1.05 | `exaggeration.json: by_truth.185.year_6.mean_significant_damage` |
| The same in dollars of 2024: published response scaled; the study's own conversion (medians) | US$1,112–1,447; US$1,764–1,959 | `exaggeration.json: by_truth.185.year_6.mean_scc, full_conversion_year_6` |
| Average of all estimates relative to the truth, with historical forcing: 1960–2019; 1860–2019 | 2.8; 4.1 | `exaggeration.json: by_truth.185.year_6.mean_of_all` |
| Size of these estimates relative to the truth: 1960–2019; 1860–2019 | 5.1, 5.8; 5.9, 6.7 | `exaggeration.json: by_truth.185.year_6.exaggeration.mean` |
| Times as probable under US$1,207 as under US$185: significance; full pattern 1960–2019; published estimates 1960–2019; 1860–2019 | 2–4; 5–7; 1.8–4.4; 1.9–11.0 | `exaggeration.json: by_truth, evidence` |
| The same, published intervals read as normal distributions: 1960–2019; 1860–2019 | 18; 25 | from the published intervals |
| Conventional estimate (US$185), updated: 1960–2019; 1860–2019; without the war years; as published 1960–2019, 1860–2019 | US$200–230; US$211–271; US$179–204; US$297, US$292 | `cost_of_carbon_update.json: updated, at_face_value` |
| The same if only the part of the US$185 that is not the value of deaths is updated: 1960–2019; 1860–2019 | US$189–199; US$192–210 | `cost_of_carbon_update.json: updated.*.conventional_without_deaths` plus 90 |
| Synthesis of the literature (US$283), updated in the same way | US$341–493; US$405–638; US$238–298; US$623, US$744 | `cost_of_carbon_update.json: updated, at_face_value` |
| Other summaries of the evidence, 1960–2019: from US$185; from US$283 | US$198–248; US$321–602 | `cost_of_carbon_update.json: other_summaries` |
| Two simplifications of the simulated climates relaxed, 1960–2019: from US$185; from US$283 | US$202–240; US$328–527 | `cost_of_carbon_update.json: variants` |
| Calibrated 95% ranges: 1960–2019 (with historical forcing); 1860–2019 | US$221–4,858 (440–2,898); US$264–3,191 | `bk_panel_scc.json: calibrated_stud_2_6` |

## What the evidence rests on (Fig. 3)

| Quantity | Value | Source |
|---|---|---|
| Mean loss over years two to six, 1860–2019: all years; without the war years; without the four warm war years; without the other eight | 15.8; 7.7; 9.1; 15.9 log points | `influential_years.json: 1860_2019.country_panel` |
| p of no effect: all years; without the war years | 0.006–0.026; 0.21–0.22 | `influential_years.json: country_panel.p_no_effect` |
| Times as probable under US$1,207 as under US$185: all years (with historical forcing); without the war years (with historical forcing) | 6.5–11.0 (2.5–4.0); 0.8–0.9 (0.6–0.8) | `influential_years.json: times_as_probable_if_1207` |
| Leaving out twelve other years; climates in which omitting the war years matters as much | 14–19; 1–3% | `influential_years.json: without_12_other_years, change_without_wars` |
| Other output and global temperature data, without the war years: combinations that meet the three conditions; loss shrinks by; times as probable under US$1,207 (with historical forcing) | all eleven; 47–64%; 0.2–1.2 (0.1–0.9) | `world_wars_other_data.json` |
| Newest versions of the records (NOAA 6.1, HadCRUT 5.2): combinations that meet the three conditions | all six | `world_wars_other_data.json: *.NOAA_v6.1, *.HadCRUT5.2` |
| Times as probable under US$1,207, all years: NOAA ocean temperatures; Met Office ocean temperatures; NOAA 6.1; HadCRUT 5.2 | 5.8–11.2; 1.0–4.7; 3.4–9.4; 1.5–1.9 | `world_wars_other_data.json: times_as_probable_if_1207` |
| Warm shock of 1941: NOAA; Met Office records | 0.21; 0.06–0.09 °C | `world_wars_other_data.json: study.*.war_shocks` |
| Land temperatures alone: p, all years; loss shrinks by | 0.13–0.22; 20–22% | `world_wars_other_data.json: *.CRUTEM5` |
| Without the war years: loss in the year of the shock, p; mean loss since 1946, p (with historical forcing), times as probable under US$1,207; before 1946 outside the wars | 5.0, 0.019–0.051; 10.4, 0.019–0.045 (0.045–0.090), 0.9–3.2; 4.9 | `bk_panel_scc.json: 1860_2019_without_wars`; `influential_years.json: country_panel` |
| Largest share of the estimate lost without five years: country panel and world output since 1960; cyclones; the other three studies | 61%, 48%; 72%; up to 25% | `leave_out_years.json: share_of_estimate_lost` |
| Climates in which some five years matter as much | 31–65% | `leave_out_years.json: share_at_least_as_large` |
| Six-year response of world output: published; without a quadratic, cubic trend in temperature | 12.1; 6.3, 8.2 log points | `bk_identical_processing.json: observed_detrended_first` |
| Mean response of simulated climates that share the forced history, as a share of the published one | 63% | `bk_identical_processing.json: control_plus_F.mean` |

## What could settle the question (Fig. 4)

| Quantity | Value | Source |
|---|---|---|
| Chance of rejecting US$185 if US$1,207 is true, the study's own measures: data since 1960; since 1860 | 11–19%; 21–41% | `distinguishing_tests.json: power_two_sided` |
| Best of 23 tests: since 1960; since 1860; since 1860 without the war years | 17–19%; 39–50%; 45–54% | `distinguishing_tests.json: power_two_sided` |
| Tests that reject US$185 / US$1,207 in the real data: 1960–2019 (with historical forcing); 1860–2019; without the war years | 0 / 0 (4 / 0); 12 / 0 (9 / 0); 2 / 0 (4 / 1) | `distinguishing_tests.json: p_real` |
| Record from 1860: by 2035 (without the war years); by 2050 (without the war years); by 2050 if output varies as since 1860; by 2100 | 42–59% (39–66%); 48–62% (51–69%); 42–46%; 74–84% | `record_length.json: power_raw_2_6, power_stud_2_6` |
| Record from 1960: by 2035; by 2050; by 2100 | 21–29%; 27–35%; 47–58% | `record_length.json: power_raw_2_6, power_stud_2_6` |
| Highest value of all 23 tests: record from 1860 by 2050, 2075, 2100; from 1960 by 2050, 2075, 2100 | 70%, 72%, 90%; 38%, 55%, 69% | `record_length.json: tests, tests_warming, power_by_test` |
| Damage immediate and constant, since 1960; built up over five years, either record; no lasting effect as the alternative, since 1960, since 1860 | 91–100%; up to 30%; 16–22%, 39–53% | `distinguishing_tests.json: profiles`; `record_length.json: noeffect` |
| US$417, five lags: brief damage rejected if it lasts; lasting damage rejected if it is brief; one lag | 20–21%; 23–26%; 62–68%, 94–97% | `local_temperature_persistence.json: rejects` |
| Share of the loss at 25 °C recovered in the real estimates | 20–45% | `local_temperature_persistence.json: observed_effect_at_25C` |
