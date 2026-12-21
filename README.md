# Global temperature records cannot yet reliably tell a high cost of carbon from a low one

Code for the paper by **Abduxoliq Ashuraliyev** (Independent Researcher, Open Data Initiative, Tashkent, Uzbekistan; ORCID [0009-0003-5482-5526](https://orcid.org/0009-0003-5482-5526)).

The paper takes climate histories that cannot have caused the outcomes and passes them, together with the real outcome data, through the published estimators of five climate-impact studies. The histories are:

- unforced and forced CMIP6 simulations;
- synthetic tropical cyclones;
- observations from before each outcome period.

From this it measures:

- how often each study's own inference declares a "significant" effect of a climate that never happened, and whether standard corrections fix that;
- which published effects stand out from chance under a test calibrated on simulated climates;
- how much of the published response to global temperature is carried by the forced climate history that all observations share;
- what a significant estimate would look like if the true social cost of carbon were US$185 or US$1,207 per tonne;
- how often records to 2019, 2050 and 2100 can tell these two values apart, and which effect sizes the records can detect.

| Study | Design |
|---|---|
| Callahan & Mankin (2023, *Science*) | El Niño and country growth |
| Bilal & Känzig (2026, *QJE*) | Global temperature shocks and world GDP |
| Krichene et al. (2023, *Nat. Commun.*) | Tropical cyclones and country growth |
| Young & Hsiang (2024, *Nature*) | US hurricanes and state mortality |
| Burke, Hsiang & Miguel (2015, *Nature*) | Local temperature and country growth |

**Data:** Zenodo, doi:[10.5281/zenodo.25290329](https://doi.org/10.5281/zenodo.25290329)

---

## Quick start

```bash
git clone https://github.com/ProgrmerJack/climate-placebo-inference.git && cd climate-placebo-inference
pip install -r requirements.txt

# 1. data: download all files from the Zenodo record into this folder, then reassemble and unzip (creates data/)
cat climate-placebo-inference-data.zip.part-* > climate-placebo-inference-data.zip
unzip climate-placebo-inference-data.zip
(cd data && unzip ../precomputed_results_plan17.zip && unzip ../precomputed_results_plan18.zip && unzip ../data_plan19_historical.zip)   # later result files
(cd data && unzip -o ../data_additions_v2.zip)      # version 2 of the record: replaces changed results and adds the later analyses
python pipeline/00_fetch_inputs.py        # inputs that cannot be redistributed (Callahan & Mankin, HadISST, Berkeley Earth)

# 2a. figures only, from the archived results (minutes)
cp data/precomputed_results/* results/
for s in fig1_fig2_main fig2 fig5 fig3 fig1_fig4 extended_data_1_2_5_7 extended_data_3_4_6; do python figures/scripts/$s.py; done

# 2b. or recompute every result, then the figures (several hours on 4 cores)
./run_pipeline.sh
```

Set `REBUILD_PLACEBOS=1` to regenerate the CMIP6 placebo climates from the Pangeo cloud archive as well (stage 01). The cyclone engine (stage 02) is not part of `run_pipeline.sh`, because its output is archived in `data/derived/storm_placebo/`; `docs/cyclone_engine.md` documents it. To rerun it, put the original downloads in place first: `ibtracs.ALL.list.v04r01.csv` in `data/raw/cyclones/ibtracs/`, `STORMV4.zip` in `data/raw/cyclones/storm/` and Young & Hsiang's `cb_2016_us_state_20m` shapefile in `data/raw/young_hsiang/`. Then run `load_ibtracs`, `convert_storm`, `get_ghspop 1975 1990 2000 2015`, `build_grid`, `run_observed`, `gate`, `run_storm 0` to `run_storm 9`, `assemble_placebo YH Krichene` and `dependence`, in this order.

## Repository layout

```
├── paths.py                     every path in one place (set CPI_ROOT to relocate)
├── run_pipeline.sh              runs stages 03–05 and the figures in order
├── lib/                         shared modules
│   ├── bk_panel.py              Bilal & Känzig country-panel local projections (Driscoll–Kraay)
│   ├── bk_model.py              Python port of Bilal & Känzig's growth model (social cost of carbon)
│   ├── bhm_common.py            Burke–Hsiang–Miguel lag models (FWL, CR1, F tests)
│   ├── kr_common.py             Krichene et al. data and regression (port of tc_cost)
│   ├── kr_meboot.py             Python port of the R meboot bootstrap
│   └── yh_core.py               Young & Hsiang distributed-lag model
├── pipeline/
│   ├── 00_fetch_inputs.py       downloads the non-redistributable inputs
│   ├── 01_climate_placebos/     CMIP6 control, historical and SSP2-4.5 series; HadISST E/C reconstruction
│   ├── 02_cyclone_placebos/     STORM tracks → Holland wind field → state/country exposure; fidelity check
│   ├── 03_case_studies/         reproductions and the placebo audit of each study
│   ├── 04_inference_audit/      remedies, test calibration and power, horizons, calibrated intervals,
│   │                            local-panel analyses, studentized tests, negative controls, multiplicity
│   └── 05_robustness/           effect-removed rates, consistent power, persistence tests, forced-simulation
│                                checks, statistical-null ladder, model robustness, damage-projection
│                                consequences, climate-matched nulls and p-value resolution
├── figures/
│   ├── scripts/                 one script per figure group
│   └── output/                  generated figures
├── results/                     JSON outputs written by the pipeline
├── data/                        filled from Zenodo (see data/README.md)
└── docs/
    ├── FINDINGS.md              reported numbers, with their source files and keys
    ├── study_selection.md       search protocol, screening funnel and classification of candidate papers
    └── cyclone_engine.md        wind engine, aggregation rules and fidelity statistics
```

Numbers in file names (plan12 to plan19) are analysis-stage labels. Each script starts with a description of what it computes and which file it writes. Several scripts reuse the setup of an earlier one by executing its source up to a marked line, so that both use exactly the same data and code.

## From results to the paper

| Paper item | Script(s) | Result file(s) |
|---|---|---|
| Table 1, Fig. 1 (false positives) | `03_case_studies/*`, `04_inference_audit/remedies.py`, `05_robustness/plan14_*`, `enso_study_bootstrap.py`, `global_temperature_1860_2019.py` | `pi_*.json`, `plan12_bhm.json`, `plan14_*.json`, `enso_study_bootstrap.json`, `bk_1860_2019.json` |
| Fig. 2 (which effects stand out) | `04_inference_audit/*`, `05_robustness/plan15_*`, `plan19_*`, `global_temperature_1860_2019.py` | `plan13.json`, `plan14_*.json`, `plan15_*.json`, `plan19_outofsample.json`, `bk_1860_2019.json` |
| Fig. 3, Supplementary Table 9 (actual forced history, trends) | `05_robustness/global_temperature_identical_processing.py` | `bk_identical_processing.json` |
| Fig. 4c, Supplementary Table 11 (country panels, social cost of carbon) | `05_robustness/global_temperature_panel_scc.py`, `lib/bk_panel.py`, `lib/bk_model.py` | `bk_panel_scc.json` |
| Fig. 4d, Supplementary Table 12 (detectable effects) | `05_robustness/detectable_effects.py` | `detectable_effects.json` |
| Fig. 4a, Supplementary Table 13a-c (size of significant estimates) | `05_robustness/exaggeration.py` | `exaggeration.json` |
| Fig. 4b, Supplementary Table 13d (longer records) | `05_robustness/record_length.py` | `record_length.json` |
| Extended Data Figs 1, 2; Supplementary Figs 2, 3 | `figures/scripts/extended_data_1_2_5_7.py` | as above |
| Extended Data Fig. 3 (placebo sources) | `figures/scripts/fig1_fig4.py` | `plan14_cmbk.json`, `bk_1860_2019.json` |
| Extended Data Fig. 4 (horizons) | `figures/scripts/fig2.py` | `plan12_BC.json`, `plan12_bhm.json`, `bk_1860_2019.json` |
| Extended Data Figs 5–7 (forced checks, statistical nulls, power) | `figures/scripts/extended_data_3_4_6.py` | `plan13.json`, `plan14_*.json`, `plan15_*.json`, `plan16.json` |
| Extended Data Fig. 8 (calibrated intervals, projection) | `figures/scripts/fig5.py`, `plan17_studentized_pcurve.py`, `plan17_projection_consequences.py` | `plan12_*.json`, `plan17_*.json`, `bk_1860_2019.json` |
| Extended Data Table 1 (corrections) | `04_inference_audit/remedies.py`, `bhm_twoway_studentized_intervals.py`, `global_temperature_1860_2019.py`, `enso_study_bootstrap.py` | `pi_remedies.json`, `plan12_fix.json`, `bk_1860_2019.json`, `enso_study_bootstrap.json` |
| Extended Data Table 2 (tests, multiplicity) | `multiplicity_sensitivity.py`, `studentized_negcontrols_multiplicity.py`, `plan14_enso_globaltemp.py`, `plan17_fidelity_matching_resolution.py` | `plan13.json`, `plan14_cmbk.json`, `plan17_dense.json`, `multiplicity_sensitivity.json` |
| Supplementary Fig. 1 (null distributions) | `04_inference_audit/collect_null_distributions.py`, `figures/scripts/fig3.py` | `fig_data.npz` |
| Supplementary Table 5 (climate-matched nulls) | `05_robustness/plan17_fidelity_matching_resolution.py` | `plan17_dense.json` |
| Supplementary Table 6 (projection variants) | `plan17_projection_consequences.py`, `plan18_projection_ensemble_weights.py` | `plan17_projection.json`, `plan18_ensemble.json` |
| Supplementary Table 7 (1900–1959) | `plan19_out_of_sample_1900_1959.py`, `plan19_posthoc_enso_excluding_war_years.py`, `detrending_checks.py`, `enso_same_countries.py` | `plan19_outofsample.json`, `plan19_posthoc_cm_wars.json`, `detrending_checks.json`, `enso_same_countries.json` |
| Supplementary Table 10 (forced checks, local panel) | `05_robustness/local_panel_forced_check.py` | `bhm_forced_check.json` |
| Supporting checks quoted in the Supplement | `cyclone_tiebreak_sensitivity.py`, `fixedb_check.py`, `noaa_negcontrol_familywise.py`, `bhm_comovement_diagnostics.py`, `bhm_fpr_by_model.py`, `plan17_posthoc_*.py`, `plan19_posthoc_enso_median_teleconnection.py` | `pi_tiebreak.json`, `pi_fixedb_check.json`, `pi_negctl.json`, `posthoc_v3.json`, `plan12_bhm_*_posthoc.json`, `plan17_exact_offsets.json`, `plan17_posthoc_bk.json`, `plan19_posthoc_teleconnection.json` |

**Global-temperature windows.** Placebo and observed series are both filtered with their trend, as in the study. `GMST_DETREND=1 ./run_pipeline.sh` instead removes a linear trend from the placebo windows first, which reproduces the first version of these results.

Seeds are fixed (`numpy.random.SeedSequence([20261215, k])`), so reruns reproduce the archived results exactly, or to rounding error (differences below 1e-10) if the number of threads or the linear-algebra library differs.

**Reproduction check.** On 17 December 2026 the pipeline as first released was rerun from the public materials alone. The Zenodo files were downloaded and reassembled, the third-party inputs were fetched with `00_fetch_inputs.py`, and a fresh Python 3.13 environment was built from `requirements.txt`. All 32 result files and all 12 figures were identical to the archived ones. On 21 December 2026 the current code was run in full again, starting from an empty results folder: 32 of the 43 result files that the scripts produce were identical, 11 agreed to rounding error, and all 15 figures were identical. Both runs were done by the author, not by an independent checker; `codecheck.yml` lists the outputs for an independent code check.

**Choices and corrections.** Supplementary Table 1 of the paper lists the analysis choices and corrections that affected a reported result, including those made after results were known.

## Citation

> Ashuraliyev, A. Global temperature records cannot yet reliably tell a high cost of carbon from a low one. (2026).
> Data: doi:10.5281/zenodo.25290329.

## Licence

Code: MIT (see `LICENSE`). Data: see `LICENSES.md` in the Zenodo record; third-party files keep their original licences.
