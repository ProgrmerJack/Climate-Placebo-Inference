# Findings: reported numbers, with their source files and keys

Result files are in `results/` (archived on Zenodo in `precomputed_results/`). Numbers in file names (plan12 to plan19) are analysis-stage labels. Entries follow the order of the work, so an early entry may be corrected or superseded by a later one, and says so. "Primary" marks the main analysis; "post hoc" marks analyses added after related results were known.

Designs: CM, Callahan & Mankin (El Niño and growth); BK, Bilal & Känzig (global temperature and world GDP); BHM, Burke, Hsiang & Miguel (local temperature and growth); KR or Krichene (cyclones and growth); YH, Young & Hsiang (hurricanes and mortality). L is the cumulative effect and N the contemporaneous effect of a design; FPR is the false-positive rate of the study's own inference.

<!-- current numbers: start -->
## Current headline numbers

These are the values in the paper. The sections below follow the order of the work and keep earlier values that were later corrected.

| Quantity | Value | Source in `results/` |
|---|---|---|
| El Niño, five-year effect: false positives of the study's bootstrap | 52% | `enso_study_bootstrap.json: FPR.country` |
| El Niño: simulation-based p, adjusted for the raw and studentized statistics | 0.016 | `plan14_cmbk.json: CM` |
| Global temperature, world output 1960-2019: false positives; p, raw / studentized | 15%; 0.075 / 0.034 | `bk_identical_processing.json: 1960_2019.control_only` |
| Global temperature, world output 1860-2019: false positives; p, raw / studentized | 12%; 0.026 / 0.045 | `bk_identical_processing.json: 1860_2019.control_only` |
| Local temperature, same-year effect: simulation-based p | 0.003 | `plan12_bhm.json: p_phys.S2` |
| Cyclones and growth: simulation-based p, studentized | 0.092 | `plan13.json: KR.p_stud` |
| Social cost of carbon, calibrated 95% interval (1960-2019, year six, studentized): control runs; with actual forcing | US$184-3,484; US$440-2,809 | `bk_panel_scc.json: calibrated_stud` |
| If the true social cost of carbon is US$185: climates with significant damage | 15-36% | `exaggeration.json: by_truth.185.year_6` |
| Median significant estimate, true value US$185 or US$1,207 | US$1,582-1,945 | `exaggeration.json: full_conversion_year_6` |
| Chance of telling US$1,207 from US$185, records to 2019 / 2050 / 2100 | 25-56% / 51-77% / 76-92% | `record_length.json` |
<!-- current numbers: end -->

## Case CM (Callahan & Mankin 2023) — results/pi_cm.json (callahan_mankin.py)
- Placebo ENSO: 56 CMIP6 piControl models built (5 failed: 3 unstructured meshes (AWI x2, ICON), 2 IPSL with nonstandard coordinate names). Fidelity criterion (lag-1 autocorrelation within +/-0.3 of observed, spectral peak 2-8 y): 48 models pass, 450 non-overlapping 60-y windows (first 50 y dropped, linear detrend per window).
- **FPR of the paper's own inference (country-clustered CR1, stand-in for their country bootstrap; observed CR1 SE 0.0081 vs their bootstrap sd 0.0088): 52.7% (95% CI 47.9-57.4%), n = 450.** Reading: "the published inference finds a significant persistent effect in 53% of climate histories that are causally unrelated to the outcome." (t-statistics are invariant to rescaling, so scaled and unscaled FPR coincide.)
- **Physics-based p for the observed L (S_peru = -0.0614), primary (scaled to observed E/C sd): 0.0089**; leave-one-model-out 0.0067-0.0095. N: p 0.0067. Unscaled sensitivity: L p 0.082, N p 0.055 (model ENSO amplitudes differ; the primary analysis is scaled).
- Placebo sd of L 0.0233 = 2.6x their bootstrap sd (2.9x CR1) (unscaled 3.8x).
- Power at the published size 0.51 (2x: 0.99); Type-M 1.16; Type-S 0.
- PC-B (real DJF E -> real same-year global temperature anomaly): slope 0.033 °C per unit, p_phys 0.020 — DETECTED.
- **Reading:** L identified (p_phys < 0.05, power >= 0.5). The published uncertainty is about 2.6x too small and the published inference is grossly miscalibrated (FPR 53% vs 5% nominal), yet the published 5-year cumulative effect at a strongly teleconnected country stands out against physically realistic placebo ENSO histories. The primary depends on rescaling placebo amplitude to observed (unscaled p 0.082).

## Case BK (Bilal & Känzig) — results/pi_bk.json (bilal_kanzig.py)
- Placebo GMST: 62 piControl models built (failed: MCM-UA-1-0, ICON-ESM-LR (grid naming), MIROC-ES2H (SVD failure)). Placebo shock = within-window 2-step forecast-error filter. Fidelity criterion (shock lag-1 autocorrelation within +/-0.3 of observed 0.267): 59 models pass; 505 non-overlapping 63-y windows.
- **FPR of the paper's own inference (Newey-West, lag 4) at h = 6: 17.6% (95% CI 14.4-21.2%); at h = 10: 17.4%.** Reading: "the published inference finds a significant effect in 18% of temperature-shock histories causally unrelated to world GDP".
- **Physics-based p, primary (scaled): h6 0.077 (leave-one-model-out 0.069-0.079); h10 0.48; h0 0.26.** Unscaled: h6 0.19.
- Placebo sd of h6 = 6.93 pp = 1.73x their Newey-West SE (4.01).
- Power at the published size 0.50 (2x: 0.86); Type-M 1.97 (2x: 1.54); Type-S 0.
- PC-A (temperature persistence h = 1..3): p_phys 0.006 — DETECTED.
- **Reading:** power = 0.50 meets the criterion (>= 0.5), p_phys = 0.077 -> "the peak GDP response is not distinguishable from responses to physically realistic placebo temperature-shock histories". The 10-year (persistent) response is far from distinguishable (p 0.48). Significant estimates from this design would exaggerate a true effect of the published size about 2x. (Corrected below.)

## Reading across the first two cases
Median FPR of published inference: 35% (cases: 52.7%, 17.6%; both CIs exclude 5%). Identified L: 1 of 2 (CM yes, p 0.009 scaled / 0.082 unscaled; BK no, p 0.077).

## Checks and corrections: CM and BK
- **Confirmed with a second implementation:** published estimates reproduced exactly inside callahan_mankin.py and bilal_kanzig.py; placebo E units/timing (r = 0.99997); CM FPR 52.7% and p_phys 0.0089; BK FPR 17.6% and p_phys 0.077; BK inference = Newey-West lag 4 with 1.96 as in their code. Model-clustered CIs: CM FPR 48.6-56.2%, BK 13.7-21.4%.
- **CM bootstrap check:** C&M's actual country bootstrap on 60 placebo windows x 200 draws rejects 61.7% (CR1 58.3% on the same windows; 97% agreement): the 52.7% FPR understates the over-rejection of their published inference.
- **Correction (BK power):** bilal_kanzig.py compared each truth with only the first 300 windows (alphabetical), not all other windows as intended. Recomputed on the full set: see the power fix below. A second implementation gives 0.448 at 1x; 87.5% of 100-truth draws fall below 0.5, so the reported 0.50 was a draw on the cutoff. **BK reading changes to "not decidable at the published size".**
- **BK Type-M 1.97 withdrawn:** inflated by a 1.43x planted-vs-measured mismatch (autocorrelated placebo shocks: an LP coefficient on an MA(1) shock does not equal the planted IRF; 0.90x with iid shocks); the significance filter alone exaggerates about 1.4x.
- **Window length:** BK placebo windows are 63 years (to yield 60 shocks after the h = 2, p = 2 filter), not 60.
- **PC-A withdrawn as a positive control:** temperature regressed on its own forecast error passes mechanically.
- **CM qualifiers:** only 3 exceedances (p 0.033 with models weighted equally); L includes lag 0 (lags 1-5 alone: p 0.022); placebo ENSO less skewed than observed (observed skewness 2.21 at the 98th percentile) and E-C more correlated (0.51 vs 0.22); post hoc scale-free p 0.011, near-observed-amplitude windows unscaled p 0.007. BK p borderline across variants (0.042-0.093); model GMST shocks smaller and more autocorrelated than observed; no volcanic forcing.
- **Overstatement corrected (mechanism, novelty):** CM over-rejection is only about one third cross-sectional correlation (year-clustered, two-way and Driscoll-Kraay still reject 42%, 36%, 25%); BK is short-sample HAC failure (T = 51; 25% at Newey-West lag 12). Over-rejection itself is textbook (Moulton; Driscoll-Kraay; HAC/LP literature). Randomization inference with simulated counterfactual shocks is Borusyak & Hull (2023, Econometrica) — conceptually the same as the physics null; must be cited. New here: the unforced-physics source of counterfactual exposures and the case-specific numbers.

## Cyclone wind engine (docs/cyclone_engine.md; data/derived/storm_placebo/gate.json)
- Holland (1980) wind field, 0.1-degree grid, forward-motion asymmetry, 300 km cutoff; STORM v4 (6 basins x 10,000 y), IBTrACS v04r01, GHS-POP (HYDE behind a bot challenge, not used).
- Fidelity criterion (corr >= 0.8, mean ratio 0.67-1.5): **YH PASS (0.953, 1.12); Krichene PASS (0.856, 1.09); Choi FAIL** (bins: 0.63/0.82, 0.54/0.80, 0.53/0.60) -> Choi "placebo engine not validated", not run.
- Placebo panels built (unscaled): YH 116 windows x 86 y; Krichene 151 windows x 66 y.
- Concerns about the placebo exposures: STORM US exposure too weak and coastal (37-56% of observed mean in coastal states, near zero inland, one third as many nonzero state-months) — mean/sd rescaling cannot fix the zero share or geography; STORM lacks observed interannual persistence (observed lag-1 autocorrelation at the 82nd-98th percentile of STORM windows; decadal variance above the 95th percentile in EP, NA, SI) -> cyclone-placebo FPRs would be lower bounds; Krichene placebo mean 1.35x observed (Caribbean islands 3-5x too high, USA/Canada too low).
- Rescaling rule adopted: quantile mapping per state or country (below).

## BK power, corrected (results/pi_bk_power_fix.json; all 504 other windows)
This file comes from a one-off check without a script in the repository. It is kept for the record only: `plan14_cmbk.json` supersedes it, and the paper does not use it.
- Power at 1x: first seed 0.50; four further seeds 0.46, 0.41, 0.43, 0.54; mean 0.47 (second implementation 0.448). The first seed meets the >= 0.5 criterion literally, but power sits on the cutoff and is below 0.5 on average. **Reading adopted (conservative, disclosed): "not decidable at the published size"**; the literal first-seed reading ("not distinguishable") is reported alongside.
- Type-M at 1x 1.89-1.97 raw; measured/planted ratio 1.34-1.49 (autocorrelated shocks), so the significance-filter exaggeration is about 1.3-1.4x.

## Remedies (results/pi_remedies.json, remedies.py) — physics placebo windows, scaled
| Case | Inference | FPR | 95% CI | restores size? |
|---|---|---|---|---|
| CM (n = 450) | CR1 country (published stand-in) | 0.527 | 0.479-0.574 | no |
| | CR1 year | 0.407 | 0.361-0.454 | no |
| | two-way (country, year) | 0.353 | 0.309-0.399 | no |
| | Driscoll-Kraay bw 3 | 0.251 | 0.212-0.294 | no |
| | Driscoll-Kraay bw 7 | 0.269 | 0.228-0.312 | no |
| | wild cluster restricted bootstrap by year | 0.313 | 0.271-0.358 | no |
| BK h6 (n = 505) | NW lag 4, normal (published) | 0.176 | 0.144-0.212 | no |
| | NW lag 4, fixed-b critical values | 0.135 | 0.106-0.168 | no |
| | EWC (Lazarus et al. 2018) | 0.160 | 0.129-0.195 | no |
| | lag-augmented LP, EHW (Montiel Olea & Plagborg-Møller 2021) | 0.123 | 0.095-0.155 | no |
**Reading: no standard remedy restores size in either case** (recommended analytic procedure: none). The observed estimate is "significant" under every remedy in both cases (CM physics p 0.009; BK physics p 0.077).
Fixed-b check (2026-12-15): coefficients VERIFIED against Kiefer & Vogelsang (2005) Table I, Bartlett 97.5% (1.9600, 2.9694, 0.4160, -0.5324). Correction: KV define b = M/T with Bartlett weights 1 - j/M, so NW lag 4 (weights 1 - j/5) has M = 5, b = 5/T, not 4/T as first used. Corrected (results/pi_fixedb_check.json; T = 51, cv 2.255): FPR 0.121 (95% CI 0.094-0.152) vs 0.135 (0.106-0.168) with b = 4/T. Conclusion unchanged: fixed-b does not restore size.

## Case YH (results/pi_yh.json, young_hsiang.py; 116 synthetic-TC windows, per-state quantile mapping primary)
| Inference for L = Omega172 | FPR (mapped) | 95% CI | FPR (unscaled) |
|---|---|---|---|
| iid OLS (published) | **0.681** | 0.588-0.764 | 0.707 |
| CR1 by state | 0.250 | 0.174-0.339 | 0.216 |
| Driscoll-Kraay (bw 6) | 0.491 | 0.397-0.586 | 0.517 |
| wild cluster restricted bootstrap by state | 0.224 | 0.152-0.311 | 0.198 |
- N (beta0): FPR iid 0.612, CR1 0.250, DK 0.431, WCR 0.224.
- CR1 and WCR rejection rates are identical for L and N (0.250, 0.224); this is a coincidence, not a bug (checked below).
- p_phys: L 0.547 (unscaled 0.598); N 0.402 (0.470). Placebo sd of L 8.68 (4.7x the published iid SE 1.83).
- Power at 1x (published profile) 0.078; flat 0.069; 2x 0.060 / 0.078 — at the test's own size; Type-M raw 4.1 (measured/planted 0.85). **Reading: "not decidable at the published size".**
- No remedy restores size. Caveat: STORM's weak interannual persistence makes these FPRs lower bounds.

## Case Krichene (results/pi_kr.json, krichene.py; 151 synthetic-TC windows, per-country quantile mapping primary)
Observed (OLS statistic): L = -0.0237, N = -0.0020; observed exposure matches TCE-DAT input to 2e-7.
| Inference for L (lag sum 0-8) | FPR (mapped) | 95% CI | FPR (unscaled) |
|---|---|---|---|
| iid | 0.073 | 0.037-0.127 | 0.099 |
| CR1 by country (stand-in for meboot) | 0.086 | 0.047-0.143 | 0.066 |
| two-way (country, year) | 0.086 | 0.047-0.143 | 0.060 |
| Driscoll-Kraay (bw 3) | 0.225 | 0.161-0.300 | 0.252 |
- N: FPR iid 0.007, CR1 0.086, two-way 0.073, DK 0.132.
- CR1 FPR is identical for L and N (0.086), as in YH (CR1 and WCR identical for L and N).
- p_phys: L 0.118 (unscaled 0.092; leave-one-basin-out 0.118-0.336); N 0.454 (unscaled 0.316).
- Power at 1x (published profile) 0.238; flat 0.252; 2x 0.861 / 0.854; Type-M raw 1.81 (measured/planted 1.01).
- **Reading: "not decidable at the published size".** Under the size criterion, CR1 (0.086, CI upper 0.143) and two-way do not "restore size" literally, but their CIs include 0.05: the published-style inference here is only mildly miscalibrated, unlike CM, BK, YH (withdrawn below). Caveat: STORM's weak interannual persistence makes these FPRs lower bounds.

## Checks and corrections: cyclone designs
- **Identical rejection counts are a coincidence, not a bug:** YH CR1 rejects 29/116 for both L and N but only 18 windows in common (t-statistics correlated 0.85); Krichene CR1 13 and 13, 3 in common. Wild-bootstrap shortcut matches an exact bootstrap (YH 30/30 L, 29/30 N; CM 60/60).
- **Correction: Krichene "mild miscalibration" withdrawn.** The intended check of CR1 against their bootstrap on observed data was not done; it fails (CR1 SE 0.0119 vs bootstrap-equivalent 0.0049, 2.4x). Their actual meboot inference on the 151 placebo windows rejects **50.3% (95% CI 42-59%)** (CR1: 8.6%). The papers' own inference over-rejects in all four cases: BK 17.6%, CM 52.7% (their bootstrap 61.7% on 60 windows), YH 68.1%, Krichene 50.3%.
- **Correction: YH physics test is non-identifying.** Planted effects leak into the other windows' estimates (sd 0.84 of the planted size); power is flat at 0.04-0.09 from 0x to 16x. YH Type-M 4.1 and Type-S 0.11 withdrawn; YH reading becomes "physics null non-identifying for this design" (not "not decidable at the published size").
- **Zero tie-break, not stated at first.** Ordering placebo zeros by US-wide/global synthetic activity places 62% of YH's nonzero state-months (90-100% of exposure in 8 inland states) and, in Krichene, 8% overall but 62-67% for Bangladesh/Myanmar (timed by West Pacific storms). No off-season artefact (Dec-May 0.9% vs 2.8% observed). Alternative tie-breaks are reported below.
- **Krichene leave-one-basin-out mis-specified** (removing a basin leaves its observed exposure timed by other basins); the 0.118-0.336 range is withdrawn.
- Wording: "persistent" -> "cumulative" (L includes lag 0); "no standard remedy" -> "none of the tested remedies"; claim (d) is post hoc and the physics null's own size had not yet been demonstrated at this point (negative control below).

## Calibration, power by effect multiple, tie-breaks and the Krichene bootstrap
**(1) Size of the physics null (each window as pseudo-observed vs all other models' windows; results/pi_negctl.json):**
CM: 5.1% (95% CI 3.3-7.6%, n = 450) — size-valid. BK: 5.0% (3.2-7.2%, n = 505) — size-valid. Heterogeneity: by-model rejection ranges 0-100% (CM) and 0-33% (BK); models are not exchangeable individually, but pooled across models the test holds its size.
**(2) Power by effect multiple (published profile):** CM 0x 0.05, 1x 0.50, 2x 0.98, 4x 0.99, 8x 0.99; BK 0x 0.04, 1x 0.50, 2x 0.88, 4x 0.98, 8x 1.00 (YH: flat 0.06-0.09 from 1x to 16x — non-identifying).
**(3) Tie-break variants (results/pi_tiebreak.json):** YH random: iid FPR 0.629 (0.535-0.717), CR1 0.284, p_phys L 0.513, N 0.376. Krichene random / own-basin: CR1 FPR 0.073 / 0.099, p_phys L 0.105 / 0.112, N 0.441 / 0.493. Conclusions unchanged.
**(4) Krichene, their actual meboot inference on 151 placebo windows (krichene_meboot_placebo.py): FPR (bootstrap p < 0.05) 50.3%; their reported 66% interval excludes 0 in 74.8% of placebo windows.**

## Synthesis of the first four cases (post hoc parts labelled)
1. **Published inference vs physically generated placebo climates (FPR):** the papers' own inference reports a significant cumulative climate effect in BK 17.6% (14.4-21.2%), CM 52.7% (47.9-57.4%; their actual country bootstrap 61.7% on 60 windows), YH 68.1% (58.8-76.4%), Krichene 50.3% (42-59%) of placebo climate histories, against 5% nominal. Cyclone FPRs are lower bounds (STORM's weak interannual persistence).
2. **None of the tested remedies restores size** (CM: 6 tested, best Driscoll-Kraay 25%; BK: 4 tested, best lag-augmented LP 12.3%, fixed-b 12.1% with b = 5/T; YH: CR1 25%, WCR 22%, DK 49%; Krichene: DK 22.5%; CR1 and two-way 8.6% with CIs including 5% but CR1 does not match their inference).
3. **Physics-based test of the published estimates:** size-valid where checked (CM 5.1%, BK 5.0%). CM: L identified (p 0.009, power 0.50; qualifiers: 3 exceedances, equal-model-weight p 0.033, lag 0 included (lags 1-5 p 0.022), unscaled p 0.082, ENSO skewness/E-C correlation mismatch). BK: h6 p 0.077, power 0.47-0.50 -> not decidable at the published size (conservative reading); h10 p 0.48. Krichene: L p 0.118, power 0.24 -> not decidable. YH: physics null non-identifying (no power at any multiple).
4. **Post hoc / not established:** a general claim that ~60 years of data cannot establish persistent climate damages is NOT supported (n = 4 cases, one identified). Supported: in all four audited designs, the published inference is far from its nominal size against physically realistic counterfactual climates, and tested standard remedies do not fix it; a physically simulated null is size-valid (2 cases checked) and decisive at 2x the published effect.
Citations required: Borusyak & Hull (2023); Kelly (2019); Wyner & Brill (2026); HAC/LP literature (Lazarus et al. 2018; Montiel Olea & Plagborg-Møller 2021; Kiefer & Vogelsang 2005; Driscoll & Kraay 1998); Moulton (1990).

## Horizons, calibrated intervals and the local panel (results/plan12_BC.json, plan12_bhm.json, plan12_fix.json)
### B. FPR by horizon / lag length (paper-style inference, same placebo windows as above)
- CM (CR1 country t, cumulative lags 0..k; n = 450): k=0 40.0% (35.4-44.7), 1 47.1%, 2 49.1%, 3 51.8%, 4 52.4%, 5 52.7% (47.9-57.4; = the value above). Spearman 1.00. Our prediction (FPR rises with lag length) holds.
- BK (NW lag 4, normal; n = 505): h0 11.3%, h1 14.9, h2 14.7, h3 13.9, h4 13.7, h5 15.6, h6 17.6 (= the value above), h7 18.2, h8 17.2, h9 16.4, h10 17.4. Spearman 0.76. Prediction holds (not strictly monotone). Note that even h0 is 2.3x nominal.
### C. Physics-calibrated 95% sets (shape-restricted test inversion, grid -3..6 step 0.05), in multiples of the published effect
- CM (L): calibrated [0.45, 1.55], excludes 0 (p(0) = 0.0089 = p_phys above). Published (their bootstrap, t = -6.94): [0.72, 1.28]. Width ratio 1.95.
- BK (h6; published IRF -12.1 log points per shock unit at h6; NW t = -3.02): calibrated [-0.10, 2.75], includes 0 (p(0) = 0.077 = p_phys above). Published [0.35, 1.65]. Width ratio 2.20. In the paper's units, the 6-year response to a 1-unit global temperature shock ranges from +1.2% to -33% of world GDP per capita, against the published -12.1% (+/- 7.9).
- Post hoc translation (labelled as such): damages that scale proportionally with these estimates inherit the same multiples. CM's El Niño cost estimates are calibrated to 0.45-1.55x published (published 0.72-1.28x). BK's damages range from about zero to 2.75x published.
- Note: the first run of horizons_calibrated_intervals.py crashed in section C (a name clash: `g` shadowed the CM country-group variable used by the demeaning lambda). Fixed and rerun in full. Section B values are identical across runs.
### A. Burke, Hsiang & Miguel (2015): local-temperature panel with year FE (plan12_bhm.json; n = 602 windows, 59 models, 51-y windows)
- **Reproduction criterion met** (results/bhm_repro.json). J=0: temp 0.01272, temp2 -0.000487 (published 0.0127, -0.0005). Table S2 cumulative effect at 25C reproduced within 0.6% (point) and 1.1% (SE) for J = 0, 1, 3, 5. Observed J=5 joint test F = 0.94 (p = 0.39). Observed J=0 joint F = 8.48 (p = 0.0003).
- **FPR of BHM's inference (CR1 country):**

  | Statistic | FPR | 95% CI | Reading |
  |---|---|---|---|
  | S1 (lag-5 cumulative joint test) | 13.0% | 10.4-15.9 | miscalibrated |
  | S2 (headline J=0 joint test) | 16.1% | 13.3-19.3 | miscalibrated |
  | S2b (temp2 t) | 9.1% | 7.0-11.7 | neither reading applies (lower < 0.075, upper > 0.10) |
  | S3 (cumulative at 25C) | 5.3% | 3.7-7.4 | near nominal |

- **Prediction failed:** "S2 closer to nominal; wrong if CI lower > 0.10". The lower bound is 0.133, so the prediction failed. The S2 FPR (16%) is about equal to BK's (18%) and well below CM's (53%).
- **Remedies:**
  - Two-way clustering (country and year): S2 7.3% (5.4-9.7), which **restores size**. S1 7.6% (5.6-10.1), which misses the criterion narrowly (0.0764 > 0.075).
  - Driscoll-Kraay lag 5: S1 29.1%, S2 16.1%. Worse.
- **Physics test:**
  - p_phys: S2 = 0.0033, S2b = 0.0017 (the BHM headline non-linear contemporaneous effect is identified); S1 = 0.54; S3 = 0.43.
  - Size by cross-model leave-out: S1 4.8% (3.2-6.8), S2 5.0% (3.4-7.0). Both size-valid.
  - Power for S1 at 1x/2x/4x: 0.10 / 0.33 / 0.79. The persistence (lag-5) question is **not decidable** at the published size.
- **B for BHM:** FPR J0 16.1%, J1 14.1%, J3 13.3%, J5 13.0%. Spearman -1.0, so our prediction (FPR rises with lag length) **fails** for BHM. It holds for CM and BK.
- **C for BHM S3:** calibrated [-1.6, 3.5] x published, includes 0. Published [-0.65, 2.65]. Width ratio 1.54.
- **POST HOC diagnostics:**
  - Placebo cross-country co-movement is realistic: share of variance in the cross-country mean is 0.146 (IQR 0.131-0.163) vs observed 0.174; mean r^2 after removing year means is 0.099 vs observed 0.086. Observed is computed on the 70 countries with complete 1960-2010 data.
  - S2 FPR by model ranges 0-62.5%. Model-equal-weight FPR 15.1%; median model 12.5%. Models with observed-like residual co-movement (19 models, 149 windows): 18.1%.
  - Per-model FPR is uncorrelated with co-movement metrics (Spearman about -0.08). The heterogeneity is consistent with few windows per model.

### Corrections and notes for this section
- **Notes on the local panel:**
  - (i) The reproduction criterion was applied to the Table S2 cumulative effects at 25C (J = 0, 1, 3, 5) instead of the J=0 coefficients. This is stricter, and the J=0 coefficients also match (0.01272 / -0.000487).
  - (ii) The temperature fidelity criterion applied to BHM is the BK global-temperature-shock criterion (r1 of filtered GMST shocks). No local-temperature fidelity criterion was applied before the run. Post hoc co-movement diagnostics only.
  - (iii) A second implementation rebuilt all 602 windows and reproduced S1/S2/S3 exactly.
  - (iv) Remedy small-sample details (two-way: no (N-1)/(N-K) factor in the first run; DK: no small-sample factor, F(q, T-1)).
- **Two-way clustering:** the first-run implementation omitted the (N-1)/(N-K) factor used by our CR1 and by BHM's own cgmreg.ado. The corrected values are in plan12_fix.json (below). The statement above that S1 misses narrowly (0.0764) is superseded.
- **DK explanation:** with year FE, the yearly score sums Σ_i x_it e_it add to zero across years. With about 46 years and lag 5, the Bartlett HAC of these sums is biased downward. Rejections rise with bandwidth (S1 26/22/29/38% at lags 0/2/5/10). This is a genuine small-T property, not a bug.
- **Calibrated intervals:** the raw-estimate inversion (primary) widens BHM S3 even though BHM's inference for S3 is size-correct (FPR 5.3%). Placebo SEs average 1.43x the observed SE, so the raw statistic is less informative. A studentized inversion is reported alongside (post hoc), and the claim "intervals are 1.5-2.2x wider" is withdrawn in that general form.
- **Claim wording:** "FPR grows with horizon" is withdrawn as a general claim: over-rejection is already present at the shortest horizon in every design (CM 40%, BK 11%, BHM 16%), rises modestly in CM and BK, and falls in BHM.
- The by-model post hoc script is bhm_fpr_by_model.py (results/plan12_bhm_bymodel_posthoc.json).
- **plan12_fix.json (bhm_twoway_studentized_intervals.py; corrections and post hoc sensitivity):**
  - **Two-way clustering, cgmreg convention:** BHM S1 5.6% (3.9-7.8); S2 4.8% (3.2-6.8). Both restore size. The variant without the (N-1)/(N-K) factor gives 7.6% / 7.3%.
  - **Studentized inversion (post hoc):**

    | Case | Interval (x published) | Includes 0? | Width ratio | Note |
    |---|---|---|---|---|
    | CM | [0.40, 1.55] | no (p(0) = 0.011) | 2.04 vs their bootstrap | |
    | BK | [0.05, 2.15] | no (p(0) = 0.042) | 1.62 | raw (primary) p(0) = 0.077 includes 0, so BK h6 is borderline and depends on the statistic |
    | BHM S3 | [-0.75, 2.70] | yes | 1.04 | |

    A second implementation gives [0.1, 2.1] (1.54) for BK; it differs slightly in its grid/tie handling. The reported values are those of the deposited script.

## Studentized test, negative controls, subsets and multiplicity (results/plan13.json, studentized_negcontrols_multiplicity.py)
1. **Studentized physics p** (a second primary statistic, adopted after its CM and BK values had been seen in plan12_fix.json).

   | Case | Studentized p | Raw p | Note |
   |---|---|---|---|
   | CM L | 0.011 | 0.009 | Identical scaled and unscaled (max |Δt| 3e-13). The studentized El Niño result does not depend on amplitude rescaling (the raw unscaled p is 0.082). |
   | BK h6 | 0.042 | 0.077 | |
   | BK h10 | 0.49 | 0.48 | |
   | Krichene L (CR1 t) | 0.092 | 0.118 | |

   Size of the studentized test (cross-model leave-out): CM 4.9% (3.1-7.3), BK 4.8% (3.1-7.0). Both size-valid.
2. **Real-exposure negative control (observed climates before the outcome period; overlapping windows, descriptive).**
   - **CM**, observed ENSO 1871-1959, 30 windows:
     - the paper-style CR1 test rejects in 53.3% (16/30), matching the model-placebo FPR of 52.7%;
     - physics p ≤ 0.05 in 0% (raw) and 3.3% (studentized); mean p 0.47 / 0.48;
     - reading: consistent with a valid null.
   - **BK**, Berkeley Earth 1850-1949, 38 windows (series differs from BK's construction):
     - NW rejects in 7.9% (3/38), below the model-placebo 17.6%;
     - physics p ≤ 0.05 in 2.6% / 0%; mean p 0.51 / 0.55;
     - reading: consistent with a valid null.
3. **Observed-like subsets.**
   - **CM:** n = 12 (observed E skewness 2.21 is rarely reached by models), so this subset is uninformative. For the record: FPR 42% (15-72%), p 0.077.
   - **BK** (|r1 - 0.267| ≤ 0.10; the median model r1 is 0.40): n = 159, FPR 16.4% (11.0-23.0), p_raw 0.056, p_stud 0.050.
4. **Volcanic sensitivity (BK, eruption-year dummies).**
   - Observed h6 changes from -12.1 (4.0) to -10.3 (4.3).
   - FPR 14.7% (11.7-18.0).
   - p_raw 0.174, p_stud 0.083.
   - The BK 6-year response weakens further.
5. **Holm adjustment over the six primary physics tests.**
   - Raw p: BHM S2 0.020, CM L 0.044, BK 0.31, KR 0.36, BHM S1 1, YH 1.
   - Studentized p: BHM S2 0.020, CM 0.055, BK 0.17, KR 0.28.
   - **Familywise any-horizon FPR:** CM (k = 0..5) 71.8% (67.4-75.9); BK (h = 0..10) 50.5% (46.0-54.9).
6. **t-LAHR for CM** (year-clustered, lag-augmented; no Imbens-Kolesár): FPR 34.4% (30.1-39.0). Does not restore size. On observed data: t = -5.75.
7. **Mechanism LPM** (rejection on the window regressor r1): CM slope -0.04 (SE 0.16); BK 0.004 (0.17). Regressor persistence across windows does not predict false rejection.

### Later additions (results/posthoc_v3.json, noaa_negcontrol_familywise.py)
- **BHM familywise any-J FPR** (omitted from the first run, computed later): 34.6% (30.8-38.5), n = 602.
- **POST HOC, BK real-exposure negative control with BK's own NOAA series** (micc_bu_ts.dta gtmp_noaa_aw; corr with gtmp_bkly_aw 1950-2021 = 0.61; 38 windows starting 1850-1887):
  - NW FPR 2.6% (1/38);
  - physics p ≤ 0.05: 2.6% raw / 0% studentized; mean p 0.50 / 0.54.
  - Together with Berkeley Earth (7.9%), the observed pre-1950 temperature windows give BK-inference FPRs of 3-8%, below the model-placebo 17.6%. The observed-like-autocorrelation subset gives 16.4%.
  - **Reading:** the BK over-rejection estimate is not confirmed by observed pre-period climates. It may partly reflect model-placebo features other than lag-1 autocorrelation, and it should be stated as uncertain (descriptive; overlapping windows).

## Effect-removed rates, consistent power, persistence, forced simulations, null ladder and multiplicity (results/plan14_{cmbk,bhm,kr,yh}.json)
Note: plan14_enso_globaltemp.py crashed in §4 on its first run (a pandas attribute clash, `hd.skew`). It was fixed (`hd['skew']`) and rerun in full. The §1–3 outputs of the two runs are identical.

### §1 False-positive rate with the published effect removed from the outcome (y* = y − ĝ(x_obs))
| Design | y_obs | y* (m = 1) | Notes |
|---|---|---|---|
| CM (CR1) | 52.7% | **31.1%** | m-grid 0/0.5/1/1.5/2: 52.7/42.7/31.1/31.1/38.7% |
| BK h6 (NW) | 17.6% | **12.7%** | m-grid: 17.6/15.6/12.7/12.7/13.5% |
| BHM S2 (CR1 F) | 16.1% | **15.4%** | |
| BHM S1 | 13.0% | **10.8%** | |
| Krichene (CR1) | 8.6% | 9.3% | |
| Krichene (meboot, the study's inference) | 50.3% | **51.7%** (43.4–59.9) | 1,200 reps per window, seed k = 148 |
| YH (iid OLS) | 68.1% | **56.0%** (46.5–65.2) | |

These rates are design-based and conditional on the realized outcomes. The y* rate is the size of the published test if the published effect is true.

### §2 Power with the consistent construction (y_obs − m·ĝ(x_obs) + m·g(x_true)); this corrects the first construction, which added the planted effect to the observed outcome
| Design | 1× | 2× | Truths |
|---|---|---|---|
| CM | **0.90** (MC s.e. 0.014) | 0.98 | all 450 |
| BK h6 | **0.53 / 0.53** (seed sets 41 / 140) | 0.84 / 0.87 | 100 + 100 |
| BHM S1 | **0.10 / 0.12** | 0.31 / 0.42 | 100 + 100 |
| Krichene | **0.30** (s.e. 0.037) | 0.88 | all 151 |
| YH | **0.07** | 0.07 | all 116; 4×: 0.10, still non-identifying |

First construction, for comparison: CM 0.50, BK 0.47 (five-seed mean), BHM 0.10, Krichene 0.24, YH 0.08.

Readings:
- CM: power ≥ 0.5.
- BK: 0.53, which is ≥ 0.5 but near the threshold.
- BHM S1, Krichene, YH: the test lacks power at the published size.

### §3 Persistence beyond the first year, with the contemporaneous effect left free (Berger–Boos)
- **CM.** Statistic: lags 1–5 cumulative effect at Peru (observed −0.0488, CR1 t −6.79). Lag-0 t is −6.81; the s grid runs 0.52–1.47.
  - p at s = 1: 0.0067 raw, 0.0089 studentized.
  - **Berger–Boos p: 0.012 raw, 0.014 studentized.**
  - Reading: **persistence beyond the first year is distinguishable from chance.**
- **BHM.** Joint F for the lags 1–5 sums (observed F 2.21; analytic p 0.11). Lag-0 t at 25 °C is −3.88; s runs 0.15–1.80.
  - p at s = 1: 0.22.
  - **Berger–Boos p: 0.23.**
  - Reading: **not distinguishable at this data length** (power for S1 is 0.10–0.12).

### §4 CMIP6 historical simulations (forced, including volcanic) as pseudo-observed climates against the piControl null
- **CM.** 104 windows (1880–1939) from 41 models.
  - p ≤ 0.05: 4.8% raw (model-bootstrap CI 0.9–9.9%) and 3.8% studentized (0–8.7%); mean p 0.50 / 0.51.
  - KS p 0.69 / 0.70.
  - **Reading: consistent (both statistics).**
  - The study's inference rejects in **51.9%** (41.9–61.8%) of these forced windows.
- **BK.** 145 windows (1880–1942) from 56 models.
  - p ≤ 0.05: raw **9.7% (5.4–14.1%): inconsistent**; studentized **5.5% (2.0–9.6%): consistent**.
  - KS p 1e-6 (raw) and 7e-6 (studentized). [Corrected: this is mainly a location shift (mean raw +3.1 vs +0.03; sd 7.30 vs 6.92) caused by the single shared forcing history; see the validation over all start years below.]
  - The study's NW inference rejects in **19.3%** (13.2–26.7%).
  - Median shock r1 is 0.41, the same as piControl (0.40).
  - **Reading:** the raw global-temperature physics p is anti-conservative for forced climates; the studentized p is the one to use. This is a reason to lead with the studentized statistic.

### §5 Null ladder (G1 iid, G2 AR/VAR(1), G3 circular block bootstrap of the observed record, G4 piControl)
| Design | FPR of the study inference, G1 / G2 / G3 / G4 | Observed p under G1–G3 (raw; studentized) | Share of piControl windows rejected by the G1 / G2 / G3 null (raw; studentized) | Share of historical windows rejected by the G1 / G2 / G3 null (raw; studentized) |
|---|---|---|---|---|
| CM | 51.9 / 53.3 / 51.2 / 52.7% | 0.001–0.007; 0.002–0.009 | 12.0 / 9.6 / 4.4%; 4.7 / 4.2 / 4.9% | 10.6 / 9.6 / 4.8%; 3.8% all |
| BK | 13.5 / 13.5 / 10.2 / 17.6% | 0.019–0.039; 0.012–0.034 | 9.9 / 10.9 / 13.1%; 6.9 / 6.9 / 10.1% | 15.9 / 15.9 / 17.2%; 7.6 / 7.6 / 11.7% |
| BHM S1 / S2 | S1 5.3 / 12.0 / 13.2 / 13.0%; S2 3.2 / 11.0 / 9.3 / 16.1% | S1 0.38–0.60; S2 0.002–0.003 | S1 11.6 / 6.6 / 5.0%; S2 18.4 / 5.3 / 6.8% | — |

Readings:
- **Over-rejection is robust to the placebo generator** for CM and BK: every generator's CI lower bound is > 5%. It is **not robust for BHM**: independent iid country temperatures give a nominal rate (S1 5.3%, S2 3.2%), so the over-rejection in the local panel requires realistic spatial and temporal dependence.
- **Statistical nulls are miscalibrated for physically realistic climates:**
  - BK: all three generators (raw), and the block bootstrap also studentized. Statistical nulls built from the observed record would call the BK 6-year response significant (p 0.012–0.039), yet they reject 10–17% of simulated and forced climates.
  - CM: the parametric nulls (raw) only; the block bootstrap performs like the physics null.
  - BHM: the iid null only; the AR(1) and block-bootstrap nulls perform similarly to the physics null.

### §6 Multiplicity
- Westfall–Young min-p over {raw, studentized}: CM **0.0155**, BK **0.059**, Krichene **0.105**.
- Holm across six designs (WY-adjusted where there are two statistics):
  - BHM S2 0.0033×6 = **0.020**;
  - CM 0.0155×5 = **0.078**;
  - BK 0.059×4 = 0.24;
  - Krichene 0.105×3 = 0.32;
  - BHM S1 and YH 1.
- Raw-only Holm (results/plan13.json): CM 0.044.

### §7 Model-level robustness
- **CM.**
  - Equal-model-weight p: 0.033 raw, 0.0084 studentized.
  - Model-bootstrap p (2.5/50/97.5%): raw 0.002 / 0.009 / 0.018; studentized 0.004 / 0.011 / 0.021.
  - Per-model heterogeneity of leave-model-out rejection: raw dispersion p 0.008 (heterogeneous; equal-weight rate 7.5%); studentized p 0.10 (equal-weight rate 7.0%).
- **BK.**
  - Equal-weight p: 0.071 raw, 0.033 studentized.
  - Model-bootstrap p: raw 0.052–0.104; studentized 0.026–0.056.
  - Heterogeneity: p 0.41 / 0.82.
- **BHM S2.** Equal-weight p 0.0004; model-bootstrap 0.0015–0.0066. **S1:** 0.54 (0.50–0.58).
- **Wording.** The leave-model-out result is "internal calibration within the ensemble". It is near 5% by construction and is not validation. The validation is §4.

### §8 Young & Hsiang's own randomization schemes on the STORM placebo windows (lead model, Ω172)
| Scheme | Exact? | FPR | 95% CI | Observed Ω172 = 5.367: p under the scheme |
|---|---|---|---|---|
| total | exact in law (multisets identical in all 116 windows) | **36.2%** | 27.5–45.6% | 0.18 |
| within panel | exact in law | **29.3%** | 21.2–38.5% | 0.24 |
| within month-year | approximate | 26.7% | 18.9–35.7% | 0.26 |
| across panel | approximate | 17.2% | 10.9–25.4% | 0.38 |

The authors' own randomization inference also over-rejects against synthetic storm histories.

## Forced simulations over all start years, persistence tests and power (results/plan15_cmbk.json, plan15_bhm_kr.json)

### §1 Forced-simulation validation over all start years
Mean share with p ≤ 0.05 over start years, with the model × start joint-resampling 95% interval and the min–max across starts.
- **El Niño** (21 starts, about 104 windows per start, 41 models; forced component sd 0.10, against about 0.9 for E):
  - original: raw 6.1% (3.7–8.9), studentized 5.8% (4.0–7.7);
  - internal only: 5.7% / 6.1%;
  - **forced at random positions: 5.4% (3.4–7.7) / 5.8% (4.0–7.7)**;
  - leave-own-model-out: essentially identical.
  - **All consistent.**
- **Global temperature** (19 starts, 145 windows, 56 models):
  - original: raw 7.3% (4.6–10.6; range 1.4–22.8% across starts), studentized 5.4% (3.0–8.3; range 0.7–17.2%), both "consistent" on average;
  - internal only: 4.8% / 3.8% (consistent);
  - **forced at random positions (primary): raw 10.4% (8.1–13.1), studentized 7.5% (5.7–9.6). Both inconsistent (lower bound > 5%).**
  - Leave-own-model-out is identical.
  - **Reading:** the control-run null is mildly anti-conservative for global-temperature shock windows that contain forced (volcanic, anthropogenic) variability. Global-temperature physics p-values should be read as lower bounds (this reading is withdrawn below). The single-start result above ("raw inconsistent, studentized consistent") was one draw from a start-year distribution with a range of 0.7–17.2%, and is superseded.

### §2 Persistence tests, physics-calibrated 2-D nuisance region (Berger–Boos; 317 grid points)
- **CM** (physics-null sd of the lag-0 coefficients: 0.0056 and 0.0071):
  - **Berger–Boos p = 0.030 (raw) and 0.021 (studentized)**;
  - with C effects imputed out: 0.030 / 0.019;
  - this supersedes the CR1-scaled 0.012 / 0.014 above.
  - **Reading: persistence beyond the first year is distinguishable from chance** (secondary, unadjusted). As a seventh test at Holm position 2 it would be 0.021 × 6 ≈ 0.13.
- **BHM: Berger–Boos p = 0.245** (minimum over the region 0.21). **Not distinguishable.**

### §3 Power of the statistic each design relies on (consistent construction)
- CM, studentized: **0.90** at 1×, 0.98 at 2× (all 450 truths).
- BK, studentized: **0.50 / 0.53** (two seed sets) at 1×; 0.81 / 0.89 at 2×.
- BHM S1 F, leave-one-window-out: **0.10 / 0.12** at 1×; 0.32 / 0.42 at 2×.
- Krichene, studentized: **0.23** at 1×; 0.83 at 2×.

## Step-free and actual-position forcing, and quantile-mapped El Niño (results/plan16.json)

**Correction.** §2 of the first run had a bug: `est, se = bkstat(...)` followed by `est/se`, although bkstat returns (estimate, t). This made the studentized shares meaningless (~100%). It was fixed and §2 was recomputed; §1 and §3 did not change. Raw §2 values were unaffected by the bug and are identical across runs.

**Correction to the random-position check above.** The first random-position variant circularly shifted a trending forced series, which created a step of 0.13–0.48 K at the wrap point. Its "inconsistent / mildly anti-conservative" reading for global temperature was an artefact and is withdrawn.

### §1 Step-free random-position checks (20 offset seeds; one offset per window shared by E and C)
Results are the mean share with p ≤ 0.05, with the seed-averaged joint interval.
- **El Niño:**
  - permuted increments: raw 5.5% (3.5–7.8), studentized 5.8% (4.0–7.6), consistent;
  - rolled detrended forcing: 5.5% / 5.8%, consistent.
- **Global temperature:**
  - permuted increments: raw 7.7% (5.9–9.7; seed range 6.9–9.0), which is inconsistent; studentized **5.7% (4.2–7.3), consistent**;
  - rolled detrended forcing: raw 6.7% (5.1–8.6), consistent; studentized **5.3% (3.9–6.8), consistent**.

Preliminary values from one offset seed were 6.5% / 5.1% (increments) and 5.9% / 4.8% (detrended).

**Reading.** With step-free forced variability, the studentized global-temperature test holds its size. The raw test is mildly elevated in one construction.

### §2 Actual-position forcing for global temperature (43 models with historical and SSP2-4.5, 1957–2019)
- The forced component F_obs has sd 0.35 K (dominated by trend). Its filtered shock correlates 0.43 with the observed shock.
- Historical internal residuals + F_obs (2,755 windows): raw **2.7% (1.6–4.1)**, studentized **0.9% (0.3–1.6)**, both calibrated.
- piControl windows + F_obs (505): raw 2.6%, studentized 0.4%, both calibrated.
- **Reading:** for the observed 1957–2019 forcing configuration, the control-run null is calibrated and, if anything, conservative for the 6-year global-temperature response.

### §3 El Niño with placebo E quantile-mapped onto the observed E distribution
- **p = 0.0022 (raw) and 0.0089 (studentized)**, the same when C is also mapped. Main analysis: 0.0089 / 0.0111.
- Study-inference FPR (CR1) under mapped placebos: 55.6% (C mapped: 53.6%).
- **Reading:** the El Niño result is robust to the skewness mismatch.

## Window sets, climate matching and projection consequences (results/plan17_dense.json, plan17_projection.json, plan17_stud_pcurve.json)

These analyses were chosen after the main results were known.

**Window sets.** The dense window set is the union of the six non-overlapping offset sets (starts o + jL, o = 0, step, …, 5·step), so the window set of the main analysis (o = 0; "registered" in the JSON keys) is included exactly. For CM this is identical to a uniform step-10 grid. For BK and BHM it differs from a uniform grid of step L/6 (BK windows are 63 years, BHM 51).

**Note.** The first run of plan17_fidelity_matching_resolution.py crashed in the BHM block (KeyError JAM: the vectorised fill used countries outside ISOS). It was fixed to iterate over ISOS ∩ observed countries, as the loop in burke_hsiang_miguel_placebo.py does, and rerun in full. CM and BK results are identical across runs.

**Checks.** The window sets of the main analysis reproduce exactly: CM 0.0089 / 0.0111 (n 450); BK 0.0771 / 0.0415 (n 505); BHM S2 0.0033 (n 602). The studentized p-curve reproduces [0.40, 1.55].

### §3 Resolution and fragility
| Statistic | Main-analysis k/n, p (CP 95% for k/n) | Dense k/n, p | Offset-set range | Reading |
|---|---|---|---|---|
| CM raw | 3/450, 0.0089 (0.001–0.019) | 17/2,576, **0.0070** | 0.0049–0.0145 | resolution-robust |
| CM studentized | 4/450, 0.0111 (0.002–0.023) | 12/2,576, **0.0050** | 0.0025–0.0111 | resolution-robust |
| BHM S2 | 1/602, 0.0033 (0.00004–0.009) | 13/3,541, **0.0040** | 0.0033–0.0067 | resolution-robust |
| BK studentized | 20/505, 0.0415 | 107/2,817, 0.0383 | 0.031–0.058 | descriptive |
| BK raw | 38/505, 0.0771 | 262/2,817, 0.093 | 0.077–0.124 | descriptive |

- **Westfall–Young (dense):** CM **0.0093** (main analysis 0.0155); BK 0.056 (main analysis 0.059).
- **(d)** Raw-only Holm with one more El Niño exceedance: **0.055** (main analysis 0.044).
- **(e) Holm across six:**
  - main analysis: BHM S2 0.020, CM 0.078, BK 0.24, KR 0.32, BHM S1 1, YH 1;
  - with dense p substituted for CM, BK and BHM S2: BHM S2 **0.024**, CM **0.047**, BK 0.23;
  - raw-only dense: BHM S2 0.024, CM 0.035, BK 0.37.

### §2 Fidelity-matched placebo populations (dense windows; Mahalanobis nearest 20% primary)

**CM.** Observed E skewness is at the 97.7th percentile of windows; C skewness at the 12.8th; AR1 of E and C near the median. The nearest-20% median E skewness is 1.31 against observed 2.21 and full-set 0.63.

| Population | p raw | p studentized | FPR (CR1) |
|---|---|---|---|
| Nearest 20% (n 515) | 0.012 | 0.004 | 56.9% (52.5–61.2) |
| Nearest 10% (n 258) | 0.008 | 0.004 | 54.3% (48.0–60.5) |
| Entropy balancing (ESS 23) | 0.045 | 0.041 | 59.6% (37–79) |
| One at a time, nearest 20% (skew E, skew C, AR1 E, AR1 C) | 0.004 / 0.014 / 0.010 / 0.012 | 0.006 / 0.004 / 0.006 / 0.008 | 51–57% |

**Reading:** robust to fidelity matching (p and miscalibration).

**BK.** Observed shock AR1 is 0.27, at the 13th percentile. Observed AR2 is −0.27, below every window (0th percentile; median −0.003). Entropy balancing is infeasible.

| Population | p raw | p studentized | FPR (NW) |
|---|---|---|---|
| Nearest 20% (n 563) | 0.156 | **0.060** | 24.2% (20.7–27.9) |
| Nearest 10% | 0.166 | 0.064 | 24.5% |
| One at a time (AR1, AR2, skew, kurtosis) | 0.044 / 0.158 / 0.098 / 0.115 | 0.034 / 0.060 / 0.046 / 0.046 | 19–26% |

**Reading:** the studentized h6 result is **fidelity-sensitive** (0.060 > 0.05; matching on AR2 drives it). The miscalibration finding is robust.

**BHM.** Observed common share is at the 76th percentile, residual r² at the 22nd, and mean country AR1 at the 97th (0.22 vs median 0.10).

| Population | p S2 | FPR S2 |
|---|---|---|
| Nearest 20% (n 708) | **0.0056** | 15.7% (13.1–18.6) |
| Nearest 10% | 0.0028 | 14.4% |
| Entropy balancing (ESS 21) | 0.046 | 11.0% (1.7–32) |
| One at a time | 0.004–0.006 | 14–17% |

**Reading:** robust to fidelity matching.

**Interpretation note.** Entropy balancing forces exact mean equality onto about 20 effective windows, so its p has resolution of order 1/ESS. It is reported as a sensitivity bound, not a test.

### §1 Consequences for the published El Niño damage projection (results/plan17_projection.json)
- **G1 passed exactly.** Our numpy translation of ENSO_Future_Damages.py, with partial persistence as in their Fig4.ipynb, reproduces all 86,000 (bootstrap sample × model) SSP2-4.5 losses in full_damages_ssp245_2020-2099.csv at r = 0.02 (corr 1.0, maximum absolute difference 2.5e-12 trillion). The median is −84.1726 trillion, matching the published value. Medians for the other SSPs also equal their notebook outputs: SSP1-2.6 −18.995, SSP3-7.0 −37.377, SSP5-8.5 −67.845.
- **G2 passed.** Their bootstrap mean cumulative effect at teleconnection 1.18 is −0.0623, against our −0.0614 (ratio 1.016).
- **SSP2-4.5, r = 0.02 (primary; GDP change in US$ trillion, negative = loss):**

  | Projection | Median | 95% range | 90% range | P(net loss) | Coefficient share of variance |
  |---|---|---|---|---|---|
  | P0 published | −84.2 | −452.7 to +80.2 | −400.6 to +58.9 | 0.83 | 3.0% (climate models 97%) |
  | P1 shape, published precision | −84.2 | −455.4 to +80.7 | −401.9 to +58.2 | 0.82 | 3.4% |
  | **P2 physics-calibrated (raw)** | −75.6 | **−488.2 to +86.8** | −416.1 to +57.9 | 0.82 | 25.4% |
  | P2s calibrated (studentized) | −74.4 | −490.4 to +85.5 | −416.7 to +56.3 | 0.82 | 21.2% |
  | P3 bootstrap inflation ×1.948 | −77.8 | −486.3 to +83.4 | −414.2 to +56.0 | 0.83 | 10.5% |

- **Width ratios (95%):** P2/P1 1.072, P2/P0 1.079, P2s/P1 1.074, P3/P0 1.069. These are about the same at r = 0.01, 0.03 and 0.05 (1.065–1.077).
- **Reading: NOT "materially widens"** (threshold 1.25). The published projection range is dominated by climate-model disagreement about future ENSO amplitude and teleconnection change (97% of variance). Recalibrating coefficient uncertainty raises the coefficient share to about 25% but widens the total 95% range by only 7–8%. The P2 95% range includes net gains, as the published one does.
- **Note on the median.** The CD median of m is 1. The pooled median moves from −84 to −76 because a wider multiplier distribution mixed with a skewed model distribution shifts the median of the product. This is not a change in the central estimate of the effect.
- **Note on variance shares.** The CD has long tails (the p-curve reaches about 1/451 at the grid ends), so variance-based shares are tail-sensitive; the 95% ranges are the primary quantity.
- **Secondary scenarios (r = 0.02; P0 → P2 95% range; width ratio P2/P1; P(net loss) P0/P2):**
  - SSP1-2.6 (61 models): −410.7 to +95.3 → −416.4 to +97.4; 1.026; 0.75 / 0.75.
  - SSP3-7.0 (33): −224.1 to +113.3 → −247.7 to +119.1; 1.079; 0.64 / 0.64.
  - SSP5-8.5 (59): −541.6 to +201.3 → −581.6 to +203.3; 1.053; 0.64 / 0.64.
  - SSP2-4.5, full persistence: median −374.1, range −1,877.8 to +536.4 → −1,986.4 to +586.8; 1.058; 0.78 / 0.78.
- **Reading across scenarios:** 2–9% widening everywhere; the climate-model spread dominates.

### Corrections to this section
- **Simulations and models.** The 86 projection "models" are 86 simulations from 9 models (MIROC6 33, MIROC-ES2L 30). Published variance at r = 0.02: coefficient 3.0%, between members of the same model 72.2%, between models 24.7% (verified from their CSV). Text reworded from "climate-model disagreement".
- **BK observed diagnostics.** These used the package shock, which is not detrended. Identically processed (detrend 1957–2019, then FE2; plan17_posthoc_globaltemp_diagnostics.py, results/plan17_posthoc_bk.json), the observed values are AR1 0.226 (8th percentile), AR2 −0.055 (13th), skewness 0.041 (48th), kurtosis −0.686 (12th).
  - Nearest 20%: p 0.071 raw / **0.044** studentized; FPR 18.8%.
  - Nearest 10%: 0.071 / 0.046.
  - Entropy balancing: feasible (ESS 161), 0.082 / 0.033.
  - The reading changes from "fidelity-sensitive" to robust at the margin (≤ 0.05); 0.060 is kept as the first-implementation value.
- **Labels.** The persistence test is secondary; the global-temperature economic translation is post hoc. All secondary projections are reported in Supplementary Table 6.
- **Wording.** The dense CM windows start every 10 years (overlapping; approximate p), not at every window position. The widening is 7–8%, not 8%.
- **Model resampling (post hoc).** Model-resampling of the overlapping-window El Niño statistics (plan17_posthoc_enso_model_resampling.py, 300 resamples) gives:
  - raw p 0.0026–0.0137 and studentized p 0.0028–0.0076;
  - Westfall–Young 0.0039–0.0128;
  - Holm ×5: 0.020–0.064 (median 0.039), above 0.05 in 19% of resamples.

## Ensemble weighting of the projection (results/plan18_ensemble.json)

This analysis was chosen after the projection results above were known.
- **Check.** Regenerated draws reproduce the equal-simulation statistics of plan17_projection.json exactly (P0, P1, P2, P2s).
- **SSP2-4.5, partial persistence, r = 0.02** (losses positive; GDP change sign reversed). Columns: published median and 95% range; P2/P1 width ratio; variance split (coefficient / between members / between models).

  | Weighting | Median; 95% range | P2/P1 | Variance split |
  |---|---|---|---|
  | Equal simulation | 84.2; −80.2 to 452.7 | 1.072 | 3.0 / 72.2 / 24.7% |
  | **Model-equal** | **28.3; −194.4 to 383.6** | **1.029** | 2.1 / 44.8 / 53.1% |
  | One simulation per model | 42.1; −92.5 to 134.4 | 1.114 | 2.6 / 0 / 97.4% |

- **Full persistence:**
  - equal simulation: median 374.1; P2/P1 1.058;
  - model-equal: 113.6 (−1,566.5 to 1,676.6); 1.036;
  - one per model: 178.9; 1.088.
- **Full / partial median ratio:** 4.44 (equal simulation), 4.01 (model-equal), 4.25 (one per model).
- **Reading: robust to ensemble composition** (P2/P1 < 1.25 under both alternative weightings).
- **Descriptive:**
  - The published US$84 trillion median depends strongly on ensemble composition: 63 of 86 simulations come from MIROC6 and MIROC-ES2L, and model-equal weighting gives US$28 trillion.
  - Coefficient uncertainty is 2–3% of projection variance under every weighting.
- **Corrections to the text:**
  - The main-text matched FPR for global temperature corrected from 24% (first implementation) to 19%; "p ≤ 0.04" corrected to "p ≤ 0.045" (entropy balancing 0.045 / 0.041).
  - The post hoc global-temperature GDP translation (0.6–26 log points) was moved out of the main text (Supplementary Table 1).

## Further post hoc analyses (2026-12-17)
- **Exact per-set El Niño values** (plan17_posthoc_enso_exact_window_sets.py, results/plan17_exact_offsets.json). Each of the six non-overlapping window sets is an exact test:
  - p raw 0.0049–0.0145; studentized 0.0025–0.0111;
  - Westfall–Young 0.0025–0.0155;
  - six-test Holm 0.0148–0.0776 (median 0.041); the window set of the main analysis (offset 0) is the least favourable.
  - These replace the pooled overlapping-window values in the main text and abstract.
- **Observed-record nulls (from the null ladder above).** G1–G3 nulls give El Niño p 0.001–0.009 (raw and studentized), local-panel S2 p 0.0017–0.0033 and global-temperature h6 p 0.012–0.039. Six-test Bonferroni for local-panel S2 ≤ 0.020, so the contemporaneous result survives adjustment under either null.
- **Correction to the persistence Holm note above.** If added to the family, the persistence test's Holm value is at least 0.11 (studentized p alone), not ≈ 0.13 at position 2.
- **One-per-model member choice.** The first member in alphabetical order of labels (r10 for EC-Earth3, MIROC-ES2L and MPI-ESM1-2-LR). Over 2,000 random member choices, the published one-per-model median ranges US$ −0.2 to 64.1 trillion (95%; median 36.3).
- **Credit.** The original study's Plot_Damage_Sensitivity.ipynb already shows full-persistence damages.

## Out-of-sample tests, 1900–1959 (results/plan19_outofsample.json, plan19_out_of_sample_1900_1959.py)

The published specifications are applied to 1900–1959. These years precede CM's 1960–2019 sample; BK also report a sample that starts in 1860, from different output data.

**Notes.**
- (i) Population has gaps for ISL, LBR, ROU and RUS (and 1895–1899 for ARG, BOL, COL and PER). The aggregate output series uses the 31 countries with complete 1900–1959 population; the El Niño panel keeps all 35.
- (ii) Units bug found after the results had been seen: historical log output was not multiplied by 100 as in the original series. This affected the global-temperature estimate, its ratio and the calibrated set; p-values are scale-invariant and identical across runs.
- (iii) The observed historical E and C are the E_mapped / C_mapped columns of the reconstruction, as used in the observed pre-outcome check. They correlate 0.995 / 0.977 with the observed indices over 1960–2019 at lag 0.

### §1 Global temperature, h = 6, shocks 1900–1959, outcomes ≤ 1959 (n = 51)
- **Primary (recession = negative aggregate growth):**
  - estimate −29.9 (NW s.e. 10.0, t −2.98), 2.47 × the published response at h = 6;
  - physics p 0.045 raw / **0.042 studentized**;
  - calibrated sets: raw [0.10, 3.75], **studentized [0.55, 3.20]**, both excluding 0 and including 1;
  - study NW FPR on the historical outcome 13.3% (10.4–16.5).
  - **Reading: out-of-sample support.**
- **Sensitivity:**
  - plus world-war indicators: estimate 1.90 × published, p 0.146 / 0.142;
  - no recession indicators: 1.84 ×, p 0.123 / 0.115.
  - Support is not robust to these control choices.
- **Fisher combination with the outcome period** (0.0415 and 0.0415): 0.013.

### §2 El Niño, 35 countries, outcomes 1905–1959 (n = 1,868)
- L = +0.0278 (CR1 s.e. 0.0181), −0.45 × the published L (opposite sign).
- Physics p 0.386 raw / 0.306 studentized.
- Calibrated sets: raw [−1.90, 0.75], **studentized [−1.60, 0.50]**, both excluding 1. The published magnitude is rejected (studentized p at m = 1: 0.007; raw 0.022).
- Study CR1 FPR on the historical panel 17.8% (14.4–21.6).
- **Reading: out-of-sample contradiction.**
- **Fisher combination with the outcome period** (0.011 and 0.306): 0.023. It is not meaningful as support because the signs disagree.
- **Post hoc, war outcome years excluded** (plan19_posthoc_cm_wars.json; n = 1,466):
  - L = +0.0289 (−0.47 × published), p 0.459 / 0.534;
  - calibrated studentized [−2.85, 1.00], with p at m = 1 of 0.060;
  - reading inconclusive. The contradiction depends on the war years; the opposite sign does not.
  - CR1 FPR 33.6%.

## Second implementation, from the Methods text and data, without the analysis code
- All nine target numbers and three window counts were reproduced exactly: El Niño, global temperature and the local panel.
- **Ambiguities in the Methods that it identified (now resolved there):**
  - El Niño fidelity-criterion segments are mean-removed, not detrended, and the 2-year endpoint is inclusive. A detrended reading gives 49 models and 457 windows, FPR 52.5% and p 0.0087 / 0.0109.
  - The global-temperature regression sample is 1963–2013, n = 51, with data cut to 1960–2019 before lags (as the original Stata code). Using pre-1960 lags gives −12.61 and p 0.063 / 0.034.
  - The BHM CSV rounds precip² (the .dta does not).

### Corrections to the 1900–1959 section
- **Evaluation point.** The El Niño statistic is evaluated at teleconnection 1.18 (Peru). In the 35-country panel only Peru is near it (next LBR 0.79, COL 0.78). Post hoc (plan19_posthoc_enso_median_teleconnection.py, results/plan19_posthoc_teleconnection.json): at the median teleconnection (0.457), L = −0.0381 (s.e. 0.0066), p 0.149 raw / 0.075 studentized. Text now says "not reproduced", not "opposite sign" in general.
- **Specifications.** Global-temperature support holds in 1 of 3 specifications; Holm over the two new tests gives 0.083. Text says "significant only in the primary specification".
- **Limitation.** There is no forced-simulation check at the 1897–1959 positions.
- **Population gaps in note (i), in full.** They span ISL, LBR and RUS 1895 to the late 1940s–1950s, and ROU intermittently to 1917. Not just "before ~1915".

## Complete rerun from the public files (2026-12-17)
- **Inputs.** All Zenodo files were downloaded and the split archive reassembled (checksum matches); the data package and the three smaller packages (plan17 to plan19) were unzipped.
- **Third-party data.** Fetched from original sources by pipeline/00_fetch_inputs.py: Callahan & Mankin from GitHub, HadISST from the Met Office, Berkeley Earth from S3.
- **Environment.** Fresh venv from requirements.txt (Python 3.13; numpy 2.5.5, pandas 3.1.2, xarray 2026.12.0).
- **Run.** run_pipeline.sh was interrupted during plan14_local_panel and resumed from that script onwards; the 1900–1959 and exact-window-set scripts were run afterwards.
- **Result:**
  - 32/32 result files are identical to the originals: all JSON, fig_data.npz, and the Krichene CSV, which matches the verified earlier run byte for byte and the original to 1e-12.
  - 12/12 figures are pixel-identical (Fig. 5 after updating the rerun's copy of the script to the current label).
- **Defect found.** requirements.txt lacked openpyxl, which the Maddison reader needs. Added; the 1900–1959 results then reproduced identically.

## Later additions: 1860-2019 sample, actual forced history, study bootstrap, forced checks (post hoc)
All of these were chosen after every other result was known, and all of their results are reported.
- **El Niño study's own bootstrap on all 450 windows** (results/enso_study_bootstrap.json; 1,000 country draws): FPR 52.4% (47.7-57.1%); CR1 52.7% (47.9-57.4%); the two agree in 98.9% of windows; bootstrap over years 30.9% (26.6-35.4%). This supersedes the 61.7% from 60 windows.
- **Global temperature, 1860-2019** (results/bk_1860_2019.json): package estimates reproduced at all 11 horizons (max difference 5e-07); 155 windows, 52 models. FPR at h = 6 11.6% (7.0-17.7%), six window sets pooled 8.6% (6.8-10.8%), any horizon 30.3% (23.2-38.2%), effect removed 12.3% (7.5-18.5%). Physics p 0.026 raw / 0.045 studentized (Westfall-Young 0.038); h = 10: 0.27 / 0.31. Power 0.83. Calibrated sets [0.1, 1.25] raw, [0.05, 1.35] studentized; published [0.20, 1.80].
- **Actual forced history, 1960-2019** (results/bk_identical_processing.json; no detrending of any series; 43 forcing models): observed h = 6 response -12.11 (s.e. 4.01). Control runs only: FPR 15.4% (12.4-18.9%), p 0.075 / 0.034. Control runs + forced history: placebo mean -7.63 (63% of the published response), the study's test rejects in 20.2% (16.8-24.0%), centred p 0.401 / 0.043. Forced history alone: -12.47 (s.e. 6.13). The control null rejects 16.0% (raw) and 4.4% (studentized) of forced climates. Observed temperature detrended first (linear / quadratic / cubic): 0.5 / -6.3 / -8.2.
- **Actual forced history, 1860-2019** (results/bk_identical_processing.json; no detrending of any series; 42 forcing models): observed h = 6 response -16.84 (s.e. 6.85). Control runs only: FPR 11.6% (7.0-17.7%), p 0.026 / 0.045. Control runs + forced history: placebo mean -4.94 (29% of the published response), the study's test rejects in 7.7% (4.1-13.1%), centred p 0.045 / 0.051. Forced history alone: -8.35 (s.e. 7.22). The control null rejects 5.2% (raw) and 4.5% (studentized) of forced climates. Observed temperature detrended first (linear / quadratic / cubic): -16.7 / -9.6 / -8.2.
- **Split of the published estimate:** 1960-2019 -6.42 forced, -5.69 rest; 1860-2019 -2.64 forced, -14.20 rest. With the published effect removed from the outcome, control runs + forced history: 1960-2019 mean -1.02, rejects in 3.2% (1.8-5.1%); 1860-2019 mean 3.47, rejects in 5.8% (2.7-10.7%).
- **Reading:** in 1960-2019 about half of the published estimate is carried by temperature changes that every climate with the actual forcing shares; in 1860-2019 about a sixth. A real effect would produce the same pattern, so this does not count against the effect. An earlier reading (that the estimate rests largely on one forced history) was withdrawn.
- **Name:** the paper calls the test simulation-based; 'physics p' in this file and in result keys is the same quantity.
- **Local panel, forced checks** (results/bhm_forced_check.json; 55 models): share of historical windows with p <= 0.05: F_contemp 5.1% (consistent), t_sq 4.6% (consistent), F_lag5 2.5% (consistent), t_cum25 4.8% (consistent). With the actual warming kept in the placebo climates the observed same-year F has p 0.0033 (main analysis 0.0033), and the study's squared-term test rejects in 20.3% (17.1-23.7%) of climates (main analysis 9.1% (7.0-11.7%)).
- **Detrending checks** (results/detrending_checks.json): El Niño p 0.011 / 0.004 with neither series detrended, 0.007 / 0.011 with both; global temperature 1900-1959 with both detrended primary_negative_growth 0.045 / 0.042; sens_recession_plus_wars 0.146 / 0.142; sens_no_recession 0.123 / 0.115.
- **Main processing of global temperature changed** (paths.py, GMST_DETREND): placebo and observed series are both filtered with their trend, as in the study. All global-temperature result files were recomputed. Entries above this section report the first version, in which the placebo windows were detrended (reproduced with GMST_DETREND=1). Now, 1960-2019: FPR 15.4% (12.4-18.9%), p 0.075 / 0.034, Westfall-Young 0.045, six-test Holm 0.18 (first version: 17.6%, 0.077 / 0.042, 0.059, 0.24). 1900-1959: p 0.026 / 0.038. The first version's results were known when this was decided.
- **El Niño, same 35 countries in 1965-2019** (results/enso_same_countries.json): -0.0532 (s.e. 0.0118), 87% of the published effect, p 0.062 / 0.035.
- **Global temperature, country panel 1960-2019 and social cost of carbon** (results/bk_panel_scc.json): estimates and standard errors reproduced (max difference 9e-07); FPR at year 6 22.4% (18.8-26.3%), any horizon 62.0% (57.6-66.2%), effect removed 26.1% (22.4-30.2%); p 0.055 / 0.030, adjusted 0.051; mean of years 2-6 0.073 / 0.034. SCC 1206.96 (published 1206.97); interval with the study's method 399 to 2015; calibrated 184 to 3484 (studentized), -49 to 3560 (raw); p of US$185 0.051 / 0.105.
- **Global temperature, country panel 1860-2019 and social cost of carbon** (results/bk_panel_scc.json): estimates and standard errors reproduced (max difference 9e-07); FPR at year 6 12.9% (8.1-19.2%), any horizon 34.2% (26.8-42.2%), effect removed 16.1% (10.7-22.9%); p 0.045 / 0.071, adjusted 0.058; mean of years 2-6 0.006 / 0.026. SCC 1519.62 (published 1519.63); interval with the study's method 544 to 2495; calibrated -297 to 2583 (studentized), 202 to 2324 (raw); p of US$185 0.109 / 0.045.
- **Smallest effects detected in 80% of cases** (results/detectable_effects.json, multiples of the published effect; every simulated climate used as truth): CM 0.86, BK60 1.89, BK160 0.94, PANEL60 2.62, PANEL160 1.06, KR 1.98, BHM 3.74.
- **Social cost of carbon, reading:** the main result is the width (calibrated range about twice as wide as published). The conventional US$185 sits at the threshold: studentized p 0.044 to 0.072 over eleven ways of cutting the control runs.
- **In the global-temperature study's favour:** significance in every year from 2 to 8 arises in 2.4% (world output 1960-2019), 2.6% (panel), 1.9% and 1.9% (1860-2019) of placebo climates.
- **Six-test adjustment without the two low-power tests** (results/multiplicity_sensitivity.json): El Niño 0.047, global temperature 0.091, same-year local temperature 0.013.
- **If the true social cost of carbon were US$185, S (F: actual forcing added)** (results/exaggeration.json): significant damage in 20.2% of climates, mean significant estimate US$1,117 (1,066-1,168), 6.1 times the true response, 4.9 times the average estimate; full ten-year conversion: median US$1,933 against US$1,913 if US$1,207 is true. A significant result is still more likely under US$1,207 (3.7 times).
- **If the true social cost of carbon were US$185, SF (F: actual forcing added)** (results/exaggeration.json): significant damage in 26.7% of climates, mean significant estimate US$1,277 (1,231-1,330), 7.0 times the true response, 2.0 times the average estimate; full ten-year conversion: median US$1,862 against US$1,582 if US$1,207 is true. A significant result is still more likely under US$1,207 (2.9 times).
- **If the true social cost of carbon were US$185, L (F: actual forcing added)** (results/exaggeration.json): significant damage in 14.8% of climates, mean significant estimate US$1,331 (1,239-1,433), 7.3 times the true response, 4.0 times the average estimate; full ten-year conversion: median US$1,713 against US$1,828 if US$1,207 is true. A significant result is still more likely under US$1,207 (5.7 times).
- **If the true social cost of carbon were US$185, LF (F: actual forcing added)** (results/exaggeration.json): significant damage in 36.1% of climates, mean significant estimate US$1,455 (1,392-1,517), 8.0 times the true response, 1.6 times the average estimate; full ten-year conversion: median US$1,915 against US$1,945 if US$1,207 is true. A significant result is still more likely under US$1,207 (2.6 times).
- **Chance of telling US$1,207 from US$185, by last year of the record** (results/record_length.json, raw / studentized): S 2019 base 0.25 / 0.25; S 2035 base 0.47 / 0.47; S 2050 base 0.62 / 0.59; S 2075 base 0.72 / 0.71; S 2100 base 0.84 / 0.83; L 2019 base 0.56 / 0.41; L 2035 base 0.67 / 0.59; L 2050 base 0.69 / 0.65; L 2075 base 0.76 / 0.71; L 2100 base 0.88 / 0.87; S 2019 warming 0.25 / 0.29; L 2019 warming 0.50 / 0.36; S 2050 conditional 0.61 / 0.68; L 2050 conditional 0.85 / 0.50; S 2100 conditional 0.81 / 0.84; L 2100 conditional 0.92 / 0.82; S 2050 block5 0.62 / 0.58; L 2050 block5 0.64 / 0.59; L 2050 allyears 0.61 / 0.55; S 2050 warming 0.51 / 0.52; L 2050 warming 0.77 / 0.70; S 2075 warming 0.62 / 0.65; L 2075 warming 0.80 / 0.77; S 2100 warming 0.76 / 0.77; L 2100 warming 0.92 / 0.90; S 2019 synthetic 0.25 / 0.29; L 2019 synthetic 0.57 / 0.52.
- **Calibrated cost of carbon with the actual forcing in every placebo climate** (results/bk_panel_scc.json, studentized, year six): 1960-2019 US$440 to 2,809 (p of US$185 0.020, centred 0.036); 1860-2019 US$-1,254 to 2,237 (p 0.18). The evidence against US$185 is mixed.
- **Longer panel and US$185:** the raw statistic rejects it (p 0.045 at year six, 0.006 for years two to six), the studentized one does not (0.11, 0.051); over six window sets 0.006 to 0.16. The title therefore says 'cannot yet reliably tell'.
- **Corrected statements:** the forced pseudo-observations of the earlier check were detrended, unlike the observed series, so that check does not show that the raw test holds its level under the actual forcing; the raw global-temperature p differs between simulated (0.077) and statistical nulls (0.019-0.039); the study's own statistics for the local panel reject in 9.1% and 5.3%, and the 16.1% and 13.0% belong to our joint tests.
