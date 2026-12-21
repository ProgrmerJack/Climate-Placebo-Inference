# Cyclone wind engine and aggregation choices
One parametric wind engine converts observed (IBTrACS) and synthetic (STORM) tracks to each study's exposure variable. Its parameters were
set from the sources below before its output was compared with the studies' exposure series.
Information used about the studies: their observed exposure files (summary statistics only: means, top values), YH's LICRICE storm-level
panel (to learn the aggregation rule: see "Facts used" below), Choi et al.'s Methods paragraph and the STORM category thresholds.

## Facts used to set the aggregation
- YH `maxs` (state-month, m/s) = max over storms assigned to that month of the storm's state value (checked on their Zenodo
  file panel_by_storm__NA_USA_density_8_yr_1930_2018.csv: corr 0.996 with the .dta, 92.5% of state-months identical; sum gives 0.968).
- The storm's state value is the equal-weight (area) mean over the state's pixels of the storm's pixel maximum wind: the state means
  of their pixel file wind_state_pop_export.csv reproduce the state means of `maxs` (corr 0.995 area-weighted vs 0.969 pop-weighted).
- YH assigns each storm to ONE month = month of its LAST track point (99.7% of 1,281 storms; first point 79%, mid 89%).
- YH tracks are North Atlantic only (LICRICE file "NA_USA").
- TCE-DAT (Krichene) `year` = year in the IBTrACS serial ID (100% of rows); exposure = population within the >= 34 kn footprint of
  each storm, summed over storms within a country-year (storms are added, not max-combined); Krichene share = that sum / country population.
- Choi et al. (PNAS 2026, Methods): per grid cell the annual maximum over all storms of the wind speed; share of a country's grid cells
  (unweighted count) with max wind in [18,33), [33,50), [50, inf) m/s; their file reports percent (0-100).
- STORM v4 maximum wind is a 10-minute mean (category-1 threshold in the file = 29.0 m/s = 33 m/s x 0.88); one month per storm.

## Grid and units
- Global regular 0.1 deg grid (cell centres at x.x5). Unit membership = cell centre inside polygon (rasterio rasterize); a unit with no
  centre cell gets its all_touched cells.
- Countries: Natural Earth 10m admin-0 map units as shipped in Choi et al.'s repository, ISO3 = ISO_A3_EH (else ADM0_A3; SDS->SSD,
  SAH->ESH, PSX->PSE), dissolved by ISO3. US states: cb_2016_us_state_20m (YH's own shapefile).
- Population (Krichene only): GHS-POP R2023A, 30 arcsec, EPSG:4326 (JRC open data, no login), epochs 1975, 1990, 2000, 2015, summed to
  0.1 deg. Year y uses the nearest epoch (ties to the earlier): <=1982 -> 1975, 1983-1995 -> 1990, 1996-2007 -> 2000, >=2008 -> 2015.
  (HYDE 3.2, TCE-DAT's source, sits behind a bot-challenge page; not used.)

## Tracks
- Observed: IBTrACS v04r01 (NCEI CSV, ibtracs.ALL.list.v04r01.csv, downloaded 2026-12-15), TRACK_TYPE == main, all NATURE values
  (including extratropical and NR points), 3-hourly as provided.
  - Vmax (1-min, kt -> m/s x 0.514444): USA_WIND; if missing, WMO_WIND (as is for agencies hurdat_atl, hurdat_epa, atcf, cphc;
    divided by 0.88 for all other agencies). Remaining gaps linearly interpolated in time within the storm (no extrapolation;
    points still missing are dropped). Storms with no wind value are dropped.
  - Central pressure: USA_PRES, else WMO_PRES; interpolated as above; missing -> B default.
  - Rmax: USA_RMW (nmi x 1.852 km) where present, else Willoughby, Darling & Rahn (2006): Rmax = 46.4 exp(-0.0155 Vmax + 0.0169 |lat|) km
    (Vmax in m/s). Clipped to [8, 200] km.
- Synthetic: STORM v4 (Bloemendaal et al. 2020), Vmax_1min = Vmax_10min / 0.88; Rmax and pressure from the catalogue; lon 0-360 -> -180..180.
- Translation vector from centred finite differences of consecutive positions (one-sided at ends), great-circle approximation.
- Sub-stepping: each segment between consecutive track points is split linearly (lat, lon, Vmax, Rmax, pressure, translation vector)
  into n = max(1, ceil(segment length / 20 km)) steps.
- A sub-step is evaluated only if it lies within 300 km of a land cell (any country cell).

## Wind model (one engine for every case)
- Holland (1980) radial profile, cyclostrophic form, applied to surface winds:
  Vsym(r) = Vm' * sqrt( (Rmax/r)^B * exp(1 - (Rmax/r)^B) ).
- B = rho * e * Vmax^2 / (p_env - p_c), rho = 1.15 kg m-3, p_env = 1010 hPa, Vmax 1-min surface m/s, clipped to [1.0, 2.5];
  B = 1.5 if pressure missing or p_env - p_c < 1 hPa.
- Forward-motion asymmetry (Lin & Chavas 2012 style background flow): wind vector = Vsym(r) x cyclonic tangential unit vector
  (counter-clockwise in NH, clockwise in SH) + 0.55 * Vt rotated 20 deg cyclonically; Vm' = max(Vmax - 0.55 |Vt|, 0.5 Vmax) so that
  the maximum of the total wind is close to the track Vmax. Wind speed = norm of the vector. No inflow angle.
- Wind evaluated at cells within 300 km of the eye (CLIMADA default max_dist_eye_km), zero beyond. No surface roughness, no gust
  factor, no separate land decay (only what is already in the track Vmax).
- Storm footprint = per-cell maximum over the storm's sub-steps.

## Aggregations (each paper's documented definition)
- YH: storm-state value = mean over all cells of the state of the storm footprint (m/s; cells without wind count 0). Storm month =
  month of its last track point (IBTrACS) / its STORM month. State-month exposure = max over storms of that month. Tracks: storms with
  at least one point in IBTrACS basin NA; STORM: NA basin. States: the 36 states (incl. DC) in YH's .dta; months 1930-01..2015-12.
- Krichene: storm-country exposed population = sum of GHS population (epoch of the storm year) over the country's cells with
  footprint >= 34 kn (17.4911 m/s); country-year exposed = sum over storms with that serial-ID year; share = exposed / GHS population
  of the country (same epoch). All IBTrACS basins; STORM all six basins. Sample: the 41 TC countries of Krichene's regression
  (kr_common.L_COUNTRIES) x 1950-2015. Observed comparator: kr_common.load_aff_shares() (TCE-DAT / their TotalPopulation).
- Choi: storm year = year in the IBTrACS serial ID (STORM: synthetic year); per-cell annual max over all storms of that year (all
  basins); share (percent) of the country's cells in [18,33), [33,50), [50,inf) m/s. Sample: sovereign countries of their panel
  x 1980-2019 with non-missing exposure. Observed comparator: tc2_maxws.csv ts_v2, cat1_v2, cat3_v2.

## Fidelity statistics (computed on the engine above)
- Pearson correlation over all unit-periods of the sample, pooled (zeros included), engine vs paper; ratio of means = mean(engine)/mean(paper).
- PASS iff corr >= 0.8 and ratio in [0.67, 1.5]. YH: state-months. Krichene: country-years. Choi: each of the three bins separately;
  the case passes only if all three bins pass (literal reading of "country-year land-area shares by wind bin"); per-bin results reported.
- Other diagnostics (descriptive only): Spearman correlation, correlation of nonzero-in-either cells, share of unit-periods where
  exactly one of the two is zero, correlation of unit means.

## Placebo windows (only for cases that pass)
- Synthetic year k of every basin is used together (basins in STORM are generated independently, so cross-basin co-movement is
  absent by construction; within-basin co-movement across units is physical). Window w = synthetic years [w L, (w+1) L), L = 86 (YH,
  monthly: 1032 months), 66 (Krichene, 1950-2015-equivalent), 40 (Choi, 1980-2019-equivalent); floor(10000 / L) windows.
- Krichene population epoch inside a window follows the equivalent calendar year (1950 + position).
- Saved unscaled; observed mean/sd (pooled and per unit) saved alongside so that rescaling can be applied downstream.

## Interannual-dependence check (descriptive)
Annual basin activity (number of storms reaching >= 18 m/s 1-min and sum over 3-hourly points with Vmax >= 18 m/s of Vmax^2), STORM vs IBTrACS
1980-2019: lag-1 autocorrelation and variance ratio of 10-year means relative to iid.
