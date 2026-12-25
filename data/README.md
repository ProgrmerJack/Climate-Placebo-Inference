# Data

This folder is filled from the Zenodo record (DOI in the main README). Download every file of the record into the repository root, reassemble the archive with `cat climate-placebo-inference-data.zip.part-* > climate-placebo-inference-data.zip` (check it against `climate-placebo-inference-data.zip.sha256`), and unzip it there. Then unzip `precomputed_results_plan17.zip`, `precomputed_results_plan18.zip` and `data_plan19_historical.zip` inside `data/` (they add the plan17 to plan19 result files to `data/precomputed_results/` and the Maddison Project Database to `data/raw/historical/`). Then unzip `data_additions_v3.zip` inside `data/` with `unzip -o` (country temperatures from historical runs, the current result files, annual global temperatures from NOAA, HadCRUT5 and CRUTEM5, a published distribution of the social cost of carbon, one replication-package file and the updated list of simulations). The layout is:

```
data/
├── catalog/pangeo-cmip6.csv              Pangeo CMIP6 catalogue snapshot used by stage 01
├── raw/
│   ├── bilal_kanzig/                     Bilal & Känzig replication files (Harvard Dataverse, CC0)
│   ├── burke_hsiang_miguel/              Burke, Hsiang & Miguel inputs (Harvard Dataverse, CC0)
│   ├── krichene/                         Krichene et al. inputs and source data (Zenodo, CC-BY 4.0)
│   ├── young_hsiang/                     Young & Hsiang panel (Zenodo, CC-BY 4.0)
│   ├── cyclones/                         STORM (CC0), IBTrACS (public domain), GHS-POP (CC-BY 4.0), processed
│   ├── natural_earth/                    Natural Earth admin-0 map units (public domain)
│   ├── callahan_mankin/                  NOT redistributed: run `python pipeline/00_fetch_inputs.py`
│   ├── social_cost_of_carbon/            Synthetic distribution of Moore et al. (2024), in bins of US$5 (CC BY 4.0)
│   └── observations/                     Annual global means: NOAA (public domain; the file for 1850–2025 and NOAAGlobalTemp 6.1.0), HadCRUT5 (5.0.2.0 and 5.2.0.0, infilled analysis) and CRUTEM5 (5.0.2.0) (Open Government Licence v3); HadISST and Berkeley Earth are NOT redistributed: run `python pipeline/00_fetch_inputs.py`
├── derived/
│   ├── cmip6_picontrol/                  El Niño indices, global and country temperatures from 63 control runs
│   ├── cmip6_historical/                 El Niño indices and global temperature, historical runs 1870–1950
│   ├── cmip6_hist_ssp245/                Global temperature 1957–2019, historical + SSP2-4.5
│   ├── bhm_country_tas_historical/       Country temperatures 1850–2014 and global mean to 2021, historical + SSP2-4.5 (from version 2 of the record)
│   ├── bhm_country_tas/                  Country temperatures on Burke et al.'s borders and population weights
│   ├── storm_placebo/                    Quantile-mapped synthetic-cyclone exposures and engine outputs
│   ├── enso_reconstruction/              E/C indices reconstructed from HadISST, 1871–2019
│   └── yh_resampling_draws/              Young & Hsiang resampling-scheme draws on the observed exposure
├── precomputed_results/                  All JSON outputs used in the paper (copy to results/ to skip reruns)
└── cmip6_sources.csv                     Model, experiment, member and data-store path of every simulation used
```

Third-party files keep their original licences (listed in `LICENSES.md` of the Zenodo record).
