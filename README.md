# Analysis code: landscape, autumn climate and social features of scrub typhus notifications in Korean districts, 2011-2025

Code-only repository (version 1.0.0).

This repository contains the data-processing and analysis code for an ecological spatio-temporal analysis of sex-and-age-standardised scrub typhus notifications in 229 districts of the Republic of Korea, 2011-2025. No data, results or manuscript files are included. All inputs are publicly released aggregate statistics.

## Software
Python 3.9 (pandas, numpy, geopandas, statsmodels, pymannkendall), R 4.x with INLA, sf and spdep.

## Environment variables

- `ST_REF_DATASET`: path to the reference SQLite dataset of district-year indicators (public statistics compiled by district and year)
- `ST_PROJECT`: project folder whose 01_데이터/ subfolder holds the KDCA notifiable disease table by district, sex and age (age_final.parquet), resident registration population by sex and age for December 2024 and 2025 (KOSIS DT_1B04005N) and the station and district point lists for climate interpolation
- `02_패널/ master panel (parquet; file name as read by 80_build_disease_panel_v.py)`: district-year master panel of public indicators (built by 01_스크립트/50_build_master_panel.py from the public source tables; place it in 02_패널/ before step 5)
- `ST_SHP`: district boundary shapefile (229 districts)
- `ST_GRAPH`: INLA graph file of the 593-edge contiguity graph
- `ST_DATA_ROOT`: folder holding auxiliary public files referenced by the shared scripts
- `ST_THREADS`: INLA threads (1 used)
- `SK_RSLOTS`: parallel R jobs (1 used)

## Order of execution

| Step | Script | Purpose |
|---|---|---|
| 1 | `01_스크립트/99L_build_Estd_scrt.py` | Notified scrub typhus cases by district of residence (KDCA notifiable disease statistics), resident population by sex and 8 age groups, indirectly standardised expected counts (national rates by sex and age, rescaled to observed annual totals) and alternative expected counts |
| 2 | `04_분석/SCRT/build_pool_scrt.py` | District-year covariate pool: reference dataset indicators, land-use shares, and autumn and summer climate interpolated from ASOS daily station records (inverse-distance weighting, five nearest stations) |
| 3 | `04_분석/SCRT/gate_outcome_scrt.py` | Outcome year-jump screen before modelling |
| 4 | `04_분석/SCRT/make_sets_scrt.py` | Model settings sets_SCRT_<version>.json and hypothesis table, fixed before fitting |
| 5 | `ST_VER=<version> python3 01_스크립트/80_build_disease_panel_v.py SCRT` | Analytic panel for the main version (std3) and the seven sensitivity versions |
| 6 | `04_분석/SCRT/run_scrt_chain.sh` | Main model, sensitivity versions, period models and maps, emerging hot spots, structural and Knorr-Held models, multiverse, sensitivity suite, posterior predictive checks and likelihood comparison |
| 7 | `04_분석/SCRT/90_scrt_numbers.py` | Robustness judgements, E-values, false discovery rates and the numbers file used for all reported values |

## Reproducibility
Re-running the code on the same inputs reproduces the expected counts, covariate pool and analytic panel byte for byte. INLA posterior summaries can differ by up to about 0.002 on the relative-risk scale between runs (numerical optimisation; WAIC within about 0.1), and newer INLA versions may shift DIC/WAIC slightly; credible/not-credible classifications were identical in a clean re-run. Software used: R 4.6.0, R-INLA 25.10.19, Python 3.9.

## Data sources
Korea Disease Control and Prevention Agency notifiable disease statistics (scrub typhus cases by district of residence, sex and age group), resident registration population (Statistics Korea, KOSIS), national land-use statistics, Korea Meteorological Administration ASOS daily station records, Korea Community Health Survey district estimates and other national district indicators.

## Korean identifiers
Folder names (`01_스크립트/` scripts, `02_패널/` panels created by the code, `04_분석/` analysis), some column and region names, variable labels and console messages are in Korean because the source tables and the shared pipeline are Korean; they are left unchanged so that the code runs on the original files. Comments are in English or were removed.

## Licence
MIT (see LICENSE).

## Citation
See CITATION.cff.
