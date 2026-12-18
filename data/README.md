# Input data

The analysis reads four tables from this folder. All of them are derived from public sources and are included in the repository. `data-raw/download_data.R` rebuilds any of them from the original sources. `run_pipeline.R` calls it automatically when a file is missing.

| File | Content | Source |
|---|---|---|
| `climate_daily_real_2010_2026.csv` | Daily national means of 2 m temperature (°C), relative humidity (%) and precipitation (mm) for mainland France and Corsica, 2010-01-01 to 2026-12-30. Each day is the cos(latitude)-weighted mean over 257 land points of a 0.5° grid. Rows from 2026-11-06 onward hold the 2010–2025 day-of-year climatology and are flagged `era5_tail_fill = True`. They only complete the simulation horizon and never enter a trend or summary. | Open-Meteo historical weather API, ERA5 reanalysis |
| `cases_annual_france_2010_2026.csv` | Annual reported chikungunya cases, mainland France: total, imported (travel-associated) and locally acquired | 2010–2024: ECDC Surveillance Atlas. 2025: Santé publique France annual bulletin (2398 imported, 809 locally acquired). 2026 locally acquired: ECDC seasonal surveillance (not used in the analysis) |
| `cases_weekly_france_2010_2026.csv` | Weekly grid (weeks 1–52 counted from 1 January; days 365–366 fall in week 52) of imported and locally acquired cases. Monthly imported counts are spread uniformly over the days of each month. Locally acquired cases are spread uniformly over ECDC cluster onset windows (2025–2026) or over published outbreak windows (2010, 2014, 2017, 2024). Values are stored to 3 decimals. | ECDC Surveillance Atlas (monthly), ECDC seasonal surveillance cluster tables, ECDC historical outbreak table |
| `imports_2025_profile.csv` | Monthly imported cases in 2025, mainland departments (overseas departments 971–976 excluded). Used for the **timing** of 2025 importations only, rescaled to the bulletin total of 2398. | Odissé (Santé publique France), dataset `arboviroses-donnees-declaration-obligatoire` |

`data-raw/ecdc_clusters_france_2025_2026.csv` keeps the France rows of the ECDC 2025 and 2026 seasonal cluster tables (`case_summary.csv`). ECDC publishes only the current season's table, so the 2025 rows can no longer be downloaded.

## Rebuilding the files

```sh
Rscript data-raw/download_data.R            # build only the files missing from data/
Rscript data-raw/download_data.R --force    # rebuild all four
```

With the same source data, the builders reproduce the committed files byte for byte. This was verified against the archived raw downloads and against live ECDC Atlas and Odissé queries in December 2026. A rebuilt file can differ where a source has since been revised. The ERA5 values from Open-Meteo, ECDC Atlas counts and Odissé records are all occasionally revised. The `source` column of the annual table records the date of the Atlas export.

Each file's MD5 hash enters the pipeline's cache signature, so changed data always trigger a fresh computation.

## Licences and attribution

| Source | Licence / terms | Attribution |
|---|---|---|
| Open-Meteo historical weather API | Data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Weather data by [Open-Meteo.com](https://open-meteo.com/). Zippenfenig, P. (2023). *Open-Meteo.com Weather API*. Zenodo. https://doi.org/10.5281/zenodo.7970649 |
| ERA5 (Copernicus Climate Change Service) | [Copernicus licence](https://cds.climate.copernicus.eu/licences): free use with acknowledgement | Hersbach, H. et al. (2023). ERA5 hourly data on single levels from 1940 to present. Copernicus Climate Change Service (C3S) Climate Data Store. https://doi.org/10.24381/cds.adbb2d47. *Contains modified Copernicus Climate Change Service information 2026. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.* |
| ECDC Surveillance Atlas of Infectious Diseases; ECDC seasonal surveillance of chikungunya | ECDC content may be reused with acknowledgement of the source ([ECDC copyright notice](https://www.ecdc.europa.eu/en/copyright)) | Source: European Centre for Disease Prevention and Control (ECDC), Surveillance Atlas of Infectious Diseases (https://atlas.ecdc.europa.eu) and seasonal surveillance of chikungunya virus disease in the EU/EEA. The views expressed here are the authors' own and not necessarily those of ECDC. |
| Odissé, Santé publique France | [Licence Ouverte / Open Licence 2.0 (Etalab)](https://www.etalab.gouv.fr/licence-ouverte-open-licence/) | Source: Santé publique France, Odissé, dataset *arboviroses-donnees-declaration-obligatoire* |
| Santé publique France annual bulletin 2025 | Published surveillance figures, cited | Santé publique France. Chikungunya, dengue et zika – Bilan de la surveillance renforcée en France hexagonale, 2025. |

If you redistribute these files, keep this attribution. To exclude the ECDC-derived files from your own fork, see the commented block in `.gitignore`. The pipeline then downloads them on first run.
