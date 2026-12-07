# Fine Particulate Matter and Respiratory Mortality across EU Member States, 2015–2023

Version: 1.0.0 (first release, 2026-12-07; see `CHANGELOG.md`)
Author: Antonio Torres, TU Wien, Biomedical Engineering
ORCID iD: https://orcid.org/0009-0008-2728-111X
Context: data management exercise of 058.005 Introduction to Research Data Management, WS2026

## 1. Overview

This dataset and code answer the question whether EU member states with higher measured fine particulate matter (PM2.5) concentrations also have higher age-standardised death rates from respiratory diseases. One observation is one country in one year: 27 EU member states × 9 years = 243 country-years. Two external datasets are reused, transformed and merged; the experiment produces a merged table in CSV format and the results of a regression analysis.

## 2. Folder structure and naming convention

```
pm25-respiratory-eu/
├── README.md               documentation (this file)
├── CHANGELOG.md            nature and significance of changes per version
├── CHECKSUMS.sha256        fixity information for input data and produced CSV
├── LICENSE-CODE            MIT, applies to src/
├── LICENSE-DATA            CC BY 4.0, applies to data/processed/ and results/
├── requirements.txt        Python packages needed to run the code
├── src/
│   └── analysis.py         complete processing pipeline
├── data/
│   ├── raw/                reused input data, unchanged copies of the sources
│   └── processed/          produced data
└── results/                regression output and figures
```

Naming convention:
- Reused input files: `[YYYYMMDD]_[source]_[content].[ext]`, where the date is the download date, e.g. `20261207_eurostat_hlth-cd-asdr2_respiratory.json`.
- Produced files: `[content]_[scope]_[period].[ext]`, e.g. `pm25_respiratory_mortality_eu27_2015-2023.csv`.
- Lowercase only, underscores separate the parts of a name, hyphens join words within a part and year ranges.

## 3. Reused data (input)

| File in `data/raw/` | Source and persistent identifier | Licence | Downloaded |
|---|---|---|---|
| `20261207_eea-zenodo_station-annual_2015-2023.parquet` | "EEA Air Quality In-Situ Measurement Station Data", version 3, Zenodo, DOI 10.5281/zenodo.17085064. Annual station aggregates of NO2, O3, SO2, PM10 and PM2.5 in µg/m³, derived from the European Environment Agency's up-to-date air quality station measurements | CC BY 4.0 | 2026-12-07 |
| `20261207_eea-zenodo_station-metadata.parquet` | Station metadata table from the same Zenodo record (station code, country, station type and area, coordinates) | CC BY 4.0 | 2026-12-07 |
| `20261207_eurostat_hlth-cd-asdr2_respiratory.json` | Eurostat, "Causes of death – standardised death rate by NUTS 2 region of residence", dataset code hlth_cd_asdr2, filtered to ICD-10 chapter J (diseases of the respiratory system), both sexes, all ages, unit rate; JSON-stat format, retrieved via the Eurostat dissemination API | CC BY 4.0 (Eurostat reuse policy) | 2026-12-07 |

Both licences allow reuse and redistribution with attribution, which is why the raw files are included here unchanged.

Provenance note: the air quality data was originally planned to be downloaded directly from the EEA Air Quality Download Service. On 2026-12-07 the EEA online services showed a temporary disruption page, so the value-added copy on Zenodo was used instead. It is derived from the same EEA data, but covers 2015–2023 only, which set the study period.

Download commands:

```
curl -L -o data/raw/20261207_eea-zenodo_station-annual_2015-2023.parquet "https://zenodo.org/api/records/17085064/files/airquality.no2.o3.so2.pm10.pm2p5_4.annual_pnt_20150101_20231231_eu_epsg.3035_v20240718.parquet/content"
curl -L -o data/raw/20261207_eea-zenodo_station-metadata.parquet "https://zenodo.org/api/records/17085064/files/EEA_stations_meta_table.parquet/content"
curl -L -o data/raw/20261207_eurostat_hlth-cd-asdr2_respiratory.json "https://ec.europa.eu/eurostat/api/dissemination/statistics/1.0/data/hlth_cd_asdr2?format=JSON&lang=en&icd10=J&sex=T&age=TOTAL&unit=RT"
```

## 4. Processing (`src/analysis.py`)

1. Station data: keep stations in the EU-27 and the years 2015–2023 (the overlap of both sources); keep station-years that have a PM2.5 value with at least 75 % valid hours (`cov.year.PM2.5 >= 0.75`).
2. Recode the country code `GR` (EEA, ISO 3166) to `EL` (Eurostat) for Greece.
3. Aggregate to one value per country and year: mean and median of the station annual means, and the number of stations.
4. Extract the respiratory death rate per country and year from the Eurostat JSON-stat file.
5. Merge both by country code and year with an outer join, so that no country-year is dropped, and flag 2020–2022 as the COVID-19 period.
6. Sort the table by country and year (stable, reproducible order).
7. Fit an ordinary least squares regression `resp_death_rate_per_100k ~ pm25_mean_ugm3 + C(year)` three times: on all country-years with both values, without 2020–2022, and on 2020–2022 only.
8. Write the merged table, the regression output, the figures and the checksums.

## 5. Produced data (output)

`data/processed/pm25_respiratory_mortality_eu27_2015-2023.csv`: UTF-8, comma-separated, one header row, 243 rows.

| Column | Unit | Description |
|---|---|---|
| `country` | – | Two-letter Eurostat country code (EL = Greece) |
| `year` | – | Calendar year |
| `pm25_mean_ugm3` | µg/m³ | Mean of the annual PM2.5 means of all stations in the country that meet the coverage criterion; empty if none does |
| `pm25_median_ugm3` | µg/m³ | Median of the same station values |
| `n_stations` | count | Number of stations used for the country-year |
| `resp_death_rate_per_100k` | deaths per 100 000 inhabitants | Age-standardised death rate, ICD-10 J00–J99, both sexes, all ages |
| `covid_period` | boolean | True for 2020–2022 |

Results in `results/`:
- `regression_summary.txt`: full statsmodels output of all three models
- `covid_comparison.csv`, `covid_comparison.png`: PM2.5 coefficient, 95 % confidence interval and p-value per subset
- `scatter_pm25_vs_respiratory_mortality.png`: one point per country-year
- `country_means_pm25_and_mortality.png`: 2015–2023 mean per country

Main result: over all years the coefficient is 1.10 deaths per 100 000 per µg/m³ (p = 0.020, n = 154). Without 2020–2022 it is 0.58 (p = 0.29, n = 99); for 2020–2022 alone it is 2.54 (p = 0.007, n = 55). The association is therefore carried by the COVID-19 years.

## 6. FAIR self-assessment

| Principle | How it is addressed |
|---|---|
| F1 persistent identifier | The dataset receives a DOI from the TU Wien Research Data repository; the reused data is referenced by DOI (Zenodo) and dataset code (Eurostat); the author is identified by ORCID iD |
| F2 rich metadata | Repository metadata (DataCite schema) plus this README with sources, processing and a data dictionary |
| F3 identifier in metadata | The repository landing page and metadata carry the DOI |
| F4 searchable resource | Published in the TU Wien Research Data repository, which is indexed and searchable |
| A1 standard protocol | Data and metadata are retrievable over HTTPS, an open and free protocol |
| A2 metadata stays available | The repository keeps the metadata (tombstone page) even if files are removed |
| I1 formal language | CSV with a documented data dictionary, JSON-stat and Parquet for inputs, Python code |
| I2 vocabularies | ISO 3166 / Eurostat country codes, ICD-10 codes for causes of death |
| I3 qualified references | The repository record links to the reused datasets ("is derived from") by DOI and URL |
| R1.1 licence | CC BY 4.0 for data, MIT for code, stated in licence files and in the repository |
| R1.2 provenance | Sources, download dates, download commands, processing steps and the change of data source are documented here |
| R1.3 community standards | Common formats and codes; no discipline-specific metadata standard exists for this kind of country-level table, so the README documents all units and labels |

5-star rating of the produced CSV: three stars. It is on the web under an open licence (1), structured (2) and in a non-proprietary format (3). It does not use URIs for its entities or link to other data, which would be required for stars 4 and 5.

## 7. Versioning and fixity

Versions follow semantic versioning (MAJOR.MINOR.PATCH). Every release is described in `CHANGELOG.md` with the nature and significance of the changes. A change to the data files creates a new version with a new DOI in the repository; a correction of metadata only does not.

`CHECKSUMS.sha256` holds SHA-256 checksums of the input data and the produced CSV. After re-running the script, `sha256sum -c CHECKSUMS.sha256` verifies that the same result was obtained. The figures and `regression_summary.txt` are not included because they contain run metadata such as the run date.

## 8. Known limitations

- PM2.5 is missing for 89 of the 243 country-years because the source has no PM2.5 station-year with sufficient coverage there (e.g. Cyprus and Estonia in all years, Bulgaria in all years except 2023). These rows remain in the table with empty PM2.5 fields and are excluded from the regressions only.
- Some country-years are based on very few stations (see `n_stations`), so their means are less representative.
- The source dataset gap-fills sparse PM2.5 series from PM10 (Horálek et al., 2023), as described in the Zenodo record.
- A station mean is not a population-weighted exposure, and confounders such as smoking prevalence are not part of the data.

## 9. How to run

Python 3.10 or newer.

```
pip install -r requirements.txt
python src/analysis.py
sha256sum -c CHECKSUMS.sha256
```

The script reads only `data/raw/` and overwrites `data/processed/`, `results/` and `CHECKSUMS.sha256`.

## 10. Licences

- Code (`src/`): MIT, see `LICENSE-CODE`
- Produced data, figures and results (`data/processed/`, `results/`): CC BY 4.0, see `LICENSE-DATA`
- Reused input data (`data/raw/`): redistributed under their original CC BY 4.0 licences; cite the sources in section 3

## 11. How to cite

Torres, A. (2026). Fine Particulate Matter and Respiratory Mortality across EU Member States, 2015–2023 (Version 1.0.0) [Data set and code]. TU Wien. DOI: assigned by the TU Wien Research Data repository on publication.
