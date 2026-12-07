# Changelog

All releases of this dataset and code. Versions follow semantic versioning (MAJOR.MINOR.PATCH).

## 1.0.0 – 2026-12-07

First release.

- Reused data: EEA-derived annual station aggregates (Zenodo, DOI 10.5281/zenodo.17085064, version 3) and Eurostat hlth_cd_asdr2, both downloaded on 2026-12-07.
- Produced data: `data/processed/pm25_respiratory_mortality_eu27_2015-2023.csv` (243 country-years).
- Analysis: three regressions (all years, without 2020–2022, 2020–2022 only) and five result files in results/.
- Deviation from the original plan: the study period is 2015–2023 instead of 2013–2022, and the air quality data comes from the Zenodo copy instead of the EEA download service, which was unavailable on the download date.
