"""PM2.5 exposure and respiratory mortality across EU member states, 2015-2023.

Version 1.0.0 (semantic versioning, see CHANGELOG.md)

Reads the reused input data from data/raw/, builds a country-year table and
writes it to data/processed/, fits three regressions and writes figures and
model output to results/. At the end it writes SHA-256 checksums of the input
data and the produced CSV to CHECKSUMS.sha256 so that a re-run can be verified.

Run from the repository root:
    python src/analysis.py
"""

import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import statsmodels.formula.api as smf

VERSION = "1.0.0"
ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"

# Parameters
EU27 = ["AT", "BE", "BG", "CY", "CZ", "DE", "DK", "EE", "EL", "ES", "FI", "FR",
        "HR", "HU", "IE", "IT", "LT", "LU", "LV", "MT", "NL", "PL", "PT", "RO",
        "SE", "SI", "SK"]
YEARS = range(2015, 2024)          # overlap of both input datasets
MIN_COVERAGE = 0.75                 # minimum share of valid hours per station-year
COVID_YEARS = {2020, 2021, 2022}    # flagged, not removed

# EEA uses ISO 3166 codes, Eurostat uses EL for Greece
EEA_TO_EUROSTAT = {"GR": "EL"}


def load_pm25() -> pd.DataFrame:
    """Annual PM2.5 per station -> mean per country and year."""
    st = pd.read_parquet(RAW / "20261207_eea-zenodo_station-annual_2015-2023.parquet",
                         columns=["Air.Quality.Station.EoI.Code", "Countrycode",
                                  "year", "PM2.5", "cov.year.PM2.5"])
    st = st.rename(columns={"Air.Quality.Station.EoI.Code": "station",
                            "Countrycode": "country", "PM2.5": "pm25",
                            "cov.year.PM2.5": "coverage"})
    st["country"] = st["country"].replace(EEA_TO_EUROSTAT)
    st["year"] = st["year"].astype(int)
    st = st[st["country"].isin(EU27) & st["year"].isin(YEARS)]
    st = st[st["pm25"].notna() & (st["coverage"] >= MIN_COVERAGE)]
    return (st.groupby(["country", "year"])
              .agg(pm25_mean_ugm3=("pm25", "mean"),
                   pm25_median_ugm3=("pm25", "median"),
                   n_stations=("station", "nunique"))
              .reset_index())


def load_mortality() -> pd.DataFrame:
    """Eurostat JSON-stat -> standardised respiratory death rate per country and year."""
    js = json.loads((RAW / "20261207_eurostat_hlth-cd-asdr2_respiratory.json").read_text())
    geo = js["dimension"]["geo"]["category"]["index"]
    time = js["dimension"]["time"]["category"]["index"]
    n_time = len(time)
    geo_by_pos = {v: k for k, v in geo.items()}
    time_by_pos = {v: k for k, v in time.items()}
    rows = []
    for idx, val in js["value"].items():
        i = int(idx)
        rows.append({"country": geo_by_pos[i // n_time],
                     "year": int(time_by_pos[i % n_time]),
                     "resp_death_rate_per_100k": val})
    df = pd.DataFrame(rows)
    return df[df["country"].isin(EU27) & df["year"].isin(YEARS)]


def main() -> None:
    PROCESSED.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)

    table = load_mortality().merge(load_pm25(), on=["country", "year"], how="outer")
    table["covid_period"] = table["year"].isin(COVID_YEARS)
    table = table.sort_values(["country", "year"])[
        ["country", "year", "pm25_mean_ugm3", "pm25_median_ugm3", "n_stations",
         "resp_death_rate_per_100k", "covid_period"]]
    table.to_csv(PROCESSED / "pm25_respiratory_mortality_eu27_2015-2023.csv",
                 index=False, float_format="%.3f")

    complete = table.dropna(subset=["pm25_mean_ugm3", "resp_death_rate_per_100k"])
    all_years = smf.ols("resp_death_rate_per_100k ~ pm25_mean_ugm3 + C(year)",
                        data=complete).fit()
    pre_covid = smf.ols("resp_death_rate_per_100k ~ pm25_mean_ugm3 + C(year)",
                        data=complete[~complete["covid_period"]]).fit()
    covid_only = smf.ols("resp_death_rate_per_100k ~ pm25_mean_ugm3 + C(year)",
                         data=complete[complete["covid_period"]]).fit()

    comparison = pd.DataFrame([
        {"subset": name, "n_country_years": int(m.nobs),
         "slope_deaths_per_100k_per_ugm3": m.params["pm25_mean_ugm3"],
         "ci95_low": m.conf_int().loc["pm25_mean_ugm3", 0],
         "ci95_high": m.conf_int().loc["pm25_mean_ugm3", 1],
         "p_value": m.pvalues["pm25_mean_ugm3"]}
        for name, m in [("all years 2015-2023", all_years),
                        ("excluding 2020-2022", pre_covid),
                        ("only 2020-2022", covid_only)]])
    comparison.to_csv(RESULTS / "covid_comparison.csv", index=False, float_format="%.4f")

    fig, ax = plt.subplots(figsize=(7, 4))
    ypos = range(len(comparison))[::-1]
    ax.errorbar(comparison["slope_deaths_per_100k_per_ugm3"], list(ypos),
                xerr=[comparison["slope_deaths_per_100k_per_ugm3"] - comparison["ci95_low"],
                      comparison["ci95_high"] - comparison["slope_deaths_per_100k_per_ugm3"]],
                fmt="o", capsize=4, color="black")
    ax.axvline(0, color="grey", lw=0.8, ls="--")
    ax.set_yticks(list(ypos))
    ax.set_yticklabels([f"{s} (n={n})" for s, n in
                        zip(comparison["subset"], comparison["n_country_years"])])
    ax.set_xlabel("Change in respiratory death rate per +1 µg/m³ PM2.5\n(per 100 000, with 95 % CI, controlled for year)")
    ax.set_title("Effect estimate with and without the COVID-19 years")
    fig.tight_layout()
    fig.savefig(RESULTS / "covid_comparison.png", dpi=200)

    with open(RESULTS / "regression_summary.txt", "w") as f:
        f.write("Model: resp_death_rate_per_100k ~ pm25_mean_ugm3 + C(year)\n")
        f.write(f"Country-year rows in table: {len(table)}\n")
        f.write(f"Rows with both values (used): {len(complete)}\n\n")
        f.write("=== All years 2015-2023 ===\n")
        f.write(all_years.summary().as_text())
        f.write("\n\n=== Excluding 2020-2022 (COVID-19 period) ===\n")
        f.write(pre_covid.summary().as_text())
        f.write("\n\n=== Only 2020-2022 (COVID-19 period) ===\n")
        f.write(covid_only.summary().as_text())

    fig, ax = plt.subplots(figsize=(7, 5))
    for flag, grp in complete.groupby("covid_period"):
        ax.scatter(grp["pm25_mean_ugm3"], grp["resp_death_rate_per_100k"],
                   s=18, alpha=0.7,
                   label="2020-2022" if flag else "2015-2019, 2023")
    ax.set_xlabel("Mean annual PM2.5 at monitoring stations (µg/m³)")
    ax.set_ylabel("Standardised respiratory death rate (per 100 000)")
    ax.set_title("EU-27 member states, 2015-2023 (one point per country-year)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(RESULTS / "scatter_pm25_vs_respiratory_mortality.png", dpi=200)

    means = (complete.groupby("country")[["pm25_mean_ugm3", "resp_death_rate_per_100k"]]
             .mean().sort_values("pm25_mean_ugm3"))
    fig, ax1 = plt.subplots(figsize=(10, 5))
    ax1.bar(means.index, means["pm25_mean_ugm3"], color="tab:grey")
    ax1.set_ylabel("Mean PM2.5 2015-2023 (µg/m³)")
    ax2 = ax1.twinx()
    ax2.plot(means.index, means["resp_death_rate_per_100k"], "o", color="tab:red")
    ax2.set_ylabel("Mean respiratory death rate (per 100 000)", color="tab:red")
    ax1.set_title("Country means 2015-2023, sorted by PM2.5")
    fig.tight_layout()
    fig.savefig(RESULTS / "country_means_pm25_and_mortality.png", dpi=200)

    write_checksums()


def write_checksums() -> None:
    """Fixity information: SHA-256 of the input data and the produced CSV.

    Figures and the regression summary are left out because they embed run
    metadata (e.g. the statsmodels run date) and change bytewise on every run.
    """
    files = sorted(list(RAW.glob("*")) + list(PROCESSED.glob("*.csv")))
    lines = []
    for p in files:
        digest = hashlib.sha256(p.read_bytes()).hexdigest()
        lines.append(f"{digest}  {p.relative_to(ROOT).as_posix()}")
    (ROOT / "CHECKSUMS.sha256").write_text(
        f"# SHA-256 checksums, version {VERSION}; verify with: sha256sum -c CHECKSUMS.sha256\n"
        + "\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
