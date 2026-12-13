# LAUNCH_FACTS.md — MH370 Atmospheric Reanalysis & 7th-Arc Wind-Sensitivity Study (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-weather-jetstream-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25164820 (Concept DOI: `10.5281/zenodo.25164819`; Record: https://zenodo.org/records/25164820)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1 `VERDICT: ACCEPT`) performed by AI agents; numbers reproduced to `<= 1e-12` from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R1 **`VERDICT: ACCEPT`** (`10/10` pytest passed, fresh-clone exact-match `<= 1e-12`, 4× step-size convergence `< 0.01%`, independent ECEF range-rate BFO check `< 5e-6 Hz` — see [`REFEREE_R1.md`](REFEREE_R1.md)).
- **License:** CC-BY-4.0 (`LICENSE`).

## Verified R1 Headline Numbers (Reproduced to `<= 1e-12`)

### 1. Primary Data Sources & Scope Disclosure
- **Upper-Air Reanalyses (`100–500 hPa`, 7 pressure levels, 6-hourly, `2.5°`):** NOAA PSL NCEP/NCAR Reanalysis 1 (**NCEP-R1**) and NCEP-DOE Reanalysis 2 (**NCEP-R2**) for `2014-03-07 18:00 UTC` to `2014-03-08 01:00 UTC`, plus NCEP-R1 pre-2014 Feb–Apr climatology (`2006–2013`, `2,856` synoptic times).
- **Boundary-Layer & Surface Reference (`0.25°`, 1-hourly):** Open-Meteo ERA5 (`100 m` wind and MSLP) along the 7th arc (`25°S–40°S`).
- **Explicit Scope Disclosure:** Upper-air FL350 / 250 hPa divergence is **NCEP-R2 vs NCEP-R1** (upper-air ARCO-ERA5 chunks could not be downloaded due to GCS/AWS bandwidth throttling at `5.7–21.8 KB/s`). Open-Meteo ERA5 (`100 m`, 1-hourly) vs NCEP (`1000 hPa`) is strictly a boundary-layer comparison (see [`GRIEF.md`](GRIEF.md) Critique 1).

### 2. Pre-Unblinding Gates (`results/gates_summary.json`, committed pre-unblinding)
- **Gate 1 (Analytical Baroclinic Jet Injection):** **PASS (Model B wins).** Model B bicubic achieved `0.0277 m/s` wind RMS, `0.0376 m/s` geostrophic RMS, `0.000156 m/s` thermal-wind RMS — beating Model A trilinear (`0.5113 m/s`, curvature clipping) by **`18.46×`**.
- **Gate 2 (`N = 2,500` Synthetic Flight-Track Perturbations):** **PASS.** Zero-injection shift `0.000°` / `0.000 Hz`; OLS recovered analytical Jacobian within `1.18%` (`u`) and `0.71%` (`v`), `R² = 0.9980`.
- **Gate 3 (`N = 2,500` Pre-2014 Climatology Null Controls, 2006–2013 Feb–Apr):** **PASS.** 250 hPa jet max median `37.40 m/s` (`p95 = 54.07 m/s`), 200–300 hPa shear max median `4.11 m/s/km` (`p95 = 6.83 m/s/km`), tropopause mean `205.28 K`; held-out `2013-03-08 00Z` control at `15.72nd` percentile.

### 3. Unblinded March 8, 2014 Results (`results/march8_unblinded_results.json`)
- **FL350 BTO-Constrained 7th-Arc Sensitivity (`18:25Z, 5.90h, M=0.84`, NCEP-R1):**
  - Meridional wind sensitivity: **`dv = +13.75 km/(m/s)`** (`+0.1236°/(m/s)`)
  - Zonal wind sensitivity: **`du = +3.99 km/(m/s)`** (`+0.0359°/(m/s)`)
  - Temperature sensitivity: **`dT = -7.98 km/K`** (`-0.0718°/K`)
  - Direct BFO sensitivity: **`-1.92 Hz/(m/s)`** (`du`), **`+3.86 Hz/(m/s)`** (`dv`)
  - Across all four tested regimes (`35.7°S–40.2°S`), meridional sensitivity stays within **`+13.53 to +14.50 km/(m/s)`** (`+0.1217° to +0.1304°/(m/s)`).
- **Direct Reanalysis-Swap & Error Budget:**
  - Direct NCEP-R2 minus NCEP-R1 swap: **`-12.58 km` southward** (`-0.113°`); mid-corridor `19:41Z` check `-12.30 km` (`-0.1106°`); bicubic minus trilinear `+3.33 km` (`+0.030°`).
  - FL350 NCEP-R2 minus NCEP-R1 divergence: `du_bias = +0.27 m/s`, `dv_bias = -1.07 m/s`, **`vec_RMS = 1.95 m/s`** (`p95 = 3.02 m/s`, `max = 3.35 m/s`); `temp_bias = +0.25 K`, `temp_RMS = 0.37 K`.
  - 100 m / 1000 hPa Open-Meteo ERA5 divergence: `vec_RMS = 1.68 m/s` vs NCEP-R1, `1.47 m/s` vs NCEP-R2.
  - 6-hour temporal interpolation error: `0.57 m/s` RMS (direct 1-hr vs 6-hr ERA5 100 m); `1.03 m/s` RMS (FL350 Richardson 12h→6h).
  - **Dominant atmospheric error:** A **`~1.5–2.5 m/s`** synoptic wind bias translates to **`±21–34 km`** along the 7th arc, dominating atmospheric 7th-arc error over interpolation choice (`+3.3 km`) and 6-hour temporal sampling.
- **Synoptic State at `00:19 UTC` (Benign Weather):**
  - 250 hPa jet core max: **`30.69 m/s`** (NCEP-R1, **`z = -0.76σ`**) / `31.01 m/s` (NCEP-R2) at `30.0°S`.
  - 200–300 hPa vertical wind shear max: **`2.79 m/s/km`** (NCEP-R1, **`z = -1.07σ`**) / `3.46 m/s/km` (NCEP-R2); min bulk `Ri = 21.46` (R1) / `14.09` (R2).
  - Tropopause cold point (`100–300 hPa`): mean `204.11 K` (`-69.04°C`, `z = -0.59σ`), min `198.74 K` (`z = -0.04σ`).
  - Surface synoptics (Open-Meteo 1-hr ERA5): broad subtropical high-pressure ridge **`1025.3–1028.6 hPa`** (`1025–1029 hPa`) across `30°S–40°S`, 100 m winds `6.9–9.3 m/s` — no synoptic storm or jet-stream shear anomaly.
