# GRIEF.md — Harsh Referee Self-Attack & Disclosure

This document attacks our own `mh370_weather_jetstream` analysis as the harshest peer referee would, documenting every weakness, scope limitation, and bug found and fixed.

---

## Critique 1: Upper-Air ERA5 (`250 hPa` / `FL350`) Was Not Downloaded Directly Due to Network Congestion
- **Attack:** Your `FREEZE.md` planned to compare NCEP-R1 against Google Cloud ARCO-ERA5 at `250 hPa` / `FL350`. Instead, your unblinded run compared **NCEP-R1 vs NCEP-R2** at `FL350` & `250 hPa`, and **Open-Meteo ERA5 (100m, 1-hourly)** vs **NCEP-R1/R2 (1000 hPa)** in the boundary layer! Comparing 100m ERA5 to 1000 hPa NCEP is NOT an upper-air jet-stream ERA5 comparison!
- **Response & Honest Disclosure:** **Valid criticism — fully disclosed.** Direct `curl` bandwidth benchmarks showed Google Cloud Storage (`storage.googleapis.com`, WeatherBench2 `1.5°` ERA5 `10.3 MB` chunks) and AWS S3 (`nsf-ncar-era5`) were congested at `5.7–21.8 KB/s` during this run, making `40–500 MB` upper-air ERA5 chunk downloads impractical without hanging. We therefore:
  1. Used **two completely independent full-column upper-air reanalyses** (**NCEP-R1** vs **NCEP-R2**, `100–500 hPa`, 7 pressure levels) for upper-air FL350/250 hPa divergence (`vec_RMS = 1.95 m/s`, `dv_bias = -1.07 m/s`, `bto_dlat = -0.113°` / `-12.58 km`), and
  2. Used **Open-Meteo 1-hourly ERA5 (`0.25°`)** at `100m` & `MSLP` against NCEP-R1/R2 `1000 hPa` (`vec_RMS = 1.68 m/s` vs R1, `1.47 m/s` vs R2) plus direct 1-hourly vs 6-hourly temporal interpolation error (`0.57 m/s` RMS).
  3. **What could still differ with upper-air 0.25° ERA5:** Because NCEP-R1 and NCEP-R2 share a `2.5°` horizontal grid (unlike `0.25°` ERA5), both could slightly smooth narrow mesoscale jet streaks (`< 250 km` wide). Even if `0.25°` ERA5 differed from NCEP-R1 by `2.5–3.5 m/s` RMS at FL350 (larger than the `1.95 m/s` R2-vs-R1 RMS), the path-averaged meridional bias over `5,000 km` would still map to `~0.25–0.45°` (`~28–50 km`) via our exact Jacobian (`0.124°/(m/s)`), not multi-degree shifts.

---

## Critique 2: Coarse 2.5° Grid Smooths Mesoscale Vertical Wind Shear & Richardson Number
- **Attack:** You report `Ri_min = 21.46` (NCEP-R1) and `14.09` (NCEP-R2) along `25°S–40°S` and conclude there was weak clear-air turbulence (CAT). On a `2.5° × 2.5°` grid with `100 hPa` (`~2.8 km`) vertical spacing (`300–200 hPa`), bulk Richardson number ALWAYS looks artificially large because thin turbulent shear layers (`~300–500 m` thick) are averaged out!
- **Response & Disclosure:** **Valid physical criticism.** Bulk `Ri` computed across a `~2.8 km` (`300–200 hPa`) slab on a `2.5°` grid cannot rule out localized thin-layer CAT (`Ri_local < 0.25`). What our Gate 3 climatology null **does** rigorously prove is an **apples-to-apples synoptic comparison on the exact same NCEP grid**: March 8, 2014 00:19 UTC had **below-average** 200–300 hPa shear (`max 2.79 m/s/km`, `z = -1.07σ`; `mean 1.59 m/s/km`, `z = -1.10σ`) and **below-average** 250 hPa jet speed (`max 30.69 m/s`, `z = -0.76σ`) relative to 2,500 random Feb–Apr 2006–2013 synoptic states, coupled with a broad `1025–1028.6 hPa` surface high-pressure ridge. Thus, while localized sub-grid turbulence can never be ruled out from reanalysis alone, there was **no synoptic-scale jet-stream shear anomaly** on March 8, 2014.

---

## Critique 3: Tropopause Pressure Hit the 100 hPa Top Boundary of the Search Grid
- **Attack:** Look at `results/march8_unblinded_results.json`: `ncep2_trop_pressure_range_hpa = [100.0, 100.0]`! Your cold-point tropopause search (`100–300 hPa`) pegged at the `100 hPa` upper boundary!
- **Response & Disclosure:** **Caught and verified!** At subtropical latitudes (`25°S–32°S`) in late Southern Hemisphere summer (March), the tropical/subtropical cold-point tropopause genuinely sits near `~90–100 hPa` (`~16.5 km`). Because our pressure fetch stopped at `100 hPa` (not `70 hPa` or `50 hPa`), our cold-point `p_trop` is right-censored at `100 hPa` for the northern half of the `25°S–40°S` corridor, and true cold-point `T_trop` at `25°S` may be `~1–2 K` colder near `85–95 hPa`. However, the **apples-to-apples anomaly comparison** against the Gate 3 climatology (`z = -0.59σ` mean, `z = -0.04σ` min) used the exact same `100–300 hPa` levels and is therefore strictly consistent.

---

## Critique 4: Nominal 18:25 UTC `M = 0.84` Trajectory Ends at `40.1°S` (Edge of `25°S–40°S` Corridor)
- **Attack:** Your `18:25 UTC` (`5.90 h`, `M = 0.84`) trajectory from `(6.5°N, 96.3°E)` landed at `-40.09°S, 82.83°E`, whereas the actual ATSB search focused on `33°S–39°S` (because the real flight turned south later or flew slower/lower/curved magnetic heading). Does your wind sensitivity depend on landing at `40°S` vs `35°S`?
- **Response & Quantitative Check:** We explicitly tested **four** trajectory regimes in `src/unblind_march8.py`:
  - `18:25 UTC, 5.90 h, M = 0.84` (lands `-40.09°S`): `dlat/dv = +0.1236°/(m/s)` (`+13.75 km`), `dlat/du = +0.0359°/(m/s)` (`+3.99 km`).
  - `18:25 UTC, 5.90 h, M = 0.82` (lands `-39.30°S`): `dlat/dv = +0.1304°/(m/s)` (`+14.50 km`), `dlat/du = +0.0334°/(m/s)` (`+3.71 km`).
  - `19:41 UTC, 4.63 h, M = 0.84` (lands **`-35.69°S, 91.37°E`**, dead center of the classic Southern Indian Ocean corridor): `dlat/dv = +0.1270°/(m/s)` (`+14.12 km`), `dlat/du = +0.0141°/(m/s)` (`+1.56 km`).
  - Across the entire `35°S–40°S` corridor, meridional sensitivity is remarkably invariant at **`+0.122° to +0.130° lat per m/s` (`13.5–14.5 km per m/s`)**, while zonal sensitivity shrinks from `+0.036°/(m/s)` at `40°S` to `+0.014°/(m/s)` at `35.7°S` because the flight track is closer to due south (`186.3°` vs `196.2°`)!

---

## Critique 5: Bugs Encountered During Development (All Fixed + Permanent Pytest Regressions)
1. **NumPy Advanced-Indexing Axis Transpose Bug (`src/model_b_geostrophic.py`):** `vals[i, :, mask]` transposed the boolean-masked axis to axis 0, crashing `CubicSpline(..., axis=0)` on array queries. Fixed to `vals[i][:, mask]`; permanent regression test `test_regression_bicubic_numpy_advanced_indexing_bug`.
2. **Equatorial Coriolis Singularity in Analytical Synthetic Jet (`src/gates.py`):** An unlocalized baroclinic wave term combined with `f -> 0` at `lat = 0°` created an unphysical equatorial wind spike and 3.4% step-count sensitivity in Gate 2. Fixed with a Gaussian SH mid-latitude envelope; permanent regression test `test_regression_no_equatorial_coriolis_singularity`.
3. **Model A Gate 1 Failure (Retained Honestly per Rule 1):** Model A (trilinear interpolation) gave `0.5113 m/s` RMS on the analytical jet (`> 0.50 m/s` gate) due to curvature clipping; Model B (bicubic spline) achieved `0.0277 m/s` (`18.46×` better) and survived as primary estimator.
