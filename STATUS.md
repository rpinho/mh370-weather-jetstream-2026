# STATUS.md — mh370_weather_jetstream (Strict Blind Clean-Room Lane)

**Last Updated (UTC):** 2026-12-13 18:03Z  
**Status:** COMPLETE — ALL GATES PASSED, UNBLINDED, AUDITED (`ASSUMPTIONS.md`, `GRIEF.md`), FRESH-CLONE VERIFIED (`100% EXACT MATCH <= 1e-12` at commit `6d8a6eb`)

---

## 1. Pre-Unblinding Gates (Committed at `b32c88c` BEFORE Unblinding)

- **Gate 1 (Analytical Baroclinic Jet Injection):** **PASS (Model B wins).** Model B bicubic achieved `0.0277 m/s` wind RMS, `0.0376 m/s` geostrophic RMS, `0.000156 m/s` thermal-wind RMS — beating Model A trilinear (`0.5113 m/s`, which lost due to jet-core curvature clipping) by **18.46×**.
- **Gate 2 (`N = 2,500` Synthetic Flight-Track Perturbations):** **PASS.** Zero-injection shift `0.000°` / `0.000 Hz`; OLS recovered analytical Jacobian within `1.18%` (`u`) and `0.71%` (`v`), `R² = 0.9980`.
- **Gate 3 (`N = 2,500` Pre-2014 Climatology Null Controls, 2006–2013 Feb–Apr, `2,856` synoptic times):** **PASS.** 250 hPa jet max median `37.40 m/s` (`p95 = 54.07 m/s`), 200–300 hPa shear max median `4.11 m/s/km` (`p95 = 6.83 m/s/km`), tropopause mean `205.28 K`; held-out `2013-03-08 00Z` control at `15.72nd` percentile.
- **Raw NCEP Consistency Check:** `2,875 / 2,875` matched grid points with archived raw NCEP 250 hPa `{u,v}wnd.nc` files gave **`max_abs_du = 0.0 m/s, max_abs_dv = 0.0 m/s`**.

---

## 2. Unblinded March 8, 2014 Results (`18:00–01:00 UTC`, 7th Arc `25°S–40°S`)

### Synoptic State & Climatology Anomaly (`00:19 UTC`)
- **250 hPa Jet Core:** Max **`30.69 m/s`** (NCEP-R1, `z = -0.76σ`) / **`31.01 m/s`** (NCEP-R2) at `30.0°S`; mean across `25°S–40°S` is `24.24 m/s` (`z = -0.005σ`).
- **200–300 hPa Vertical Wind Shear:** Max **`2.79 m/s/km`** (NCEP-R1, `z = -1.07σ`) / **`3.46 m/s/km`** (NCEP-R2); mean `1.59 m/s/km` (`z = -1.10σ`); min bulk `Ri = 21.46` (NCEP-R1) / `14.09` (NCEP-R2).
- **Tropopause Temperature (`100–300 hPa` cold point):** Mean **`204.11 K`** (`-69.04°C`, `z = -0.59σ`), min **`198.74 K`** (`z = -0.04σ`).
- **Surface Synoptics (Open-Meteo 1-hr ERA5):** Broad subtropical high-pressure ridge `1025.3–1028.6 hPa` from `30°S–40°S`, 100m winds `6.9–9.3 m/s` (benign weather, no synoptic storm/shear anomaly).
- **Model B Geostrophic Balance:** Mean ageostrophic wind `2.03 m/s` (`9.0%`, NCEP-R1) / `1.63 m/s` (`8.3%`, NCEP-R2); geostrophic thermal-wind residual `0.72 m/s` RMS.

### Multi-Reanalysis Divergence (`25°S–40°S`, `18:00–01:00 UTC`)
- **FL350 (`238.42 hPa`) NCEP-R2 minus NCEP-R1 (Bicubic):** `du_bias = +0.27 m/s`, `dv_bias = -1.07 m/s`, **`vec_RMS = 1.95 m/s`**, `p95 = 3.02 m/s`, `max = 3.35 m/s`; `temp_bias = +0.25 K`, `temp_RMS = 0.37 K`.
- **100m/1000 hPa Open-Meteo ERA5 minus NCEP-R1:** `du_bias = +0.22 m/s`, `dv_bias = +0.64 m/s`, **`vec_RMS = 1.68 m/s`**, `p95 = 2.79 m/s`.
- **100m/1000 hPa Open-Meteo ERA5 minus NCEP-R2:** `du_bias = +0.26 m/s`, `dv_bias = -0.07 m/s`, **`vec_RMS = 1.47 m/s`**, `p95 = 2.52 m/s`.
- **6-Hour Temporal Interpolation Error:** Direct 1-hr vs 6-hr Open-Meteo ERA5 100m = **`0.57 m/s`** RMS (`p95 = 1.07 m/s`); FL350 Richardson 12h→6h estimate = **`1.03 m/s`** RMS.

### Wind-Error → 7th-Arc Latitude & BFO Sensitivity (BTO-Constrained)
| Regime | $\partial\phi_{7\text{th}}/\partial v$ (meridional) | $\partial\phi_{7\text{th}}/\partial u$ (zonal) | $\partial\phi_{7\text{th}}/\partial T$ | Direct BFO ($\delta u, \delta v$) |
|---|---:|---:|---:|---:|
| `18:25Z, 5.90h, M=0.84` (NCEP-R1, `-40.09°S`) | **`+0.1236°/(m/s)`** (`+13.75 km`) | **`+0.0359°/(m/s)`** (`+3.99 km`) | `-0.0718°/K` | `-1.92, +3.86 Hz/(m/s)` |
| `18:25Z, 5.90h, M=0.82` (NCEP-R1, `-39.30°S`) | **`+0.1304°/(m/s)`** (`+14.50 km`) | **`+0.0334°/(m/s)`** (`+3.71 km`) | `-0.0732°/K` | `-2.12, +3.76 Hz/(m/s)` |
| `18:25Z, 5.90h, M=0.84` (NCEP-R2, `-40.21°S`) | **`+0.1217°/(m/s)`** (`+13.53 km`) | **`+0.0356°/(m/s)`** (`+3.96 km`) | `-0.0707°/K` | `-1.89, +3.88 Hz/(m/s)` |
| `19:41Z, 4.63h, M=0.84` (NCEP-R1, `-35.69°S`) | **`+0.1270°/(m/s)`** (`+14.12 km`) | **`+0.0141°/(m/s)`** (`+1.56 km`) | `-0.0712°/K` | `-2.76, +3.31 Hz/(m/s)` |

- **Direct Reanalysis-Swap 7th-Arc Shift (NCEP-R2 minus NCEP-R1):** **`-0.113°` (`-12.58 km` southward)**; bicubic minus trilinear shift = `+0.030°` (`+3.33 km`).
