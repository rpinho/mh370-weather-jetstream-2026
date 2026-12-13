# FREEZE.md — Pre-Registered Protocol & Gates (BLINDED)

**Date Frozen (UTC):** 2026-12-13  
**Lane:** `mh370_weather_jetstream` (strictly blind, clean-room)  
**Target Window (HELD BLIND UNTIL ALL GATES PASS):** 2014-03-07 18:00 UTC to 2014-03-08 06:00 UTC (focus: 2014-03-07 18:00 UTC – 2014-03-08 01:00 UTC, i.e., March 7/8 night into March 8 morning UTC; note MH370's Southern Indian Ocean flight occurred 2014-03-07 18:25 UTC through 2014-03-08 00:19 UTC, which is 2014-03-08 02:25–08:19 MYT/AWST; we fetch 2014-03-07 18:00 UTC through 2014-03-08 12:00 UTC so both the exact 18:00–01:00 UTC flight window and the full March 8, 2014 00:00–12:00 UTC synoptic evolution are covered without ambiguity).  
**Spatial Domain:** Southern Indian Ocean `lat ∈ [-50°, 10°]`, `lon ∈ [70°, 125°]`; primary 7th-arc corridor `lat ∈ [-40°, -25°]` along the Inmarsat-3F1 00:19 UTC BTO ring (~92°E–106°E).

---

## 1. Raw Data Sources (Public Only)

1. **NCEP/NCAR Reanalysis 1 (R1)** via NOAA PSL OPeNDAP (`https://psl.noaa.gov/thredds/dodsC/Datasets/ncep.reanalysis/pressure/`):
   - Variables: `uwnd` (m/s), `vwnd` (m/s), `air` (K), `hgt` (geopotential meters, gpm).
   - Grid: `2.5° × 2.5°`, 6-hourly (`00, 06, 12, 18 UTC`).
   - Pressure levels: `100, 150, 200, 250, 300, 400, 500 hPa`.
   - Climatology null archive: 10 years (`2004–2013`, strictly pre-2014 out-of-sample) of 6-hourly Southern Indian Ocean fields at `200, 250, 300 hPa` (and `150, 100 hPa` for tropopause) yielding `> 14,000` synoptic timestamps (`>= 3,600` in the late-summer/early-autumn Feb–Apr seasonal window).
2. **NCEP-DOE Reanalysis 2 (R2)** via NOAA PSL OPeNDAP (`https://psl.noaa.gov/thredds/dodsC/Datasets/ncep.reanalysis2/pressure/`):
   - Independent assimilation & forecast model (`2.5° × 2.5°`, 6-hourly, same pressure levels).
3. **ECMWF ERA5 (ARCO-ERA5 Public Zarr)** (`https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3`):
   - High-resolution independent reanalysis: `0.25° × 0.25°`, **1-hourly**, pressure levels `100, 150, 200, 250, 300, 400, 500 hPa`.
   - Variables: `u_component_of_wind`, `v_component_of_wind`, `temperature`, `geopotential` ($\Phi = g_0 Z$, divided by $g_0 = 9.80665\text{ m s}^{-2}$ to obtain gpm).

---

## 2. Three Independent Atmospheric Models

### Model A: Trilinear NCEP Pressure-Level Interpolator (`model_a_trilinear.py`)
- **Interpolation:** 4D multilinear interpolation in `(time, ln(p), lat, lon)` on NCEP-R1 pressure levels (`100–500 hPa`).
- **Diagnostics:**
  - Wind vector $(u, v)$, speed $|\mathbf{V}| = \sqrt{u^2 + v^2}$, direction.
  - Vertical wind shear across `[300, 200] hPa` (bracketing FL350 $\approx 238.4\text{ hPa}$):
    $$S = \frac{\|\mathbf{V}(200\text{ hPa}) - \mathbf{V}(300\text{ hPa})\|}{Z(200\text{ hPa}) - Z(300\text{ hPa})} \quad [\text{m s}^{-1}\text{ km}^{-1}]$$
  - Brunt–Väisälä frequency squared $N^2 = \frac{g_0}{\bar{\theta}} \frac{\Delta \theta}{\Delta Z}$ where $\theta = T (p_0/p)^{R_d/c_p}$ ($p_0 = 1000\text{ hPa}$, $R_d/c_p = 0.2857$), and bulk Richardson number $\text{Ri} = N^2 / (S^2 + \epsilon)$.
  - Cold-point tropopause temperature $T_{\text{trop}}$ and pressure $p_{\text{trop}}$ (minimum $T$ over `100–300 hPa` via quadratic refinement in $\ln p$) plus WMO lapse-rate tropopause ($\Gamma \le 2\text{ K km}^{-1}$).
  - Local speed of sound $a = \sqrt{\gamma R_d T}$ ($\gamma = 1.4, R_d = 287.058\text{ J kg}^{-1}\text{ K}^{-1}$) and Boeing 777 cruise true airspeed $\text{TAS} = M \cdot a$.

### Model B: Bicubic / Spline Geostrophic-Wind & Thermal-Wind Consistency Checker (`model_b_geostrophic.py`)
- **Interpolation:** 2D bicubic B-spline (`RectBivariateSpline`, degree 3 in `lat, lon`) per pressure level, cubic spline in $\ln p$, and cubic Hermite / natural cubic spline in time across 6-hourly steps.
- **Independent Physical Derivation (does not use `uwnd/vwnd` for $\mathbf{V}_g$):**
  - Geostrophic wind from geopotential height $Z$ ($\Phi = g_0 Z$):
    $$u_g = -\frac{g_0}{f R_E} \frac{\partial Z}{\partial \phi}, \qquad v_g = \frac{g_0}{f R_E \cos\phi} \frac{\partial Z}{\partial \lambda}, \qquad f = 2\Omega \sin\phi$$
    with $R_E = 6.371 \times 10^6\text{ m}$, $\Omega = 7.292115 \times 10^{-5}\text{ rad s}^{-1}$. Note $f < 0$ in the Southern Hemisphere ($\phi < 0$).
  - Thermal wind across `[300, 200] hPa` from layer-mean temperature $\bar{T}$:
    $$u_T = u_g(200) - u_g(300) = -\frac{R_d}{f R_E} \ln\!\left(\frac{300}{200}\right) \frac{\partial \bar{T}}{\partial \phi}, \qquad v_T = \frac{R_d}{f R_E \cos\phi} \ln\!\left(\frac{300}{200}\right) \frac{\partial \bar{T}}{\partial \lambda}$$
  - **Consistency diagnostics:**
    - Ageostrophic wind $\mathbf{V}_a = \mathbf{V}_{\text{obs}} - \mathbf{V}_g$ and ageostrophic fraction $\|\mathbf{V}_a\| / \|\mathbf{V}_{\text{obs}}\|$.
    - Thermal-wind residual $\mathbf{R}_T = [\mathbf{V}_{\text{obs}}(200) - \mathbf{V}_{\text{obs}}(300)] - \mathbf{V}_T$ (quantifies baroclinic imbalance / jet-streak ageostrophic circulation).

### Model C: Multi-Reanalysis Divergence (NCEP-R1 vs NCEP-R2 vs ERA5) & BTO/BFO-Shift Uncertainty Propagator (`model_c_propagator.py`)
- **Multi-Reanalysis Comparison:**
  - Bilinearly/conservatively remap ERA5 (`0.25°`, 1-hourly) and NCEP-R2 (`2.5°`, 6-hourly) onto the 7th-arc corridor (`lat ∈ [-40°, -25°]`) and onto the NCEP-R1 grid for exact paired differences:
    - $\Delta u_{\text{ERA5-R1}} = u_{\text{ERA5}} - u_{\text{R1}}$, $\Delta v_{\text{ERA5-R1}} = v_{\text{ERA5}} - v_{\text{R1}}$, $\Delta T_{\text{ERA5-R1}} = T_{\text{ERA5}} - T_{\text{R1}}$, and vector RMS difference $\text{RMSV} = \sqrt{\langle \Delta u^2 + \Delta v^2 \rangle}$.
    - Same for R2 vs R1 and ERA5 vs R2.
  - **6-Hour Temporal Interpolation Error:** Subsample 1-hourly ERA5 to 6-hourly (`00, 06, 12, 18 UTC`), linearly and cubically interpolate to intermediate hours (`01..05, 07..11, 19..23 UTC`), and measure exact RMS and 95th-percentile temporal interpolation error against true hourly ERA5.
- **7th-Arc BTO/BFO Trajectory & Wind-Error Propagator:**
  - **Inmarsat-3F1 7th-Arc Geometry (00:19 UTC):**
    - Sub-satellite point on 2014-03-08 00:19 UTC: $\phi_s = +1.57^\circ$, $\lambda_s = 64.52^\circ\text{E}$, geostationary radius $R_s = 42,164\text{ km}$ (altitude $35,786\text{ km}$ above $R_E = 6,378.137\text{ km}$).
    - 7th-arc BTO slant-range constraint: central angle $\psi_{7\text{th}} = 40.3^\circ$ (slant range $\approx 39,580\text{ km}$, passing through `(-25°S, 100.7°E)`, `(-30°S, 97.6°E)`, `(-35°S, 93.4°E)`, `(-38°S, 90.2°E)` — we verify exact spherical trigonometry).
  - **Flight Integration:**
    - Integrate from $t_0 = \text{18:25 UTC}$ (post-turn south, e.g. `6.5°N, 96.3°E` or 19:41 UTC 2nd-arc entry) to 7th-arc intersection at $t_7 = \text{00:19 UTC}$ ($\Delta t = 5.90\text{ h}$ from 18:25 UTC; also test $\Delta t = 4.63\text{ h}$ from 19:41 UTC) at FL350 ($p = 238.4\text{ hPa}$), constant Mach $M = 0.82$–$0.84$, under two autopilot steering modes:
      1. **Constant True Heading / Magnetic Heading** (where wind pushes the aircraft laterally and longitudinally, shifting both arrival time on the 7th arc and 7th-arc latitude).
      2. **BTO-Constrained Fixed-Time-to-7th-Arc** (solving for the heading that hits the 7th arc at exact $t_7 = \text{00:19 UTC}$ under wind field $\mathbf{V} + \delta\mathbf{V}$, giving exact constrained $\partial\phi_{7\text{th}}/\partial u_{\text{err}}$, $\partial\phi_{7\text{th}}/\partial v_{\text{err}}$, and $\partial\phi_{7\text{th}}/\partial T_{\text{err}}$).
  - **BFO Shift Sensitivity:**
    - L-band uplink frequency $f_0 = 1646.6525\text{ MHz}$, $c = 2.99792458 \times 10^8\text{ m s}^{-1}$.
    - Line-of-sight Doppler shift from ground-velocity perturbation $\delta\mathbf{v}_g$:
      $$\Delta\text{BFO} = \frac{f_0}{c} (\delta\mathbf{v}_g \cdot \hat{\mathbf{e}}_{\text{sat}})$$
      where $\hat{\mathbf{e}}_{\text{sat}}$ is the unit vector from aircraft to Inmarsat-3F1 at the 7th-arc crossing.

---

## 3. Pre-Registered Synthetic Injection & Null Control Gates (MUST PASS BEFORE UNBLINDING)

### Gate 1: Analytical Baroclinic Jet-Stream Injection (Models A & B)
- Construct an exact analytical baroclinic atmosphere on the NCEP `2.5° × 2.5°` grid (`100–500 hPa`):
  - Exact analytical geopotential $Z(\phi, \lambda, p)$, temperature $T(\phi, \lambda, p) = -\frac{g_0}{R_d} \frac{\partial Z}{\partial \ln p}$ (hydrostatic!), and exact geostrophic wind $(u_g, v_g)$.
- **Pass criteria:**
  - Model A trilinear interpolation recovers analytical $(u, v, T)$ at off-grid points to RMS `< 0.5 m/s` (wind) and `< 0.2 K` (temperature).
  - Model B bicubic geostrophic wind recovers analytical $(u_g, v_g)$ across `25°S–40°S` to RMS `< 0.25 m/s` and thermal wind $\mathbf{V}_T$ across `300–200 hPa` to RMS `< 0.25 m/s`.
  - Model B beats Model A in interpolation accuracy on smooth analytical fields (documented explicitly).

### Gate 2: Planted Wind-Error Swarm (`N = 2,500` synthetic flight-track perturbations)
- Inject known synthetic wind perturbations $(\delta u, \delta v) \sim \mathcal{N}(0, \sigma^2)$ with $\sigma \in [1, 15]\text{ m/s}$ and temperature perturbations $\delta T \sim \mathcal{N}(0, 3\text{ K}^2)$ across `N = 2,500` synthetic flight tracks spanning Mach `0.80–0.85`, FL300–FL390, and target latitudes `25°S–40°S`.
- **Pass criteria:**
  - Recovered linear sensitivity slope $\partial\phi_{7\text{th}}/\partial v_{\text{err}}$ and $\partial\phi_{7\text{th}}/\partial u_{\text{err}}$ agrees with finite-difference analytical Jacobian within `< 2%` relative error (`R^2 > 0.995` in small-perturbation regime).
  - Zero-injection null (`delta_u = delta_v = 0`) produces exact `0.000°` latitude shift and `0.000 Hz` BFO shift.
  - BFO shift matches analytical $\frac{f_0}{c} (\delta\mathbf{v}_g \cdot \hat{\mathbf{e}}_{\text{sat}})$ to `< 0.01 Hz`.

### Gate 3: Random-Date Climatology Null Controls (`N = 2,500` random-date draws from 2004–2013)
- Draw `N = 2,500` random synoptic times from 2004–2013 (strictly excluding 2014!) — both seasonal (Feb–Apr, `N = 2,500` with replacement / full seasonal population) and full-year (`N = 2,500`).
- Verify null-calibration: a randomly selected held-out 2013 control date lies within the central 95% null interval (no systematic pipeline bias or sign-flip bug in Southern Hemisphere Coriolis $f < 0$).
- Establish exact null percentiles (`p05, p50, p95, p99`) for jet-stream speed, 200–300 hPa vertical shear, ageostrophic fraction, and tropopause temperature along the 7th arc (`25°S–40°S`).

---

## 4. Unblinding Rule

Only AFTER:
1. This `FREEZE.md` is committed to git,
2. All unit tests and Gates 1–3 pass on synthetic & pre-2014 climatology data,

may the pipeline evaluate and score the 2014-03-07 18:00 UTC – 2014-03-08 06:00 UTC target fields (NCEP-R1, NCEP-R2, ERA5) and report March 8, 2014 wind-error bounds, jet-stream shear anomalies, tropopause temperature, and 7th-arc latitude/BFO sensitivity.
