# ASSUMPTIONS.md — Explicit Audit of Every Implicit Assumption

Every implicit physical, numerical, and statistical assumption in `mh370_weather_jetstream` is listed below and either **proven** mathematically/numerically or confronted with a **concrete counterexample** from our codebase (`src/gates.py`, `src/assumptions_audit.py`, `src/unblind_march8.py`).

---

## Assumption 1: 6-Hour Temporal Interpolation Error Is Negligible
- **Verdict:** **DISPROVEN IN GENERAL (CONCRETE COUNTEREXAMPLE); QUANTIFIED AS ~0.6–1.0 m/s ON MARCH 8, 2014.**
- **Concrete Counterexample (`src/assumptions_audit.py`):** A realistic Southern Ocean baroclinic jet streak (`amplitude = 15.0 m/s`, half-width `600 km`) propagating eastward at phase speed `c_x = 22.0 m/s` passing a point at the exact 3-hour midpoint between 6-hourly NCEP analyses suffers **`-2.18 m/s`** midpoint peak-clipping error under 6-hour linear interpolation (`12.82 m/s` interpolated vs `15.00 m/s` true).
- **Direct Measurement on March 8, 2014 (`18:00–01:00 UTC`, `25°S–40°S`):**
  - Direct 1-hourly vs 6-hourly **Open-Meteo ERA5 (100m)** across all 16 7th-arc points at intermediate hours (`19, 20, 21, 22, 23, 25 UTC`): **`0.573 m/s`** vector RMS (`p95 = 1.069 m/s`) for linear interpolation; **`0.571 m/s`** vector RMS (`p95 = 1.025 m/s`) for cubic spline interpolation.
  - Upper-air **FL350 (NCEP-R2)** 12-hour midpoint error is `4.118 m/s` vector RMS; by Richardson $O(\Delta t^2)$ scaling ($\times 1/4$), the 6-hour midpoint error at FL350 is **`1.029 m/s`** vector RMS (consistent with the `0.982 m/s` RMS difference between 6-hour cubic and linear temporal interpolation at FL350).
- **Consequence:** 6-hour temporal interpolation is non-zero (`~1.0 m/s` pointwise at FL350), though partially zero-mean along a 5.9-hour flight crossing multiple synoptic phases.

---

## Assumption 2: Sub-Grid Turbulence & Inertia-Gravity Waves Significantly Shift 7th-Arc Latitude
- **Verdict:** **DISPROVEN FOR UNCORRELATED MESOSCALE WAVES (PROVEN BY $\sqrt{2 L_c / D}$ AVERAGING LAW); ONLY SYNOPTIC-SCALE BIASES DOMINATE.**
- **Mathematical & Numerical Proof (`src/assumptions_audit.py`, `N = 2,000` Ornstein–Uhlenbeck tracks over $D = 5,200\text{ km}$):**
  For a zero-mean stationary wind perturbation with pointwise standard deviation $\sigma$ and spatial correlation length $L_c$, the path-averaged wind error standard deviation obeys:
  $$\sigma_{\text{path}} = \sigma \sqrt{\frac{2 L_c}{D}\left[1 - \frac{L_c}{D}\left(1 - e^{-D/L_c}\right)\right]}$$
  Verified numerically over `N = 2,000` simulated tracks with $\sigma = 5.0\text{ m/s}$:
  | Regime | $L_c$ (km) | Empirical $\sigma_{\text{path}}$ (m/s) | Analytical $\sigma_{\text{path}}$ (m/s) | Attenuation |
  |---|---:|---:|---:|---:|
  | Clear-air turbulence | `10` | `0.358` | `0.310` | `7.2%` |
  | Inertia-gravity waves | `100` | `1.007` | `0.971` | `20.1%` |
  | Mesoscale jet-streak error | `500` | `2.033` | `2.085` | `40.7%` |
  | Synoptic-scale bias | `2,000` | `3.553` | `3.519` | `71.1%` |
- **Physical Check on March 8, 2014:** Minimum bulk Richardson number along `25°S–40°S` at FL350 is **`Ri = 21.46`** (NCEP-R1) / **`14.09`** (NCEP-R2) — far above the Kelvin–Helmholtz instability threshold (`Ri < 0.25–1.0`), indicating weak shear turbulence. Even a `5 m/s` gravity-wave field (`L_c = 100 km`) averages down to `~1.0 m/s` (`~0.12°` latitude), whereas a `2 m/s` persistent synoptic bias does not average down.

---

## Assumption 3: NCEP Reanalysis 1 Has Negligible Systematic Bias vs Independent Reanalyses (NCEP-R2 & ERA5)
- **Verdict:** **DISPROVEN — MEASURABLE ~1.07 m/s MERIDIONAL BIAS AT FL350 & ~1.5–2.0 m/s VECTOR RMS DIVERGENCE.**
- **Measured on March 8, 2014 (`18:00–01:00 UTC`, `25°S–40°S`):**
  - **FL350 (`238.42 hPa`), NCEP-R2 minus NCEP-R1 (Model B bicubic):** `du_bias = +0.269 m/s`, **`dv_bias = -1.070 m/s`**, `vec_RMS = 1.955 m/s`, `p95 = 3.018 m/s`, `max = 3.354 m/s`; `temp_bias = +0.248 K`, `temp_RMS = 0.370 K`.
  - **100m/1000 hPa, Open-Meteo ERA5 minus NCEP-R1:** `du_bias = +0.217 m/s`, `dv_bias = +0.642 m/s`, `vec_RMS = 1.683 m/s`, `p95 = 2.791 m/s`, `max = 3.483 m/s`.
  - **100m/1000 hPa, Open-Meteo ERA5 minus NCEP-R2:** `du_bias = +0.257 m/s`, `dv_bias = -0.065 m/s`, `vec_RMS = 1.473 m/s`, `p95 = 2.521 m/s` (ERA5 aligns more closely with NCEP-R2 than NCEP-R1).
- **Direct Impact on 7th-Arc Crossing:** Replacing NCEP-R1 with NCEP-R2 in an identical BTO-constrained `M = 0.84` trajectory shifts the 7th-arc crossing by **`-0.113°` (`-12.58 km` southward)** — a real, non-zero systematic reanalysis shift, though bounded to `< 0.15°`.

---

## Assumption 4: Trilinear Spatial Interpolation on a 2.5° Grid Accurately Resolves Jet Cores
- **Verdict:** **DISPROVEN (CONCRETE COUNTEREXAMPLE IN GATE 1) — TRILINEAR CLIPS CURVED JET PEAKS.**
- **Proof / Counterexample (`src/gates.py`, Gate 1):** On an exact analytical hydrostatic, geostrophically balanced Southern Hemisphere baroclinic jet sampled on a `2.5° × 2.5°` grid:
  - **Model A (trilinear):** `0.5113 m/s` vector RMS — **failed** our pre-registered `< 0.50 m/s` gate due to $\frac{1}{8} h^2 |u''|$ jet-core curvature clipping.
  - **Model B (bicubic spline):** `0.0277 m/s` vector RMS (**18.46× more accurate**), `0.0376 m/s` geostrophic RMS, `0.000156 m/s` thermal-wind RMS.
- **Measured Impact on March 8, 2014 NCEP-R1:** Bicubic minus trilinear along `25°S–40°S` at FL350 is `1.016 m/s` vector RMS (`p95 = 1.784 m/s`), shifting the 7th-arc crossing by `+0.030°` (`+3.33 km`). Model B is retained as primary estimator per SWARM_IT_RULES Rule 1.

---

## Assumption 5: Vertical Interpolation in $\ln(p)$ vs Linear $p$ Matters at FL350 (`238.42 hPa`)
- **Verdict:** **PROVEN NEGLIGIBLE FOR WIND (`0.052 m/s`), SMALL FOR TEMPERATURE (`0.154 K`).**
- **Measured on March 8, 2014 NCEP-R1 (`25°S–40°S`, `18:00–01:00 UTC`):** `log(p)` vs linear-`p` vertical interpolation between `250 hPa` and `200 hPa` to `238.42 hPa` yields `vec_RMS = 0.052 m/s` (`max = 0.104 m/s`) and `temp_RMS = 0.154 K` (`bias = -0.150 K`), corresponding to `< 0.01°` (`< 1 km`) 7th-arc latitude shift.

---

## Assumption 6: Quasi-Geostrophic & Thermal-Wind Balance Holds Along the 7th Arc
- **Verdict:** **PROVEN TO ~8–9% AGEOSTROPHIC RESIDUAL ON MARCH 8, 2014.**
- **Measured (`Model B` at `00:19 UTC`, `250 hPa`, `25°S–40°S`):**
  - Mean ageostrophic wind $\|\mathbf{V} - \mathbf{V}_g\|$: **`2.03 m/s`** (`9.0%` of wind speed, NCEP-R1) and **`1.63 m/s`** (`8.3%`, NCEP-R2).
  - Geostrophic vertical shear vs thermal-wind residual (`300–200 hPa`): **`0.716 m/s`** RMS (confirming hydrostatic-geostrophic consistency), while observed-vs-thermal-wind residual is `3.433 m/s` RMS (ageostrophic vertical shear).

---

## Assumption 7: Constant True Heading & Constant FL350/Mach Trajectory Approximation
- **Verdict:** **KNOWN SIMPLIFICATION (DISCLOSED IN `GRIEF.md`).**
- Our BTO-constrained propagator assumes constant true heading, constant Mach (`0.82`–`0.84`), and constant pressure altitude (`FL350 = 238.42 hPa`). Real Boeing 777 autopilot lateral modes (`HDG SEL` magnetic vs true, `TRK SEL`, or `LNAV`) curve slightly across the Southern Indian Ocean due to changing magnetic declination (`~10–20° W`). However, the **differential wind-error Jacobian** ($\partial\phi_{7\text{th}}/\partial v \approx +0.124^\circ\text{ to }+0.130^\circ\text{ per m/s}$) is governed primarily by flight duration $\Delta t \approx 4.6\text{–}5.9\text{ h}$ and 7th-arc range geometry: notice that changing duration from `5.90 h` (`18:25 UTC`) to `4.63 h` (`19:41 UTC`) changes $\partial\phi_{7\text{th}}/\partial v$ only from `+0.1236°/(m/s)` to `+0.1270°/(m/s)` (within `2.7%`!), proving the meridional sensitivity is geometrically robust.
