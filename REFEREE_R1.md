# REFEREE_R1.md — Independent Blind CLEAN_ROOM Referee Report

**Target Repository:** `mh370-weather-jetstream-2026` (development workspace `mh370_weather_jetstream`)  
**Audited Commit:** `HEAD = 7eead293a78a4f3228babb449775890d42a5a0ba` (Lead #23)  
**Standard:** Independent Blind CLEAN_ROOM Referee Protocol  
**Date (UTC):** 2026-12-13  

---

## VERDICT: ACCEPT

All pre-registration ordering requirements, unit/regression tests (`10/10` pytest), fresh-clone exact-match reproducibility (`<= 1e-12`), physical derivations, and headline numerical results survive adversarial clean-room audit. Four non-blocking minor findings (including one tautological check inside Gate 2's BFO verification, which we independently verified to `< 5e-6 Hz` via ECEF range-rate finite differences) are documented below for transparency and optional cleanup prior to archival.

---

## 1. Git Pre-Registration & Blinding Ordering Audit

Verified via `git log --stat --reverse` and `git diff b32c88c..6d8a6eb`:

1. **`9947cc2` (2026-12-13 10:00:56 -0500):** Committed `FREEZE.md` (101 lines) and `.gitignore` strictly prior to implementing models, running gates, or fetching target data.
2. **`b32c88c` (2026-12-13 10:59:16 -0500):** Implemented Models A/B/C (`src/model_a_trilinear.py`, `src/model_b_geostrophic.py`, `src/model_c_propagator.py`), `src/gates.py`, `tests/test_models_and_gates.py` (9/9), and `results/gates_summary.json` (`all_passed: true`) strictly prior to unblinding. `src/unblind_march8.py:82-87` enforces a runtime blinding guard requiring `results/gates_summary.json` with `all_passed == true`.
3. **`6d8a6eb` (2026-12-13 13:01:32 -0500):** Executed March 8 unblinding (`results/march8_unblinded_results.json`), `ASSUMPTIONS.md`, `GRIEF.md`, `STATUS.md`, `scripts/verify_fresh_clone.sh`, and added a 10th pytest regression (`test_assumptions_audit_ou_scaling_and_jet_streak_counterexample`). The post-gate addition of `BicubicGeostrophicModel.query_uvt()` (`src/model_b_geostrophic.py:123-156`) was independently audited against `BicubicGeostrophicModel.query()`: max difference along the 7th arc at FL350 is `1.46e-4 m/s` (`u`), `1.10e-4 m/s` (`v`), and `2.39e-3 K` (`T`) — functionally identical.
4. **`7eead29` (2026-12-13 13:02:38 -0500):** Recorded fresh-clone exact-match verification in `STATUS.md`.

**Status:** PASS.

---

## 2. Automated Verification & Fresh-Clone Reproducibility

- **`.venv/bin/pytest -v`:** `10 passed in 8.01s`.
- **`bash scripts/verify_fresh_clone.sh`:** Cloned to a clean temporary directory, created fresh `.venv`, re-ran pytest (`10 passed`), re-ran `src.gates`, `src.assumptions_audit`, and `src.unblind_march8`, and verified:
  - `EXACT MATCH (<= 1e-12): results/gates_summary.json`
  - `EXACT MATCH (<= 1e-12): results/assumptions_audit.json`
  - `EXACT MATCH (<= 1e-12): results/march8_unblinded_results.json`

**Status:** PASS.

---

## 3. Critical Physics & Numerical Audit of Headline Results

### 3.1 Wind-Error → 7th-Arc Latitude & Temperature Jacobian
Reported in `STATUS.md:35` and `results/march8_unblinded_results.json:181-194` (`18:25Z, 5.90h, M=0.84`, NCEP-R1):
- `dlat/dv = +0.12365°/(m/s)` (`+13.75 km/(m/s)`)
- `dlat/du = +0.03589°/(m/s)` (`+3.99 km/(m/s)`)
- `dlat/dT = -0.07177°/K` (`-7.98 km/K`)

**Independent Referee Checks:**
- **Sign & scaling:** A `+1 m/s` northward wind (`dv > 0`) acts as a headwind on a southbound track, shifting the BTO-constrained 7th-arc crossing northward (`dlat > 0`). A `+1 K` warming increases `a = sqrt(gamma R_d T)` and `TAS = M a` by `~0.56 m/s`, allowing the aircraft to reach further south (`dlat < 0`, `~ -7.98 km/K`).
- **4× Step-Size Convergence (`n_steps = 45` vs `180`):**
  - `dkm_dv`: `13.7491` vs `13.7501 km/(m/s)` (`0.007%` change)
  - `dkm_du`: `3.9903` vs `3.9907 km/(m/s)` (`0.010%` change)
  - `dkm_dT`: `-7.9807` vs `-7.9813 km/K` (`0.008%` change)
- **Independent ECEF Range-Rate BFO Check:** Finite-differencing `-(f0/c) * d|r_sat - r_ac|/dt` in ECEF at `(-35°S, 92.36°E, 10,668 m)` matches `src/constants.py:103-110` (`bfo_shift_hz`) to `< 5e-6 Hz` across `(du, dv) = (1, 0), (0, 1), (-3.5, 2.2) m/s`.

**Status:** VERIFIED.

### 3.2 NCEP-R2 minus NCEP-R1 Reanalysis Swap (`-12.58 km`)
Reported in `STATUS.md:40` and `results/march8_unblinded_results.json:244-245`:
- `bto_dlat_ncep2_minus_ncep1_deg = -0.1131°` (`-12.58 km` southward).

**Independent Referee Checks:**
- Converged under 4× step refinement: `-12.5785 km` (`n_steps=45`) vs `-12.5719 km` (`n_steps=180`).
- **Mid-corridor robustness check (`19:41Z, 4.63h, M=0.84` landing at `-35.69°S`):** Independently computed NCEP-R2 minus NCEP-R1 shift = **`-0.1106°` (`-12.30 km`)**, confirming the ~12–13 km southward reanalysis shift is not an artifact of the `18:25Z` track ending at `-40.09°S`.

**Status:** VERIFIED.

### 3.3 March 8, 2014 `30.69 m/s` (`z = -0.76σ`) Jet Climatology
Reported in `STATUS.md:20` and `results/march8_unblinded_results.json:10-25`:
- `30.686 m/s` (`z = -0.756σ`) against `N = 2,500` random pre-2014 Feb–Apr draws (`2,856` synoptic times, `2006–2013`, `mean = 37.82 m/s`, `std = 9.44 m/s`, `p50 = 37.40 m/s`).
- Both `src/gates.py:294-312` and `src/unblind_march8.py:166,184` use bilinear/trilinear 2.5° sampling, making the z-score strictly apples-to-apples. Bicubic NCEP-R1 gives `30.731 m/s` (`+0.045 m/s` difference), confirming complete insensitivity to interpolator choice.

**Status:** VERIFIED.

### 3.4 Honest Disclosure of ERA5 Upper-Air vs Open-Meteo 100 m Scope
- `FREEZE.md:19-21` planned upper-air ARCO-ERA5 (`100–500 hPa`), which could not be downloaded due to GCS/AWS bandwidth throttling (`5.7–21.8 KB/s`).
- `GRIEF.md:7-12` (Critique 1) and `STATUS.md:27-30` explicitly and prominently disclose that upper-air FL350/250 hPa divergence is NCEP-R2 vs NCEP-R1 (not ERA5), that Open-Meteo ERA5 (`100 m`, 1-hr) vs NCEP (`1000 hPa`) is strictly a boundary-layer comparison, and transparently bound the potential residual `0.25°` ERA5 upper-air shift (`~0.25–0.45°` / `28–50 km` even under a `2.5–3.5 m/s` RMS difference).

**Status:** HONESTLY DISCLOSED.

---

## 4. Non-Blocking Minor Findings (Exact `file:line` Citations)

None of the following alter any headline number or conclusion, but should be noted for completeness:

1. **Tautological BFO check in Gate 2 (`src/gates.py:208-212`):**
   `bfo_num` and `bfo_ref` both call `bfo_shift_hz(du_lin[i], dv_lin[i], base["lat_end"], base["lon_end"])` with identical arguments, guaranteeing `bfo_max_err_hz = 0.0` tautologically. *Mitigation:* Our independent ECEF range-rate finite-difference check confirms `bfo_shift_hz` is exact to `< 5e-6 Hz`; Gate 2 should ideally be updated in a future revision to test against ECEF range-rate.
2. **Mixed interpolator pairing in secondary R1-vs-R2 summary fields (`src/unblind_march8.py:192,207,309-318`, `STATUS.md:20`):**
   `ncep1_250hpa_jet_max_ms` (`30.69 m/s`) uses Model A (trilinear, `qa_0019`) while `ncep2_250hpa_jet_max_ms` (`31.01 m/s`) uses Model B (bicubic, `q2_0019`), and `profile_7th` subtracts `qa_fl350` from `q2_fl350`. *Impact:* Negligible (`R1_bicub = 30.73 m/s`, `R2_trilin = 30.89 m/s`), and the primary FL350 divergence (`src/unblind_march8.py:233`, `STATUS.md:27`) properly compares Model B vs Model B.
3. **Minor pre-unblinding parameter adjustments vs `FREEZE.md` (all committed pre-unblinding in `b32c88c`):**
   - Climatology archive span: `2006–2013` (`2,856` Feb–Apr times, `src/data_fetch.py:93`) vs `2004–2013` in `FREEZE.md:16` (still exceeds the `>= 2,500` draw requirement of `FREEZE.md:89`).
   - 7th-arc central angle: `44.9°` (`src/constants.py:19`) vs `40.3°` draft note in `FREEZE.md:58` (which explicitly noted "we verify exact spherical trigonometry"; `44.9°` matches the real Inmarsat-3F1 7th-arc coordinates `psi = 44.0°–46.1°`).
4. **Omitted endpoint-shift geometry derivative in `dbfo_*_bto_hz_per_ms` (`src/model_c_propagator.py:258-259`):**
   Evaluates `bfo_shift_hz` at the unperturbed `base["lat_end"], base["lon_end"]`, omitting `v_g · (∂e_sat/∂lat) * dlat`. Does not affect `STATUS.md`, which reports only `Direct BFO`.
