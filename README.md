# MH370 Atmospheric Reanalysis & 7th-Arc Wind-Sensitivity Study (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25164820.svg)](https://doi.org/10.5281/zenodo.25164820)

> **Policy Notice:** This archival open-science repository is under a **social embargo** (no X/social media promotion or external outreach). See [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md).

A blind, pre-registered, three-model atmospheric reanalysis and flight-track wind-sensitivity study of the **March 8, 2014 (`00:19 UTC`)** Southern Indian Ocean corridor (`25°S–40°S`) for Malaysia Airlines Flight 370 (MH370), combining **NCEP-R1/R2 upper-air reanalyses (`100–500 hPa`)**, **Open-Meteo 1-hourly ERA5 (`100 m` & MSLP)**, **`2,500` pre-2014 climatology null controls**, and **`2,500` synthetic flight-track perturbations**.

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1 `VERDICT: ACCEPT`) performed by AI agents; numbers reproduced to `<= 1e-12` from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Audit:** R1 **`VERDICT: ACCEPT`** (`10/10` pytest passed, fresh-clone exact-match `<= 1e-12`, 4× step-size convergence `< 0.01%`, independent ECEF range-rate BFO check `< 5e-6 Hz` — see [`REFEREE_R1.md`](REFEREE_R1.md)).

---

## Headline Scientific Findings

1. **FL350 BTO-Constrained 7th-Arc Wind & Temperature Sensitivity:**
   For the nominal `18:25 UTC` (`5.90 h`, `M = 0.84`, NCEP-R1) southbound trajectory constrained to the Inmarsat-3F1 7th arc:
   - Meridional wind sensitivity: **`dv = +13.75 km/(m/s)`** (`+0.1236°/(m/s)`)
   - Zonal wind sensitivity: **`du = +3.99 km/(m/s)`** (`+0.0359°/(m/s)`)
   - Temperature sensitivity: **`dT = -7.98 km/K`** (`-0.0718°/K`)
   - Direct BFO sensitivity: **`-1.92 Hz/(m/s)`** (`du`), **`+3.86 Hz/(m/s)`** (`dv`)
   Across all four tested regimes (`35.7°S–40.2°S`), meridional sensitivity remains invariant at **`+13.53 to +14.50 km/(m/s)`** (`+0.1217° to +0.1304°/(m/s)`).
2. **Synoptic Wind Bias Dominates Atmospheric 7th-Arc Error:**
   - Direct **NCEP-R2 minus NCEP-R1** swap shifts the 7th-arc crossing **`-12.58 km` southward** (`-0.113°`; mid-corridor `19:41 UTC` check `-12.30 km`), whereas bicubic minus trilinear interpolation shifts it only `+3.33 km` (`+0.030°`).
   - FL350 NCEP-R2 minus NCEP-R1 vector divergence is **`1.95 m/s` RMS** (`dv_bias = -1.07 m/s`, `du_bias = +0.27 m/s`, `p95 = 3.02 m/s`). A coherent synoptic bias of **`~1.5–2.5 m/s`** maps to **`±21–34 km`** along the 7th arc — dominating atmospheric 7th-arc uncertainty over interpolator choice and 6-hour temporal sampling (`0.57 m/s` RMS at 100 m; `1.03 m/s` RMS at FL350).
3. **March 8, 2014 `00:19 UTC` Was a Benign, Below-Average Jet & Shear Night:**
   Compared apples-to-apples against `N = 2,500` pre-2014 Feb–Apr climatology draws (`2006–2013`, `2,856` synoptic times):
   - **250 hPa jet core max:** **`30.69 m/s`** (NCEP-R1, **`z = -0.76σ`**) / `31.01 m/s` (NCEP-R2) at `30.0°S` (climatology median `37.40 m/s`, `p95 = 54.07 m/s`).
   - **200–300 hPa vertical wind shear max:** **`2.79 m/s/km`** (NCEP-R1, **`z = -1.07σ`**) / `3.46 m/s/km` (NCEP-R2); min bulk `Ri = 21.46` (R1) / `14.09` (R2).
   - **Tropopause cold point (`100–300 hPa`):** mean `204.11 K` (`-69.04°C`, `z = -0.59σ`), min `198.74 K` (`z = -0.04σ`).
   - **Surface synoptics (Open-Meteo 1-hr ERA5):** broad subtropical high-pressure ridge **`1025.3–1028.6 hPa`** (`1025–1029 hPa`) across `30°S–40°S`, 100 m winds `6.9–9.3 m/s` — no synoptic storm or jet-stream shear anomaly.
4. **Honest Scope Disclosure (ERA5 Upper-Air vs 100 m):**
   Upper-air FL350 / 250 hPa reanalysis divergence is **NCEP-R2 vs NCEP-R1** (direct upper-air ARCO-ERA5 chunk downloads were throttled at `5.7–21.8 KB/s`). Open-Meteo 1-hourly ERA5 (`0.25°`) is strictly a **boundary-layer (`100 m` & MSLP)** comparison against NCEP `1000 hPa` (`vec_RMS = 1.68 m/s` vs R1, `1.47 m/s` vs R2). See [`GRIEF.md`](GRIEF.md) Critique 1 for the full quantitative bound on potential `0.25°` upper-air ERA5 differences.

---

## Summary Tables

### Pre-Unblinding Validation Gates (`results/gates_summary.json`)

| Gate | Description | Result | Key Metric |
|---|---|---|---|
| **Gate 1** | Analytical baroclinic jet injection | **PASS (Model B wins)** | Model B bicubic `0.0277 m/s` RMS vs Model A trilinear `0.5113 m/s` (**`18.46×`** better) |
| **Gate 2** | `N = 2,500` synthetic flight perturbations | **PASS** | Zero-injection shift `0.000°` / `0.000 Hz`; OLS Jacobian error `1.18%` (`u`), `0.71%` (`v`), `R² = 0.9980` |
| **Gate 3** | `N = 2,500` pre-2014 climatology controls (`2006–2013` Feb–Apr) | **PASS** | Jet max median `37.40 m/s` (`p95 = 54.07 m/s`); shear median `4.11 m/s/km`; `2013-03-08 00Z` at `15.72nd` pct |

### Wind-Error → 7th-Arc Latitude & BFO Sensitivity (`results/march8_unblinded_results.json`)

| Regime | $\partial\phi_{7\text{th}}/\partial v$ (meridional) | $\partial\phi_{7\text{th}}/\partial u$ (zonal) | $\partial\phi_{7\text{th}}/\partial T$ | Direct BFO ($\delta u, \delta v$) |
|---|---:|---:|---:|---:|
| `18:25Z, 5.90h, M=0.84` (NCEP-R1, `-40.09°S`) | **`+0.1236°/(m/s)`** (`+13.75 km`) | **`+0.0359°/(m/s)`** (`+3.99 km`) | `-0.0718°/K` (`-7.98 km/K`) | `-1.92, +3.86 Hz/(m/s)` |
| `18:25Z, 5.90h, M=0.82` (NCEP-R1, `-39.30°S`) | **`+0.1304°/(m/s)`** (`+14.50 km`) | **`+0.0334°/(m/s)`** (`+3.71 km`) | `-0.0732°/K` | `-2.12, +3.76 Hz/(m/s)` |
| `18:25Z, 5.90h, M=0.84` (NCEP-R2, `-40.21°S`) | **`+0.1217°/(m/s)`** (`+13.53 km`) | **`+0.0356°/(m/s)`** (`+3.96 km`) | `-0.0707°/K` | `-1.89, +3.88 Hz/(m/s)` |
| `19:41Z, 4.63h, M=0.84` (NCEP-R1, `-35.69°S`) | **`+0.1270°/(m/s)`** (`+14.12 km`) | **`+0.0141°/(m/s)`** (`+1.56 km`) | `-0.0712°/K` | `-2.76, +3.31 Hz/(m/s)` |

---

## Key Caveats & Limitations

See [`ASSUMPTIONS.md`](ASSUMPTIONS.md) for the formal assumption audit (including Ornstein-Uhlenbeck correlation-length scaling and narrow jet-streak counterexamples) and [`GRIEF.md`](GRIEF.md) for the full adversarial self-critique:
- **Upper-air ERA5 scope:** FL350/250 hPa comparison is NCEP-R2 vs NCEP-R1 (`2.5°`), while Open-Meteo ERA5 (`0.25°`, 1-hr) covers `100 m` wind and MSLP only.
- **Coarse `2.5°` bulk Richardson number:** Bulk `Ri` across `200–300 hPa` (`~2.8 km` slab) cannot rule out thin-layer sub-grid CAT; the rigorous claim is the apples-to-apples synoptic comparison against the `2006–2013` NCEP climatology.
- **Tropopause `100 hPa` ceiling:** The subtropical cold-point tropopause at `25°S–32°S` reaches the `100 hPa` upper limit of the pressure search grid; climatology anomaly comparisons use the identical `100–300 hPa` stack.

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                  # Formal assumption audit & OU/jet-streak counterexamples
├── CITATION.cff                    # Machine-readable citation metadata
├── FREEZE.md                       # Immutable pre-registration committed before unblinding
├── GRIEF.md                        # Adversarial referee self-critique & honest scope disclosures
├── LAUNCH_FACTS.md                 # Verified R1 headline receipt & social embargo notice
├── LICENSE                         # CC-BY-4.0 license
├── REFEREE_R1.md                   # Blind CLEAN_ROOM R1 audit (VERDICT: ACCEPT)
├── STATUS.md                       # Chronological lane checklist & verification log
├── pyproject.toml                  # Pytest configuration
├── results/
│   ├── assumptions_audit.json
│   ├── gates_summary.json
│   └── march8_unblinded_results.json
├── scripts/
│   └── verify_fresh_clone.sh       # End-to-end fresh-clone reproducibility verifier
├── src/
│   ├── __init__.py
│   ├── assumptions_audit.py        # OU scaling & jet-streak counterexample audits
│   ├── constants.py                # 7th-arc geometry, Coriolis, BFO Doppler, ISA/FL350
│   ├── data_fetch.py               # NOAA PSL OPeNDAP (NCEP-R1/R2) & Open-Meteo ERA5 fetcher
│   ├── gates.py                    # Pre-unblinding Gates 1, 2, and 3
│   ├── model_a_trilinear.py        # Model A: 4D trilinear baseline
│   ├── model_b_geostrophic.py      # Model B: 4D bicubic spline + geostrophic/thermal-wind check
│   ├── model_c_propagator.py       # Model C: BTO-constrained 7th-arc trajectory & Jacobian
│   └── unblind_march8.py           # Unblinded March 8, 2014 analysis (guarded by Gates 1–3)
└── tests/
    └── test_models_and_gates.py    # 10 permanent pytest unit & regression tests
```

---

## Reproducing From Scratch

Requires Python `>= 3.10`, `numpy`, `scipy`, `netCDF4`, `requests`, and `pytest`.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy netCDF4 requests pytest

# 1. Run all 10 permanent unit & regression tests (standalone, no network required)
python -m pytest -v

# 2. Reproduce Gates 1–3 (fetches public NOAA OPeNDAP NCEP-R1 climatology into data/)
python -m src.gates

# 3. Reproduce assumptions audit & March 8, 2014 unblinded analysis
python -m src.assumptions_audit
python -m src.unblind_march8
```

---

## Primary Data Sources & Credit

- NOAA Physical Sciences Laboratory (PSL) NCEP/NCAR Reanalysis 1 (Kalnay et al. 1996) and NCEP-DOE Reanalysis 2 (Kanamitsu et al. 2002) via public OPeNDAP.
- Open-Meteo Historical Weather API (ECMWF ERA5 1-hourly `0.25°` `100 m` wind and MSLP).
- Inmarsat-3F1 7th-arc geometry and MH370 BTO/BFO physics following Ashton et al. (2015) and ATSB (2014–2017).

---

## License

Released under [CC-BY-4.0](LICENSE).

---

## Citation

```bibtex
@software{pinho_2026_mh370_weather_jetstream,
  author       = {Pinho, Ricardo},
  title        = {{Blind Clean-Room Atmospheric Reanalysis & 7th-Arc Wind-Sensitivity Study for MH370 (March 8, 2014 Southern Indian Ocean)}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25164820},
  url          = {https://doi.org/10.5281/zenodo.25164820}
}
```
