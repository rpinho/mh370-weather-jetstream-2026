"""Unblinding analysis for 2014-03-07 18:00 UTC - 2014-03-08 01:00 UTC (RUN ONLY AFTER GATES PASS)."""

import json
import os
from pathlib import Path
import datetime as dt
import numpy as np
import netCDF4 as nc
from scipy.interpolate import CubicSpline

from .constants import (
    FL350_PRESSURE_HPA,
    R_EARTH,
    seventh_arc_lon,
)
from .data_fetch import (
    DATA_DIR,
    fetch_ncep_window,
    fetch_open_meteo_era5_hourly,
)
from .model_a_trilinear import TrilinearAtmosphereModel
from .model_b_geostrophic import BicubicGeostrophicModel
from .model_c_propagator import (
    compute_reanalysis_divergence,
    propagate_trajectory,
    solve_seventh_arc_heading,
    wind_sensitivity_jacobian,
)


def verify_raw_ncep_consistency(ncep1_data):
    """Cross-check freshly fetched NOAA OPeNDAP NCEP-R1 against local raw 250 hPa files if present."""
    raw_dir_env = os.environ.get("MH370_RAW_NCEP_DIR")
    if not raw_dir_env:
        return {"checked": False, "reason": "MH370_RAW_NCEP_DIR not set"}
    raw_dir = Path(raw_dir_env)
    raw_u = raw_dir / "uwnd.nc"
    raw_v = raw_dir / "vwnd.nc"
    if not (raw_u.exists() and raw_v.exists()):
        return {"checked": False, "reason": "local raw files not found"}

    dsu = nc.Dataset(raw_u)
    dsv = nc.Dataset(raw_v)
    try:
        t_raw = np.asarray(dsu.variables["time"][:], dtype=float)
        lat_raw = np.asarray(dsu.variables["lat"][:], dtype=float)
        lon_raw = np.asarray(dsu.variables["lon"][:], dtype=float)
        u_raw = np.asarray(dsu.variables["uwnd"][:, 0, :, :], dtype=float)
        v_raw = np.asarray(dsv.variables["vwnd"][:, 0, :, :], dtype=float)
    finally:
        dsu.close()
        dsv.close()

    i250 = int(np.argmin(np.abs(ncep1_data["levels_hpa"] - 250.0)))
    t_new = ncep1_data["times_1800_h"]
    lat_new = ncep1_data["lats_deg"]
    lon_new = ncep1_data["lons_deg"]

    diffs_u, diffs_v = [], []
    for it_r, tr in enumerate(t_raw):
        m_t = np.where(np.abs(t_new - tr) < 0.1)[0]
        if len(m_t) == 0:
            continue
        it_n = m_t[0]
        for il_r, lr in enumerate(lat_raw):
            m_lat = np.where(np.abs(lat_new - lr) < 0.01)[0]
            if len(m_lat) == 0:
                continue
            il_n = m_lat[0]
            for io_r, lor in enumerate(lon_raw):
                m_lon = np.where(np.abs(lon_new - lor) < 0.01)[0]
                if len(m_lon) == 0:
                    continue
                io_n = m_lon[0]
                diffs_u.append(float(ncep1_data["u"][it_n, i250, il_n, io_n] - u_raw[it_r, il_r, io_r]))
                diffs_v.append(float(ncep1_data["v"][it_n, i250, il_n, io_n] - v_raw[it_r, il_r, io_r]))

    return {
        "checked": True,
        "n_matched_gridpoints": len(diffs_u),
        "max_abs_du_ms": float(np.max(np.abs(diffs_u))) if diffs_u else None,
        "max_abs_dv_ms": float(np.max(np.abs(diffs_v))) if diffs_v else None,
    }


def main():
    gates_path = Path(__file__).resolve().parent.parent / "results" / "gates_summary.json"
    if not gates_path.exists():
        raise RuntimeError("BLINDING VIOLATION GUARD: results/gates_summary.json does not exist. Run src.gates first.")
    gates = json.loads(gates_path.read_text())
    if not gates.get("all_passed", False):
        raise RuntimeError("BLINDING VIOLATION GUARD: Not all pre-unblinding gates passed.")

    t_start = dt.datetime(2014, 3, 7, 12, 0)
    t_end = dt.datetime(2014, 3, 8, 18, 0)

    print("Loading/fetching NCEP-R1 (100-500 hPa, 2014-03-07 12Z to 2014-03-08 18Z)...", flush=True)
    ncep1 = fetch_ncep_window(
        dataset="ncep1", year=2014, t_start_utc=t_start, t_end_utc=t_end,
        cache_path=DATA_DIR / "ncep1_2014_03_07_08.npz",
    )
    print("Loading/fetching NCEP-R2 (100-500 hPa, 2014-03-07 12Z to 2014-03-08 18Z)...", flush=True)
    ncep2 = fetch_ncep_window(
        dataset="ncep2", year=2014, t_start_utc=t_start, t_end_utc=t_end,
        cache_path=DATA_DIR / "ncep2_2014_03_07_08.npz",
    )
    print("Loading/fetching NCEP-R1 & NCEP-R2 1000 hPa (for direct NCEP-vs-ERA5 100m comparison)...", flush=True)
    ncep1_sfc = fetch_ncep_window(
        dataset="ncep1", year=2014, t_start_utc=t_start, t_end_utc=t_end,
        levels_hpa=np.array([925.0, 1000.0]),
        cache_path=DATA_DIR / "ncep1_sfc_2014_03_07_08.npz",
    )
    ncep2_sfc = fetch_ncep_window(
        dataset="ncep2", year=2014, t_start_utc=t_start, t_end_utc=t_end,
        levels_hpa=np.array([925.0, 1000.0]),
        cache_path=DATA_DIR / "ncep2_sfc_2014_03_07_08.npz",
    )

    arc_lats = np.arange(-40.0, -24.5, 1.0)
    arc_lons = seventh_arc_lon(arc_lats)
    print("Loading/fetching batched 1-hourly Open-Meteo ERA5 along 7th arc (25S-40S)...", flush=True)
    om_era5 = fetch_open_meteo_era5_hourly(
        arc_lats, arc_lons, cache_path=DATA_DIR / "open_meteo_era5_7th_arc.npz"
    )

    raw_check = verify_raw_ncep_consistency(ncep1)

    # Instantiate Models A, B, and multi-reanalysis comparisons
    m_a_ncep1 = TrilinearAtmosphereModel(
        ncep1["times_h"], ncep1["levels_hpa"], ncep1["lats_deg"], ncep1["lons_deg"],
        ncep1["u"], ncep1["v"], ncep1["temp_k"], ncep1["hgt_m"], vertical_coord="logp"
    )
    m_a_ncep1_linp = TrilinearAtmosphereModel(
        ncep1["times_h"], ncep1["levels_hpa"], ncep1["lats_deg"], ncep1["lons_deg"],
        ncep1["u"], ncep1["v"], ncep1["temp_k"], ncep1["hgt_m"], vertical_coord="p"
    )
    m_b_ncep1 = BicubicGeostrophicModel(
        ncep1["times_h"], ncep1["levels_hpa"], ncep1["lats_deg"], ncep1["lons_deg"],
        ncep1["u"], ncep1["v"], ncep1["temp_k"], ncep1["hgt_m"]
    )
    m_a_ncep2 = TrilinearAtmosphereModel(
        ncep2["times_h"], ncep2["levels_hpa"], ncep2["lats_deg"], ncep2["lons_deg"],
        ncep2["u"], ncep2["v"], ncep2["temp_k"], ncep2["hgt_m"], vertical_coord="logp"
    )
    m_b_ncep2 = BicubicGeostrophicModel(
        ncep2["times_h"], ncep2["levels_hpa"], ncep2["lats_deg"], ncep2["lons_deg"],
        ncep2["u"], ncep2["v"], ncep2["temp_k"], ncep2["hgt_m"]
    )
    m_ncep1_sfc = TrilinearAtmosphereModel(
        ncep1_sfc["times_h"], ncep1_sfc["levels_hpa"], ncep1_sfc["lats_deg"], ncep1_sfc["lons_deg"],
        ncep1_sfc["u"], ncep1_sfc["v"], ncep1_sfc["temp_k"], ncep1_sfc["hgt_m"]
    )
    m_ncep2_sfc = TrilinearAtmosphereModel(
        ncep2_sfc["times_h"], ncep2_sfc["levels_hpa"], ncep2_sfc["lats_deg"], ncep2_sfc["lons_deg"],
        ncep2_sfc["u"], ncep2_sfc["v"], ncep2_sfc["temp_k"], ncep2_sfc["hgt_m"]
    )

    # 12-hourly subsampled NCEP-R2 for FL350 Richardson 12h->6h temporal error bound
    idx_12h = np.where((np.round(ncep2["times_h"]).astype(int) % 12) == 0)[0]
    m_ncep2_12h = TrilinearAtmosphereModel(
        ncep2["times_h"][idx_12h], ncep2["levels_hpa"], ncep2["lats_deg"], ncep2["lons_deg"],
        ncep2["u"][idx_12h], ncep2["v"][idx_12h], ncep2["temp_k"][idx_12h], ncep2["hgt_m"][idx_12h]
    )

    t_flight_window = np.arange(18.0, 25.5, 1.0)  # 18:00..01:00 UTC
    t_7th = 24.0 + 19.0 / 60.0                    # 2014-03-08 00:19 UTC
    T_arc, LAT_arc = np.meshgrid(t_flight_window, arc_lats, indexing="ij")
    LON_arc = seventh_arc_lon(LAT_arc)

    # 1. Synoptic state at exact 00:19 UTC along 25S-40S
    qa_0019 = m_a_ncep1.query(t_7th, 250.0, arc_lats, arc_lons)
    qa_fl350 = m_a_ncep1.query(t_7th, FL350_PRESSURE_HPA, arc_lats, arc_lons)
    qa_shear = m_a_ncep1.vertical_shear_and_ri(t_7th, arc_lats, arc_lons, 300.0, 200.0)
    qa_trop = m_a_ncep1.tropopause(t_7th, arc_lats, arc_lons)

    qb_0019 = m_b_ncep1.query(t_7th, 250.0, arc_lats, arc_lons)
    qb_tw = m_b_ncep1.thermal_wind_check(t_7th, arc_lats, arc_lons, 300.0, 200.0)

    q2_0019 = m_b_ncep2.query(t_7th, 250.0, arc_lats, arc_lons)
    q2_fl350 = m_b_ncep2.query(t_7th, FL350_PRESSURE_HPA, arc_lats, arc_lons)
    q2_shear = m_a_ncep2.vertical_shear_and_ri(t_7th, arc_lats, arc_lons, 300.0, 200.0)
    q2_trop = m_a_ncep2.tropopause(t_7th, arc_lats, arc_lons)

    # Compare against Gate 3 pre-2014 climatology null distributions (N=2,500)
    nulls = gates["gate3"]["null_distributions"]
    def _zscore(val, dist):
        return float((val - dist["mean"]) / max(dist["std"], 1e-9))

    ncep_jet_max = float(np.max(qa_0019["speed"]))
    ncep_jet_mean = float(np.mean(qa_0019["speed"]))
    ncep_shear_max = float(np.max(qa_shear["shear_ms_per_km"]))
    ncep_shear_mean = float(np.mean(qa_shear["shear_ms_per_km"]))
    ncep_trop_mean = float(np.mean(qa_trop["trop_temp_k"]))
    ncep_trop_min = float(np.min(qa_trop["trop_temp_k"]))

    climatology_anomaly = {
        "ncep1_250hpa_jet_max_ms": ncep_jet_max,
        "ncep1_250hpa_jet_max_lat_deg": float(arc_lats[int(np.argmax(qa_0019["speed"]))]),
        "ncep1_250hpa_jet_max_zscore": _zscore(ncep_jet_max, nulls["jet_250hpa_max_ms"]),
        "ncep1_250hpa_jet_mean_ms": ncep_jet_mean,
        "ncep1_250hpa_jet_mean_zscore": _zscore(ncep_jet_mean, nulls["jet_250hpa_mean_ms"]),
        "ncep1_shear_max_ms_per_km": ncep_shear_max,
        "ncep1_shear_max_lat_deg": float(arc_lats[int(np.argmax(qa_shear["shear_ms_per_km"]))]),
        "ncep1_shear_max_zscore": _zscore(ncep_shear_max, nulls["shear_200_300_max_ms_per_km"]),
        "ncep1_shear_mean_ms_per_km": ncep_shear_mean,
        "ncep1_shear_mean_zscore": _zscore(ncep_shear_mean, nulls["shear_200_300_mean_ms_per_km"]),
        "ncep1_min_ri": float(np.min(qa_shear["ri"])),
        "ncep1_trop_mean_k": ncep_trop_mean,
        "ncep1_trop_mean_zscore": _zscore(ncep_trop_mean, nulls["tropopause_temp_mean_k"]),
        "ncep1_trop_min_k": ncep_trop_min,
        "ncep1_trop_min_zscore": _zscore(ncep_trop_min, nulls["tropopause_temp_min_k"]),
        "ncep2_250hpa_jet_max_ms": float(np.max(q2_0019["speed"])),
        "ncep2_250hpa_jet_max_lat_deg": float(arc_lats[int(np.argmax(q2_0019["speed"]))]),
        "ncep2_shear_max_ms_per_km": float(np.max(q2_shear["shear_ms_per_km"])),
        "ncep2_min_ri": float(np.min(q2_shear["ri"])),
        "ncep2_trop_mean_k": float(np.mean(q2_trop["trop_temp_k"])),
        "ncep2_trop_pressure_range_hpa": [float(np.min(q2_trop["trop_pressure_hpa"])),
                                          float(np.max(q2_trop["trop_pressure_hpa"]))],
    }

    # 2. Model B geostrophic & thermal-wind consistency along 7th arc (00:19 UTC)
    geostrophic_consistency = {
        "ncep1_mean_ageostrophic_mag_ms": float(np.mean(qb_0019["ageo_mag"])),
        "ncep1_max_ageostrophic_mag_ms": float(np.max(qb_0019["ageo_mag"])),
        "ncep1_mean_ageostrophic_fraction": float(np.mean(qb_0019["ageo_frac"])),
        "ncep1_thermal_wind_obs_residual_rms_ms": float(np.sqrt(np.mean(qb_tw["thermal_residual_obs_mag"] ** 2))),
        "ncep1_thermal_wind_geo_residual_rms_ms": float(np.sqrt(np.mean(qb_tw["thermal_residual_geo_mag"] ** 2))),
        "ncep2_mean_ageostrophic_mag_ms": float(np.mean(q2_0019["ageo_mag"])),
        "ncep2_mean_ageostrophic_fraction": float(np.mean(q2_0019["ageo_frac"])),
        "trilinear_vs_bicubic_ncep1_vec_rms_ms": float(
            np.sqrt(np.mean((qa_0019["u"] - qb_0019["u"]) ** 2 + (qa_0019["v"] - qb_0019["v"]) ** 2))
        ),
    }

    # 3. Multi-reanalysis divergence along 25S-40S (7th arc, 18:00-01:00 UTC)
    div_fl350 = {
        "ncep2_minus_ncep1_trilinear": compute_reanalysis_divergence(m_a_ncep1, m_a_ncep2, T_arc, FL350_PRESSURE_HPA, LAT_arc, LON_arc),
        "ncep2_minus_ncep1_bicubic": compute_reanalysis_divergence(m_b_ncep1, m_b_ncep2, T_arc, FL350_PRESSURE_HPA, LAT_arc, LON_arc),
        "bicubic_minus_trilinear_ncep1": compute_reanalysis_divergence(m_a_ncep1, m_b_ncep1, T_arc, FL350_PRESSURE_HPA, LAT_arc, LON_arc),
        "logp_vs_linp_ncep1": compute_reanalysis_divergence(m_a_ncep1, m_a_ncep1_linp, T_arc, FL350_PRESSURE_HPA, LAT_arc, LON_arc),
    }
    div_250 = {
        "ncep2_minus_ncep1_trilinear": compute_reanalysis_divergence(m_a_ncep1, m_a_ncep2, T_arc, 250.0, LAT_arc, LON_arc),
        "ncep2_minus_ncep1_bicubic": compute_reanalysis_divergence(m_b_ncep1, m_b_ncep2, T_arc, 250.0, LAT_arc, LON_arc),
    }

    # Direct NCEP-R1/R2 (1000 hPa) vs 1-hourly Open-Meteo ERA5 (100m) along 25S-40S (18:00-01:00 UTC)
    idx_win = np.where((om_era5["times_h"] >= 18.0) & (om_era5["times_h"] <= 25.0))[0]
    u_era5_100 = om_era5["u100"][idx_win]  # (8, 16)
    v_era5_100 = om_era5["v100"][idx_win]
    q_n1_1000 = m_ncep1_sfc.query(T_arc, 1000.0, LAT_arc, LON_arc)
    q_n2_1000 = m_ncep2_sfc.query(T_arc, 1000.0, LAT_arc, LON_arc)

    def _pair_stats(u_cmp, v_cmp, u_ref, v_ref):
        du = u_cmp - u_ref
        dv = v_cmp - v_ref
        vr = np.hypot(du, dv)
        return {
            "n_points": int(du.size),
            "du_bias_ms": float(np.mean(du)),
            "dv_bias_ms": float(np.mean(dv)),
            "du_rms_ms": float(np.sqrt(np.mean(du ** 2))),
            "dv_rms_ms": float(np.sqrt(np.mean(dv ** 2))),
            "vec_rms_ms": float(np.sqrt(np.mean(vr ** 2))),
            "vec_p95_ms": float(np.percentile(vr, 95)),
            "vec_max_ms": float(np.max(vr)),
        }

    div_era5_vs_ncep_100m_1000hpa = {
        "era5_100m_minus_ncep1_1000hpa": _pair_stats(u_era5_100, v_era5_100, q_n1_1000["u"], q_n1_1000["v"]),
        "era5_100m_minus_ncep2_1000hpa": _pair_stats(u_era5_100, v_era5_100, q_n2_1000["u"], q_n2_1000["v"]),
        "ncep2_1000hpa_minus_ncep1_1000hpa": _pair_stats(q_n2_1000["u"], q_n2_1000["v"], q_n1_1000["u"], q_n1_1000["v"]),
    }

    # 4. 6-hour temporal interpolation error (direct 1-hourly ERA5 + FL350 Richardson 12h->6h)
    t_om = om_era5["times_h"]
    idx_om_6h = np.where((t_om.astype(int) % 6) == 0)[0]
    mask_inter = (t_om >= 18.0) & (t_om <= 25.0) & ((t_om.astype(int) % 6) != 0)
    u_lin_om = np.column_stack([np.interp(t_om[mask_inter], t_om[idx_om_6h], om_era5["u100"][idx_om_6h, j]) for j in range(len(arc_lats))])
    v_lin_om = np.column_stack([np.interp(t_om[mask_inter], t_om[idx_om_6h], om_era5["v100"][idx_om_6h, j]) for j in range(len(arc_lats))])
    u_cub_om = CubicSpline(t_om[idx_om_6h], om_era5["u100"][idx_om_6h], axis=0)(t_om[mask_inter])
    v_cub_om = CubicSpline(t_om[idx_om_6h], om_era5["v100"][idx_om_6h], axis=0)(t_om[mask_inter])
    du_om_lin = u_lin_om - om_era5["u100"][mask_inter]
    dv_om_lin = v_lin_om - om_era5["v100"][mask_inter]
    du_om_cub = u_cub_om - om_era5["u100"][mask_inter]
    dv_om_cub = v_cub_om - om_era5["v100"][mask_inter]

    t_mid12 = np.array([18.0, 30.0])
    T_m12, LAT_m12 = np.meshgrid(t_mid12, arc_lats, indexing="ij")
    LON_m12 = seventh_arc_lon(LAT_m12)
    err_12h_fl350 = compute_reanalysis_divergence(m_a_ncep2, m_ncep2_12h, T_m12, FL350_PRESSURE_HPA, LAT_m12, LON_m12)

    t_inter = np.array([19.0, 20.0, 21.0, 22.0, 23.0, 25.0])
    T_int, LAT_int = np.meshgrid(t_inter, arc_lats, indexing="ij")
    LON_int = seventh_arc_lon(LAT_int)
    err_6h_cub_vs_lin = compute_reanalysis_divergence(m_a_ncep2, m_b_ncep2, T_int, FL350_PRESSURE_HPA, LAT_int, LON_int)

    temporal_6hr = {
        "open_meteo_era5_100m_6h_linear_vec_rms_ms": float(np.sqrt(np.mean(du_om_lin ** 2 + dv_om_lin ** 2))),
        "open_meteo_era5_100m_6h_linear_vec_p95_ms": float(np.percentile(np.hypot(du_om_lin, dv_om_lin), 95)),
        "open_meteo_era5_100m_6h_cubic_vec_rms_ms": float(np.sqrt(np.mean(du_om_cub ** 2 + dv_om_cub ** 2))),
        "open_meteo_era5_100m_6h_cubic_vec_p95_ms": float(np.percentile(np.hypot(du_om_cub, dv_om_cub), 95)),
        "fl350_ncep2_12h_midpoint_vec_rms_ms": err_12h_fl350["vec_rms_ms"],
        "fl350_ncep2_6h_richardson_est_vec_rms_ms": float(0.25 * err_12h_fl350["vec_rms_ms"]),
        "fl350_ncep2_6h_cubic_vs_linear_vec_rms_ms": err_6h_cub_vs_lin["vec_rms_ms"],
    }

    # 5. Latitude-by-latitude profile along 25S-40S at 00:19 UTC (FL350)
    profile_7th = []
    for i, lat in enumerate(arc_lats):
        profile_7th.append({
            "lat_deg": float(lat),
            "lon_7th_deg": float(arc_lons[i]),
            "ncep1_u_ms": float(qa_fl350["u"][i]),
            "ncep1_v_ms": float(qa_fl350["v"][i]),
            "ncep1_spd_ms": float(qa_fl350["speed"][i]),
            "ncep1_temp_k": float(qa_fl350["temp_k"][i]),
            "ncep2_u_ms": float(q2_fl350["u"][i]),
            "ncep2_v_ms": float(q2_fl350["v"][i]),
            "ncep2_spd_ms": float(q2_fl350["speed"][i]),
            "ncep2_temp_k": float(q2_fl350["temp_k"][i]),
            "du_ncep2_minus_ncep1_ms": float(q2_fl350["u"][i] - qa_fl350["u"][i]),
            "dv_ncep2_minus_ncep1_ms": float(q2_fl350["v"][i] - qa_fl350["v"][i]),
            "ncep1_shear_ms_per_km": float(qa_shear["shear_ms_per_km"][i]),
            "ncep1_ri": float(qa_shear["ri"][i]),
            "ncep1_trop_k": float(qa_trop["trop_temp_k"][i]),
            "era5_mslp_00Z_hpa": float(om_era5["mslp_hpa"][24, i]),
            "era5_spd100m_00Z_ms": float(np.hypot(om_era5["u100"][24, i], om_era5["v100"][24, i])),
        })

    # 6. Trajectory propagation & wind-error -> 7th-arc latitude/BFO sensitivity
    t0_sio = 18.0 + 25.0 / 60.0
    dur_sio = 5.90
    lat0_sio, lon0_sio = 6.5, 96.3

    jac_ncep1_m84 = wind_sensitivity_jacobian(m_b_ncep1, t0_sio, dur_sio, lat0_sio, lon0_sio, mach=0.84, n_steps=45)
    jac_ncep1_m82 = wind_sensitivity_jacobian(m_b_ncep1, t0_sio, dur_sio, lat0_sio, lon0_sio, mach=0.82, n_steps=45)
    jac_ncep2_m84 = wind_sensitivity_jacobian(m_b_ncep2, t0_sio, dur_sio, lat0_sio, lon0_sio, mach=0.84, n_steps=45)
    jac_ncep1_1941 = wind_sensitivity_jacobian(m_b_ncep1, 19.0 + 41.0 / 60.0, 4.6333, 2.0, 95.0, mach=0.84, n_steps=45)

    tr_ncep1_a = solve_seventh_arc_heading(m_a_ncep1, t0_sio, dur_sio, lat0_sio, lon0_sio, mach=0.84, n_steps=45)
    tr_ncep1_b = solve_seventh_arc_heading(m_b_ncep1, t0_sio, dur_sio, lat0_sio, lon0_sio, mach=0.84, n_steps=45)
    tr_ncep2_b = solve_seventh_arc_heading(m_b_ncep2, t0_sio, dur_sio, lat0_sio, lon0_sio, mach=0.84, n_steps=45)
    tr_ncep2_fh = propagate_trajectory(m_b_ncep2, t0_sio, dur_sio, lat0_sio, lon0_sio, tr_ncep1_b["heading_true_deg"], mach=0.84, n_steps=45)

    km_per_deg = (np.pi / 180.0) * R_EARTH / 1000.0
    reanalysis_trajectory_shifts = {
        "ncep1_trilinear_bto_lat_end": tr_ncep1_a["lat_end"],
        "ncep1_bicubic_bto_lat_end": tr_ncep1_b["lat_end"],
        "ncep1_bicubic_bto_lon_end": tr_ncep1_b["lon_end"],
        "ncep1_bicubic_bto_heading_deg": tr_ncep1_b["heading_true_deg"],
        "ncep2_bicubic_bto_lat_end": tr_ncep2_b["lat_end"],
        "bto_dlat_ncep2_minus_ncep1_deg": float(tr_ncep2_b["lat_end"] - tr_ncep1_b["lat_end"]),
        "bto_dkm_ncep2_minus_ncep1_km": float((tr_ncep2_b["lat_end"] - tr_ncep1_b["lat_end"]) * km_per_deg),
        "bto_dlat_bicubic_minus_trilinear_deg": float(tr_ncep1_b["lat_end"] - tr_ncep1_a["lat_end"]),
        "fixed_hdg_dlat_ncep2_minus_ncep1_deg": float(tr_ncep2_fh["lat_end"] - tr_ncep1_b["lat_end"]),
        "fixed_hdg_dpsi_ncep2_minus_ncep1_deg": float(tr_ncep2_fh["psi_end_deg"] - tr_ncep1_b["psi_end_deg"]),
    }

    out = {
        "unblinded_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "raw_ncep_consistency_check": raw_check,
        "climatology_anomaly_2014_03_08_0019Z": climatology_anomaly,
        "model_b_geostrophic_consistency": geostrophic_consistency,
        "divergence_7th_arc_fl350_18Z_01Z": div_fl350,
        "divergence_7th_arc_250hpa_18Z_01Z": div_250,
        "divergence_7th_arc_era5_100m_vs_ncep_1000hpa": div_era5_vs_ncep_100m_1000hpa,
        "temporal_6hr_interp_error": temporal_6hr,
        "sensitivity_jacobians": {
            "ncep1_1825Z_5p9h_M084": jac_ncep1_m84,
            "ncep1_1825Z_5p9h_M082": jac_ncep1_m82,
            "ncep2_1825Z_5p9h_M084": jac_ncep2_m84,
            "ncep1_1941Z_4p63h_M084": jac_ncep1_1941,
        },
        "reanalysis_trajectory_shifts": reanalysis_trajectory_shifts,
        "profile_7th_arc_0019Z_fl350": profile_7th,
    }

    out_path = Path(__file__).resolve().parent.parent / "results" / "march8_unblinded_results.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote {out_path}")
    print(json.dumps({
        "raw_ncep_consistency_check": raw_check,
        "climatology_anomaly": climatology_anomaly,
        "geostrophic_consistency": geostrophic_consistency,
        "ncep2_minus_ncep1_fl350": div_fl350["ncep2_minus_ncep1_bicubic"],
        "era5_100m_minus_ncep1_1000hpa": div_era5_vs_ncep_100m_1000hpa["era5_100m_minus_ncep1_1000hpa"],
        "temporal_6hr": temporal_6hr,
        "jac_ncep1_M084": jac_ncep1_m84,
        "reanalysis_trajectory_shifts": reanalysis_trajectory_shifts,
    }, indent=2))


if __name__ == "__main__":
    main()
