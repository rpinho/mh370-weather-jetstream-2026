"""Model C: Multi-Reanalysis Divergence & 7th-Arc BTO/BFO Wind-Error Propagator."""

import numpy as np
from scipy.optimize import brentq
from .constants import (
    R_EARTH,
    FL350_PRESSURE_HPA,
    SEVENTH_ARC_CENTRAL_ANGLE_DEG,
    speed_of_sound,
    central_angle_to_sat_deg,
    bfo_shift_hz,
)


def compute_reanalysis_divergence(model_ref, model_cmp, times_h, p_hpa, lats_deg, lons_deg):
    """
    Compare two atmospheric models (model_cmp - model_ref) on a set of query points.
    Returns bias, RMS, vector RMS, 95th percentile, and max absolute discrepancies.
    """
    q_ref = model_ref.query(times_h, p_hpa, lats_deg, lons_deg)
    q_cmp = model_cmp.query(times_h, p_hpa, lats_deg, lons_deg)

    du = q_cmp["u"] - q_ref["u"]
    dv = q_cmp["v"] - q_ref["v"]
    dspeed = q_cmp["speed"] - q_ref["speed"]
    dt = q_cmp["temp_k"] - q_ref["temp_k"]
    vec_err = np.hypot(du, dv)

    return {
        "n_points": int(du.size),
        "du_bias_ms": float(np.mean(du)),
        "dv_bias_ms": float(np.mean(dv)),
        "du_rms_ms": float(np.sqrt(np.mean(du ** 2))),
        "dv_rms_ms": float(np.sqrt(np.mean(dv ** 2))),
        "vec_rms_ms": float(np.sqrt(np.mean(vec_err ** 2))),
        "vec_p95_ms": float(np.percentile(vec_err, 95)),
        "vec_max_ms": float(np.max(vec_err)),
        "speed_bias_ms": float(np.mean(dspeed)),
        "speed_rms_ms": float(np.sqrt(np.mean(dspeed ** 2))),
        "temp_bias_k": float(np.mean(dt)),
        "temp_rms_k": float(np.sqrt(np.mean(dt ** 2))),
        "temp_p95_k": float(np.percentile(np.abs(dt), 95)),
    }


def evaluate_temporal_6hr_error(model_hourly, model_6hr_linear, model_6hr_cubic,
                                intermediate_times_h, p_hpa, lats_deg, lons_deg):
    """
    Quantify 6-hour temporal interpolation error by comparing 6-hourly subsampled
    interpolators (linear and cubic) against true 1-hourly ERA5 at intermediate hours.
    """
    lin = compute_reanalysis_divergence(model_hourly, model_6hr_linear, intermediate_times_h, p_hpa, lats_deg, lons_deg)
    cub = compute_reanalysis_divergence(model_hourly, model_6hr_cubic, intermediate_times_h, p_hpa, lats_deg, lons_deg)
    return {"linear_6hr_vs_1hr": lin, "cubic_6hr_vs_1hr": cub}


def propagate_trajectory(
    atm_model,
    t0_h,
    duration_h,
    lat0_deg,
    lon0_deg,
    heading_true_deg,
    mach=0.84,
    p_hpa=FL350_PRESSURE_HPA,
    du_err_ms=0.0,
    dv_err_ms=0.0,
    dtemp_err_k=0.0,
    n_steps=180,
):
    """
    Integrate a constant-true-heading, constant-Mach cruise trajectory using RK2 midpoint
    integration over duration_h hours.

    heading_true_deg: clockwise from true North (e.g. 180 = due South, 190 = SSW).
    du_err_ms, dv_err_ms, dtemp_err_k: constant (or callable f(t_h, lat, lon)) perturbations
    added to the atmospheric model.
    """
    dt_s = (duration_h * 3600.0) / n_steps
    dt_h = duration_h / n_steps
    chi = np.deg2rad(heading_true_deg)
    sin_chi = np.sin(chi)
    cos_chi = np.cos(chi)

    lat = float(lat0_deg)
    lon = float(lon0_deg)
    t = float(t0_h)

    lats = np.empty(n_steps + 1, dtype=float)
    lons = np.empty(n_steps + 1, dtype=float)
    ts = np.empty(n_steps + 1, dtype=float)
    lats[0], lons[0], ts[0] = lat, lon, t

    def _vel(ti, lati, loni):
        if atm_model is None:
            u, v, temp = 0.0, 0.0, 218.8  # ISA FL350
        else:
            q_fn = getattr(atm_model, "query_uvt", atm_model.query)
            q = q_fn(ti, p_hpa, lati, loni)
            u = float(q["u"])
            v = float(q["v"])
            temp = float(q["temp_k"])

        du = du_err_ms(ti, lati, loni) if callable(du_err_ms) else float(du_err_ms)
        dv = dv_err_ms(ti, lati, loni) if callable(dv_err_ms) else float(dv_err_ms)
        dT = dtemp_err_k(ti, lati, loni) if callable(dtemp_err_k) else float(dtemp_err_k)

        tas = mach * float(speed_of_sound(temp + dT))
        v_east = tas * sin_chi + u + du
        v_north = tas * cos_chi + v + dv
        return v_east, v_north

    for k in range(n_steps):
        ve1, vn1 = _vel(t, lat, lon)
        dlat1 = np.rad2deg((vn1 * dt_s) / R_EARTH)
        dlon1 = np.rad2deg((ve1 * dt_s) / (R_EARTH * np.cos(np.deg2rad(lat))))

        ve2, vn2 = _vel(t + 0.5 * dt_h, lat + 0.5 * dlat1, lon + 0.5 * dlon1)
        dlat2 = np.rad2deg((vn2 * dt_s) / R_EARTH)
        dlon2 = np.rad2deg((ve2 * dt_s) / (R_EARTH * np.cos(np.deg2rad(lat + 0.5 * dlat1))))

        lat += dlat2
        lon += dlon2
        t += dt_h
        lats[k + 1], lons[k + 1], ts[k + 1] = lat, lon, t

    ve_end, vn_end = _vel(t, lat, lon)
    psi_end = float(central_angle_to_sat_deg(lat, lon))
    return {
        "lat_end": lat,
        "lon_end": lon,
        "psi_end_deg": psi_end,
        "v_east_end": ve_end,
        "v_north_end": vn_end,
        "lats": lats,
        "lons": lons,
        "times_h": ts,
    }


def solve_seventh_arc_heading(
    atm_model,
    t0_h,
    duration_h,
    lat0_deg,
    lon0_deg,
    mach=0.84,
    p_hpa=FL350_PRESSURE_HPA,
    du_err_ms=0.0,
    dv_err_ms=0.0,
    dtemp_err_k=0.0,
    target_psi_deg=SEVENTH_ARC_CENTRAL_ANGLE_DEG,
    heading_bracket=(165.0, 215.0),
    n_steps=120,
):
    """
    Solve for the constant true heading that places the aircraft on the 7th arc
    (central angle = target_psi_deg from Inmarsat-3F1) at exact t = t0_h + duration_h.
    """
    def residual(hdg):
        res = propagate_trajectory(
            atm_model, t0_h, duration_h, lat0_deg, lon0_deg, hdg,
            mach=mach, p_hpa=p_hpa,
            du_err_ms=du_err_ms, dv_err_ms=dv_err_ms, dtemp_err_k=dtemp_err_k,
            n_steps=n_steps,
        )
        return res["psi_end_deg"] - target_psi_deg

    # Scan bracket to find a clean sign change (southern branch: higher heading -> more west/south)
    grid = np.linspace(heading_bracket[0], heading_bracket[1], 21)
    vals = [residual(h) for h in grid]
    a, b = None, None
    for i in range(len(grid) - 1):
        if vals[i] == 0.0:
            a = b = grid[i]
            break
        if vals[i] * vals[i + 1] < 0.0:
            a, b = grid[i], grid[i + 1]
            break

    if a is None:
        raise ValueError(
            f"No 7th-arc intersection found in heading bracket {heading_bracket}: "
            f"psi residuals range [{min(vals):.2f}, {max(vals):.2f}] deg"
        )

    hdg_star = a if a == b else brentq(residual, a, b, xtol=1e-6, rtol=1e-6)
    traj = propagate_trajectory(
        atm_model, t0_h, duration_h, lat0_deg, lon0_deg, hdg_star,
        mach=mach, p_hpa=p_hpa,
        du_err_ms=du_err_ms, dv_err_ms=dv_err_ms, dtemp_err_k=dtemp_err_k,
        n_steps=n_steps,
    )
    traj["heading_true_deg"] = float(hdg_star)
    return traj


def wind_sensitivity_jacobian(
    atm_model,
    t0_h,
    duration_h,
    lat0_deg,
    lon0_deg,
    mach=0.84,
    p_hpa=FL350_PRESSURE_HPA,
    eps_wind_ms=1.0,
    eps_temp_k=1.0,
    n_steps=120,
):
    """
    Compute finite-difference BTO-constrained sensitivities at the 7th arc:
      - dlat_du [deg / (m/s)] and dkm_du [km / (m/s)]
      - dlat_dv [deg / (m/s)] and dkm_dv [km / (m/s)]
      - dlat_dT [deg / K]
      - dbfo_du [Hz / (m/s)] and dbfo_dv [Hz / (m/s)] (both fixed-heading and BTO-constrained)
    """
    base = solve_seventh_arc_heading(
        atm_model, t0_h, duration_h, lat0_deg, lon0_deg, mach=mach, p_hpa=p_hpa, n_steps=n_steps
    )
    u_plus = solve_seventh_arc_heading(
        atm_model, t0_h, duration_h, lat0_deg, lon0_deg, mach=mach, p_hpa=p_hpa,
        du_err_ms=+eps_wind_ms, n_steps=n_steps
    )
    u_minus = solve_seventh_arc_heading(
        atm_model, t0_h, duration_h, lat0_deg, lon0_deg, mach=mach, p_hpa=p_hpa,
        du_err_ms=-eps_wind_ms, n_steps=n_steps
    )
    v_plus = solve_seventh_arc_heading(
        atm_model, t0_h, duration_h, lat0_deg, lon0_deg, mach=mach, p_hpa=p_hpa,
        dv_err_ms=+eps_wind_ms, n_steps=n_steps
    )
    v_minus = solve_seventh_arc_heading(
        atm_model, t0_h, duration_h, lat0_deg, lon0_deg, mach=mach, p_hpa=p_hpa,
        dv_err_ms=-eps_wind_ms, n_steps=n_steps
    )
    t_plus = solve_seventh_arc_heading(
        atm_model, t0_h, duration_h, lat0_deg, lon0_deg, mach=mach, p_hpa=p_hpa,
        dtemp_err_k=+eps_temp_k, n_steps=n_steps
    )
    t_minus = solve_seventh_arc_heading(
        atm_model, t0_h, duration_h, lat0_deg, lon0_deg, mach=mach, p_hpa=p_hpa,
        dtemp_err_k=-eps_temp_k, n_steps=n_steps
    )

    dlat_du = (u_plus["lat_end"] - u_minus["lat_end"]) / (2.0 * eps_wind_ms)
    dlat_dv = (v_plus["lat_end"] - v_minus["lat_end"]) / (2.0 * eps_wind_ms)
    dlat_dT = (t_plus["lat_end"] - t_minus["lat_end"]) / (2.0 * eps_temp_k)

    # Fixed-heading BFO shift per m/s direct wind perturbation at 7th-arc endpoint
    dbfo_du_direct = float(bfo_shift_hz(1.0, 0.0, base["lat_end"], base["lon_end"]))
    dbfo_dv_direct = float(bfo_shift_hz(0.0, 1.0, base["lat_end"], base["lon_end"]))

    # BTO-constrained BFO shift per m/s (includes heading re-adjustment)
    dve_du = (u_plus["v_east_end"] - u_minus["v_east_end"]) / (2.0 * eps_wind_ms)
    dvn_du = (u_plus["v_north_end"] - u_minus["v_north_end"]) / (2.0 * eps_wind_ms)
    dve_dv = (v_plus["v_east_end"] - v_minus["v_east_end"]) / (2.0 * eps_wind_ms)
    dvn_dv = (v_plus["v_north_end"] - v_minus["v_north_end"]) / (2.0 * eps_wind_ms)
    dbfo_du_bto = float(bfo_shift_hz(dve_du, dvn_du, base["lat_end"], base["lon_end"]))
    dbfo_dv_bto = float(bfo_shift_hz(dve_dv, dvn_dv, base["lat_end"], base["lon_end"]))

    km_per_deg = (np.pi / 180.0) * R_EARTH / 1000.0
    return {
        "base_lat_end": base["lat_end"],
        "base_lon_end": base["lon_end"],
        "base_heading_deg": base["heading_true_deg"],
        "dlat_du_deg_per_ms": float(dlat_du),
        "dlat_dv_deg_per_ms": float(dlat_dv),
        "dlat_dT_deg_per_k": float(dlat_dT),
        "dkm_du_km_per_ms": float(dlat_du * km_per_deg),
        "dkm_dv_km_per_ms": float(dlat_dv * km_per_deg),
        "dbfo_du_direct_hz_per_ms": dbfo_du_direct,
        "dbfo_dv_direct_hz_per_ms": dbfo_dv_direct,
        "dbfo_du_bto_hz_per_ms": dbfo_du_bto,
        "dbfo_dv_bto_hz_per_ms": dbfo_dv_bto,
    }


def propagate_trajectory_batch(
    atm_model,
    t0_h,
    duration_h,
    lat0_deg,
    lon0_deg,
    heading_true_deg,
    mach=0.84,
    p_hpa=FL350_PRESSURE_HPA,
    du_err_ms=0.0,
    dv_err_ms=0.0,
    dtemp_err_k=0.0,
    n_steps=45,
):
    """Vectorized RK2 midpoint trajectory propagator for N simultaneous tracks."""
    hdg = np.asarray(heading_true_deg, dtype=float)
    n = hdg.shape[0]
    mach_a = np.broadcast_to(np.asarray(mach, dtype=float), (n,))
    p_a = np.broadcast_to(np.asarray(p_hpa, dtype=float), (n,))
    du_a = np.broadcast_to(np.asarray(du_err_ms, dtype=float), (n,))
    dv_a = np.broadcast_to(np.asarray(dv_err_ms, dtype=float), (n,))
    dT_a = np.broadcast_to(np.asarray(dtemp_err_k, dtype=float), (n,))

    dt_s = (duration_h * 3600.0) / n_steps
    dt_h = duration_h / n_steps
    chi = np.deg2rad(hdg)
    sin_chi = np.sin(chi)
    cos_chi = np.cos(chi)

    lat = np.full(n, float(lat0_deg), dtype=float)
    lon = np.full(n, float(lon0_deg), dtype=float)
    t = float(t0_h)

    def _vel(ti, lati, loni):
        t_arr = np.full(n, ti, dtype=float)
        q = atm_model.query(t_arr, p_a, lati, loni)
        tas = mach_a * speed_of_sound(q["temp_k"] + dT_a)
        ve = tas * sin_chi + q["u"] + du_a
        vn = tas * cos_chi + q["v"] + dv_a
        return ve, vn

    for _ in range(n_steps):
        ve1, vn1 = _vel(t, lat, lon)
        dlat1 = np.rad2deg((vn1 * dt_s) / R_EARTH)
        dlon1 = np.rad2deg((ve1 * dt_s) / (R_EARTH * np.cos(np.deg2rad(lat))))

        ve2, vn2 = _vel(t + 0.5 * dt_h, lat + 0.5 * dlat1, lon + 0.5 * dlon1)
        dlat2 = np.rad2deg((vn2 * dt_s) / R_EARTH)
        dlon2 = np.rad2deg((ve2 * dt_s) / (R_EARTH * np.cos(np.deg2rad(lat + 0.5 * dlat1))))

        lat = lat + dlat2
        lon = lon + dlon2
        t += dt_h

    ve_end, vn_end = _vel(t, lat, lon)
    psi_end = central_angle_to_sat_deg(lat, lon)
    return {
        "lat_end": lat,
        "lon_end": lon,
        "psi_end_deg": psi_end,
        "v_east_end": ve_end,
        "v_north_end": vn_end,
    }


def solve_seventh_arc_heading_batch(
    atm_model,
    t0_h,
    duration_h,
    lat0_deg,
    lon0_deg,
    mach,
    p_hpa=FL350_PRESSURE_HPA,
    du_err_ms=0.0,
    dv_err_ms=0.0,
    dtemp_err_k=0.0,
    target_psi_deg=SEVENTH_ARC_CENTRAL_ANGLE_DEG,
    heading_bracket=(165.0, 215.0),
    n_steps=45,
    n_bisect=24,
):
    """Vectorized bisection solver placing N tracks simultaneously on the 7th arc."""
    mach_a, p_a, du_a, dv_a, dT_a = np.broadcast_arrays(
        np.asarray(mach, dtype=float),
        np.asarray(p_hpa, dtype=float),
        np.asarray(du_err_ms, dtype=float),
        np.asarray(dv_err_ms, dtype=float),
        np.asarray(dtemp_err_k, dtype=float),
    )
    n = mach_a.shape[0]
    lo = np.full(n, float(heading_bracket[0]), dtype=float)
    hi = np.full(n, float(heading_bracket[1]), dtype=float)

    r_lo = propagate_trajectory_batch(
        atm_model, t0_h, duration_h, lat0_deg, lon0_deg, lo,
        mach=mach_a, p_hpa=p_a, du_err_ms=du_a, dv_err_ms=dv_a, dtemp_err_k=dT_a, n_steps=n_steps
    )["psi_end_deg"] - target_psi_deg

    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        r_mid = propagate_trajectory_batch(
            atm_model, t0_h, duration_h, lat0_deg, lon0_deg, mid,
            mach=mach_a, p_hpa=p_a, du_err_ms=du_a, dv_err_ms=dv_a, dtemp_err_k=dT_a, n_steps=n_steps
        )["psi_end_deg"] - target_psi_deg
        same_sign = (r_lo * r_mid) >= 0.0
        lo = np.where(same_sign, mid, lo)
        r_lo = np.where(same_sign, r_mid, r_lo)
        hi = np.where(same_sign, hi, mid)

    hdg_star = 0.5 * (lo + hi)
    res = propagate_trajectory_batch(
        atm_model, t0_h, duration_h, lat0_deg, lon0_deg, hdg_star,
        mach=mach_a, p_hpa=p_a, du_err_ms=du_a, dv_err_ms=dv_a, dtemp_err_k=dT_a, n_steps=n_steps
    )
    res["heading_true_deg"] = hdg_star
    return res
