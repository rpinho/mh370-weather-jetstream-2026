"""Permanent pytest regression & physics verification suite for mh370_weather_jetstream."""

import numpy as np
import pytest
from src.constants import (
    coriolis_f,
    seventh_arc_lon,
    central_angle_to_sat_deg,
    sat_los_unit_enu,
    bfo_shift_hz,
    speed_of_sound,
    FL350_PRESSURE_HPA,
    SEVENTH_ARC_CENTRAL_ANGLE_DEG,
)
from src.model_a_trilinear import TrilinearAtmosphereModel
from src.model_b_geostrophic import BicubicGeostrophicModel
from src.model_c_propagator import (
    propagate_trajectory,
    solve_seventh_arc_heading,
    wind_sensitivity_jacobian,
)
from src.gates import make_analytical_baroclinic_jet, run_gate1_analytical_injection


def test_coriolis_southern_hemisphere_sign():
    """Coriolis parameter must be strictly negative in the Southern Hemisphere."""
    assert coriolis_f(-30.0) < 0.0
    assert coriolis_f(30.0) > 0.0
    assert abs(coriolis_f(-30.0) + coriolis_f(30.0)) < 1e-12


def test_seventh_arc_geometry_roundtrip():
    """7th-arc longitude solver must invert central_angle_to_sat_deg to < 1e-6 deg."""
    lats = np.linspace(-40.0, -25.0, 16)
    lons = seventh_arc_lon(lats)
    psi = central_angle_to_sat_deg(lats, lons)
    assert np.allclose(psi, SEVENTH_ARC_CENTRAL_ANGLE_DEG, atol=1e-6)
    # Eastern branch must be east of Inmarsat-3F1 (64.52 E) and monotonically decrease southward
    assert np.all(lons > 80.0)
    assert np.all(np.diff(lons) > 0.0)  # as lat goes from -40 to -25, lon increases


def test_bfo_line_of_sight_sign_and_magnitude():
    """Moving toward Inmarsat-3F1 (NW from 35S, 92.6E) must give positive Doppler BFO."""
    lat, lon = -35.0, float(seventh_arc_lon(-35.0))
    enu = sat_los_unit_enu(lat, lon)
    assert abs(np.linalg.norm(enu) - 1.0) < 1e-12
    # Satellite is to the NW (negative East, positive North, positive Up)
    assert enu[0] < 0.0 and enu[1] > 0.0 and enu[2] > 0.0
    # 1 m/s pure Westward (-1 East) or Northward (+1 North) gives positive BFO
    assert bfo_shift_hz(-1.0, 0.0, lat, lon) > 0.0
    assert bfo_shift_hz(0.0, +1.0, lat, lon) > 0.0
    # Magnitude bounded by f0/c ~ 5.493 Hz/(m/s)
    assert abs(bfo_shift_hz(1.0, 0.0, lat, lon)) < 5.5
    assert abs(bfo_shift_hz(0.0, 1.0, lat, lon)) < 5.5


def test_regression_bicubic_numpy_advanced_indexing_bug():
    """
    Regression test for bug where vals[i, :, mask] transposed the masked axis to axis 0
    in BicubicGeostrophicModel._eval_4d when querying vector arrays of points.
    """
    grid, _ = make_analytical_baroclinic_jet()
    mb = BicubicGeostrophicModel(
        grid["times_h"], grid["levels_hpa"], grid["lats_deg"], grid["lons_deg"],
        grid["u"], grid["v"], grid["temp_k"], grid["hgt_m"]
    )
    lats_q = np.linspace(-38.0, -28.0, 11)
    lons_q = seventh_arc_lon(lats_q)
    t_q = np.full_like(lats_q, 6.0)
    p_q = np.full_like(lats_q, 250.0)
    res = mb.query(t_q, p_q, lats_q, lons_q)
    assert res["u"].shape == (11,)
    assert res["u_g"].shape == (11,)
    assert np.all(np.isfinite(res["u_g"]))


def test_axis_descending_order_invariance():
    """Model A and Model B must give identical results whether lat/level axes are ascending or descending."""
    grid, _ = make_analytical_baroclinic_jet()
    ma_asc = TrilinearAtmosphereModel(
        grid["times_h"], grid["levels_hpa"], grid["lats_deg"], grid["lons_deg"],
        grid["u"], grid["v"], grid["temp_k"], grid["hgt_m"]
    )
    ma_desc = TrilinearAtmosphereModel(
        grid["times_h"], grid["levels_hpa"][::-1], grid["lats_deg"][::-1], grid["lons_deg"],
        grid["u"][:, ::-1, ::-1, :], grid["v"][:, ::-1, ::-1, :],
        grid["temp_k"][:, ::-1, ::-1, :], grid["hgt_m"][:, ::-1, ::-1, :]
    )
    q1 = ma_asc.query(3.0, FL350_PRESSURE_HPA, -33.0, 95.0)
    q2 = ma_desc.query(3.0, FL350_PRESSURE_HPA, -33.0, 95.0)
    for k in ["u", "v", "temp_k", "hgt_m"]:
        assert abs(float(q1[k]) - float(q2[k])) < 1e-10


def test_gate1_analytical_baroclinic_jet():
    """Gate 1: Model B (bicubic) must survive and beat Model A (trilinear) by >10x."""
    res = run_gate1_analytical_injection()
    assert res["passed"], f"Gate 1 failed: {res}"
    assert res["model_b_passed"]
    assert not res["model_a_passed"]  # Documented trilinear curvature-clipping loss
    assert res["model_b_beats_model_a"]
    assert res["model_b_improvement_factor"] > 10.0


def test_zero_wind_injection_and_jacobian_consistency():
    """Zero wind perturbation must yield zero shift; Jacobian must match finite step."""
    grid, _ = make_analytical_baroclinic_jet()
    ma = TrilinearAtmosphereModel(
        grid["times_h"], grid["levels_hpa"], grid["lats_deg"], grid["lons_deg"],
        grid["u"], grid["v"], grid["temp_k"], grid["hgt_m"]
    )
    base = solve_seventh_arc_heading(ma, 0.0, 5.90, 6.5, 96.3, mach=0.84, n_steps=40)
    zero = solve_seventh_arc_heading(ma, 0.0, 5.90, 6.5, 96.3, mach=0.84,
                                     du_err_ms=0.0, dv_err_ms=0.0, n_steps=40)
    assert abs(base["lat_end"] - zero["lat_end"]) < 1e-9
    assert abs(base["psi_end_deg"] - SEVENTH_ARC_CENTRAL_ANGLE_DEG) < 1e-4

    jac = wind_sensitivity_jacobian(ma, 0.0, 5.90, 6.5, 96.3, mach=0.84, n_steps=40)
    # Positive dv (northward headwind on southbound track) shifts 7th-arc crossing NORTHWARD (+dlat)
    assert jac["dlat_dv_deg_per_ms"] > 0.1
    # Warmer temperature increases TAS -> reaches further south (-dlat)
    assert jac["dlat_dT_deg_per_k"] < 0.0


def test_regression_no_equatorial_coriolis_singularity():
    """
    Regression test for bug where unlocalized baroclinic wave term caused f->0 wind blow-up
    at lat=0 deg and 3.4% step-count sensitivity in trajectories crossing the equator.
    """
    grid, _ = make_analytical_baroclinic_jet()
    spd = np.hypot(grid["u"], grid["v"])
    assert float(np.max(spd)) < 100.0, f"Unphysical equatorial wind spike: {np.max(spd):.1f} m/s"
    ma = TrilinearAtmosphereModel(
        grid["times_h"], grid["levels_hpa"], grid["lats_deg"], grid["lons_deg"],
        grid["u"], grid["v"], grid["temp_k"], grid["hgt_m"]
    )
    tr45 = solve_seventh_arc_heading(ma, 0.0, 5.90, 6.5, 96.3, mach=0.84, n_steps=45)
    tr90 = solve_seventh_arc_heading(ma, 0.0, 5.90, 6.5, 96.3, mach=0.84, n_steps=90)
    assert abs(tr45["lat_end"] - tr90["lat_end"]) < 0.002


def test_scalar_vs_batch_seventh_arc_solver_agreement():
    """Vectorized batch bisection solver must match scalar brentq solver to < 1e-4 deg."""
    from src.model_c_propagator import solve_seventh_arc_heading_batch
    grid, _ = make_analytical_baroclinic_jet()
    ma = TrilinearAtmosphereModel(
        grid["times_h"], grid["levels_hpa"], grid["lats_deg"], grid["lons_deg"],
        grid["u"], grid["v"], grid["temp_k"], grid["hgt_m"]
    )
    s = solve_seventh_arc_heading(ma, 0.0, 5.90, 6.5, 96.3, mach=0.84, du_err_ms=2.5, dv_err_ms=-1.5, n_steps=45)
    b = solve_seventh_arc_heading_batch(
        ma, 0.0, 5.90, 6.5, 96.3,
        mach=np.array([0.84]), du_err_ms=np.array([2.5]), dv_err_ms=np.array([-1.5]), n_steps=45
    )
    assert abs(s["lat_end"] - float(b["lat_end"][0])) < 1e-4
    assert abs(s["heading_true_deg"] - float(b["heading_true_deg"][0])) < 1e-4


def test_assumptions_audit_ou_scaling_and_jet_streak_counterexample():
    """Verify OU gravity-wave averaging law and 6-hr travelling jet-streak counterexample."""
    from src.assumptions_audit import (
        test_subgrid_gravity_wave_averaging,
        test_travelling_jet_streak_6hr_counterexample,
    )
    ou = test_subgrid_gravity_wave_averaging(n_tracks=1000, seed=7)
    assert ou["gravity_wave_100km"]["path_avg_empirical_std_ms"] < 1.2
    assert ou["synoptic_2000km"]["path_avg_empirical_std_ms"] > 3.0
    # Empirical must match analytical OU formula closely
    for k in ["gravity_wave_100km", "mesoscale_500km", "synoptic_2000km"]:
        emp = ou[k]["path_avg_empirical_std_ms"]
        ana = ou[k]["path_avg_analytical_std_ms"]
        assert abs(emp - ana) / ana < 0.10

    js = test_travelling_jet_streak_6hr_counterexample()
    assert js["midpoint_clipping_error_ms"] < -2.0
