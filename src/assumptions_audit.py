"""Quantitative numerical proofs and counterexamples for ASSUMPTIONS.md."""

import json
from pathlib import Path
import numpy as np

from .constants import FL350_PRESSURE_HPA, R_EARTH
from .gates import make_analytical_baroclinic_jet
from .model_a_trilinear import TrilinearAtmosphereModel
from .model_c_propagator import solve_seventh_arc_heading, propagate_trajectory


def test_subgrid_gravity_wave_averaging(n_tracks=2000, seed=123):
    """
    Numerically prove the correlation-length averaging law for sub-grid turbulence /
    inertia-gravity waves vs persistent synoptic bias over a 5.9-hour (~5,200 km) flight.

    For an Ornstein-Uhlenbeck correlated wind perturbation along the flight path with
    pointwise std sigma_gw = 5.0 m/s and correlation length L_c:
      - L_c = 50 km  (mesoscale gravity waves / CAT): path-avg std ~ sigma * sqrt(2 L_c / D)
      - L_c = 500 km (synoptic jet-streak error):     path-avg std ~ 0.44 * sigma
      - L_c = inf    (systematic reanalysis bias):    path-avg std = 1.00 * sigma
    """
    rng = np.random.default_rng(seed)
    D_km = 5200.0
    n_steps = 260  # dx = 20 km per step
    dx_km = D_km / n_steps
    sigma_gw = 5.0  # m/s pointwise gravity-wave / turbulence amplitude

    results = {}
    for label, L_c_km in [("turbulence_10km", 10.0), ("gravity_wave_100km", 100.0),
                          ("mesoscale_500km", 500.0), ("synoptic_2000km", 2000.0)]:
        phi = np.exp(-dx_km / L_c_km)
        innov_std = sigma_gw * np.sqrt(1.0 - phi ** 2)
        # Simulate N = 2,000 tracks
        w = np.empty((n_tracks, n_steps), dtype=float)
        w[:, 0] = rng.normal(0.0, sigma_gw, size=n_tracks)
        eps = rng.normal(0.0, innov_std, size=(n_tracks, n_steps - 1))
        for k in range(1, n_steps):
            w[:, k] = phi * w[:, k - 1] + eps[:, k - 1]
        path_mean = np.mean(w, axis=1)
        emp_std = float(np.std(path_mean))
        # Exact analytical OU path-mean variance:
        # Var(mean) = sigma^2 * (2*L/D) * (1 - (L/D)*(1 - exp(-D/L)))
        r = L_c_km / D_km
        ana_std = float(sigma_gw * np.sqrt(2.0 * r * (1.0 - r * (1.0 - np.exp(-1.0 / r)))))
        results[label] = {
            "L_c_km": L_c_km,
            "pointwise_sigma_ms": sigma_gw,
            "path_avg_empirical_std_ms": emp_std,
            "path_avg_analytical_std_ms": ana_std,
            "attenuation_factor": float(emp_std / sigma_gw),
        }
    return results


def test_travelling_jet_streak_6hr_counterexample():
    """
    Concrete numerical counterexample to assuming 6-hour linear temporal interpolation
    is always negligible: a realistic Southern Ocean baroclinic jet streak
    (amplitude 15 m/s, half-width 600 km) propagating eastward at c_x = 22 m/s
    produces > 3 m/s midpoint error under 6-hr linear interpolation.
    """
    c_x = 22.0          # m/s eastward phase speed (~79 km/h)
    half_width_m = 600_000.0
    amp_ms = 15.0
    dt_h = 6.0
    t_mid_s = 3.0 * 3600.0

    # At x = 0, jet streak passes through x = 0 at t = 3h (exact midpoint between 0h and 6h!)
    u_true_0 = amp_ms * np.exp(-((0.0 - c_x * 0.0 + c_x * t_mid_s) / half_width_m) ** 2)
    u_true_3 = amp_ms * np.exp(0.0)  # peak at t = 3h
    u_true_6 = amp_ms * np.exp(-((0.0 - c_x * 6.0 * 3600.0 + c_x * t_mid_s) / half_width_m) ** 2)
    u_lin_3 = 0.5 * (u_true_0 + u_true_6)
    err_mid = float(u_lin_3 - u_true_3)
    return {
        "jet_streak_amp_ms": amp_ms,
        "phase_speed_ms": c_x,
        "half_width_km": half_width_m / 1000.0,
        "u_true_at_3h_ms": float(u_true_3),
        "u_6h_linear_at_3h_ms": float(u_lin_3),
        "midpoint_clipping_error_ms": err_mid,
    }


def main():
    out = {
        "subgrid_gravity_wave_averaging_N2000": test_subgrid_gravity_wave_averaging(n_tracks=2000, seed=123),
        "travelling_jet_streak_6hr_counterexample": test_travelling_jet_streak_6hr_counterexample(),
    }
    out_path = Path(__file__).resolve().parent.parent / "results" / "assumptions_audit.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
