"""Physical constants and Inmarsat-3F1 7th-arc spherical geometry."""

import numpy as np

# Earth & atmospheric constants
R_EARTH = 6_371_000.0          # Mean Earth radius [m]
G0 = 9.80665                   # Standard gravity [m s^-2]
OMEGA_EARTH = 7.292115e-5      # Earth angular rotation rate [rad s^-1]
R_DRY = 287.058                # Specific gas constant for dry air [J kg^-1 K^-1]
GAMMA_AIR = 1.4                # Ratio of specific heats for dry air
KAPPA_AIR = 0.2857142857142857 # R_d / c_p
P0_HPA = 1000.0                # Reference pressure [hPa]
C_LIGHT = 299_792_458.0        # Speed of light [m s^-1]

# Inmarsat-3F1 geostationary satellite parameters at 2014-03-08 00:19 UTC (public geometry)
SAT_LAT_DEG = 1.57             # Sub-satellite latitude [deg N]
SAT_LON_DEG = 64.52            # Sub-satellite longitude [deg E]
SAT_ORBIT_RADIUS_M = 42_164_000.0  # Geostationary orbital radius [m]
SEVENTH_ARC_CENTRAL_ANGLE_DEG = 44.9  # Great-circle central angle from sub-sat point [deg]
INMARSAT_L_BAND_HZ = 1_646_652_500.0  # L-band uplink frequency [Hz]

# Flight level FL350 standard pressure (ISA)
FL350_PRESSURE_HPA = 238.42


def coriolis_f(lat_deg):
    """Coriolis parameter f = 2 * Omega * sin(lat) [s^-1]. Negative in Southern Hemisphere."""
    return 2.0 * OMEGA_EARTH * np.sin(np.deg2rad(lat_deg))


def speed_of_sound(temp_k):
    """Local speed of sound a = sqrt(gamma * R_d * T) [m s^-1]."""
    return np.sqrt(GAMMA_AIR * R_DRY * np.asarray(temp_k, dtype=float))


def potential_temperature(temp_k, pressure_hpa):
    """Potential temperature theta = T * (1000 / p)^kappa [K]."""
    return np.asarray(temp_k, dtype=float) * (P0_HPA / np.asarray(pressure_hpa, dtype=float)) ** KAPPA_AIR


def seventh_arc_lon(lat_deg, psi_deg=SEVENTH_ARC_CENTRAL_ANGLE_DEG,
                    sat_lat_deg=SAT_LAT_DEG, sat_lon_deg=SAT_LON_DEG):
    """
    Eastern-hemisphere longitude [deg E] on the Inmarsat-3F1 7th arc
    at a given latitude lat_deg [deg N].
    """
    phi = np.deg2rad(lat_deg)
    phi_s = np.deg2rad(sat_lat_deg)
    psi = np.deg2rad(psi_deg)
    cos_dlon = (np.cos(psi) - np.sin(phi_s) * np.sin(phi)) / (np.cos(phi_s) * np.cos(phi))
    cos_dlon = np.clip(cos_dlon, -1.0, 1.0)
    return sat_lon_deg + np.rad2deg(np.arccos(cos_dlon))


def central_angle_to_sat_deg(lat_deg, lon_deg,
                             sat_lat_deg=SAT_LAT_DEG, sat_lon_deg=SAT_LON_DEG):
    """Great-circle central angle [deg] between (lat_deg, lon_deg) and sub-satellite point."""
    phi = np.deg2rad(lat_deg)
    phi_s = np.deg2rad(sat_lat_deg)
    dlon = np.deg2rad(lon_deg - sat_lon_deg)
    cos_psi = np.sin(phi_s) * np.sin(phi) + np.cos(phi_s) * np.cos(phi) * np.cos(dlon)
    return np.rad2deg(np.arccos(np.clip(cos_psi, -1.0, 1.0)))


def sat_los_unit_enu(lat_deg, lon_deg, alt_m=10_668.0,
                     sat_lat_deg=SAT_LAT_DEG, sat_lon_deg=SAT_LON_DEG,
                     sat_r_m=SAT_ORBIT_RADIUS_M):
    """
    Unit line-of-sight vector from aircraft at (lat_deg, lon_deg, alt_m) to Inmarsat-3F1,
    expressed in local East-North-Up (ENU) coordinates.
    """
    phi = np.deg2rad(lat_deg)
    lam = np.deg2rad(lon_deg)
    phi_s = np.deg2rad(sat_lat_deg)
    lam_s = np.deg2rad(sat_lon_deg)

    ra = R_EARTH + alt_m
    r_ac = np.array([
        ra * np.cos(phi) * np.cos(lam),
        ra * np.cos(phi) * np.sin(lam),
        ra * np.sin(phi),
    ])
    r_sat = np.array([
        sat_r_m * np.cos(phi_s) * np.cos(lam_s),
        sat_r_m * np.cos(phi_s) * np.sin(lam_s),
        sat_r_m * np.sin(phi_s),
    ])
    diff = r_sat - r_ac
    los_ecef = diff / np.linalg.norm(diff)

    # Local ENU basis vectors in ECEF
    e_east = np.array([-np.sin(lam), np.cos(lam), 0.0])
    e_north = np.array([-np.sin(phi) * np.cos(lam), -np.sin(phi) * np.sin(lam), np.cos(phi)])
    e_up = np.array([np.cos(phi) * np.cos(lam), np.cos(phi) * np.sin(lam), np.sin(phi)])

    return np.array([
        float(np.dot(los_ecef, e_east)),
        float(np.dot(los_ecef, e_north)),
        float(np.dot(los_ecef, e_up)),
    ])


def bfo_shift_hz(du_east_ms, dv_north_ms, lat_deg, lon_deg, alt_m=10_668.0):
    """
    Doppler BFO shift [Hz] induced by horizontal ground-velocity perturbation
    (du_east_ms, dv_north_ms) at (lat_deg, lon_deg) relative to Inmarsat-3F1.
    """
    enu = sat_los_unit_enu(lat_deg, lon_deg, alt_m=alt_m)
    v_los = du_east_ms * enu[0] + dv_north_ms * enu[1]
    return (INMARSAT_L_BAND_HZ / C_LIGHT) * v_los
