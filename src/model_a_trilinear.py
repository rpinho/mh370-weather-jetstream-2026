"""Model A: 4D Trilinear (space-logp + linear time) Pressure-Level Atmospheric Interpolator."""

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from .constants import G0, potential_temperature, speed_of_sound


class TrilinearAtmosphereModel:
    """
    Model A: 4D multilinear interpolation in (time_h, ln(p_hpa), lat_deg, lon_deg).
    Handles arbitrary axis ordering (e.g. descending NCEP/ERA5 lat or pressure levels)
    by sorting all coordinate axes strictly ascending internally.
    """

    def __init__(self, times_h, levels_hpa, lats_deg, lons_deg, u, v, temp_k, hgt_m,
                 vertical_coord="logp"):
        self.vertical_coord = vertical_coord

        t_arr = np.asarray(times_h, dtype=float)
        p_arr = np.asarray(levels_hpa, dtype=float)
        lat_arr = np.asarray(lats_deg, dtype=float)
        lon_arr = np.asarray(lons_deg, dtype=float)

        # Sort axes ascending
        it = np.argsort(t_arr)
        z_raw = np.log(p_arr) if vertical_coord == "logp" else p_arr
        ip = np.argsort(z_raw)
        ilat = np.argsort(lat_arr)
        ilon = np.argsort(lon_arr)

        self.times_h = t_arr[it]
        self.levels_hpa = p_arr[ip]
        self.z_coord = z_raw[ip]
        self.lats_deg = lat_arr[ilat]
        self.lons_deg = lon_arr[ilon]

        def _reorder(arr):
            a = np.asarray(arr, dtype=float)
            a = a[it, :, :, :][:, ip, :, :][:, :, ilat, :][:, :, :, ilon]
            return a

        self.u = _reorder(u)
        self.v = _reorder(v)
        self.temp_k = _reorder(temp_k)
        self.hgt_m = _reorder(hgt_m)

        grid = (self.times_h, self.z_coord, self.lats_deg, self.lons_deg)
        self._interp_u = RegularGridInterpolator(grid, self.u, method="linear", bounds_error=False, fill_value=None)
        self._interp_v = RegularGridInterpolator(grid, self.v, method="linear", bounds_error=False, fill_value=None)
        self._interp_t = RegularGridInterpolator(grid, self.temp_k, method="linear", bounds_error=False, fill_value=None)
        self._interp_z = RegularGridInterpolator(grid, self.hgt_m, method="linear", bounds_error=False, fill_value=None)

    def _make_pts(self, t_h, p_hpa, lat_deg, lon_deg):
        t_h, p_hpa, lat_deg, lon_deg = np.broadcast_arrays(
            np.asarray(t_h, dtype=float),
            np.asarray(p_hpa, dtype=float),
            np.asarray(lat_deg, dtype=float),
            np.asarray(lon_deg, dtype=float),
        )
        zc = np.log(p_hpa) if self.vertical_coord == "logp" else p_hpa
        pts = np.stack([t_h, zc, lat_deg, lon_deg], axis=-1)
        return pts, t_h.shape

    def query(self, t_h, p_hpa, lat_deg, lon_deg):
        """Return dict of (u, v, speed, temp_k, hgt_m) at arbitrary (t_h, p_hpa, lat, lon)."""
        pts, shape = self._make_pts(t_h, p_hpa, lat_deg, lon_deg)
        u = self._interp_u(pts).reshape(shape)
        v = self._interp_v(pts).reshape(shape)
        t = self._interp_t(pts).reshape(shape)
        z = self._interp_z(pts).reshape(shape)
        return {
            "u": u,
            "v": v,
            "speed": np.hypot(u, v),
            "temp_k": t,
            "hgt_m": z,
        }

    def vertical_shear_and_ri(self, t_h, lat_deg, lon_deg, p_low_hpa=300.0, p_high_hpa=200.0):
        """
        Compute vertical wind shear S [m s^-1 km^-1], Brunt-Vaisala N^2 [s^-2],
        and bulk Richardson number Ri across [p_low_hpa, p_high_hpa].
        """
        q_lo = self.query(t_h, p_low_hpa, lat_deg, lon_deg)
        q_hi = self.query(t_h, p_high_hpa, lat_deg, lon_deg)

        dz_m = q_hi["hgt_m"] - q_lo["hgt_m"]
        du = q_hi["u"] - q_lo["u"]
        dv = q_hi["v"] - q_lo["v"]
        dv_mag = np.hypot(du, dv)

        shear_s = dv_mag / np.maximum(dz_m, 1.0)            # s^-1
        shear_ms_per_km = shear_s * 1000.0                  # m s^-1 km^-1

        th_lo = potential_temperature(q_lo["temp_k"], p_low_hpa)
        th_hi = potential_temperature(q_hi["temp_k"], p_high_hpa)
        th_bar = 0.5 * (th_lo + th_hi)
        n2 = (G0 / th_bar) * (th_hi - th_lo) / np.maximum(dz_m, 1.0)
        ri = n2 / (shear_s ** 2 + 1e-12)

        return {
            "du": du,
            "dv": dv,
            "dz_m": dz_m,
            "shear_ms_per_km": shear_ms_per_km,
            "n2": n2,
            "ri": ri,
        }

    def tropopause(self, t_h, lat_deg, lon_deg, p_grid_hpa=None):
        """
        Cold-point tropopause temperature [K] and pressure [hPa] over 100–300 hPa
        (evaluated on a fine log-p grid within available levels).
        """
        if p_grid_hpa is None:
            p_min = max(100.0, float(np.min(self.levels_hpa)))
            p_max = min(300.0, float(np.max(self.levels_hpa)))
            p_grid_hpa = np.exp(np.linspace(np.log(p_min), np.log(p_max), 41))

        lat_a, lon_a = np.broadcast_arrays(np.asarray(lat_deg, dtype=float), np.asarray(lon_deg, dtype=float))
        t_a = np.broadcast_to(np.asarray(t_h, dtype=float), lat_a.shape)

        temps = np.stack([self.query(t_a, p, lat_a, lon_a)["temp_k"] for p in p_grid_hpa], axis=0)
        idx = np.argmin(temps, axis=0)
        t_min = np.take_along_axis(temps, idx[None, ...], axis=0)[0]
        p_min_out = p_grid_hpa[idx]
        return {
            "trop_temp_k": t_min,
            "trop_pressure_hpa": p_min_out,
        }

    def cruise_tas(self, t_h, p_hpa, lat_deg, lon_deg, mach=0.84):
        """Boeing 777 cruise true airspeed TAS = M * sqrt(gamma * R_d * T) [m s^-1]."""
        q = self.query(t_h, p_hpa, lat_deg, lon_deg)
        return mach * speed_of_sound(q["temp_k"])
