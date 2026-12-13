"""Model B: Bicubic/Spline Geostrophic-Wind & Thermal-Wind Consistency Checker."""

import numpy as np
from scipy.interpolate import RectBivariateSpline, CubicSpline, RegularGridInterpolator
from .constants import G0, R_EARTH, R_DRY, coriolis_f


class BicubicGeostrophicModel:
    """
    Model B: Smooth 2D bicubic B-spline interpolation in (lat, lon), cubic spline in ln(p),
    and cubic (or linear if <4 time steps) interpolation in time.
    Independently computes geostrophic wind from geopotential height Z and thermal wind
    from layer-mean temperature T_bar, then compares against observed wind to quantify
    ageostrophic wind and thermal-wind imbalance.
    """

    def __init__(self, times_h, levels_hpa, lats_deg, lons_deg, u, v, temp_k, hgt_m):
        t_arr = np.asarray(times_h, dtype=float)
        p_arr = np.asarray(levels_hpa, dtype=float)
        lat_arr = np.asarray(lats_deg, dtype=float)
        lon_arr = np.asarray(lons_deg, dtype=float)

        it = np.argsort(t_arr)
        ip = np.argsort(np.log(p_arr))
        ilat = np.argsort(lat_arr)
        ilon = np.argsort(lon_arr)

        self.times_h = t_arr[it]
        self.levels_hpa = p_arr[ip]
        self.logp = np.log(self.levels_hpa)
        self.lats_deg = lat_arr[ilat]
        self.lons_deg = lon_arr[ilon]

        def _reorder(arr):
            a = np.asarray(arr, dtype=float)
            return a[it, :, :, :][:, ip, :, :][:, :, ilat, :][:, :, :, ilon]

        self.u = _reorder(u)
        self.v = _reorder(v)
        self.temp_k = _reorder(temp_k)
        self.hgt_m = _reorder(hgt_m)

        # Precompute 2D bicubic splines for every (time, level)
        nt, np_ = len(self.times_h), len(self.levels_hpa)
        self._spl_u = [[RectBivariateSpline(self.lats_deg, self.lons_deg, self.u[i, j], kx=3, ky=3)
                        for j in range(np_)] for i in range(nt)]
        self._spl_v = [[RectBivariateSpline(self.lats_deg, self.lons_deg, self.v[i, j], kx=3, ky=3)
                        for j in range(np_)] for i in range(nt)]
        self._spl_t = [[RectBivariateSpline(self.lats_deg, self.lons_deg, self.temp_k[i, j], kx=3, ky=3)
                        for j in range(np_)] for i in range(nt)]
        self._spl_z = [[RectBivariateSpline(self.lats_deg, self.lons_deg, self.hgt_m[i, j], kx=3, ky=3)
                        for j in range(np_)] for i in range(nt)]
        self._uvt_level_cache = {}

    def _eval_4d(self, spl_grid, t_h, p_hpa, lat_deg, lon_deg, dlat=0, dlon=0):
        """
        Evaluate spline (or its partial derivative w.r.t. lat_deg / lon_deg)
        at arrays (t_h, p_hpa, lat_deg, lon_deg).
        """
        t_h, p_hpa, lat_deg, lon_deg = np.broadcast_arrays(
            np.asarray(t_h, dtype=float),
            np.asarray(p_hpa, dtype=float),
            np.asarray(lat_deg, dtype=float),
            np.asarray(lon_deg, dtype=float),
        )
        shape = t_h.shape
        lat_f = lat_deg.ravel()
        lon_f = lon_deg.ravel()
        t_f = t_h.ravel()
        lp_f = np.log(p_hpa.ravel())

        nt, np_ = len(self.times_h), len(self.levels_hpa)
        # Evaluate all (time, level) splines at (lat_f, lon_f): shape (nt, np_, N)
        vals = np.empty((nt, np_, len(lat_f)), dtype=float)
        for i in range(nt):
            for j in range(np_):
                vals[i, j] = spl_grid[i][j].ev(lat_f, lon_f, dx=dlat, dy=dlon)

        # Interpolate in ln(p) -> shape (nt, N)
        if np_ >= 4:
            # Vectorized cubic spline along axis=1? Loop over unique lp_f if few, else per point
            unique_lp = np.unique(lp_f)
            vals_p = np.empty((nt, len(lat_f)), dtype=float)
            if len(unique_lp) <= 16:
                for ulp in unique_lp:
                    mask = (lp_f == ulp)
                    for i in range(nt):
                        cs = CubicSpline(self.logp, vals[i][:, mask], axis=0)
                        vals_p[i, mask] = cs(ulp)
            else:
                for i in range(nt):
                    cs = CubicSpline(self.logp, vals[i], axis=0)
                    for k in range(len(lat_f)):
                        vals_p[i, k] = cs(lp_f[k])[k]
        elif np_ >= 2:
            vals_p = np.empty((nt, len(lat_f)), dtype=float)
            for i in range(nt):
                for k in range(len(lat_f)):
                    vals_p[i, k] = np.interp(lp_f[k], self.logp, vals[i, :, k])
        else:
            vals_p = vals[:, 0, :]

        # Interpolate in time -> shape (N,)
        if nt >= 4:
            unique_t = np.unique(t_f)
            out = np.empty(len(lat_f), dtype=float)
            if len(unique_t) <= 32:
                for ut in unique_t:
                    mask = (t_f == ut)
                    cs = CubicSpline(self.times_h, vals_p[:, mask], axis=0)
                    out[mask] = cs(ut)
            else:
                cs = CubicSpline(self.times_h, vals_p, axis=0)
                for k in range(len(lat_f)):
                    out[k] = cs(t_f[k])[k]
        elif nt >= 2:
            out = np.array([np.interp(t_f[k], self.times_h, vals_p[:, k]) for k in range(len(lat_f))])
        else:
            out = vals_p[0]

        return out.reshape(shape)

    def _get_level_interpolators(self, p_hpa):
        key = float(p_hpa)
        if key not in self._uvt_level_cache:
            lp = np.log(key)
            u_p = CubicSpline(self.logp, self.u, axis=1)(lp)
            v_p = CubicSpline(self.logp, self.v, axis=1)(lp)
            t_p = CubicSpline(self.logp, self.temp_k, axis=1)(lp)
            mth = "cubic" if len(self.times_h) >= 4 else "linear"
            grid3 = (self.times_h, self.lats_deg, self.lons_deg)
            iu = RegularGridInterpolator(grid3, u_p, method=mth, bounds_error=False, fill_value=None)
            iv = RegularGridInterpolator(grid3, v_p, method=mth, bounds_error=False, fill_value=None)
            it = RegularGridInterpolator(grid3, t_p, method=mth, bounds_error=False, fill_value=None)
            self._uvt_level_cache[key] = (iu, iv, it)
        return self._uvt_level_cache[key]

    def query_uvt(self, t_h, p_hpa, lat_deg, lon_deg):
        """Fast 3D-cubic + ln(p)-cubic query returning (u, v, temp_k) without geopotential derivatives."""
        if np.ndim(p_hpa) == 0 and len(self.logp) >= 4:
            iu, iv, it = self._get_level_interpolators(float(p_hpa))
            pt = np.array([[float(t_h), float(lat_deg), float(lon_deg)]]) if np.ndim(t_h) == 0 else np.stack(
                np.broadcast_arrays(np.asarray(t_h, float), np.asarray(lat_deg, float), np.asarray(lon_deg, float)),
                axis=-1,
            )
            u = iu(pt)
            v = iv(pt)
            t = it(pt)
            if np.ndim(t_h) == 0:
                return {"u": float(u[0]), "v": float(v[0]), "temp_k": float(t[0])}
            return {"u": u, "v": v, "temp_k": t}
        return {
            "u": self._eval_4d(self._spl_u, t_h, p_hpa, lat_deg, lon_deg),
            "v": self._eval_4d(self._spl_v, t_h, p_hpa, lat_deg, lon_deg),
            "temp_k": self._eval_4d(self._spl_t, t_h, p_hpa, lat_deg, lon_deg),
        }

    def query(self, t_h, p_hpa, lat_deg, lon_deg):
        """Bicubic-interpolated (u, v, speed, temp_k, hgt_m) plus geostrophic wind (u_g, v_g)."""
        u = self._eval_4d(self._spl_u, t_h, p_hpa, lat_deg, lon_deg)
        v = self._eval_4d(self._spl_v, t_h, p_hpa, lat_deg, lon_deg)
        t = self._eval_4d(self._spl_t, t_h, p_hpa, lat_deg, lon_deg)
        z = self._eval_4d(self._spl_z, t_h, p_hpa, lat_deg, lon_deg)

        # Geostrophic wind from bicubic gradients of geopotential height Z
        dz_dlat_deg = self._eval_4d(self._spl_z, t_h, p_hpa, lat_deg, lon_deg, dlat=1, dlon=0)
        dz_dlon_deg = self._eval_4d(self._spl_z, t_h, p_hpa, lat_deg, lon_deg, dlat=0, dlon=1)
        deg2rad_inv = 180.0 / np.pi
        dz_dphi = dz_dlat_deg * deg2rad_inv
        dz_dlam = dz_dlon_deg * deg2rad_inv

        lat_a = np.broadcast_to(np.asarray(lat_deg, dtype=float), u.shape)
        f = coriolis_f(lat_a)
        cos_phi = np.cos(np.deg2rad(lat_a))

        u_g = -(G0 / (f * R_EARTH)) * dz_dphi
        v_g = +(G0 / (f * R_EARTH * cos_phi)) * dz_dlam

        u_a = u - u_g
        v_a = v - v_g
        speed = np.hypot(u, v)
        ageo_mag = np.hypot(u_a, v_a)

        return {
            "u": u,
            "v": v,
            "speed": speed,
            "temp_k": t,
            "hgt_m": z,
            "u_g": u_g,
            "v_g": v_g,
            "speed_g": np.hypot(u_g, v_g),
            "u_ageo": u_a,
            "v_ageo": v_a,
            "ageo_mag": ageo_mag,
            "ageo_frac": ageo_mag / np.maximum(speed, 1e-6),
        }

    def thermal_wind_check(self, t_h, lat_deg, lon_deg, p_low_hpa=300.0, p_high_hpa=200.0):
        """
        Compare observed vertical wind shear [V(p_high) - V(p_low)] against
        analytical thermal wind V_T derived from bicubic gradient of layer-mean temperature.
        """
        q_lo = self.query(t_h, p_low_hpa, lat_deg, lon_deg)
        q_hi = self.query(t_h, p_high_hpa, lat_deg, lon_deg)

        # Layer-mean temperature gradient (trapezoidal in ln p across 3 sub-levels for accuracy)
        p_mid = np.sqrt(p_low_hpa * p_high_hpa)
        dt_dlat_lo = self._eval_4d(self._spl_t, t_h, p_low_hpa, lat_deg, lon_deg, dlat=1, dlon=0)
        dt_dlat_mi = self._eval_4d(self._spl_t, t_h, p_mid, lat_deg, lon_deg, dlat=1, dlon=0)
        dt_dlat_hi = self._eval_4d(self._spl_t, t_h, p_high_hpa, lat_deg, lon_deg, dlat=1, dlon=0)
        dt_dlat_bar = (dt_dlat_lo + 4.0 * dt_dlat_mi + dt_dlat_hi) / 6.0

        dt_dlon_lo = self._eval_4d(self._spl_t, t_h, p_low_hpa, lat_deg, lon_deg, dlat=0, dlon=1)
        dt_dlon_mi = self._eval_4d(self._spl_t, t_h, p_mid, lat_deg, lon_deg, dlat=0, dlon=1)
        dt_dlon_hi = self._eval_4d(self._spl_t, t_h, p_high_hpa, lat_deg, lon_deg, dlat=0, dlon=1)
        dt_dlon_bar = (dt_dlon_lo + 4.0 * dt_dlon_mi + dt_dlon_hi) / 6.0

        deg2rad_inv = 180.0 / np.pi
        dt_dphi = dt_dlat_bar * deg2rad_inv
        dt_dlam = dt_dlon_bar * deg2rad_inv

        lat_a = np.broadcast_to(np.asarray(lat_deg, dtype=float), q_lo["u"].shape)
        f = coriolis_f(lat_a)
        cos_phi = np.cos(np.deg2rad(lat_a))
        ln_ratio = np.log(p_low_hpa / p_high_hpa)

        u_th = -(R_DRY / (f * R_EARTH)) * ln_ratio * dt_dphi
        v_th = +(R_DRY / (f * R_EARTH * cos_phi)) * ln_ratio * dt_dlam

        du_obs = q_hi["u"] - q_lo["u"]
        dv_obs = q_hi["v"] - q_lo["v"]
        du_g = q_hi["u_g"] - q_lo["u_g"]
        dv_g = q_hi["v_g"] - q_lo["v_g"]

        res_obs_u = du_obs - u_th
        res_obs_v = dv_obs - v_th
        res_geo_u = du_g - u_th
        res_geo_v = dv_g - v_th

        return {
            "du_obs": du_obs,
            "dv_obs": dv_obs,
            "du_g": du_g,
            "dv_g": dv_g,
            "u_th": u_th,
            "v_th": v_th,
            "thermal_residual_obs_mag": np.hypot(res_obs_u, res_obs_v),
            "thermal_residual_geo_mag": np.hypot(res_geo_u, res_geo_v),
            "dz_m": q_hi["hgt_m"] - q_lo["hgt_m"],
            "shear_ms_per_km": np.hypot(du_obs, dv_obs) / np.maximum(q_hi["hgt_m"] - q_lo["hgt_m"], 1.0) * 1000.0,
        }
