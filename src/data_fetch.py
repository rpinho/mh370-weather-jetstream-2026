"""Public atmospheric reanalysis data fetchers (NOAA PSL OPeNDAP & GCS ARCO-ERA5)."""

from pathlib import Path
import datetime as dt
import numpy as np
import netCDF4 as nc
import zarr
import fsspec
from .constants import G0

DATA_DIR = Path(__file__).resolve().parent.parent / "data"

NCEP1_BASE = "https://psl.noaa.gov/thredds/dodsC/Datasets/ncep.reanalysis/pressure"
NCEP2_BASE = "https://psl.noaa.gov/thredds/dodsC/Datasets/ncep.reanalysis2/pressure"
ERA5_ZARR_URL = "https://storage.googleapis.com/weatherbench2/datasets/era5/1959-2023_01_10-6h-240x121_equiangular_with_poles_conservative.zarr"

TARGET_LEVELS_HPA = np.array([100.0, 150.0, 200.0, 250.0, 300.0, 400.0, 500.0])
CLIM_LEVELS_HPA = np.array([100.0, 150.0, 200.0, 250.0, 300.0])


def _hours_since_1800(dt_utc):
    ref = dt.datetime(1800, 1, 1, 0, 0, 0)
    return (dt_utc - ref).total_seconds() / 3600.0


def _hours_since_1900(dt_utc):
    ref = dt.datetime(1900, 1, 1, 0, 0, 0)
    return int(round((dt_utc - ref).total_seconds() / 3600.0))


def fetch_ncep_window(
    dataset="ncep1",
    year=2014,
    t_start_utc=dt.datetime(2014, 3, 7, 12, 0),
    t_end_utc=dt.datetime(2014, 3, 8, 18, 0),
    levels_hpa=TARGET_LEVELS_HPA,
    lat_bounds=(-50.0, 10.0),
    lon_bounds=(70.0, 125.0),
    cache_path=None,
):
    """Fetch (uwnd, vwnd, air, hgt) from NOAA PSL OPeNDAP for NCEP-R1 or NCEP-R2."""
    if cache_path is not None and Path(cache_path).exists():
        d = np.load(cache_path)
        return {k: d[k] for k in d.files}

    base = NCEP1_BASE if dataset == "ncep1" else NCEP2_BASE
    vars_map = {"u": "uwnd", "v": "vwnd", "temp_k": "air", "hgt_m": "hgt"}
    out = {}

    t0_h = _hours_since_1800(t_start_utc)
    t1_h = _hours_since_1800(t_end_utc)

    for key, var in vars_map.items():
        url = f"{base}/{var}.{year}.nc"
        ds = nc.Dataset(url)
        try:
            times = np.asarray(ds.variables["time"][:], dtype=float)
            levels = np.asarray(ds.variables["level"][:], dtype=float)
            lats = np.asarray(ds.variables["lat"][:], dtype=float)
            lons = np.asarray(ds.variables["lon"][:], dtype=float)

            it = np.where((times >= t0_h - 0.1) & (times <= t1_h + 0.1))[0]
            ip = np.array([int(np.argmin(np.abs(levels - p))) for p in levels_hpa])
            ilat = np.where((lats >= lat_bounds[0] - 0.01) & (lats <= lat_bounds[1] + 0.01))[0]
            ilon = np.where((lons >= lon_bounds[0] - 0.01) & (lons <= lon_bounds[1] + 0.01))[0]

            # Slice contiguous ranges (including level range!) for fast OPeNDAP transfer
            ip_lo, ip_hi = int(np.min(ip)), int(np.max(ip))
            arr = np.asarray(
                ds.variables[var][it[0]:it[-1] + 1, ip_lo:ip_hi + 1, ilat[0]:ilat[-1] + 1, ilon[0]:ilon[-1] + 1],
                dtype=np.float32,
            )
            arr = arr[:, ip - ip_lo, :, :]

            out[key] = arr
            if "times_h" not in out:
                # Express times_h as hours relative to 2014-03-07 00:00 UTC (or year-01-01 00:00 UTC)
                out["times_1800_h"] = times[it]
                out["times_h"] = times[it] - _hours_since_1800(dt.datetime(year, 3, 7, 0, 0))
                out["levels_hpa"] = levels[ip]
                out["lats_deg"] = lats[ilat]
                out["lons_deg"] = lons[ilon]
        finally:
            ds.close()

    if cache_path is not None:
        Path(cache_path).parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(cache_path, **out)
    return out


def fetch_ncep1_climatology(
    years=range(2006, 2014),
    month_start=2,
    day_start=1,
    month_end=4,
    day_end=30,
    levels_hpa=CLIM_LEVELS_HPA,
    lat_bounds=(-45.0, -20.0),
    lon_bounds=(80.0, 110.0),
    cache_path=None,
):
    """
    Fetch multi-year pre-2014 NCEP-R1 Southern Indian Ocean 7th-arc corridor
    climatology (Feb 1 - Apr 30 across 2006-2013 => 2,852 unique 6-hourly synoptic times).
    Uses up to 3 concurrent workers and per-year caching.
    """
    from concurrent.futures import ThreadPoolExecutor

    if cache_path is None:
        cache_path = DATA_DIR / "ncep1_clim_2006_2013_feb_apr.npz"
    if Path(cache_path).exists():
        d = np.load(cache_path)
        return {k: d[k] for k in d.files}

    yr_list = list(years)

    def _fetch_one(yr):
        yr_cache = DATA_DIR / f"ncep1_clim_{yr}_feb_apr.npz"
        print(f"  [clim] fetching NCEP-R1 {yr} Feb-Apr...", flush=True)
        res = fetch_ncep_window(
            dataset="ncep1",
            year=yr,
            t_start_utc=dt.datetime(yr, month_start, day_start, 0, 0),
            t_end_utc=dt.datetime(yr, month_end, day_end, 18, 0),
            levels_hpa=levels_hpa,
            lat_bounds=lat_bounds,
            lon_bounds=lon_bounds,
            cache_path=yr_cache,
        )
        print(f"  [clim] done NCEP-R1 {yr} ({res['u'].shape[0]} steps)", flush=True)
        return yr, res

    by_yr = {}
    with ThreadPoolExecutor(max_workers=3) as ex:
        for yr, res in ex.map(_fetch_one, yr_list):
            by_yr[yr] = res

    u_list, v_list, t_list, z_list, t1800_list = [], [], [], [], []
    lats_out = lons_out = levels_out = None
    for yr in yr_list:
        d_yr = by_yr[yr]
        u_list.append(d_yr["u"])
        v_list.append(d_yr["v"])
        t_list.append(d_yr["temp_k"])
        z_list.append(d_yr["hgt_m"])
        t1800_list.append(d_yr["times_1800_h"])
        lats_out = d_yr["lats_deg"]
        lons_out = d_yr["lons_deg"]
        levels_out = d_yr["levels_hpa"]

    out = {
        "u": np.concatenate(u_list, axis=0),
        "v": np.concatenate(v_list, axis=0),
        "temp_k": np.concatenate(t_list, axis=0),
        "hgt_m": np.concatenate(z_list, axis=0),
        "times_1800_h": np.concatenate(t1800_list, axis=0),
        "levels_hpa": levels_out,
        "lats_deg": lats_out,
        "lons_deg": lons_out,
    }
    Path(cache_path).parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache_path, **out)
    return out


def _hours_since_1959(dt_utc):
    ref = dt.datetime(1959, 1, 1, 0, 0, 0)
    return int(round((dt_utc - ref).total_seconds() / 3600.0))


def fetch_era5_window(
    t_start_utc=dt.datetime(2014, 3, 7, 12, 0),
    t_end_utc=dt.datetime(2014, 3, 8, 18, 0),
    levels_hpa=TARGET_LEVELS_HPA,
    lat_bounds=(-50.0, 10.0),
    lon_bounds=(70.0, 125.0),
    cache_path=None,
):
    """
    Fetch 6-hourly, 1.5-deg ECMWF ERA5 pressure-level fields from Google Cloud
    public WeatherBench2 ERA5 Zarr store (1 single chunk per variable covers 48h).
    Uses 3 concurrent workers and direct chunk HTTP + numcodecs.
    """
    import requests
    import numcodecs
    from concurrent.futures import ThreadPoolExecutor

    if cache_path is not None and Path(cache_path).exists():
        d = np.load(cache_path)
        return {k: d[k] for k in d.files}

    store = fsspec.get_mapper(ERA5_ZARR_URL)
    root = zarr.open_group(store, mode="r")
    levels = np.asarray(root["level"][:], dtype=float)
    lats = np.asarray(root["latitude"][:], dtype=float)
    lons = np.asarray(root["longitude"][:], dtype=float)

    # 6-hourly steps since 1959-01-01 00:00 UTC
    h0 = _hours_since_1959(t_start_utc)
    h1 = _hours_since_1959(t_end_utc)
    idx0 = h0 // 6
    idx1 = h1 // 6
    assert int(root["time"][idx0]) == h0 and int(root["time"][idx1]) == h1, "ERA5 time index mismatch"

    ip = np.array([int(np.argmin(np.abs(levels - p))) for p in levels_hpa])
    ilat = np.where((lats >= lat_bounds[0] - 0.01) & (lats <= lat_bounds[1] + 0.01))[0]
    ilon = np.where((lons >= lon_bounds[0] - 0.01) & (lons <= lon_bounds[1] + 0.01))[0]
    lat_s = slice(int(ilat[0]), int(ilat[-1]) + 1)
    lon_s = slice(int(ilon[0]), int(ilon[-1]) + 1)

    chunk_t = 8
    c0 = idx0 // chunk_t
    c1 = idx1 // chunk_t
    chunk_ids = list(range(c0, c1 + 1))

    vars_map = {
        "u": "u_component_of_wind",
        "v": "v_component_of_wind",
        "temp_k": "temperature",
        "hgt_m": "geopotential",
    }

    metas = {}
    for key, zvar in vars_map.items():
        metas[key] = requests.get(f"{ERA5_ZARR_URL}/{zvar}/.zarray", timeout=20).json()

    tasks = [(key, vars_map[key], cid) for key in vars_map for cid in chunk_ids]

    def _fetch_chunk(item):
        key, zvar, cid = item
        meta = metas[key]
        url = f"{ERA5_ZARR_URL}/{zvar}/{cid}.0.0.0"
        print(f"  [era5-wb2] downloading {zvar} chunk {cid}...", flush=True)
        r = requests.get(url, timeout=240)
        r.raise_for_status()
        codec = numcodecs.get_codec(meta["compressor"])
        arr = np.frombuffer(codec.decode(r.content), dtype=meta["dtype"]).reshape(meta["chunks"])
        # Slice (time, level, lon, lat) -> transpose to (time, level, lat, lon)
        sub = arr[:, ip, lon_s, lat_s].transpose(0, 1, 3, 2).copy()
        if key == "hgt_m":
            sub = sub / np.float32(G0)
        print(f"  [era5-wb2] done {zvar} chunk {cid} ({len(r.content)/1e6:.2f} MB)", flush=True)
        return (key, cid), sub

    results = {}
    with ThreadPoolExecutor(max_workers=3) as ex:
        for k, sub in ex.map(_fetch_chunk, tasks):
            results[k] = sub

    t_offset = idx0 - c0 * chunk_t
    n_t = idx1 - idx0 + 1
    out = {}
    for key in vars_map:
        full = np.concatenate([results[(key, cid)] for cid in chunk_ids], axis=0)
        out[key] = full[t_offset:t_offset + n_t].astype(np.float32)

    t_ref = _hours_since_1959(dt.datetime(t_start_utc.year, 3, 7, 0, 0))
    out["times_h"] = (np.arange(idx0, idx1 + 1) * 6 - t_ref).astype(float)
    out["levels_hpa"] = levels[ip]
    out["lats_deg"] = lats[lat_s]
    out["lons_deg"] = lons[lon_s]

    if cache_path is not None:
        Path(cache_path).parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(cache_path, **out)
    return out


def fetch_open_meteo_era5_hourly(lats_deg, lons_deg, start_date="2014-03-07", end_date="2014-03-08", cache_path=None):
    """
    Fetch 1-hourly ERA5 100m wind (u, v), MSLP, and 2m temperature along the 7th arc
    from Open-Meteo Archive API in a single batched HTTP request (~2s).
    """
    import requests
    if cache_path is not None and Path(cache_path).exists():
        d = np.load(cache_path)
        return {k: d[k] for k in d.files}

    lats_arr = np.asarray(lats_deg, dtype=float)
    lons_arr = np.asarray(lons_deg, dtype=float)
    r = requests.get(
        "https://archive-api.open-meteo.com/v1/archive",
        params={
            "latitude": ",".join(f"{x:.3f}" for x in lats_arr),
            "longitude": ",".join(f"{x:.3f}" for x in lons_arr),
            "start_date": start_date,
            "end_date": end_date,
            "hourly": "wind_speed_100m,wind_direction_100m,pressure_msl,temperature_2m",
            "wind_speed_unit": "ms",
            "models": "era5",
        },
        timeout=25,
    )
    r.raise_for_status()
    payload = r.json()
    if isinstance(payload, dict):
        payload = [payload]

    u_all, v_all, p_all, t_all = [], [], [], []
    times_h = None
    for item in payload:
        h = item["hourly"]
        spd = np.asarray(h["wind_speed_100m"], dtype=float)
        wdir_rad = np.deg2rad(np.asarray(h["wind_direction_100m"], dtype=float))
        # Meteorological convention: direction wind blows FROM
        u = -spd * np.sin(wdir_rad)
        v = -spd * np.cos(wdir_rad)
        u_all.append(u)
        v_all.append(v)
        p_all.append(np.asarray(h["pressure_msl"], dtype=float))
        t_all.append(np.asarray(h["temperature_2m"], dtype=float) + 273.15)
        if times_h is None:
            times_h = np.arange(len(spd), dtype=float)

    out = {
        "times_h": times_h,
        "lats_deg": lats_arr,
        "lons_deg": lons_arr,
        "u100": np.stack(u_all, axis=1),  # (48, N_pts)
        "v100": np.stack(v_all, axis=1),
        "mslp_hpa": np.stack(p_all, axis=1),
        "t2m_k": np.stack(t_all, axis=1),
    }
    if cache_path is not None:
        Path(cache_path).parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(cache_path, **out)
    return out
