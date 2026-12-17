"""Reusable Earth Engine export and raster cube I/O utilities for Gujarat drought analysis."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import io
import math
import tempfile
import time
import zipfile
from pathlib import Path
from typing import Iterable, Sequence

import ee
import geopandas as gpd
import numpy as np
import pandas as pd
from pyproj import Transformer
import rasterio
from rasterio.features import geometry_mask, rasterize
from rasterio.merge import merge as rio_merge
import requests
import rioxarray  # noqa: F401 - registers .rio accessor on xarray objects
from scipy import stats as scipy_stats
from shapely.geometry import box
from shapely.ops import unary_union
import xarray as xr


DEFAULT_EE_PROJECT = "iconic-parsec-456416-b4"
_GEE_SIZE_LIMIT_TOKENS = (
    "total request size",
    "must be less than or equal to",
    "number of pixels requested",
    "exceeds the maximum allowed",
    "user memory limit exceeded",
)


def init_ee(project_id: str = DEFAULT_EE_PROJECT) -> None:
    """Initialize Google Earth Engine explicitly against a Cloud project.

    Parameters
    ----------
    project_id : str
        Google Cloud project ID enabled for Earth Engine.
    """
    try:
        ee.Initialize(project=project_id)
    except Exception as exc:
        raise RuntimeError(
            f"Failed to initialize Google Earth Engine with project='{project_id}'. "
            "Ensure `earthengine authenticate` has been completed and the Cloud project is active."
        ) from exc


def _month_to_season(month: int) -> str:
    """Map calendar month (1-12) to Indian agricultural/meteorological season."""
    if month in (6, 7, 8, 9, 10):
        return "Kharif"
    if month in (11, 12, 1, 2, 3):
        return "Rabi"
    return "Summer"


def _sanitize_array_and_profile(
    arr: np.ndarray, profile: dict, nodata_val: float | int | None
) -> tuple[np.ndarray, dict]:
    """Convert GEE's `-inf` / source NoData sentinel values cleanly to `nodata_val` (`np.nan`)."""
    prof = profile.copy()
    src_nodata = prof.get("nodata")
    if np.issubdtype(arr.dtype, np.floating):
        arr = arr.astype(np.float32, copy=False)
        if src_nodata is not None and not np.isnan(src_nodata):
            arr = np.where(arr == src_nodata, np.nan, arr)
        arr = np.where(np.isinf(arr), np.nan, arr)
        prof["nodata"] = np.nan if nodata_val is None else nodata_val
    elif nodata_val is not None:
        prof["nodata"] = nodata_val
    return arr, prof


def _download_single_ee_geotiff(
    image: ee.Image,
    region: ee.Geometry,
    scale: float | None = None,
    crs: str = "EPSG:4326",
    crs_transform: Sequence[float] | None = None,
    max_retries: int = 4,
    timeout: int = 240,
) -> bytes:
    """Download a single GeoTIFF payload from Earth Engine via `getDownloadURL`."""
    params: dict = {
        "region": region,
        "crs": crs,
        "format": "GEO_TIFF",
    }
    if crs_transform is not None:
        params["crs_transform"] = list(crs_transform)
    elif scale is not None:
        params["scale"] = float(scale)

    last_exc: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            url = image.getDownloadURL(params)
            resp = requests.get(url, timeout=timeout)
            if resp.status_code == 200:
                content = resp.content
                if content[:2] == b"PK":
                    with zipfile.ZipFile(io.BytesIO(content)) as zf:
                        tif_names = [n for n in zf.namelist() if n.lower().endswith(".tif")]
                        if not tif_names:
                            raise RuntimeError(f"Zip archive from GEE contained no .tif: {zf.namelist()}")
                        return zf.read(tif_names[0])
                return content

            err_text = resp.text[:500]
            if any(tok in err_text.lower() for tok in _GEE_SIZE_LIMIT_TOKENS):
                raise ValueError(f"GEE_SIZE_LIMIT: HTTP {resp.status_code}: {err_text}")
            raise RuntimeError(f"GEE download HTTP {resp.status_code}: {err_text}")
        except ValueError:
            raise
        except Exception as exc:
            last_exc = exc
            msg = str(exc).lower()
            if any(tok in msg for tok in _GEE_SIZE_LIMIT_TOKENS):
                raise ValueError(f"GEE_SIZE_LIMIT: {exc}") from exc
            if attempt < max_retries:
                time.sleep(2 ** attempt)
            else:
                raise RuntimeError(
                    f"GEE download failed after {max_retries} attempts: {last_exc}"
                ) from last_exc
    raise RuntimeError(f"GEE download failed: {last_exc}")


def _split_bbox(
    bbox: tuple[float, float, float, float], nx: int, ny: int
) -> list[tuple[float, float, float, float]]:
    """Split `(minx, miny, maxx, maxy)` into an `nx x ny` grid of sub-bboxes."""
    minx, miny, maxx, maxy = bbox
    xs = np.linspace(minx, maxx, nx + 1)
    ys = np.linspace(miny, maxy, ny + 1)
    tiles: list[tuple[float, float, float, float]] = []
    for iy in range(ny):
        for ix in range(nx):
            tiles.append((float(xs[ix]), float(ys[iy]), float(xs[ix + 1]), float(ys[iy + 1])))
    return tiles


def _mosaic_tile_arrays(
    tile_results: list[tuple[np.ndarray, dict]], nodata_val: float | int | None
) -> tuple[np.ndarray, dict]:
    """Mosaic a list of `(array, profile)` tiles into a single array and profile."""
    with tempfile.TemporaryDirectory() as tmpdir:
        tile_paths: list[Path] = []
        for idx, (arr, prof) in enumerate(tile_results):
            tile_path = Path(tmpdir) / f"tile_{idx}.tif"
            p = prof.copy()
            p.update(driver="GTiff", compress="deflate", tiled=True)
            with rasterio.open(tile_path, "w", **p) as dst:
                dst.write(arr)
            tile_paths.append(tile_path)

        datasets = [rasterio.open(p) for p in tile_paths]
        try:
            mosaic_arr, mosaic_transform = rio_merge(datasets, nodata=nodata_val)
            out_profile = datasets[0].profile.copy()
            out_profile.update(
                height=mosaic_arr.shape[1],
                width=mosaic_arr.shape[2],
                transform=mosaic_transform,
                count=mosaic_arr.shape[0],
            )
        finally:
            for ds in datasets:
                ds.close()
        return mosaic_arr, out_profile


def _download_band_chunk_with_tiling(
    image: ee.Image,
    bbox: tuple[float, float, float, float],
    scale: float | None,
    crs: str,
    crs_transform: Sequence[float] | None,
    nodata_val: float | int | None,
    depth: int = 0,
) -> tuple[np.ndarray, dict]:
    """Download a band-chunk GeoTIFF, recursively subdividing spatially if size limits hit."""
    region_geom = ee.Geometry.Rectangle(list(bbox), proj=crs, geodesic=False)
    try:
        tif_bytes = _download_single_ee_geotiff(
            image=image,
            region=region_geom,
            scale=scale,
            crs=crs,
            crs_transform=crs_transform,
        )
        with rasterio.io.MemoryFile(tif_bytes) as mem:
            with mem.open() as src:
                arr = src.read()
                profile = src.profile.copy()
                return _sanitize_array_and_profile(arr, profile, nodata_val)
    except ValueError as exc:
        if "GEE_SIZE_LIMIT" not in str(exc) or depth >= 3:
            raise

    sub_bboxes = _split_bbox(bbox, 2, 2)
    tile_results = [
        _download_band_chunk_with_tiling(
            image=image,
            bbox=sub_bbox,
            scale=scale,
            crs=crs,
            crs_transform=crs_transform,
            nodata_val=nodata_val,
            depth=depth + 1,
        )
        for sub_bbox in sub_bboxes
    ]
    return _mosaic_tile_arrays(tile_results, nodata_val)


def export_ee_image_to_geotiff(
    image: ee.Image,
    region: ee.Geometry,
    out_path: str | Path,
    scale: float | None = None,
    crs: str = "EPSG:4326",
    crs_transform: Sequence[float] | None = None,
    band_names: Sequence[str] | None = None,
    bands_per_chunk: int | None = None,
    tile_grid: tuple[int, int] | None = None,
    local_clip_shapes: Sequence | None = None,
    max_workers: int = 4,
    dtype: str = "float32",
    nodata: float | int | None = np.nan,
    clip_geometry: ee.Geometry | None = None,
    verbose: bool = True,
) -> Path:
    """Download an Earth Engine `ee.Image` directly to a compressed GeoTIFF in `data/`.

    Supports parallel band-chunk downloading, explicit spatial `tile_grid`
    parallelism (skipping tiles outside `local_clip_shapes`), recursive 2x2
    tiling fallback on GEE payload/memory limits, `-inf` -> `NaN` sanitization,
    and fast local polygon clipping.
    """
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    img = image.clip(clip_geometry) if clip_geometry is not None else image
    if band_names is None:
        band_names = img.bandNames().getInfo()
    band_names = list(band_names)
    total_bands = len(band_names)
    if total_bands == 0:
        raise ValueError("Cannot export an ee.Image with zero bands.")

    bounds_coords = region.bounds(maxError=1, proj=crs).coordinates().get(0).getInfo()
    xs = [pt[0] for pt in bounds_coords]
    ys = [pt[1] for pt in bounds_coords]
    bbox = (min(xs), min(ys), max(xs), max(ys))

    clip_union = unary_union(list(local_clip_shapes)) if local_clip_shapes is not None else None

    chunk_size = bands_per_chunk or total_bands
    n_chunks = math.ceil(total_bands / chunk_size)

    def _cast_subimg(sub: ee.Image) -> ee.Image:
        if dtype == "float32":
            return sub.toFloat()
        if dtype == "int16":
            return sub.toInt16()
        if dtype == "uint8":
            return sub.toUint8()
        return sub

    def _fetch_chunk(c_idx: int) -> tuple[int, np.ndarray, dict]:
        start = c_idx * chunk_size
        end = min(start + chunk_size, total_bands)
        sub_img = _cast_subimg(img.select(band_names[start:end]))

        if tile_grid is not None:
            nx, ny = tile_grid
            all_tiles = _split_bbox(bbox, nx, ny)
            if clip_union is not None:
                active_tiles = [tb for tb in all_tiles if box(*tb).intersects(clip_union)]
            else:
                active_tiles = all_tiles
            if verbose:
                print(
                    f"  [GEE Export] {out_path.name}: chunk {c_idx + 1}/{n_chunks} "
                    f"({len(active_tiles)}/{len(all_tiles)} active {nx}x{ny} tiles)"
                )
            tile_results: list[tuple[np.ndarray, dict]] = []
            with ThreadPoolExecutor(max_workers=max_workers) as tpool:
                futs = [
                    tpool.submit(
                        _download_band_chunk_with_tiling,
                        sub_img,
                        tb,
                        scale,
                        crs,
                        crs_transform,
                        nodata,
                    )
                    for tb in active_tiles
                ]
                for fut in as_completed(futs):
                    tile_results.append(fut.result())
            arr, prof = _mosaic_tile_arrays(tile_results, nodata)
            return c_idx, arr, prof

        if verbose:
            print(
                f"  [GEE Export] {out_path.name}: chunk {c_idx + 1}/{n_chunks} "
                f"(bands {start + 1}-{end} of {total_bands})"
            )
        arr, prof = _download_band_chunk_with_tiling(
            image=sub_img,
            bbox=bbox,
            scale=scale,
            crs=crs,
            crs_transform=crs_transform,
            nodata_val=nodata,
        )
        return c_idx, arr, prof

    chunk_results: dict[int, tuple[np.ndarray, dict]] = {}
    if tile_grid is None and n_chunks > 1 and max_workers > 1:
        with ThreadPoolExecutor(max_workers=min(max_workers, n_chunks)) as pool:
            futs = [pool.submit(_fetch_chunk, idx) for idx in range(n_chunks)]
            for fut in as_completed(futs):
                c_idx, arr, prof = fut.result()
                chunk_results[c_idx] = (arr, prof)
    else:
        for idx in range(n_chunks):
            c_idx, arr, prof = _fetch_chunk(idx)
            chunk_results[c_idx] = (arr, prof)

    arrays = [chunk_results[i][0] for i in range(n_chunks)]
    base_profile = chunk_results[0][1].copy()

    # Align shapes if 1-pixel rounding occurs across chunks
    min_h = min(a.shape[1] for a in arrays)
    min_w = min(a.shape[2] for a in arrays)
    arrays = [a[:, :min_h, :min_w].astype(dtype, copy=False) for a in arrays]
    stacked = np.concatenate(arrays, axis=0)

    if local_clip_shapes is not None:
        in_mask = geometry_mask(
            list(local_clip_shapes),
            transform=base_profile["transform"],
            invert=True,
            out_shape=(min_h, min_w),
        )
        stacked[:, ~in_mask] = nodata

    out_profile = base_profile.copy()
    out_profile.update(
        driver="GTiff",
        height=min_h,
        width=min_w,
        count=stacked.shape[0],
        dtype=dtype,
        compress="deflate",
        tiled=True,
        blockxsize=min(256, max(16, (min_w // 16) * 16 or 16)),
        blockysize=min(256, max(16, (min_h // 16) * 16 or 16)),
        nodata=nodata,
    )
    if np.issubdtype(np.dtype(dtype), np.floating):
        out_profile["predictor"] = 3
    else:
        out_profile["predictor"] = 2

    with rasterio.open(out_path, "w", **out_profile) as dst:
        dst.write(stacked)
        for idx, bname in enumerate(band_names, start=1):
            dst.set_band_description(idx, str(bname))

    return out_path


def save_raster_cube(
    data_array: xr.DataArray,
    tif_path: str | Path,
    dates_csv_path: str | Path,
    dates: Sequence[str | pd.Timestamp] | None = None,
    nodata: float = np.nan,
) -> tuple[Path, Path]:
    """Write an `(time, y, x)` `xarray.DataArray` to a compressed GeoTIFF and band-date CSV."""
    tif_path = Path(tif_path)
    dates_csv_path = Path(dates_csv_path)
    tif_path.parent.mkdir(parents=True, exist_ok=True)
    dates_csv_path.parent.mkdir(parents=True, exist_ok=True)

    time_dim = "time" if "time" in data_array.dims else data_array.dims[0]
    da = data_array.transpose(time_dim, "y", "x")

    if dates is None:
        if time_dim not in da.coords:
            raise ValueError("`dates` must be supplied when `time` coordinate is absent.")
        dt_index = pd.to_datetime(da.coords[time_dim].values)
    else:
        dt_index = pd.to_datetime(list(dates))

    if len(dt_index) != da.sizes[time_dim]:
        raise ValueError(
            f"Length of dates ({len(dt_index)}) does not match `{time_dim}` size ({da.sizes[time_dim]})."
        )

    crs = da.rio.crs
    transform = da.rio.transform()
    arr = da.values.astype(np.float32, copy=False)

    profile = {
        "driver": "GTiff",
        "height": arr.shape[1],
        "width": arr.shape[2],
        "count": arr.shape[0],
        "dtype": "float32",
        "crs": crs,
        "transform": transform,
        "compress": "deflate",
        "tiled": True,
        "predictor": 3,
        "nodata": nodata,
    }
    with rasterio.open(tif_path, "w", **profile) as dst:
        dst.write(arr)
        for idx, ts in enumerate(dt_index, start=1):
            dst.set_band_description(idx, ts.strftime("%Y-%m-%d"))

    meta_df = pd.DataFrame(
        {
            "band_idx": np.arange(1, len(dt_index) + 1, dtype=int),
            "date": dt_index.strftime("%Y-%m-%d"),
            "year": dt_index.year.astype(int),
            "month": dt_index.month.astype(int),
            "season": [_month_to_season(int(m)) for m in dt_index.month],
        }
    )
    meta_df.to_csv(dates_csv_path, index=False)
    return tif_path, dates_csv_path


def write_dates_csv(
    dates: Iterable[str | pd.Timestamp],
    dates_csv_path: str | Path,
    extra_cols: dict[str, Sequence] | None = None,
) -> Path:
    """Create a standardized band-date index CSV for an existing multi-band GeoTIFF."""
    dates_csv_path = Path(dates_csv_path)
    dates_csv_path.parent.mkdir(parents=True, exist_ok=True)
    dt_index = pd.to_datetime(list(dates))
    df = pd.DataFrame(
        {
            "band_idx": np.arange(1, len(dt_index) + 1, dtype=int),
            "date": dt_index.strftime("%Y-%m-%d"),
            "year": dt_index.year.astype(int),
            "month": dt_index.month.astype(int),
            "season": [_month_to_season(int(m)) for m in dt_index.month],
        }
    )
    if extra_cols:
        for col, vals in extra_cols.items():
            df[col] = list(vals)
    df.to_csv(dates_csv_path, index=False)
    return dates_csv_path


def load_raster_cube(
    tif_path: str | Path,
    dates_csv_path: str | Path,
    name: str | None = None,
) -> xr.DataArray:
    """Load a multi-band GeoTIFF and attach a `pandas.DatetimeIndex` `time` coordinate."""
    tif_path = Path(tif_path)
    dates_csv_path = Path(dates_csv_path)

    meta_df = pd.read_csv(dates_csv_path)
    if "band_idx" in meta_df.columns:
        meta_df = meta_df.sort_values("band_idx").reset_index(drop=True)

    da = rioxarray.open_rasterio(tif_path, masked=True)
    if da.sizes["band"] != len(meta_df):
        raise ValueError(
            f"Band count mismatch for {tif_path.name}: GeoTIFF has {da.sizes['band']} bands, "
            f"but {dates_csv_path.name} has {len(meta_df)} rows."
        )

    dt_index = pd.DatetimeIndex(pd.to_datetime(meta_df["date"]), name="time")
    da = da.rename({"band": "time"}).assign_coords(time=dt_index)
    if name is not None:
        da.name = name
    return da


def compute_pixel_area_km2(
    raster: xr.DataArray, equal_area_crs: str = "EPSG:32643"
) -> xr.DataArray:
    """Compute true per-pixel surface area (km2) in an equal-area/UTM CRS (`EPSG:32643`).

    Transforms the `(ny + 1, nx + 1)` cell-corner lattice from `raster.rio.crs`
    to `equal_area_crs` and evaluates exact quadrilateral areas via the shoelace
    cross-product in vectorized NumPy.
    """
    src_crs = raster.rio.crs
    if src_crs is None:
        raise ValueError("Input raster must have a valid CRS via `.rio.crs`.")

    transform = raster.rio.transform()
    ny, nx = raster.sizes["y"], raster.sizes["x"]

    cols = np.arange(nx + 1, dtype=np.float64)
    rows = np.arange(ny + 1, dtype=np.float64)
    col_grid, row_grid = np.meshgrid(cols, rows)

    x_src, y_src = rasterio.transform.xy(transform, row_grid, col_grid, offset="ul")
    x_src = np.asarray(x_src, dtype=np.float64).reshape(ny + 1, nx + 1)
    y_src = np.asarray(y_src, dtype=np.float64).reshape(ny + 1, nx + 1)
    transformer = Transformer.from_crs(src_crs, equal_area_crs, always_xy=True)
    x_m, y_m = transformer.transform(x_src, y_src)
    x_m = np.asarray(x_m, dtype=np.float64).reshape(ny + 1, nx + 1)
    y_m = np.asarray(y_m, dtype=np.float64).reshape(ny + 1, nx + 1)

    # Shoelace formula for each pixel quadrilateral (m^2 -> km^2)
    x0, y0 = x_m[:-1, :-1], y_m[:-1, :-1]
    x1, y1 = x_m[:-1, 1:], y_m[:-1, 1:]
    x2, y2 = x_m[1:, 1:], y_m[1:, 1:]
    x3, y3 = x_m[1:, :-1], y_m[1:, :-1]

    area_m2 = 0.5 * np.abs(
        (x0 * y1 - x1 * y0)
        + (x1 * y2 - x2 * y1)
        + (x2 * y3 - x3 * y2)
        + (x3 * y0 - x0 * y3)
    )
    area_km2 = (area_m2 / 1e6).astype(np.float32)

    return xr.DataArray(
        area_km2,
        dims=("y", "x"),
        coords={"y": raster.coords["y"], "x": raster.coords["x"]},
        name="pixel_area_km2",
    ).rio.write_crs(src_crs)


def compute_spi(
    precip_cube: xr.DataArray,
    scale: int = 3,
    calib_start: str = "1995-01-01",
    calib_end: str = "2024-12-31",
) -> xr.DataArray:
    """Compute Standardized Precipitation Index (SPI) using mixed Gamma-normal transform.

    For each calendar month (1-12) and each pixel independently:
    1. Computes rolling `scale`-month precipitation sums (`min_periods=scale`).
    2. Fits a two-parameter Gamma distribution (`scipy.stats.gamma.fit(..., floc=0)`)
       strictly on positive accumulations (`x > 0`) within `[calib_start, calib_end]`.
    3. Accounts for empirical zero-precipitation probability `q = P(X == 0)` via:
       `H(x) = q + (1 - q) * G(x; alpha, beta)` for `x > 0`, and
       `H(0) = q` (or `(q + 1) / (2 * (N + 1))` when `q == 0`).
    4. Clips `H(x)` to `[1e-6, 1 - 1e-6]` and maps to standard normal Z-scores.
    """
    if "time" not in precip_cube.dims:
        raise ValueError("`precip_cube` must have a `time` dimension.")

    accum = precip_cube.rolling(time=scale, min_periods=scale).sum()
    arr = accum.values.astype(np.float64, copy=False)
    times = pd.DatetimeIndex(accum.coords["time"].values)
    calib_mask_t = (times >= pd.Timestamp(calib_start)) & (times <= pd.Timestamp(calib_end))

    nt, ny, nx = arr.shape
    spi_arr = np.full((nt, ny, nx), np.nan, dtype=np.float32)

    # Identify spatial pixels that have valid observations in the calibration window
    spatial_valid = np.any(~np.isnan(arr[calib_mask_t]), axis=0)
    ys, xs = np.where(spatial_valid)

    months = times.month.to_numpy()
    for m in range(1, 13):
        m_all = months == m
        m_cal = m_all & calib_mask_t
        if not np.any(m_all):
            continue

        cal_slice = arr[m_cal][:, ys, xs]  # (n_cal_years, n_valid_px)
        all_slice = arr[m_all][:, ys, xs]  # (n_all_years, n_valid_px)
        out_m = np.full_like(all_slice, np.nan, dtype=np.float64)

        for p_idx in range(len(ys)):
            cal_v = cal_slice[:, p_idx]
            cal_v = cal_v[~np.isnan(cal_v)]
            n_cal = cal_v.size
            if n_cal < 5:
                continue

            x_all = all_slice[:, p_idx]
            valid_x = ~np.isnan(x_all)
            if not np.any(valid_x):
                continue

            zeros = cal_v <= 0.0
            n_zero = int(zeros.sum())
            q = n_zero / float(n_cal)
            pos_cal = cal_v[~zeros]

            h_vals = np.full(x_all.shape, np.nan, dtype=np.float64)
            is_zero_x = valid_x & (x_all <= 0.0)
            is_pos_x = valid_x & (x_all > 0.0)

            # Center-of-mass probability for zeros (Stagge et al. 2015) prevents 0 mm from scoring positive SPI
            h_zero = (0.5 * q) if q > 0.0 else (q + 1.0) / (2.0 * (n_cal + 1.0))
            if np.any(is_zero_x):
                h_vals[is_zero_x] = 0.5 if pos_cal.size == 0 else h_zero

            if np.any(is_pos_x):
                if pos_cal.size >= 3 and np.std(pos_cal) > 1e-8:
                    alpha, _, beta = scipy_stats.gamma.fit(pos_cal, floc=0)
                    g_vals = scipy_stats.gamma.cdf(x_all[is_pos_x], a=alpha, loc=0, scale=beta)
                    h_vals[is_pos_x] = q + (1.0 - q) * g_vals
                elif pos_cal.size >= 1:
                    # Fallback exponential CDF when <3 positive calibration samples exist
                    mean_pos = max(float(np.mean(pos_cal)), 1e-3)
                    g_vals = 1.0 - np.exp(-x_all[is_pos_x] / mean_pos)
                    h_vals[is_pos_x] = q + (1.0 - q) * g_vals
                else:
                    # Rare positive rainfall in a climatologically 100%-dry month
                    h_vals[is_pos_x] = 1.0 - 1.0 / (2.0 * (n_cal + 1.0))

            h_clipped = np.clip(h_vals[valid_x], 1e-6, 1.0 - 1e-6)
            out_m[valid_x, p_idx] = scipy_stats.norm.ppf(h_clipped)

        spi_sub = spi_arr[m_all]
        spi_sub[:, ys, xs] = out_m.astype(np.float32)
        spi_arr[m_all] = spi_sub

    out_da = xr.DataArray(
        spi_arr,
        dims=precip_cube.dims,
        coords=precip_cube.coords,
        name=f"spi_{scale}",
        attrs={"long_name": f"Standardized Precipitation Index (SPI-{scale})", "scale_months": scale},
    )
    if precip_cube.rio.crs is not None:
        out_da = out_da.rio.write_crs(precip_cube.rio.crs)
    return out_da


def compute_standardized_anomaly(
    monthly_cube: xr.DataArray,
    calib_start: str = "1995-01-01",
    calib_end: str = "2024-12-31",
) -> tuple[xr.DataArray, xr.DataArray]:
    """Compute monthly raw anomalies and standardized Z-score anomalies by calendar month.

    Parameters
    ----------
    monthly_cube : xr.DataArray
        3D DataArray `(time, y, x)` with `DatetimeIndex` `time` coordinate.
    calib_start, calib_end : str
        Inclusive baseline window for calendar-month mean and standard deviation.

    Returns
    -------
    tuple[xr.DataArray, xr.DataArray]
        `(raw_anomaly, z_anomaly)` DataArrays matching `monthly_cube` shape and CRS.
    """
    calib = monthly_cube.sel(time=slice(calib_start, calib_end))
    clim_mean = calib.groupby("time.month").mean(dim="time", skipna=True)
    clim_std = calib.groupby("time.month").std(dim="time", ddof=1, skipna=True)
    clim_std_safe = clim_std.where(clim_std > 1e-8)

    raw_anom = (monthly_cube.groupby("time.month") - clim_mean).astype(np.float32)
    z_anom = (raw_anom.groupby("time.month") / clim_std_safe).astype(np.float32)

    if "month" in raw_anom.coords:
        raw_anom = raw_anom.drop_vars("month")
    if "month" in z_anom.coords:
        z_anom = z_anom.drop_vars("month")

    base_name = monthly_cube.name or "var"
    raw_anom.name = f"{base_name}_anom"
    z_anom.name = f"{base_name}_z_anom"
    if monthly_cube.rio.crs is not None:
        raw_anom = raw_anom.rio.write_crs(monthly_cube.rio.crs)
        z_anom = z_anom.rio.write_crs(monthly_cube.rio.crs)
    return raw_anom, z_anom


def compute_vci(ndvi_cube: xr.DataArray) -> tuple[xr.DataArray, xr.DataArray]:
    """Compute pixel-wise NDVI anomaly and Vegetation Condition Index (VCI, 0-100).

    Pixels with dynamic range `NDVI_max - NDVI_min < 0.02` are masked to `NaN`
    to avoid amplifying sensor noise over non-vegetated or invariant targets.
    """
    ndvi_mean = ndvi_cube.mean(dim="time", skipna=True)
    ndvi_min = ndvi_cube.min(dim="time", skipna=True)
    ndvi_max = ndvi_cube.max(dim="time", skipna=True)
    ndvi_range = ndvi_max - ndvi_min

    ndvi_anom = (ndvi_cube - ndvi_mean).astype(np.float32)
    vci = (((ndvi_cube - ndvi_min) / ndvi_range.where(ndvi_range >= 0.02)) * 100.0).clip(0.0, 100.0).astype(np.float32)

    ndvi_anom.name = "ndvi_anom"
    vci.name = "vci"
    if ndvi_cube.rio.crs is not None:
        ndvi_anom = ndvi_anom.rio.write_crs(ndvi_cube.rio.crs)
        vci = vci.rio.write_crs(ndvi_cube.rio.crs)
    return ndvi_anom, vci


def compute_detrended_vci(
    ndvi_cube: xr.DataArray,
    min_valid: int = 15,
) -> tuple[xr.DataArray, xr.DataArray]:
    """Compute linearly detrended NDVI anomaly and detrended VCI (`dVCI`, 0-100).

    For each pixel along ``time``, an OLS linear trend ``NDVI(t) = a + b * t``
    is estimated using centered year coordinates and removed while keeping the
    pixel's temporal mean anchored: ``ndvi_detrended(t) = ndvi(t) - b * (t - mean_t)``.
    Pixels with fewer than ``min_valid`` non-NaN time steps or dynamic detrended
    range ``max - min < 0.02`` are masked to ``NaN``.
    """
    arr = ndvi_cube.values.astype(np.float64, copy=False)
    years = pd.DatetimeIndex(ndvi_cube["time"].values).year.to_numpy(dtype=np.float64)
    t = years[:, None, None]

    valid = np.isfinite(arr)
    n_valid = valid.sum(axis=0)
    denom_n = np.maximum(n_valid, 1)

    t_mean = np.sum(np.where(valid, t, 0.0), axis=0) / denom_n
    y_mean = np.sum(np.where(valid, arr, 0.0), axis=0) / denom_n

    dt = np.where(valid, t - t_mean[None, :, :], 0.0)
    dy = np.where(valid, arr - y_mean[None, :, :], 0.0)
    denom_t = np.sum(dt * dt, axis=0)

    good_trend = (n_valid >= min_valid) & (denom_t > 1e-12)
    slope = np.where(
        good_trend,
        np.sum(dt * dy, axis=0) / np.where(denom_t > 1e-12, denom_t, 1.0),
        np.nan,
    )

    ndvi_detrended = np.where(
        valid & good_trend[None, :, :],
        arr - slope[None, :, :] * (t - t_mean[None, :, :]),
        np.nan,
    )

    any_valid = np.any(np.isfinite(ndvi_detrended), axis=0)
    safe_detrended = np.where(any_valid[None, :, :], ndvi_detrended, 0.0)

    detrend_mean = np.where(any_valid, np.nanmean(safe_detrended, axis=0), np.nan)
    detrend_min = np.where(any_valid, np.nanmin(safe_detrended, axis=0), np.nan)
    detrend_max = np.where(any_valid, np.nanmax(safe_detrended, axis=0), np.nan)
    detrend_range = detrend_max - detrend_min

    ndvi_detrended_anom_arr = (ndvi_detrended - detrend_mean[None, :, :]).astype(np.float32)
    valid_range = np.where(detrend_range >= 0.02, detrend_range, np.nan)
    dvci_arr = np.clip(
        ((ndvi_detrended - detrend_min[None, :, :]) / valid_range[None, :, :]) * 100.0,
        0.0,
        100.0,
    ).astype(np.float32)

    ndvi_detrended_anom = xr.DataArray(
        ndvi_detrended_anom_arr,
        dims=ndvi_cube.dims,
        coords=ndvi_cube.coords,
        name="ndvi_detrended_anom",
    )
    dvci = xr.DataArray(
        dvci_arr,
        dims=ndvi_cube.dims,
        coords=ndvi_cube.coords,
        name="dvci",
    )
    if ndvi_cube.rio.crs is not None:
        ndvi_detrended_anom = ndvi_detrended_anom.rio.write_crs(ndvi_cube.rio.crs)
        dvci = dvci.rio.write_crs(ndvi_cube.rio.crs)
    return ndvi_detrended_anom, dvci


def compute_district_zonal_stats(
    raster_2d_or_3d: xr.DataArray,
    districts_gdf: gpd.GeoDataFrame,
    valid_mask: xr.DataArray | None = None,
    regime_mask: xr.DataArray | None = None,
    regime_labels: dict[int, str] | None = None,
) -> pd.DataFrame:
    """Compute equal-area (`EPSG:32643`) zonal statistics across Gujarat districts.

    Parameters
    ----------
    raster_2d_or_3d : xr.DataArray
        2D `(y, x)` or 3D `(time, y, x)` raster DataArray with valid `.rio.crs`.
    districts_gdf : gpd.GeoDataFrame
        District polygon layer (must contain `district_name`; optionally `agro_zone`).
    valid_mask : xr.DataArray | None
        Optional 2D mask (`1` = retain, `0`/`NaN` = exclude) aligned to `raster_2d_or_3d`.
    regime_mask : xr.DataArray | None
        Optional 2D integer regime raster (e.g., `1=Cropland`, `2=Natural_Veg`).
        When supplied, returns rows for `"All_Valid"` plus each positive regime class.
    regime_labels : dict[int, str] | None
        Optional mapping from `regime_mask` integer codes to descriptive labels.

    Returns
    -------
    pd.DataFrame
        Zonal summary containing `district_name`, `agro_zone`, `regime`, `time`,
        `year`, `month`, `mean`, `median`, `std`, `valid_area_km2`, `total_area_km2`.
    """
    src_crs = raster_2d_or_3d.rio.crs
    if src_crs is None:
        raise ValueError("`raster_2d_or_3d` must carry a valid `.rio.crs`.")

    gdf = districts_gdf.to_crs(src_crs).reset_index(drop=True)
    ny, nx = raster_2d_or_3d.sizes["y"], raster_2d_or_3d.sizes["x"]
    transform = raster_2d_or_3d.rio.transform()

    area_da = compute_pixel_area_km2(raster_2d_or_3d, equal_area_crs="EPSG:32643")
    area_2d = area_da.values.astype(np.float64)

    # Rasterize district IDs (1..N) onto exact grid; fallback to all_touched if any small district has 0 hits
    shapes = [(geom, idx + 1) for idx, geom in enumerate(gdf.geometry)]
    dist_id_grid = rasterize(
        shapes=shapes,
        out_shape=(ny, nx),
        transform=transform,
        fill=0,
        all_touched=False,
        dtype="int32",
    )
    for idx, geom in enumerate(gdf.geometry):
        did = idx + 1
        if not np.any(dist_id_grid == did):
            touch_mask = geometry_mask([geom], transform=transform, invert=True, out_shape=(ny, nx), all_touched=True)
            dist_id_grid[touch_mask & (dist_id_grid == 0)] = did

    # Prepare regime masks
    if valid_mask is not None:
        vm_arr = np.squeeze(valid_mask.values)
        base_valid = (vm_arr == 1) & (~np.isnan(vm_arr))
    else:
        base_valid = np.ones((ny, nx), dtype=bool)

    regime_slices: list[tuple[str, np.ndarray]] = [("All_Valid", base_valid)]
    if regime_mask is not None:
        rm_arr = np.squeeze(regime_mask.values)
        labels = regime_labels or {1: "Cropland", 2: "Natural_Veg"}
        for code, lbl in labels.items():
            regime_slices.append((lbl, base_valid & (rm_arr == code)))

    # Normalize 2D vs 3D
    if "time" in raster_2d_or_3d.dims:
        da_3d = raster_2d_or_3d.transpose("time", "y", "x")
        times = pd.DatetimeIndex(da_3d.coords["time"].values)
        arr_3d = da_3d.values.astype(np.float64, copy=False)
    else:
        arr_3d = raster_2d_or_3d.values.astype(np.float64, copy=False)[np.newaxis, :, :]
        times = pd.DatetimeIndex([pd.Timestamp("2000-01-01")])

    n_dist = len(gdf)
    dist_names = gdf["district_name"].tolist()
    agro_zones = gdf["agro_zone"].tolist() if "agro_zone" in gdf.columns else ["Gujarat"] * n_dist
    total_areas = (
        gdf["area_km2"].tolist()
        if "area_km2" in gdf.columns
        else (gdf.to_crs("EPSG:32643").geometry.area / 1e6).round(2).tolist()
    )

    # Pre-index pixels per district & regime for fast extraction
    records: list[dict] = []
    for reg_name, reg_bool in regime_slices:
        dist_indices: list[tuple[int, np.ndarray, np.ndarray]] = []
        for idx in range(n_dist):
            m = (dist_id_grid == (idx + 1)) & reg_bool
            py, px = np.where(m)
            dist_indices.append((idx, py, px))

        for t_idx, ts in enumerate(times):
            slc = arr_3d[t_idx]
            for idx, py, px in dist_indices:
                if py.size == 0:
                    records.append({
                        "district_name": dist_names[idx],
                        "agro_zone": agro_zones[idx],
                        "regime": reg_name,
                        "time": ts,
                        "year": int(ts.year),
                        "month": int(ts.month),
                        "mean": np.nan,
                        "median": np.nan,
                        "std": np.nan,
                        "valid_area_km2": 0.0,
                        "total_area_km2": float(total_areas[idx]),
                    })
                    continue

                vals = slc[py, px]
                w = area_2d[py, px]
                ok = ~np.isnan(vals)
                if not np.any(ok):
                    records.append({
                        "district_name": dist_names[idx],
                        "agro_zone": agro_zones[idx],
                        "regime": reg_name,
                        "time": ts,
                        "year": int(ts.year),
                        "month": int(ts.month),
                        "mean": np.nan,
                        "median": np.nan,
                        "std": np.nan,
                        "valid_area_km2": 0.0,
                        "total_area_km2": float(total_areas[idx]),
                    })
                    continue

                v_ok = vals[ok]
                w_ok = w[ok]
                w_sum = float(w_ok.sum())
                w_mean = float(np.sum(v_ok * w_ok) / w_sum)
                w_var = float(np.sum(w_ok * (v_ok - w_mean) ** 2) / w_sum)
                records.append({
                    "district_name": dist_names[idx],
                    "agro_zone": agro_zones[idx],
                    "regime": reg_name,
                    "time": ts,
                    "year": int(ts.year),
                    "month": int(ts.month),
                    "mean": w_mean,
                    "median": float(np.median(v_ok)),
                    "std": float(np.sqrt(max(w_var, 0.0))),
                    "valid_area_km2": round(w_sum, 2),
                    "total_area_km2": float(total_areas[idx]),
                })

    return pd.DataFrame.from_records(records)


def compute_mann_kendall_grid(
    cube_3d: xr.DataArray, min_valid: int = 15
) -> tuple[xr.DataArray, xr.DataArray, xr.DataArray]:
    """Compute pixel-wise non-parametric Sen's slope, Mann-Kendall p-value, and Kendall's tau.

    Uses vectorized pairwise differences across `(i < j)` in pixel chunks so full
    25-year 1 km grids run in ~1-3 seconds while matching `pymannkendall.original_test`
    (with exact tie correction in S-statistic variance).

    Parameters
    ----------
    cube_3d : xr.DataArray
        3D DataArray `(time, y, x)` with `DatetimeIndex` `time` coordinate.
    min_valid : int
        Minimum non-NaN temporal observations required per pixel.

    Returns
    -------
    tuple[xr.DataArray, xr.DataArray, xr.DataArray]
        `(slope, p_value, tau)` where `slope` is in units per year.
    """
    if "time" not in cube_3d.dims:
        raise ValueError("`cube_3d` must have a `time` dimension.")

    da = cube_3d.transpose("time", "y", "x")
    times = pd.DatetimeIndex(da.coords["time"].values)
    # Use integer years if annual spacing, else exact fractional years
    if len(times) > 1 and np.all(np.diff(times.year) == 1) and np.all(times.month == times.month[0]):
        t_yr = times.year.to_numpy(dtype=np.float64)
    else:
        t_yr = times.year.to_numpy(dtype=np.float64) + (times.dayofyear.to_numpy(dtype=np.float64) - 1.0) / 365.25

    arr = da.values.astype(np.float64, copy=False)
    nt, ny, nx = arr.shape

    valid_cnt = np.sum(~np.isnan(arr), axis=0)
    ys, xs = np.where(valid_cnt >= min_valid)

    slope_2d = np.full((ny, nx), np.nan, dtype=np.float32)
    pval_2d = np.full((ny, nx), np.nan, dtype=np.float32)
    tau_2d = np.full((ny, nx), np.nan, dtype=np.float32)

    if ys.size == 0:
        raise ValueError(f"No pixels had >= {min_valid} valid observations.")

    i_idx, j_idx = np.triu_indices(nt, k=1)
    dt_pairs = (t_yr[j_idx] - t_yr[i_idx])[:, np.newaxis]

    chunk_size = 20000
    n_pix = ys.size
    slope_out = np.full(n_pix, np.nan, dtype=np.float64)
    pval_out = np.full(n_pix, np.nan, dtype=np.float64)
    tau_out = np.full(n_pix, np.nan, dtype=np.float64)

    for start in range(0, n_pix, chunk_size):
        end = min(start + chunk_size, n_pix)
        y_blk = arr[:, ys[start:end], xs[start:end]]  # (nt, P)
        n_vec = np.sum(~np.isnan(y_blk), axis=0).astype(np.float64)

        diff_y = y_blk[j_idx, :] - y_blk[i_idx, :]  # (M, P)
        slopes_mat = diff_y / dt_pairs
        slope_blk = np.nanmedian(slopes_mat, axis=0)

        s_stat = np.nansum(np.sign(diff_y), axis=0)
        denom_d = 0.5 * n_vec * (n_vec - 1.0)
        tau_blk = np.where(denom_d > 0, s_stat / denom_d, np.nan)

        var_s = n_vec * (n_vec - 1.0) * (2.0 * n_vec + 5.0) / 18.0

        # Apply exact tie-group correction only where ties exist (sign == 0 on valid pair)
        tie_pairs = np.any((diff_y == 0.0) & (~np.isnan(diff_y)), axis=0)
        tie_cols = np.where(tie_pairs)[0]
        for col in tie_cols:
            v_col = y_blk[:, col]
            v_col = v_col[~np.isnan(v_col)]
            _, counts = np.unique(v_col, return_counts=True)
            tp = counts[counts > 1]
            if tp.size > 0:
                tie_corr = np.sum(tp * (tp - 1.0) * (2.0 * tp + 5.0)) / 18.0
                var_s[col] = max(var_s[col] - tie_corr, 1e-12)
                # Kendall's tau-b tie adjustment matching pymannkendall
                u_x = 0.5 * np.sum(tp * (tp - 1.0))
                denom_b = np.sqrt(max((denom_d[col]) * (denom_d[col] - u_x), 1e-12))
                tau_blk[col] = s_stat[col] / denom_b

        z_stat = np.zeros_like(s_stat)
        pos = s_stat > 0
        neg = s_stat < 0
        z_stat[pos] = (s_stat[pos] - 1.0) / np.sqrt(var_s[pos])
        z_stat[neg] = (s_stat[neg] + 1.0) / np.sqrt(var_s[neg])
        p_blk = 2.0 * scipy_stats.norm.sf(np.abs(z_stat))

        slope_out[start:end] = slope_blk
        pval_out[start:end] = p_blk
        tau_out[start:end] = tau_blk

    slope_2d[ys, xs] = slope_out.astype(np.float32)
    pval_2d[ys, xs] = pval_out.astype(np.float32)
    tau_2d[ys, xs] = tau_out.astype(np.float32)

    coords_2d = {"y": da.coords["y"], "x": da.coords["x"]}
    base_name = da.name or "var"
    da_slope = xr.DataArray(slope_2d, dims=("y", "x"), coords=coords_2d, name=f"{base_name}_sens_slope")
    da_pval = xr.DataArray(pval_2d, dims=("y", "x"), coords=coords_2d, name=f"{base_name}_mk_pvalue")
    da_tau = xr.DataArray(tau_2d, dims=("y", "x"), coords=coords_2d, name=f"{base_name}_kendall_tau")
    if da.rio.crs is not None:
        da_slope = da_slope.rio.write_crs(da.rio.crs)
        da_pval = da_pval.rio.write_crs(da.rio.crs)
        da_tau = da_tau.rio.write_crs(da.rio.crs)
    return da_slope, da_pval, da_tau


def compute_lag_correlation_cube(
    driver_cube: xr.DataArray,
    response_cube: xr.DataArray,
    max_lag: int = 3,
    min_pairs: int = 24,
) -> tuple[xr.DataArray, xr.DataArray]:
    """Compute vectorized Pearson `r` and two-sided `p`-value at lags `0..max_lag` months.

    A lag `tau` means `driver[t - tau]` leads `response[t]` by `tau` months.
    """
    common_times = np.intersect1d(
        pd.DatetimeIndex(driver_cube.coords["time"].values).to_numpy(),
        pd.DatetimeIndex(response_cube.coords["time"].values).to_numpy(),
    )
    if common_times.size <= max_lag + min_pairs:
        raise ValueError(f"Insufficient overlapping time steps ({common_times.size}) for max_lag={max_lag}.")

    drv = driver_cube.sel(time=common_times).transpose("time", "y", "x")
    rsp = response_cube.sel(time=common_times).transpose("time", "y", "x")
    if drv.sizes["y"] != rsp.sizes["y"] or drv.sizes["x"] != rsp.sizes["x"]:
        raise ValueError(
            f"Spatial grid mismatch: driver {drv.shape[1:]} vs response {rsp.shape[1:]}. "
            "Regrid with `.rio.reproject_match(...)` before computing lag correlations."
        )

    x_arr = drv.values.astype(np.float64, copy=False)
    y_arr = rsp.values.astype(np.float64, copy=False)
    nt, ny, nx = x_arr.shape
    lags = np.arange(0, max_lag + 1, dtype=int)

    r_stack = np.full((lags.size, ny, nx), np.nan, dtype=np.float32)
    p_stack = np.full((lags.size, ny, nx), np.nan, dtype=np.float32)

    for idx, tau in enumerate(lags):
        xs = x_arr[: nt - tau] if tau > 0 else x_arr
        ys = y_arr[tau:] if tau > 0 else y_arr
        valid = (~np.isnan(xs)) & (~np.isnan(ys))
        n_ok = np.sum(valid, axis=0)

        x_clean = np.where(valid, xs, 0.0)
        y_clean = np.where(valid, ys, 0.0)
        denom_n = np.where(n_ok > 0, n_ok, 1)
        mx = np.sum(x_clean, axis=0) / denom_n
        my = np.sum(y_clean, axis=0) / denom_n

        dx = np.where(valid, x_clean - mx, 0.0)
        dy = np.where(valid, y_clean - my, 0.0)
        sxx = np.sum(dx * dx, axis=0)
        syy = np.sum(dy * dy, axis=0)
        sxy = np.sum(dx * dy, axis=0)
        den = np.sqrt(sxx * syy)

        ok_px = (n_ok >= min_pairs) & (den > 1e-12)
        r_2d = np.where(ok_px, np.clip(sxy / np.where(ok_px, den, 1.0), -1.0, 1.0), np.nan)
        df = np.maximum(n_ok - 2, 1)
        t_stat = r_2d * np.sqrt(df / np.maximum(1.0 - r_2d * r_2d, 1e-12))
        p_2d = np.where(ok_px, 2.0 * scipy_stats.t.sf(np.abs(t_stat), df=df), np.nan)

        r_stack[idx] = r_2d.astype(np.float32)
        p_stack[idx] = p_2d.astype(np.float32)

    coords = {"lag_months": lags, "y": rsp.coords["y"], "x": rsp.coords["x"]}
    da_r = xr.DataArray(r_stack, dims=("lag_months", "y", "x"), coords=coords, name="lag_pearson_r")
    da_p = xr.DataArray(p_stack, dims=("lag_months", "y", "x"), coords=coords, name="lag_pvalue")
    if rsp.rio.crs is not None:
        da_r = da_r.rio.write_crs(rsp.rio.crs)
        da_p = da_p.rio.write_crs(rsp.rio.crs)
    return da_r, da_p


def apply_bh_fdr(
    p_values: np.ndarray, alpha: float = 0.05
) -> tuple[np.ndarray, np.ndarray]:
    """Apply Benjamini-Hochberg False Discovery Rate (BH-FDR) control.

    Adjusts all finite p-values in ``p_values`` simultaneously while preserving
    the input array shape and leaving non-finite (``NaN``) entries as ``NaN``.

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        ``(q_values, sig_mask)`` where ``q_values`` holds BH-adjusted q-values
        and ``sig_mask`` is a boolean mask where ``q_values < alpha``.
    """
    p_arr = np.asarray(p_values, dtype=np.float64)
    q_arr = np.full(p_arr.shape, np.nan, dtype=np.float64)

    valid = np.isfinite(p_arr)
    n_tests = int(np.sum(valid))
    if n_tests == 0:
        return q_arr, np.zeros(p_arr.shape, dtype=bool)

    p_valid = np.clip(p_arr[valid], 0.0, 1.0)
    order = np.argsort(p_valid, kind="mergesort")
    p_sorted = p_valid[order]

    ranks = np.arange(1, n_tests + 1, dtype=np.float64)
    bh_raw = (p_sorted * n_tests) / ranks
    # Enforce monotonicity from largest rank down to smallest rank
    q_sorted = np.minimum.accumulate(bh_raw[::-1])[::-1]
    q_sorted = np.clip(q_sorted, 0.0, 1.0)

    q_valid = np.empty(n_tests, dtype=np.float64)
    q_valid[order] = q_sorted
    q_arr[valid] = q_valid

    sig_mask = valid & (q_arr < alpha)
    return q_arr, sig_mask


def compute_lagged_correlation_grid(
    driver_cube: xr.DataArray,
    response_cube: xr.DataArray,
    max_lag: int = 3,
    min_pairs: int = 24,
    alpha: float = 0.05,
    bonferroni: bool = True,
) -> tuple[xr.DataArray, xr.DataArray]:
    """Compute peak positive driver-to-vegetation coupling `max_r` and `optimal_lag` (months).

    Evaluates Pearson correlation at lags `0..max_lag` months (driver leading
    deseasonalized response) and masks pixels where peak positive `r` fails
    significance after multiple-lag correction (`p_adj = min(1.0, p * (max_lag + 1))`
    when ``bonferroni=True``) or has `max_r <= 0`.
    """
    da_r, da_p = compute_lag_correlation_cube(driver_cube, response_cube, max_lag=max_lag, min_pairs=min_pairs)
    r_arr = da_r.values
    p_arr = da_p.values

    any_valid = np.any(~np.isnan(r_arr), axis=0)
    r_fill = np.where(np.isnan(r_arr), -np.inf, r_arr)
    best_lag = np.argmax(r_fill, axis=0).astype(np.float32)

    iy, ix = np.indices(best_lag.shape)
    best_r = r_arr[best_lag.astype(int), iy, ix]
    best_p = p_arr[best_lag.astype(int), iy, ix]

    n_lags = max_lag + 1
    p_adj = np.minimum(1.0, best_p * n_lags) if bonferroni else best_p

    sig_pos = any_valid & (~np.isnan(best_r)) & (best_r > 0.0) & (p_adj < alpha)
    max_r_2d = np.where(sig_pos, best_r, np.nan).astype(np.float32)
    opt_lag_2d = np.where(sig_pos, best_lag, np.nan).astype(np.float32)

    coords_2d = {"y": da_r.coords["y"], "x": da_r.coords["x"]}
    da_max_r = xr.DataArray(max_r_2d, dims=("y", "x"), coords=coords_2d, name="max_r")
    da_opt_lag = xr.DataArray(opt_lag_2d, dims=("y", "x"), coords=coords_2d, name="optimal_lag_months")
    if da_r.rio.crs is not None:
        da_max_r = da_max_r.rio.write_crs(da_r.rio.crs)
        da_opt_lag = da_opt_lag.rio.write_crs(da_r.rio.crs)
    return da_max_r, da_opt_lag


def compute_categorical_skill_scores(
    obs_bool: np.ndarray, pred_bool: np.ndarray
) -> dict[str, float | int]:
    """Compute binary drought-detection contingency counts and skill scores.

    Calculates Hits (`H`), Misses (`M`), False Alarms (`F`), Correct Negatives
    (`CN`), Base Rate, Overall Accuracy, Probability of Detection (`POD`),
    False Alarm Ratio (`FAR`), Critical Success Index (`CSI`), and Heidke
    Skill Score (`HSS`) with safe zero-division guards.
    """
    obs = np.asarray(obs_bool, dtype=bool).ravel()
    pred = np.asarray(pred_bool, dtype=bool).ravel()
    if obs.shape != pred.shape:
        raise ValueError(f"Shape mismatch: obs {obs.shape} vs pred {pred.shape}.")

    hits = int(np.sum(obs & pred))
    misses = int(np.sum(obs & (~pred)))
    false_alarms = int(np.sum((~obs) & pred))
    correct_negatives = int(np.sum((~obs) & (~pred)))
    n_total = hits + misses + false_alarms + correct_negatives

    base_rate = (hits + misses) / n_total if n_total > 0 else np.nan
    overall_acc = (hits + correct_negatives) / n_total if n_total > 0 else np.nan
    pod = hits / (hits + misses) if (hits + misses) > 0 else np.nan
    far = false_alarms / (hits + false_alarms) if (hits + false_alarms) > 0 else np.nan
    csi = hits / (hits + misses + false_alarms) if (hits + misses + false_alarms) > 0 else np.nan

    hss_num = 2.0 * (hits * correct_negatives - false_alarms * misses)
    hss_den = (
        (hits + misses) * (misses + correct_negatives)
        + (hits + false_alarms) * (false_alarms + correct_negatives)
    )
    hss = hss_num / hss_den if hss_den > 0 else np.nan

    return {
        "n": n_total,
        "base_rate": round(float(base_rate), 4) if not np.isnan(base_rate) else np.nan,
        "hits": hits,
        "misses": misses,
        "false_alarms": false_alarms,
        "correct_negatives": correct_negatives,
        "overall_accuracy": round(float(overall_acc), 4) if not np.isnan(overall_acc) else np.nan,
        "pod": round(float(pod), 4) if not np.isnan(pod) else np.nan,
        "far": round(float(far), 4) if not np.isnan(far) else np.nan,
        "csi": round(float(csi), 4) if not np.isnan(csi) else np.nan,
        "hss": round(float(hss), 4) if not np.isnan(hss) else np.nan,
    }



