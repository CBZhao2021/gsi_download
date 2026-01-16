# -*- coding: utf-8 -*-
"""
Download XYZ tiles for an AOI (shp/geojson), then mosaic to a single GeoTIFF (EPSG:4326).

Key features:
- No Luigi, no CLI: edit parameters in __main__ and run.
- Target zoom fixed to start_zoom (default 18).
- Per-tile fallback: try z=18 tile; if missing, fallback to 17/16/.../min_zoom,
  crop the corresponding subregion from lower-zoom tile and upscale to 256x256.
- Missing tiles stay transparent.
- Writes mosaic first in EPSG:3857 (correct for XYZ tiles), then reprojects to EPSG:4326.
- Includes request throttling (download_sleep) and in-memory tile cache to reduce requests.

Requirements:
  pip install geopandas shapely requests pillow rasterio numpy
"""

from __future__ import annotations

import io
import os
import math
import time
from dataclasses import dataclass
from typing import Dict, List, Tuple, Optional

import numpy as np
import requests
from PIL import Image

import geopandas as gpd
from shapely.geometry import box, Polygon
from shapely.ops import unary_union

import rasterio
from rasterio.transform import from_bounds
from rasterio.crs import CRS
from rasterio.warp import reproject, Resampling, calculate_default_transform


# =========================
# Constants
# =========================

TILE_SIZE = 256
WEBMERCATOR = CRS.from_epsg(3857)
WGS84 = CRS.from_epsg(4326)


# =========================
# XYZ tile math
# =========================

def deg_to_num(lat_deg: float, lon_deg: float, zoom: int) -> Tuple[int, int]:
    """
    Convert lat/lon (EPSG:4326) to XYZ tile x,y at zoom (Web Mercator / Slippy map).
    """
    lat_deg = max(min(lat_deg, 85.05112878), -85.05112878)
    lat_rad = math.radians(lat_deg)
    n = 2.0 ** zoom
    xtile_f = (lon_deg + 180.0) / 360.0 * n
    ytile_f = (1.0 - math.log(math.tan(lat_rad) + (1 / math.cos(lat_rad))) / math.pi) / 2.0 * n
    return int(xtile_f), int(ytile_f)


def num_to_deg_bounds(x: int, y: int, z: int) -> Tuple[float, float, float, float]:
    """
    Tile bounds in EPSG:4326: (west, south, east, north)
    """
    n = 2.0 ** z
    west = x / n * 360.0 - 180.0
    east = (x + 1) / n * 360.0 - 180.0

    def merc_to_lat(yy: float) -> float:
        lat_rad = math.atan(math.sinh(math.pi * (1 - 2 * yy / n)))
        return math.degrees(lat_rad)

    north = merc_to_lat(y)
    south = merc_to_lat(y + 1)
    return west, south, east, north


def lonlat_to_webmercator(lon: float, lat: float) -> Tuple[float, float]:
    """
    Convert lon/lat (EPSG:4326) to EPSG:3857 meters (Spherical Mercator).
    """
    origin_shift = 2 * math.pi * 6378137 / 2.0
    mx = lon * origin_shift / 180.0
    my = math.log(math.tan((90.0 + lat) * math.pi / 360.0)) * 6378137
    return mx, my


def tile_bounds_3857(x: int, y: int, z: int) -> Tuple[float, float, float, float]:
    """
    Tile bounds in EPSG:3857 meters: (left, bottom, right, top)
    """
    west, south, east, north = num_to_deg_bounds(x, y, z)
    left, bottom = lonlat_to_webmercator(west, south)
    right, top = lonlat_to_webmercator(east, north)
    return left, bottom, right, top


# =========================
# Core types & utilities
# =========================

@dataclass(frozen=True)
class TileXYZ:
    z: int
    x: int
    y: int


def ensure_dir(path: str) -> None:
    os.makedirs(path, exist_ok=True)


def infer_extension_from_template(url_template: str) -> str:
    tpl = url_template.lower()
    if tpl.endswith(".jpg") or "{y}.jpg" in tpl:
        return ".jpg"
    if tpl.endswith(".jpeg") or "{y}.jpeg" in tpl:
        return ".jpeg"
    if tpl.endswith(".png") or "{y}.png" in tpl:
        return ".png"
    return ".png"


def read_aoi_union(aoi_path: str) -> Polygon:
    """
    Read AOI (shp/geojson) and return unary_union geometry in EPSG:4326.
    """
    gdf = gpd.read_file(aoi_path)
    if gdf.empty:
        raise ValueError(f"AOI file is empty: {aoi_path}")

    if gdf.crs is None:
        raise ValueError("AOI has no CRS. Please define CRS in the file (prefer EPSG:4326).")

    if gdf.crs.to_epsg() != 4326:
        gdf = gdf.to_crs(epsg=4326)

    geom = unary_union(gdf.geometry.values)
    if geom.is_empty:
        raise ValueError("AOI geometry is empty after union.")
    return geom


def tiles_for_aoi(aoi_geom_4326: Polygon, zoom: int) -> List[TileXYZ]:
    """
    Compute tiles that intersect AOI at given zoom.
    bbox tile range + intersects filter.
    """
    minx, miny, maxx, maxy = aoi_geom_4326.bounds  # lon/lat

    # clamp to mercator valid latitude range
    miny = max(miny, -85.05112878)
    maxy = min(maxy, 85.05112878)

    x0, y0 = deg_to_num(maxy, minx, zoom)  # NW
    x1, y1 = deg_to_num(miny, maxx, zoom)  # SE

    xmin, xmax = min(x0, x1), max(x0, x1)
    ymin, ymax = min(y0, y1), max(y0, y1)

    out: List[TileXYZ] = []
    for x in range(xmin, xmax + 1):
        for y in range(ymin, ymax + 1):
            west, south, east, north = num_to_deg_bounds(x, y, zoom)
            tile_poly = box(west, south, east, north)
            if tile_poly.intersects(aoi_geom_4326):
                out.append(TileXYZ(zoom, x, y))

    return out


# =========================
# HTTP helpers
# =========================

def is_valid_image_response(r: requests.Response) -> bool:
    if r.status_code != 200:
        return False
    ctype = (r.headers.get("Content-Type") or "").lower()
    if "image" not in ctype:
        return False
    if r.content is None or len(r.content) < 200:
        return False
    return True


def make_headers() -> Dict[str, str]:
    return {
        "User-Agent": "Mozilla/5.0 (TileDownloader; +https://maps.gsi.go.jp/)",
        "Accept": "image/avif,image/webp,image/apng,image/*,*/*;q=0.8",
    }


# =========================
# Download + fallback + caching
# =========================

def fetch_source_tile_rgba_cached(
    session: requests.Session,
    url_template: str,
    z: int,
    x: int,
    y: int,
    cache: Dict[Tuple[int, int, int], Optional[Image.Image]],
    timeout: int,
    max_retries: int,
    download_sleep: float,
) -> Optional[Image.Image]:
    """
    Fetch a source tile (z,x,y) as RGBA using in-memory cache.
    Cache stores None for missing/invalid tiles to avoid repeated requests.
    """
    key = (z, x, y)
    if key in cache:
        return cache[key]

    url = url_template.format(z=z, x=x, y=y)
    headers = make_headers()

    content = None
    for attempt in range(1, max_retries + 1):
        try:
            r = session.get(url, headers=headers, timeout=timeout)
            if is_valid_image_response(r):
                content = r.content
                break
            else:
                # missing or invalid
                content = None
                break
        except requests.RequestException:
            if attempt == max_retries:
                content = None
            else:
                time.sleep(0.2 * attempt)

        # throttle between retries too
        if download_sleep > 0:
            time.sleep(download_sleep)

    if download_sleep > 0:
        time.sleep(download_sleep)

    if content is None:
        cache[key] = None
        return None

    try:
        img = Image.open(io.BytesIO(content)).convert("RGBA")
    except Exception:
        cache[key] = None
        return None

    cache[key] = img
    return img


def fetch_tile_rgba_with_fallback(
    session: requests.Session,
    url_template: str,
    z_target: int,
    x_target: int,
    y_target: int,
    min_zoom: int,
    cache: Dict[Tuple[int, int, int], Optional[Image.Image]],
    timeout: int = 20,
    max_retries: int = 3,
    download_sleep: float = 0.05,
) -> Tuple[Optional[Image.Image], Optional[int]]:
    """
    Return a 256x256 RGBA image for target (z_target, x_target, y_target).
    Prefer exact tile at z_target; if missing, fallback to lower zoom tiles,
    crop the corresponding subregion, then upscale to 256x256.

    Returns: (image or None, source_zoom or None)
    """
    for z in range(z_target, min_zoom - 1, -1):
        factor = 2 ** (z_target - z)  # target tiles per one source tile
        xs = x_target // factor
        ys = y_target // factor

        src = fetch_source_tile_rgba_cached(
            session=session,
            url_template=url_template,
            z=z,
            x=xs,
            y=ys,
            cache=cache,
            timeout=timeout,
            max_retries=max_retries,
            download_sleep=download_sleep,
        )
        if src is None:
            continue

        if factor == 1:
            return src, z

        # Crop the correct subregion inside the lower-zoom tile:
        # Each source tile corresponds to (factor x factor) target tiles
        sub_x = x_target % factor
        sub_y = y_target % factor

        # Source tile is 256x256; subregion size is 256/factor
        w = TILE_SIZE // factor
        left = sub_x * w
        upper = sub_y * w

        crop = src.crop((left, upper, left + w, upper + w))
        crop_up = crop.resize((TILE_SIZE, TILE_SIZE), resample=Image.BILINEAR)
        return crop_up, z

    return None, None


def save_tile_file_rgba(
    tile_root: str,
    ext: str,
    tile: TileXYZ,
    img_rgba: Image.Image,
) -> str:
    """
    Save a 256x256 RGBA tile image to disk, preserving requested extension where possible.
    For JPG/JPEG: alpha is dropped (converted to RGB).
    For PNG: alpha preserved.
    """
    out_dir = os.path.join(tile_root, str(tile.z), str(tile.x))
    ensure_dir(out_dir)
    out_path = os.path.join(out_dir, f"{tile.y}{ext}")

    if ext.lower() in [".jpg", ".jpeg"]:
        img_rgba.convert("RGB").save(out_path, quality=95)
    else:
        img_rgba.save(out_path)

    return out_path


# =========================
# Mosaic + GeoTIFF export
# =========================

def write_geotiff_3857(
    out_tif_3857: str,
    mosaic_rgba: np.ndarray,
    z: int,
    tile_bounds_xyxy: Tuple[int, int, int, int],
) -> None:
    """
    Write mosaic RGBA to GeoTIFF in EPSG:3857 with correct geotransform.
    """
    xmin, ymin, xmax, ymax = tile_bounds_xyxy

    # upper-left tile bounds
    left, _, _, top = tile_bounds_3857(xmin, ymin, z)
    # lower-right tile bounds (inclusive)
    _, bottom, right, _ = tile_bounds_3857(xmax, ymax, z)

    height, width = mosaic_rgba.shape[0], mosaic_rgba.shape[1]
    transform = from_bounds(left, bottom, right, top, width, height)

    bands = np.transpose(mosaic_rgba, (2, 0, 1))  # (4, H, W)

    ensure_dir(os.path.dirname(out_tif_3857))
    with rasterio.open(
        out_tif_3857,
        "w",
        driver="GTiff",
        height=height,
        width=width,
        count=4,
        dtype=np.uint8,
        crs=WEBMERCATOR,
        transform=transform,
        compress="deflate",
        predictor=2,
        tiled=True,
        blockxsize=256,
        blockysize=256,
    ) as dst:
        dst.write(bands)


def reproject_to_4326(
    src_tif_3857: str,
    out_tif_4326: str,
    resampling: Resampling = Resampling.bilinear,
) -> None:
    """
    Reproject a GeoTIFF from EPSG:3857 to EPSG:4326.
    """
    ensure_dir(os.path.dirname(out_tif_4326))

    with rasterio.open(src_tif_3857) as src:
        dst_crs = WGS84
        transform, width, height = calculate_default_transform(
            src.crs, dst_crs, src.width, src.height, *src.bounds
        )

        profile = src.profile.copy()
        profile.update(
            crs=dst_crs,
            transform=transform,
            width=width,
            height=height,
            compress="deflate",
            predictor=2,
            tiled=True,
            blockxsize=256,
            blockysize=256,
        )

        with rasterio.open(out_tif_4326, "w", **profile) as dst:
            for i in range(1, src.count + 1):
                src_data = src.read(i)
                dst_data = np.zeros((height, width), dtype=src_data.dtype)

                reproject(
                    source=src_data,
                    destination=dst_data,
                    src_transform=src.transform,
                    src_crs=src.crs,
                    dst_transform=transform,
                    dst_crs=dst_crs,
                    resampling=resampling,
                )
                dst.write(dst_data, i)


# =========================
# One-call pipeline (per-tile fallback)
# =========================

def download_tiles_and_mosaic_to_4326(
    aoi_path: str,
    out_dir: str,
    url_template: str,
    start_zoom: int = 18,
    min_zoom: int = 0,
    tiles_subdir: str = "tiles",
    mosaic_name: str = "mosaic",
    download_sleep: float = 0.05,
    timeout: int = 20,
    max_retries: int = 3,
    save_tiles_to_disk: bool = True,
    print_every: int = 200,
) -> str:
    """
    Pipeline:
      1) Read AOI
      2) Compute target tiles at start_zoom (default 18)
      3) For each target tile, fetch with fallback z=start_zoom..min_zoom (crop+upscale)
      4) Mosaic in-memory to a single RGBA image (missing tiles transparent)
      5) Write EPSG:3857 GeoTIFF
      6) Reproject to EPSG:4326 GeoTIFF
    """
    ensure_dir(out_dir)
    tile_root = os.path.join(out_dir, tiles_subdir)
    ext = infer_extension_from_template(url_template)

    aoi = read_aoi_union(aoi_path)

    # Target tile list at fixed start_zoom
    tiles_target = tiles_for_aoi(aoi, start_zoom)
    if not tiles_target:
        raise ValueError("No intersecting tiles found at target zoom. Check AOI and zoom.")

    xs = [t.x for t in tiles_target]
    ys = [t.y for t in tiles_target]
    xmin, xmax = min(xs), max(xs)
    ymin, ymax = min(ys), max(ys)

    width_px = (xmax - xmin + 1) * TILE_SIZE
    height_px = (ymax - ymin + 1) * TILE_SIZE
    mosaic = Image.new("RGBA", (width_px, height_px), (0, 0, 0, 0))

    print(f"[INFO] AOI tiles at target zoom={start_zoom}: {len(tiles_target)}")
    print(f"[INFO] Mosaic pixel size: {width_px} x {height_px}")

    cache: Dict[Tuple[int, int, int], Optional[Image.Image]] = {}

    filled = 0
    missing = 0
    exact = 0
    fallback = 0

    with requests.Session() as sess:
        for idx, t in enumerate(tiles_target, 1):
            img, src_zoom = fetch_tile_rgba_with_fallback(
                session=sess,
                url_template=url_template,
                z_target=start_zoom,
                x_target=t.x,
                y_target=t.y,
                min_zoom=min_zoom,
                cache=cache,
                timeout=timeout,
                max_retries=max_retries,
                download_sleep=download_sleep,
            )

            paste_x = (t.x - xmin) * TILE_SIZE
            paste_y = (t.y - ymin) * TILE_SIZE

            if img is None:
                missing += 1
            else:
                mosaic.paste(img, (paste_x, paste_y))
                filled += 1
                if src_zoom == start_zoom:
                    exact += 1
                else:
                    fallback += 1

                if save_tiles_to_disk:
                    # Save the *final* 256x256 tile used for target zoom grid
                    save_tile_file_rgba(
                        tile_root=tile_root,
                        ext=ext,
                        tile=TileXYZ(start_zoom, t.x, t.y),
                        img_rgba=img,
                    )

            if idx % print_every == 0 or idx == len(tiles_target):
                print(
                    f"[INFO] Progress: {idx}/{len(tiles_target)} | filled={filled} "
                    f"(exact={exact}, fallback={fallback}) | missing={missing} | cache={len(cache)}"
                )

    print(
        f"[INFO] Done tiles. filled={filled} (exact={exact}, fallback={fallback}), missing={missing}, cache_entries={len(cache)}"
    )

    mosaic_rgba = np.array(mosaic, dtype=np.uint8)
    tile_bounds_xyxy = (xmin, ymin, xmax, ymax)

    # Write EPSG:3857 GeoTIFF
    out_3857 = os.path.join(out_dir, f"{mosaic_name}_z{start_zoom}_epsg3857.tif")
    write_geotiff_3857(out_3857, mosaic_rgba, start_zoom, tile_bounds_xyxy)
    print(f"[INFO] Wrote EPSG:3857 mosaic: {out_3857}")

    # Reproject to EPSG:4326
    out_4326 = os.path.join(out_dir, f"{mosaic_name}_z{start_zoom}_epsg4326.tif")
    reproject_to_4326(out_3857, out_4326, resampling=Resampling.bilinear)
    print(f"[INFO] Wrote EPSG:4326 mosaic: {out_4326}")

    # Preview (non-georeferenced)
    preview_png = os.path.join(out_dir, f"{mosaic_name}_z{start_zoom}_preview.png")
    mosaic.save(preview_png, "PNG")
    print(f"[INFO] Wrote preview PNG: {preview_png}")

    return out_4326


# =========================
# Example usage (edit here)
# =========================

if __name__ == "__main__":
    AOI_PATH = r"C:\zcb\data\project\minoh\info\minoh\minoh.shp"
    OUT_DIR = r"./output"

    # Example observed:
    # https://maps.gsi.go.jp/xyz/nendophoto2012/17/114869/51997.png
    URL_TEMPLATE = "https://maps.gsi.go.jp/xyz/nendophoto2022/{z}/{x}/{y}.png"

    out_tif = download_tiles_and_mosaic_to_4326(
        aoi_path=AOI_PATH,
        out_dir=OUT_DIR,
        url_template=URL_TEMPLATE,
        start_zoom=18,        # target grid zoom (fixed)
        min_zoom=0,           # fallback down to this zoom
        tiles_subdir="tiles",
        mosaic_name="nendophoto2022",
        download_sleep=0.05,  # your requested throttle
        timeout=20,
        max_retries=3,
        save_tiles_to_disk=True,
        print_every=200,
    )

    print("[DONE]", out_tif)
