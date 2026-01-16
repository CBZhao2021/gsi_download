# XYZ Tile Downloader & AOI Mosaic (EPSG:4326 GeoTIFF)

This repository provides a single Python script to download **XYZ map tiles** within a given **AOI (Shapefile/GeoJSON)** and mosaic them into a **single georeferenced GeoTIFF**.

It supports **per-tile fallback**: if a tile at the target zoom level does not exist, the script automatically falls back to lower zoom levels, crops the corresponding subregion, upscales it to 256×256, and uses it to fill the missing tile.

The mosaic is first written in **Web Mercator (EPSG:3857)** (the correct projection for XYZ tiles), and then reprojected to **WGS84 (EPSG:4326)**.

---

## Features

- ✅ No CLI / No Luigi — edit parameters in `__main__` and run
- ✅ Fixed target zoom (`start_zoom`, default 18)
- ✅ **Per-tile fallback** for missing tiles:
  - Try `z = start_zoom` first
  - If missing, fallback to `z = start_zoom-1, ..., min_zoom`
  - Crop correct subregion from lower-zoom tile
  - Upscale to 256×256
- ✅ Missing tiles stay **transparent**
- ✅ Correct mosaic workflow:
  - write GeoTIFF in **EPSG:3857**
  - reproject to **EPSG:4326**
- ✅ Optional saving of tiles to disk (`save_tiles_to_disk`)
- ✅ Request throttling (`download_sleep`) + in-memory cache to reduce requests

---

## Requirements

Python 3.9+ recommended.

Install dependencies:

```bash
pip install geopandas shapely requests pillow rasterio numpy
```

Windows note: Installing rasterio / geopandas via pip may fail due to native dependencies.
If that happens, use conda-forge:

conda install -c conda-forge geopandas rasterio shapely requests pillow numpy

Outputs

The script generates the following outputs inside OUT_DIR:

*_epsg3857.tif
Mosaic GeoTIFF in EPSG:3857 (native XYZ projection)

*_epsg4326.tif
Reprojected mosaic GeoTIFF in EPSG:4326 (lon/lat)

*_preview.png
Quick preview image (non-georeferenced)

tiles/ (optional)
Saved final 256×256 tiles used in the mosaic grid

Usage

Edit the Example usage section in the script:
```python
if __name__ == "__main__":
    AOI_PATH = r"C:\path\to\aoi.shp"
    OUT_DIR = r"./output"

    URL_TEMPLATE = "https://maps.gsi.go.jp/xyz/nendophoto2022/{z}/{x}/{y}.png"

    out_tif = download_tiles_and_mosaic_to_4326(
        aoi_path=AOI_PATH,
        out_dir=OUT_DIR,
        url_template=URL_TEMPLATE,
        start_zoom=18,        # target grid zoom (fixed)
        min_zoom=0,           # fallback down to this zoom
        tiles_subdir="tiles",
        mosaic_name="nendophoto2022",
        download_sleep=0.05,  # request throttle
        timeout=20,
        max_retries=3,
        save_tiles_to_disk=True,
        print_every=200,
    )

    print("[DONE]", out_tif)
```

Run:
```
python download.py
```
