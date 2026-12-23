"""Drainage from the DEM with WhiteboxTools (MIT): breach depressions, D8 flow accumulation, stream cells."""

from __future__ import annotations

import os
import tempfile
from pathlib import Path

import numpy as np

from exploregeo.engine.grid import MapGrid

os.environ.setdefault("GDAL_PAM_ENABLED", "NO")


def drainage(grid: MapGrid, min_area_m2: float = 50_000.0, workdir: str | Path | None = None) -> dict[str, np.ndarray]:
    """Flow accumulation and stream network for the map grid.

    Args:
        grid: map grid with DEM.
        min_area_m2: upstream area that starts a stream (m2).
        workdir: folder for intermediate rasters (a temporary folder by default; never next to source data).

    Returns:
        ``{"accumulation": upstream area (m2), "streams": bool}``.
    """
    import rasterio
    import whitebox

    wbt = whitebox.WhiteboxTools()
    wbt.set_verbose_mode(False)
    with tempfile.TemporaryDirectory(dir=workdir) as tmp_name:
        tmp = Path(tmp_name)
        prof = dict(driver="GTiff", width=grid.shape[1], height=grid.shape[0], count=1, dtype="float32",
                    crs=f"EPSG:{grid.epsg}", transform=grid.transform(), nodata=-9999.0)
        z = np.where(np.isfinite(grid.z), grid.z, -9999.0).astype("float32")
        with rasterio.Env(GDAL_PAM_ENABLED="NO"), rasterio.open(tmp / "dem.tif", "w", **prof) as d:
            d.write(z, 1)
        wbt.breach_depressions_least_cost(str(tmp / "dem.tif"), str(tmp / "breached.tif"), dist=int(500 / grid.cell),
                                          fill=True)
        wbt.d8_flow_accumulation(str(tmp / "breached.tif"), str(tmp / "acc.tif"), out_type="specific contributing area")
        with rasterio.open(tmp / "acc.tif") as d:
            sca = d.read(1).astype(float)
    sca[~np.isfinite(grid.z) | (sca < 0)] = np.nan
    area = sca * grid.cell                                      # specific contributing area x cell width = m2
    return {"accumulation": area, "streams": np.nan_to_num(area) >= min_area_m2}
