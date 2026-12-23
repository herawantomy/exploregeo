"""Map grid and terrain: the DEM resampled over the map scope, slope, relative relief."""

from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np
from scipy import ndimage

os.environ.setdefault("GDAL_PAM_ENABLED", "NO")        # never write .aux.xml sidecars next to source rasters


@dataclass
class MapGrid:
    """A north-up map grid with the DEM sampled at cell centres.

    Attributes:
        x0: west edge (m).
        y1: north edge (m).
        cell: cell size (m).
        z: DEM elevation per cell (m), NaN outside the DEM.
        epsg: projected CRS.
    """

    x0: float
    y1: float
    cell: float
    z: np.ndarray
    epsg: int

    @property
    def shape(self) -> tuple[int, int]:
        return self.z.shape

    @property
    def extent(self) -> tuple[float, float, float, float]:
        """``(xmin, xmax, ymin, ymax)`` for plotting."""
        ny, nx = self.shape
        return self.x0, self.x0 + nx * self.cell, self.y1 - ny * self.cell, self.y1

    def centres(self) -> tuple[np.ndarray, np.ndarray]:
        """Cell-centre coordinates as 2D arrays ``(X, Y)``."""
        ny, nx = self.shape
        xs = self.x0 + (np.arange(nx) + 0.5) * self.cell
        ys = self.y1 - (np.arange(ny) + 0.5) * self.cell
        return np.meshgrid(xs, ys)

    def transform(self):
        """Affine transform (rasterio) of the grid."""
        from rasterio.transform import from_origin

        return from_origin(self.x0, self.y1, self.cell, self.cell)

    def sample_z(self, x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """DEM elevation at points (bilinear).

        Args:
            x: eastings (m).
            y: northings (m).

        Returns:
            Elevations, NaN outside the grid.
        """
        col = (np.asarray(x) - self.x0) / self.cell - 0.5
        row = (self.y1 - np.asarray(y)) / self.cell - 0.5
        return ndimage.map_coordinates(self.z, [row, col], order=1, mode="constant", cval=np.nan)

    def slope_deg(self) -> np.ndarray:
        """Slope in degrees."""
        gy, gx = np.gradient(np.nan_to_num(self.z, nan=np.nanmean(self.z)), self.cell)
        return np.degrees(np.arctan(np.hypot(gx, gy)))

    def relative_relief(self, radius: float) -> np.ndarray:
        """Elevation minus the mean elevation within ``radius`` (negative = valley floor).

        Args:
            radius: neighbourhood radius (m).

        Returns:
            Relative relief (m).
        """
        size = max(3, int(round(2 * radius / self.cell)) | 1)
        filled = np.nan_to_num(self.z, nan=np.nanmean(self.z))
        return self.z - ndimage.uniform_filter(filled, size=size)

    def hillshade(self, azimuth: float = 315.0, altitude: float = 45.0) -> np.ndarray:
        """Hillshade (0-1) for map backgrounds."""
        filled = np.nan_to_num(self.z, nan=np.nanmean(self.z))
        gy, gx = np.gradient(filled, self.cell)
        slope = np.arctan(np.hypot(gx, gy))
        aspect = np.arctan2(-gx, gy)
        az, alt = np.radians(azimuth), np.radians(altitude)
        hs = np.sin(alt) * np.cos(slope) + np.cos(alt) * np.sin(slope) * np.cos(az - aspect)
        return np.clip(hs, 0, 1)


def grid_from_dem(dem_path: str, bounds: tuple[float, float, float, float], cell: float) -> MapGrid:
    """Resample a DEM onto a map grid covering ``bounds``.

    Args:
        dem_path: GeoTIFF (read-only; no sidecar files are written).
        bounds: ``(xmin, ymin, xmax, ymax)`` in the DEM CRS (m).
        cell: output cell size (m).

    Returns:
        The map grid.
    """
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.warp import reproject

    xmin, ymin, xmax, ymax = bounds
    nx, ny = int(np.ceil((xmax - xmin) / cell)), int(np.ceil((ymax - ymin) / cell))
    with rasterio.Env(GDAL_PAM_ENABLED="NO"), rasterio.open(dem_path) as src:
        z = np.full((ny, nx), np.nan, dtype="float32")
        from rasterio.transform import from_origin

        reproject(rasterio.band(src, 1), z, dst_transform=from_origin(xmin, ymax, cell, cell), dst_crs=src.crs,
                  dst_nodata=np.nan, src_nodata=src.nodata, resampling=Resampling.bilinear)
        epsg = src.crs.to_epsg()
    z[z <= -1000] = np.nan
    return MapGrid(xmin, ymax, cell, z.astype(float), int(epsg))
