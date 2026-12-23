"""Map outputs: a print layout (PNG / PDF), a georeferenced PDF and GIS layers (GeoTIFF, GeoPackage)."""

from __future__ import annotations

import os
import textwrap
from pathlib import Path
from typing import Any

import matplotlib
from matplotlib.artist import Artist

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from exploregeo.core import BY_KEY, UNITS  # noqa: E402
from exploregeo.engine.grid import MapGrid  # noqa: E402
from exploregeo.engine.model import NO_DATA, MapResult  # noqa: E402

os.environ.setdefault("GDAL_PAM_ENABLED", "NO")

COLOURS = {
    "cover": "#f3eecb", "mafic_volcanic": "#4daf4a", "intermediate_volcanic": "#a6d96a",
    "felsic_volcanic": "#fdae61", "volcanic_unknown": "#c7c7a0", "sedimentary": "#f6e8a0",
    "metamorphic": "#9e9ac8", "ultramafic_intrusive": "#1b7837", "mafic_intrusive": "#7b3294",
    "felsic_intrusive": "#e7298a", "other_intrusive": "#8c510a", "symbol": "#bbbbbb",
}
PAPER = {"A4": (11.69, 8.27), "A3": (16.54, 11.69), "A2": (23.39, 16.54), "A1": (33.11, 23.39), "A0": (46.81, 33.11)}


def _rgba(units: np.ndarray, conf: np.ndarray | None = None) -> np.ndarray:
    lut = np.array([matplotlib.colors.to_rgba(COLOURS[u.key]) for u in UNITS])
    rgba = np.zeros(units.shape + (4,))
    ok = units != NO_DATA
    rgba[ok] = lut[units[ok]]
    rgba[~ok, 3] = 0
    if conf is not None:                                           # fade low-confidence cells
        a = np.where(np.isfinite(conf), 0.45 + 0.55 * np.clip((conf - 0.34) / 0.66, 0, 1), 1.0)
        rgba[..., 3] *= np.where(ok, a, 0)
    return rgba


def map_layout(grid: MapGrid, result: MapResult, out: str | Path, *, title: str, faults=None, other_lines=None,
               unit_labels: dict[str, str] | None = None,
               paper: str = "A3", orientation: str = "landscape", dpi: int = 200, show_samples: bool = True) -> Path:
    """Draw the lithology map as a print layout.

    Args:
        grid: map grid.
        result: map result.
        out: output path; ``.png`` or ``.pdf``.
        title: map title.
        faults: fault lines (GeoDataFrame) drawn in black.
        other_lines: dict ``{label: GeoDataFrame}`` of extra lines (contacts, dykes ...).
        unit_labels: legend text per unit key, e.g. ``{"metamorphic": "Metamorphic - schist"}``.
        paper: ``A4`` .. ``A0``.
        orientation: ``landscape`` or ``portrait``.
        dpi: raster resolution for PNG.
        show_samples: plot sample points.

    Returns:
        The written path.
    """
    from geotoolkit.figure_style import add_north_arrow, add_scale_bar

    w, h = PAPER[paper]
    if orientation == "portrait":
        w, h = h, w
    fig = plt.figure(figsize=(w, h))
    ax = fig.add_axes((0.05, 0.07, 0.68, 0.86))
    ext = grid.extent
    ax.imshow(grid.hillshade(), cmap="gray", extent=ext, origin="upper", vmin=0, vmax=1, interpolation="bilinear")
    ax.imshow(_rgba(result.units, result.confidence), extent=ext, origin="upper", interpolation="nearest")
    if faults is not None and len(faults):
        faults.plot(ax=ax, color="black", linewidth=1.2, zorder=5)
    style: dict[str, dict[str, Any]] = {"Contact (interpreted)": dict(color="#333333", linewidth=0.8, linestyle="--"),
             "Dyke (interpreted)": dict(color="#7b3294", linewidth=1.4)}
    for label, gdf in (other_lines or {}).items():
        if gdf is not None and len(gdf):
            gdf.plot(ax=ax, zorder=5, **style.get(label, dict(color="#555555", linewidth=0.8)))
    if show_samples and len(result.samples):
        ax.scatter(result.samples["x"], result.samples["y"], s=2, c="k", alpha=0.5, zorder=6, linewidths=0)
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(ext[2], ext[3])
    ax.set_aspect("equal")
    ax.ticklabel_format(useOffset=False, style="plain")
    ax.tick_params(labelsize=7)
    ax.grid(color="white", linewidth=0.4, alpha=0.6)
    add_north_arrow(ax)
    add_scale_bar(ax)
    ax.set_title(title, fontsize=13, fontweight="bold", loc="left")

    present = sorted(set(np.unique(result.units)) - {NO_DATA})
    handles = [Patch(facecolor=COLOURS[UNITS[i].key], edgecolor="k", linewidth=0.3, label=textwrap.fill((unit_labels or {}).get(UNITS[i].key, UNITS[i].name), 38,
                                                subsequent_indent="  "))
               for i in present]
    handles.append(Patch(facecolor="white", edgecolor="k", linewidth=0.3, alpha=0.5, label="Faded = lower confidence"))
    lax = fig.add_axes((0.75, 0.30, 0.23, 0.63))
    lax.axis("off")
    leg = lax.legend(handles=handles, loc="upper left", fontsize=8, title="Lithology (auto-interpreted)",
                     title_fontsize=9, frameon=False)
    leg._legend_box.align = "left"  # type: ignore[attr-defined]
    lines = [plt.Line2D([], [], color="black", linewidth=1.2, label="Fault (interpreted)")]
    lines += [plt.Line2D([], [], **style.get(k, dict(color="#555555")), label=k) for k in (other_lines or {})]
    lines.append(plt.Line2D([], [], marker=".", color="k", linestyle="", label="Sample"))
    lax.add_artist(leg)
    lax.legend(handles=lines, loc="lower left", fontsize=8, frameon=False, bbox_to_anchor=(0, 0.0))
    nax = fig.add_axes((0.75, 0.07, 0.23, 0.2))
    nax.axis("off")
    nax.text(0, 1, "\n".join(["Draft interpretation - generated automatically.",
                               "Intrusions: plug / dyke rule (groups of 2+ samples).", *result.notes]),
             va="top", fontsize=7, wrap=True, linespacing=1.4)
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=dpi)
    plt.close(fig)
    return out


def write_rasters(grid: MapGrid, result: MapResult, folder: str | Path) -> dict[str, Path]:
    """Write ``units.tif`` (unit index), ``confidence.tif`` and ``map_rgb.tif`` (styled, for the GeoPDF).

    Args:
        grid: map grid.
        result: map result.
        folder: output folder.

    Returns:
        Paths by name.
    """
    import rasterio

    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    prof = dict(driver="GTiff", width=grid.shape[1], height=grid.shape[0], crs=f"EPSG:{grid.epsg}",
                transform=grid.transform(), compress="deflate")
    paths = {"units": folder / "units.tif", "confidence": folder / "confidence.tif", "rgb": folder / "map_rgb.tif"}
    with rasterio.Env(GDAL_PAM_ENABLED="NO"):
        with rasterio.open(paths["units"], "w", count=1, dtype="uint8", nodata=NO_DATA, **prof) as d:
            d.write(result.units, 1)
        with rasterio.open(paths["confidence"], "w", count=1, dtype="float32", nodata=np.nan, **prof) as d:
            d.write(result.confidence.astype("float32"), 1)
        hs = grid.hillshade()[..., None]
        rgba = _rgba(result.units, result.confidence)
        rgb = (hs * (1 - rgba[..., 3:]) + rgba[..., :3] * rgba[..., 3:]) * 255
        with rasterio.open(paths["rgb"], "w", count=3, dtype="uint8", **prof) as d:
            d.write(np.moveaxis(rgb.astype("uint8"), -1, 0))
    return paths


def write_geopdf(rgb_tif: str | Path, out: str | Path) -> Path:
    """Georeferenced PDF of the styled map (GDAL PDF driver); opens in GIS and PDF readers with coordinates.

    Args:
        rgb_tif: styled RGB GeoTIFF from :func:`write_rasters`.
        out: output PDF path.

    Returns:
        The written path.
    """
    from osgeo import gdal

    gdal.UseExceptions()
    gdal.SetConfigOption("GDAL_PAM_ENABLED", "NO")
    gdal.Translate(str(out), str(rgb_tif), format="PDF", creationOptions=["DPI=200", "GEO_ENCODING=ISO32000"])
    return Path(out)


def write_polygons(grid: MapGrid, result: MapResult, out: str | Path) -> Path:
    """Lithology polygons as a GeoPackage layer (``unit``, ``name``, ``rule``).

    Args:
        grid: map grid.
        result: map result.
        out: ``.gpkg`` path.

    Returns:
        The written path.
    """
    import geopandas as gpd
    from rasterio.features import shapes
    from shapely.geometry import shape

    recs = [(shape(g), int(v)) for g, v in shapes(result.units, mask=result.units != NO_DATA,
                                                   transform=grid.transform())]
    gdf = gpd.GeoDataFrame({"unit": [UNITS[v].key for _, v in recs], "name": [UNITS[v].name for _, v in recs],
                            "rule": [UNITS[v].rule.value for _, v in recs]},
                           geometry=[g for g, _ in recs], crs=f"EPSG:{grid.epsg}")
    gdf = gdf.dissolve(by=["unit", "name", "rule"], as_index=False).explode(index_parts=False)
    gdf.to_file(out, layer="lithology", driver="GPKG")
    return Path(out)


def contour_map(grid: MapGrid, out: str | Path, *, title: str, samples=None, faults=None, streams=None,
                traces=None, contacts=None, minor: float = 5.0, major: float = 25.0, paper: str = "A3",
                orientation: str = "landscape", dpi: int = 200) -> Path:
    """Detailed topographic contour map with drainage, samples by unit, faults and predicted contact traces.

    Args:
        grid: map grid with DEM.
        out: ``.png`` or ``.pdf``.
        title: map title.
        samples: samples with ``x, y, unit`` (coloured by unit).
        faults: fault lines (GeoDataFrame).
        streams: boolean stream raster on the grid.
        traces: ``{label: [LineString, ...]}`` predicted outcrop traces (plane x DEM).
        contacts: contact points with ``x, y`` (from samples).
        minor: minor contour interval (m).
        major: labelled contour interval (m).
        paper: ``A4`` .. ``A0``.
        orientation: ``landscape`` / ``portrait``.
        dpi: PNG resolution.

    Returns:
        The written path.
    """
    from geotoolkit.figure_style import add_north_arrow, add_scale_bar
    from matplotlib.lines import Line2D

    w, h = PAPER[paper]
    if orientation == "portrait":
        w, h = h, w
    fig = plt.figure(figsize=(w, h))
    ax = fig.add_axes((0.05, 0.07, 0.68, 0.86))
    ext = grid.extent
    X, Y = grid.centres()
    ax.imshow(grid.hillshade(), cmap="gray", extent=ext, origin="upper", vmin=-0.4, vmax=1.3, interpolation="bilinear")
    zmin, zmax = np.nanmin(grid.z), np.nanmax(grid.z)
    lo = np.floor(zmin / minor) * minor
    ax.contour(X, Y, grid.z, levels=np.arange(lo, zmax + minor, minor), colors="#a0522d", linewidths=0.25, alpha=0.7)
    cs = ax.contour(X, Y, grid.z, levels=np.arange(np.floor(zmin / major) * major, zmax + major, major),
                    colors="#8b3a0e", linewidths=0.7)
    ax.clabel(cs, fmt="%d", fontsize=5.5, inline_spacing=2)
    handles: list[Artist] = [Line2D([], [], color="#a0522d", lw=0.5, label=f"Contour {minor:g} m"),
               Line2D([], [], color="#8b3a0e", lw=1, label=f"Contour {major:g} m (labelled)")]
    if streams is not None:
        rgba = np.zeros(streams.shape + (4,))
        rgba[streams] = matplotlib.colors.to_rgba("#1f78b4")
        ax.imshow(rgba, extent=ext, origin="upper", interpolation="nearest")
        handles.append(Patch(facecolor="#1f78b4", label="Drainage (D8, from DEM)"))
    if faults is not None and len(faults):
        faults.plot(ax=ax, color="black", linewidth=1.2, zorder=5)
        handles.append(Line2D([], [], color="black", lw=1.2, label="Fault (interpreted)"))
    palette = ["#d62728", "#ff7f0e", "#9467bd", "#2ca02c", "#17becf", "#8c564b"]
    for i, (label, lines) in enumerate((traces or {}).items()):
        c = palette[i % len(palette)]
        for ln in lines:
            xs, ys = ln.xy
            ax.plot(xs, ys, color=c, lw=1.6, zorder=6)
        handles.append(Line2D([], [], color=c, lw=1.6, label=label))
    if samples is not None and len(samples):
        for key in [u.key for u in UNITS]:
            s = samples[samples["unit"] == key]
            if len(s):
                ax.scatter(s["x"], s["y"], s=7, color=COLOURS[key], edgecolors="k", linewidths=0.2, zorder=7)
                handles.append(Line2D([], [], marker="o", color="w", markerfacecolor=COLOURS[key],
                                      markeredgecolor="k", markersize=5, label=f"Sample: {BY_KEY[key].name}"))
    if contacts is not None and len(contacts):
        ax.scatter(contacts["x"], contacts["y"], s=6, marker="x", color="#d62728", linewidths=0.6, zorder=8)
        handles.append(Line2D([], [], marker="x", color="#d62728", linestyle="", label="Contact point (between units)"))
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(ext[2], ext[3])
    ax.set_aspect("equal")
    ax.ticklabel_format(useOffset=False, style="plain")
    ax.tick_params(labelsize=7)
    add_north_arrow(ax)
    add_scale_bar(ax)
    ax.set_title(title, fontsize=13, fontweight="bold", loc="left")
    lax = fig.add_axes((0.75, 0.07, 0.23, 0.86))
    lax.axis("off")
    lax.legend(handles=handles, loc="upper left", fontsize=7.5, frameon=False)
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=dpi)
    plt.close(fig)
    return out
