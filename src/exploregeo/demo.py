"""A small made-up exploration area to try Exploregeo end to end, with no real data.

``make_demo(folder)`` writes, all invented:

* ``dem.tif`` - rolling hills cut by a valley (4 x 4 km, 20 m cells);
* ``demo.sqlite`` - 360 rock samples (rhyolite tuff, andesite, basalt, sandstone, granite, alluvium) and
  layering readings, in the table layout of ``exploregeo/data/layouts/demo_sqlite.yaml``;
* ``structures.gpkg`` - one north-south fault that offsets the layered sequence.

The hidden "true" geology: a volcanic-sedimentary sequence dipping 35 degrees east, a granite plug, alluvium in
the valley, and the block east of the fault moved 300 m east. The coordinates are
an invented local grid stored as UTM zone 32N (EPSG 32632) so GIS software can read the files.
"""

from __future__ import annotations

import math
import sqlite3
from contextlib import closing
from pathlib import Path

import numpy as np

EPSG = 32632
X0, Y0, SIZE, CELL = 10_000.0, 20_000.0, 4_000.0, 20.0
DIP, DIP_DIRECTION = 35.0, 90.0
FAULT_X, FAULT_SHIFT = 12_050.0, 300.0
SEQUENCE = [                                          # west (top of the sequence) to east, thickness in m
    ("RHT", "rhyolite tuff", 280.0),
    ("AND", "andesite", 320.0),
    ("BAS", "basalt", 300.0),
    ("SST", "sandstone", 10_000.0),
]
PLUG = (12_900.0, 21_700.0, 420.0)                   # granite plug: centre x, y and radius
PROJECT = "DEMO"


_RELIEF = None


def _relief():
    """Smooth random hills (fixed seed), so drainage branches like real ground."""
    global _RELIEF
    if _RELIEF is None:
        from scipy.interpolate import RegularGridInterpolator
        from scipy.ndimage import gaussian_filter

        k = 81
        noise = gaussian_filter(np.random.default_rng(2024).normal(size=(k, k)), 4.0, mode="reflect")
        noise = noise / np.abs(noise).max()
        ax = np.linspace(X0 - 200, X0 + SIZE + 200, k)
        ay = np.linspace(Y0 - 200, Y0 + SIZE + 200, k)
        _RELIEF = RegularGridInterpolator((ay, ax), noise, method="cubic")
    return _RELIEF


def _dem(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    x, y = np.asarray(x, float), np.asarray(y, float)
    hills = 640 + 95 * _relief()(np.stack([y.ravel(), x.ravel()], -1)).reshape(x.shape) + 0.02 * (y - Y0)
    valley = 70 * np.exp(-(((x - X0) - 0.35 * (y - Y0) - 1900) / 260) ** 2)
    return hills - valley


def true_unit(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Index into ``SEQUENCE`` (or 4 = granite, 5 = alluvium) of the invented geology."""
    x = np.asarray(x, float)
    xs = np.where(x > FAULT_X, x - FAULT_SHIFT, x)                          # east block moved east
    s = (xs - (X0 + 900)) - (z - 600) / math.tan(math.radians(DIP))         # position in the sequence (dips east)
    tops = np.cumsum([0.0] + [t for _, _, t in SEQUENCE[:-1]])
    u = np.clip(np.searchsorted(tops, s, side="right") - 1, 0, len(SEQUENCE) - 1)
    u = np.where(np.hypot(x - PLUG[0], np.asarray(y) - PLUG[1]) < PLUG[2], 4, u)
    return np.where(np.abs((x - X0) - 0.35 * (np.asarray(y) - Y0) - 1900) < 110, 5, u)   # alluvium in the valley


def make_demo(folder: str | Path, seed: int = 7) -> dict[str, Path]:
    """Write the demo area into ``folder``.

    Args:
        folder: output folder (created).
        seed: random seed for the sample positions.

    Returns:
        Paths of ``dem``, ``db``, ``layout`` and ``structures``.
    """
    import geopandas as gpd
    import rasterio
    from rasterio.transform import from_origin
    from shapely.geometry import LineString

    out = Path(folder)
    out.mkdir(parents=True, exist_ok=True)
    n = int(SIZE / CELL)
    xc = X0 + (np.arange(n) + 0.5) * CELL
    yc = Y0 + SIZE - (np.arange(n) + 0.5) * CELL
    gx, gy = np.meshgrid(xc, yc)
    dem = _dem(gx, gy).astype("float32")
    paths = {"dem": out / "dem.tif", "db": out / "demo.sqlite", "structures": out / "structures.gpkg"}
    with rasterio.Env(GDAL_PAM_ENABLED="NO"), rasterio.open(
            paths["dem"], "w", driver="GTiff", width=n, height=n, count=1, dtype="float32",
            crs=f"EPSG:{EPSG}", transform=from_origin(X0, Y0 + SIZE, CELL, CELL)) as d:
        d.write(dem, 1)

    rng = np.random.default_rng(seed)
    m = 360
    x = rng.uniform(X0 + 150, X0 + SIZE - 150, m)
    y = rng.uniform(Y0 + 150, Y0 + SIZE - 150, m)
    u = true_unit(x, y, _dem(x, y))
    names = [*SEQUENCE, ("GRA", "granite", 0.0), ("ALL", "alluvium", 0.0)]
    rows = [(PROJECT, f"R{i + 1:04d}", round(float(x[i]), 1), round(float(y[i]), 1), "LOCAL", names[k][0],
             names[k][1], "OUTCROP") for i, k in enumerate(u)]
    ori = []
    for _ in range(14):                                                    # layering readings in the sequence
        k = rng.integers(0, m)
        if u[k] < 3:
            ori.append((PROJECT, "bedding", round(DIP + rng.normal(0, 3), 1), round(DIP_DIRECTION + rng.normal(0, 6), 1),
                        float(x[k]), float(y[k])))
    if paths["db"].exists():
        paths["db"].unlink()
    with closing(sqlite3.connect(paths["db"])) as con, con:
        con.execute("CREATE TABLE rock_samples (project TEXT, site_id TEXT, x REAL, y REAL, grid TEXT, code TEXT, "
                    "description TEXT, site_type TEXT)")
        con.execute("CREATE TABLE orientations (project TEXT, type TEXT, dip REAL, dip_direction REAL, x REAL, y REAL)")
        con.executemany("INSERT INTO rock_samples VALUES (?,?,?,?,?,?,?,?)", rows)
        con.executemany("INSERT INTO orientations VALUES (?,?,?,?,?,?)", ori)
    gpd.GeoDataFrame({"Type": ["Fault"], "Name": ["F1"]},
                     geometry=[LineString([(FAULT_X, Y0), (FAULT_X + 60, Y0 + SIZE)])], crs=f"EPSG:{EPSG}"
                     ).to_file(paths["structures"], driver="GPKG")
    paths["layout"] = Path(__file__).resolve().parent / "data" / "layouts" / "demo_sqlite.yaml"
    return paths


def run_demo(folder: str | Path) -> dict:
    """Make the demo area, map it, draft a cross-section and write the section editor.

    Args:
        folder: output folder.

    Returns:
        The map run summary with ``section_html`` and ``editor_html`` added.
    """
    from exploregeo.pipeline import RunSettings, run, split_structures
    from exploregeo.section import section_from_map, write_editor

    out = Path(folder)
    p = make_demo(out / "input")
    s = RunSettings(project=PROJECT, dem=str(p["dem"]), structure_files=[str(p["structures"])], cell=CELL,
                    formats=("png", "gis"))
    with closing(sqlite3.connect(p["db"])) as con:
        summary = run(con, p["layout"], None, s, out / "map")
    units = Path(summary["outputs"]["tif_units"])
    yy = Y0 + SIZE / 2
    faults = split_structures([str(p["structures"])], EPSG)[0]
    doc = section_from_map(units, p["dem"], (X0 + 200, yy), (X0 + SIZE - 200, yy), dip=DIP, dip_direction=DIP_DIRECTION,
                           depth=400, faults=faults, fault_name_field="Name", title="Demo section", labels=("W", "E"))
    summary["section_html"] = str(write_editor(doc, out / "demo_section.html", viewers=[]))
    summary["editor_html"] = str(write_editor(None, out / "section_editor.html", viewers=[]))
    return summary
