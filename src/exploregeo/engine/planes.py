"""Planar contacts and the rule of V's: three-point (n-point) plane fitting and plane-DEM intersection.

A contact is treated as a plane ``n . (p - c) = 0`` in 3D. Where it meets the topography is where
``n . ([x, y, DEM(x, y)] - c) = 0`` - the zero contour of that field over the DEM is the outcrop trace, and its
V's in valleys and on ridges follow automatically.

Going the other way, contact points (x, y, DEM z) found between neighbouring samples of different units are fitted
with an orthogonal (SVD) plane. This works for steep and vertical contacts too, unlike fitting z = f(x, y).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from exploregeo.engine.grid import MapGrid


@dataclass
class PlaneFit:
    """A fitted plane.

    Attributes:
        dip: dip (deg, 0-90).
        dip_direction: dip direction (deg, 0-360).
        centre: ``(x, y, z)`` of the points' centroid.
        rms: RMS distance of the points from the plane (m).
        n: points used.
        spread: second / first singular value (0 = points on a line -> orientation not constrained).
        z_range: elevation range of the points (m); small range = dip poorly constrained.
        width: RMS spread of the points across their long axis within the plane (m); this is what pins the dip
            (a V in the trace). Near zero = points on a straight line.
        dip_sd: bootstrap standard deviation of the dip (deg).
        dipdir_sd: bootstrap standard deviation of the dip direction (deg).
    """

    dip: float
    dip_direction: float
    centre: tuple[float, float, float]
    rms: float
    n: int
    spread: float
    z_range: float
    width: float = float("nan")
    dip_sd: float = float("nan")
    dipdir_sd: float = float("nan")

    @property
    def normal(self) -> np.ndarray:
        """Upward unit normal."""
        return plane_normal(self.dip, self.dip_direction)

    @property
    def reliable(self) -> bool:
        """True when the points fan out of a straight line (a real V) and the bootstrap dip is stable."""
        return (self.n >= 5 and self.width >= max(20.0, 3 * self.rms)
                and (not np.isfinite(self.dip_sd) or self.dip_sd <= 10))


def plane_normal(dip: float, dip_direction: float) -> np.ndarray:
    """Upward unit normal of a plane from dip / dip direction (deg)."""
    d, a = np.radians(dip), np.radians(dip_direction)
    return np.array([np.sin(d) * np.sin(a), np.sin(d) * np.cos(a), np.cos(d)])


def normal_to_dip(n: np.ndarray) -> tuple[float, float]:
    """Dip and dip direction (deg) from a normal vector (either sign)."""
    n = np.asarray(n, float)
    n = n / np.linalg.norm(n)
    if n[2] < 0:
        n = -n
    dip = float(np.degrees(np.arccos(np.clip(n[2], -1, 1))))
    ddir = float(np.degrees(np.arctan2(n[0], n[1])) % 360)
    return dip, ddir


def _svd_fit(p: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    c = p.mean(axis=0)
    _, s, vt = np.linalg.svd(p - c, full_matrices=False)
    return c, vt[2], s


def fit_plane(points: np.ndarray, trim: float = 2.5, n_boot: int = 100, seed: int = 0) -> PlaneFit:
    """Orthogonal least-squares plane through 3D points (three-point problem for n >= 3).

    Args:
        points: ``(n, 3)`` x, y, z (m).
        trim: after a first fit, drop points farther than ``trim`` x RMS and refit (0 = no trimming).
        n_boot: bootstrap resamples for the dip uncertainty (0 = skip).
        seed: random seed for the bootstrap.

    Returns:
        The fitted plane.

    Raises:
        ValueError: fewer than 3 points.
    """
    p = np.asarray(points, float)
    p = p[np.all(np.isfinite(p), axis=1)]
    if len(p) < 3:
        raise ValueError("a plane needs at least 3 points")
    c, n, s = _svd_fit(p)
    if trim and len(p) > 5:
        d = np.abs((p - c) @ n)
        rms = np.sqrt(np.mean(d**2))
        keep = d <= max(trim * rms, 1e-9)
        if keep.sum() >= 3:
            p = p[keep]
            c, n, s = _svd_fit(p)
    dip, ddir = normal_to_dip(n)
    rms = float(np.sqrt(np.mean(((p - c) @ n) ** 2)))
    dsd = asd = float("nan")
    if n_boot and len(p) >= 5:
        rng = np.random.default_rng(seed)
        ref = plane_normal(dip, ddir)
        dips, dirs = [], []
        for _ in range(n_boot):
            q = p[rng.integers(0, len(p), len(p))]
            _, nb, _ = _svd_fit(q)
            nb = nb if nb @ ref >= 0 else -nb
            b_dip, b_dir = normal_to_dip(nb)
            dips.append(b_dip)
            dirs.append((b_dir - ddir + 180) % 360 - 180)
        dsd, asd = float(np.std(dips)), float(np.std(dirs))
    return PlaneFit(dip, ddir, tuple(c), rms, len(p), float(s[1] / s[0]) if s[0] > 0 else 0.0,
                    float(np.ptp(p[:, 2])), float(s[1] / np.sqrt(len(p))), dsd, asd)


def plane_field(grid: MapGrid, dip: float, dip_direction: float, through: tuple[float, float, float]) -> np.ndarray:
    """Signed distance (m) from each DEM cell to a plane; its zero contour is the outcrop trace.

    Args:
        grid: map grid with DEM.
        dip: plane dip (deg).
        dip_direction: plane dip direction (deg).
        through: a point ``(x, y, z)`` on the plane.

    Returns:
        Signed distance per cell (positive = above the plane), NaN outside the DEM.
    """
    X, Y = grid.centres()
    n = plane_normal(dip, dip_direction)
    return (X - through[0]) * n[0] + (Y - through[1]) * n[1] + (grid.z - through[2]) * n[2]


def plane_trace(grid: MapGrid, dip: float, dip_direction: float, through: tuple[float, float, float]):
    """Outcrop trace of a plane on the DEM (rule of V's) as lines.

    Args:
        grid: map grid with DEM.
        dip: plane dip (deg).
        dip_direction: plane dip direction (deg).
        through: a point on the plane.

    Returns:
        List of shapely LineStrings (may be empty).
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from shapely.geometry import LineString

    f = plane_field(grid, dip, dip_direction, through)
    if not (np.nanmin(f) < 0 < np.nanmax(f)):
        return []
    X, Y = grid.centres()
    fig, ax = plt.subplots()
    cs = ax.contour(X, Y, f, levels=[0.0])
    lines = [LineString(seg) for seg in cs.allsegs[0] if len(seg) >= 2]
    plt.close(fig)
    return lines


def v_shift(relief: float, dip: float) -> float:
    """Horizontal shift (m) of a contact trace across ``relief`` metres of topography for a given dip.

    This is the size of the V: ``relief / tan(dip)``. Near-vertical contacts hardly bend; gentle ones bend a lot.
    """
    return float(relief / np.tan(np.radians(max(dip, 0.1))))


def contact_points(samples: pd.DataFrame, grid: MapGrid, units: list[str], max_edge: float = 250.0,
                   burnt: np.ndarray | None = None) -> pd.DataFrame:
    """Contact points between neighbouring samples of different units (Delaunay edges).

    Args:
        samples: samples with ``x, y, unit``.
        grid: map grid with DEM (gives z).
        units: unit keys to use (e.g. layered units).
        max_edge: longest sample-to-sample edge that can hold a contact (m).
        burnt: optional fault raster; edges crossing a fault are skipped (that is offset, not a contact).

    Returns:
        Columns ``x, y, z, slope, unit_a, unit_b, pair, edge`` (slope = land slope in degrees) (pair = the two units in alphabetical order).
    """
    from scipy.spatial import Delaunay

    from exploregeo.engine.model import crosses_fault

    s = samples[samples["unit"].isin(units)].drop_duplicates(["x", "y"]).reset_index(drop=True)
    cols = ["x", "y", "z", "slope", "unit_a", "unit_b", "pair", "edge"]
    if len(s) < 3:
        return pd.DataFrame(columns=cols)
    xy = s[["x", "y"]].to_numpy(float)
    tri = Delaunay(xy)
    e = np.vstack([tri.simplices[:, [0, 1]], tri.simplices[:, [1, 2]], tri.simplices[:, [0, 2]]])
    e = np.unique(np.sort(e, axis=1), axis=0)
    u = s["unit"].to_numpy()
    e = e[u[e[:, 0]] != u[e[:, 1]]]
    length = np.hypot(*(xy[e[:, 0]] - xy[e[:, 1]]).T)
    e, length = e[length <= max_edge], length[length <= max_edge]
    if burnt is not None and len(e):
        ok = ~crosses_fault(grid, burnt, xy[e[:, 0]], xy[e[:, 1]])
        e, length = e[ok], length[ok]
    mid = (xy[e[:, 0]] + xy[e[:, 1]]) / 2
    a, b = u[e[:, 0]], u[e[:, 1]]
    out = pd.DataFrame({"x": mid[:, 0], "y": mid[:, 1], "z": grid.sample_z(mid[:, 0], mid[:, 1]),
                        "unit_a": np.minimum(a, b), "unit_b": np.maximum(a, b), "edge": length})
    out["pair"] = out["unit_a"] + " | " + out["unit_b"]
    out["slope"] = _sample(grid, grid.slope_deg(), mid[:, 0], mid[:, 1])
    return out.dropna(subset=["z"])[cols]


def _sample(grid: MapGrid, arr: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    from scipy import ndimage

    col = (np.asarray(x) - grid.x0) / grid.cell - 0.5
    row = (grid.y1 - np.asarray(y)) / grid.cell - 0.5
    return ndimage.map_coordinates(arr, [row, col], order=1, mode="nearest")


def fit_contacts(points: pd.DataFrame, link: float = 400.0, min_points: int = 6,
                 min_elongation: float = 3.0) -> pd.DataFrame:
    """Split contact points into individual contacts (per unit pair, spatial groups) and fit a plane to each.

    Args:
        points: output of :func:`contact_points`.
        link: points closer than this (m) belong to the same contact.
        min_points: smallest group that is fitted.
        min_elongation: plan-view length / width the group must reach to count as a line-like contact.

    Returns:
        One row per contact: ``contact, pair, n, dip, dip_direction, dip_sd, dipdir_sd, rms, spread, width, z_range,
        cx, cy, cz, plan_elongation, land_slope, reliable, note``.
    """
    from scipy.cluster.hierarchy import fcluster, linkage

    rows = []
    for pair, g in points.groupby("pair"):
        xy = g[["x", "y"]].to_numpy()
        lab = np.ones(len(g), int) if len(g) < 2 else fcluster(linkage(xy, "single"), link, criterion="distance")
        for k in np.unique(lab):
            q = g[lab == k]
            if len(q) < min_points:
                continue
            f = fit_plane(q[["x", "y", "z"]].to_numpy())
            ev = np.sort(np.linalg.eigvalsh(np.cov(q[["x", "y"]].to_numpy().T)))
            elong = float(np.sqrt(ev[1] / max(ev[0], 1e-9)))
            land = float(np.nanmedian(q["slope"])) if "slope" in q else 0.0
            if elong < min_elongation:
                note = "contact zone is a patch, not a line: dip = land surface"
            elif f.dip <= land + 5:
                note = "dip not steeper than the land slope: samples too far apart to see the V; use field dips"
            else:
                note = ""
            rows.append({"contact": f"{pair} #{k}", "pair": pair, "n": f.n, "dip": round(f.dip, 1),
                         "dip_direction": round(f.dip_direction, 1), "dip_sd": round(f.dip_sd, 1),
                         "dipdir_sd": round(f.dipdir_sd, 1), "rms": round(f.rms, 1), "spread": round(f.spread, 2), "width": round(f.width, 1),
                         "z_range": round(f.z_range, 1), "cx": f.centre[0], "cy": f.centre[1], "cz": f.centre[2],
                         "plan_elongation": round(elong, 1),
                         # a contact is a line on the map; a 2D patch of contact points only reproduces the
                         # land surface (dip ~ slope), so its dip is meaningless
                         "land_slope": round(land, 1), "reliable": bool(f.reliable and not note), "note": note})
    return pd.DataFrame(rows)
