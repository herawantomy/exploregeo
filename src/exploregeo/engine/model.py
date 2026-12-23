"""Build the lithology map: cover rule, rule of V's for layered units, fault blocks and the intrusion rule.

Rule of V's
    Layered units are interpolated in **3D** (x, y, DEM elevation) with a search ellipsoid flattened across the
    layering: distance across the layers counts ``anisotropy`` times more than distance along strike or down dip.
    Each map cell takes the unit with the strongest inverse-distance vote. Because samples and cells sit on the
    real topography, a dipping layer is followed up valleys and down ridges - the V's come from the geometry.
    The layering orientation comes from field readings (foliation, contacts, bedding), interpolated in space, or
    from a single trend set by the user.

Fault blocks
    Interpreted faults are burnt into the grid; cells are grouped into blocks between faults and votes only come
    from samples in the same block, so contacts are offset across faults instead of smeared through them.

Intrusion rule
    Intrusive samples are grouped into bodies. An elongated group (or a dyke/sill code) becomes a dyke - a
    straight band along its long axis; a compact group becomes a plug - an ellipse. Intrusions are drawn over the
    layered units; cover is drawn on top of everything.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy import ndimage
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial import cKDTree

from exploregeo.core import UNITS, Rule
from exploregeo.engine.grid import MapGrid

LAYERED = [u.key for u in UNITS if u.rule is Rule.V_RULE]
INTRUSIVE = [u.key for u in UNITS if u.rule is Rule.INTRUSION]
UNIT_INDEX = {u.key: i for i, u in enumerate(UNITS)}      # raster value = index in UNITS
NO_DATA = 255


@dataclass
class Params:
    """User parameters (the sliders in the app).

    Attributes:
        radius: search radius along the layering (m); cells farther than this from any sample stay unmapped.
        anisotropy: how much more distance across the layers counts than along them (>= 1).
        k: neighbours considered per cell.
        power: inverse-distance power.
        default_dip: layering dip (deg) when there are no readings.
        default_dip_direction: layering dip direction (deg) when there are no readings.
        cover_relief: a cell this many metres below its surroundings (and gentle) is a valley floor.
        cover_slope: maximum slope (deg) for cover.
        relief_radius: neighbourhood for relative relief (m).
        cover_min_area: smallest valley-floor patch mapped as cover (m2).
        dyke_elongation: a group of intrusive samples longer/wider than this becomes a dyke.
        dyke_width: dyke width (m) when the samples cannot resolve it.
        mode: ``v_rule`` (3D, samples and cells on the DEM), ``strike`` (2D, stretched along strike only) or
            ``auto``: V-rule only where the V's are bigger than about two map cells
            (local relief / tan(dip) >= 2 x cell), otherwise strike-controlled.
        min_body_samples: intrusive groups with fewer samples are kept as points, not drawn as bodies.
        cover_stream_area: upstream area (m2) above which a drainage line carries mapped alluvium.
        smooth: smoothing length (m, Gaussian sigma) applied to the unit probabilities before the winning unit
            is picked; rounds contacts and removes speckle. 0 = off.
        min_patch_area: patches of one unit smaller than this (m2) are merged into their neighbours. 0 = off.
        edge_buffer: the map reaches this far (m) beyond the outermost samples; the outline is rounded at the same
            scale, so it follows the sampled ground instead of the straight ends of the search ellipses.
            0 = keep the search-radius outline.
    """

    radius: float = 300.0
    anisotropy: float = 4.0
    k: int = 24
    power: float = 2.0
    default_dip: float = 85.0
    default_dip_direction: float = 270.0
    cover_relief: float = 4.0
    cover_slope: float = 4.0
    relief_radius: float = 250.0
    cover_min_area: float = 40000.0
    dyke_elongation: float = 3.0
    dyke_width: float = 20.0
    mode: str = "auto"
    min_body_samples: int = 2
    cover_stream_area: float = 200_000.0
    smooth: float = 25.0
    min_patch_area: float = 10_000.0
    edge_buffer: float = 150.0


@dataclass
class MapResult:
    """Output rasters and tables.

    Attributes:
        units: unit index per cell (index into ``UNITS``; ``NO_DATA`` = unmapped).
        confidence: share of the vote taken by the winning unit (0-1); NaN where unmapped.
        blocks: fault-block label per cell.
        bodies: intrusive bodies (unit, form, centre, axes, azimuth, n samples).
        samples: the classified samples used (with ``z`` and ``block``).
        notes: run notes.
    """

    units: np.ndarray
    confidence: np.ndarray
    blocks: np.ndarray
    bodies: pd.DataFrame
    samples: pd.DataFrame
    notes: list[str] = field(default_factory=list)


# ------------------------------------------------------------------------------------------------ orientation


def _normal(dip: np.ndarray, dipdir: np.ndarray) -> np.ndarray:
    d, a = np.radians(dip), np.radians(dipdir)
    return np.stack([np.sin(d) * np.sin(a), np.sin(d) * np.cos(a), np.cos(d)], axis=-1)


def layering_normals(points: np.ndarray, readings: pd.DataFrame, p: Params) -> np.ndarray:
    """Unit normal to the layering at each point, interpolated from readings (or the default trend).

    Args:
        points: ``(n, 2)`` x, y.
        readings: columns ``x, y, dip, dip_direction`` (may be empty).
        p: parameters (default orientation).

    Returns:
        ``(n, 3)`` unit normals (upward-pointing z component).
    """
    if readings is None or len(readings) == 0:
        n = _normal(np.array(p.default_dip), np.array(p.default_dip_direction))
        return np.tile(n, (len(points), 1))
    rn = _normal(readings["dip"].to_numpy(), readings["dip_direction"].to_numpy())
    tree = cKDTree(readings[["x", "y"]].to_numpy())
    k = min(8, len(readings))
    d, i = tree.query(points, k=k)
    if k == 1:
        d, i = d[:, None], i[:, None]
    w = 1.0 / np.maximum(d, 1.0) ** 2
    vec = rn[i]                                                    # (n, k, 3)
    ref = vec[:, :1, :]
    vec = vec * np.sign(np.sum(vec * ref, axis=-1, keepdims=True))   # normals are axial: align before averaging
    m = np.sum(vec * w[..., None], axis=1)
    return m / np.linalg.norm(m, axis=1, keepdims=True)


# ------------------------------------------------------------------------------------------------ fault blocks


def fault_raster(grid: MapGrid, faults) -> np.ndarray:
    """Boolean raster of fault traces (all touched cells)."""
    ny, nx = grid.shape
    if faults is None or len(faults) == 0:
        return np.zeros((ny, nx), dtype=bool)
    from rasterio.features import rasterize

    return rasterize(((g, 1) for g in faults.geometry if g is not None and not g.is_empty), out_shape=(ny, nx),
                     transform=grid.transform(), all_touched=True, fill=0, dtype="uint8").astype(bool)


def crosses_fault(grid: MapGrid, burnt: np.ndarray, a: np.ndarray, b: np.ndarray, steps: int = 24) -> np.ndarray:
    """True where the straight segment a->b crosses a fault trace (end cells excluded).

    Args:
        grid: map grid.
        burnt: fault raster from :func:`fault_raster`.
        a: ``(n, 2)`` start points.
        b: ``(n, 2)`` end points.
        steps: samples along each segment.

    Returns:
        Boolean ``(n,)``.
    """
    hit = np.zeros(len(a), dtype=bool)
    if not burnt.any() or len(a) == 0:
        return hit
    for t in np.linspace(0.06, 0.94, steps):
        p = a + (b - a) * t
        r, c = _cell_of(grid, p[:, 0], p[:, 1])
        hit |= burnt[r, c]
    return hit


def fault_blocks(grid: MapGrid, faults) -> np.ndarray:
    """Label fault blocks: connected cells not cut by a fault line.

    Args:
        grid: map grid.
        faults: GeoDataFrame of fault lines in the grid CRS (may be empty / None).

    Returns:
        Integer label per cell (fault cells take the label of the nearest block).
    """
    ny, nx = grid.shape
    if faults is None or len(faults) == 0:
        return np.ones((ny, nx), dtype=int)
    from rasterio.features import rasterize

    burnt = rasterize(((g, 1) for g in faults.geometry if g is not None and not g.is_empty), out_shape=(ny, nx),
                      transform=grid.transform(), all_touched=True, fill=0, dtype="uint8").astype(bool)
    labels, _ = ndimage.label(~burnt, structure=[[0, 1, 0], [1, 1, 1], [0, 1, 0]])
    idx = ndimage.distance_transform_edt(labels == 0, return_distances=False, return_indices=True)
    return labels[tuple(idx)]


def _cell_of(grid: MapGrid, x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    ny, nx = grid.shape
    col = np.clip(((x - grid.x0) / grid.cell).astype(int), 0, nx - 1)
    row = np.clip(((grid.y1 - y) / grid.cell).astype(int), 0, ny - 1)
    return row, col


# ------------------------------------------------------------------------------------------------ V-rule


def choose_mode(grid: MapGrid, readings: pd.DataFrame, p: Params) -> tuple[str, str]:
    """Decide V-rule (3D) or strike-controlled (2D) from the size of the V's.

    Args:
        grid: map grid with DEM.
        readings: layering readings (dip column) - their median dip is used, else the default dip.
        p: parameters (``mode`` other than ``auto`` is returned as is).

    Returns:
        ``(mode, reason)``.
    """
    from exploregeo.engine.planes import v_shift

    dip = float(np.median(readings["dip"])) if readings is not None and len(readings) else p.default_dip
    relief = 2 * float(np.nanpercentile(np.abs(grid.relative_relief(p.relief_radius)), 95))
    v = v_shift(relief, dip)
    why = f"V size {v:.0f} m (local relief {relief:.0f} m, dip {dip:.0f} deg) vs cell {grid.cell:g} m"
    if p.mode != "auto":
        return p.mode, why
    return ("v_rule" if v >= 2 * grid.cell else "strike"), why


def layered_units(grid: MapGrid, samples: pd.DataFrame, readings: pd.DataFrame, burnt: np.ndarray | None,
                  p: Params, mode: str = "v_rule") -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Rule of V's: 3D anisotropic inverse-distance vote of layered units, within fault blocks.

    Args:
        grid: map grid with DEM.
        samples: classified samples with ``x, y, z, unit, block``.
        readings: layering orientation readings.
        burnt: fault raster (cells on fault traces); votes never cross a fault.
        p: parameters.
        mode: ``v_rule`` measures distance in 3D on the DEM; ``strike`` in map view, stretched along strike.

    Returns:
        ``(unit index per cell, confidence per cell, probability per layered unit (n_units, ny, nx))``;
        unmapped cells are ``NO_DATA`` / NaN / 0.
    """
    s = samples[samples["unit"].isin(LAYERED)].reset_index(drop=True)
    ny, nx = grid.shape
    units = np.full((ny, nx), NO_DATA, dtype=np.uint8)
    conf = np.full((ny, nx), np.nan)
    prob = np.zeros((len(LAYERED), ny, nx))
    if s.empty:
        return units, conf, prob
    X, Y = grid.centres()
    cells = np.column_stack([X.ravel(), Y.ravel(), grid.z.ravel()])
    ok = np.isfinite(cells[:, 2])
    sp = s[["x", "y", "z"]].to_numpy(float)
    tree = cKDTree(sp[:, :2])
    k = min(p.k, len(s))
    d2, idx = tree.query(cells[ok, :2], k=k, distance_upper_bound=p.radius * 1.5)
    if k == 1:
        d2, idx = d2[:, None], idx[:, None]
    valid = idx < len(s)
    idx_c = np.where(valid, idx, 0)
    n = layering_normals(cells[ok, :2], readings, p)                 # (m, 3)
    delta = sp[idx_c] - cells[ok][:, None, :]                        # (m, k, 3)
    if mode == "strike":                                             # map view: only the strike direction counts
        delta[..., 2] = 0.0
        n = n.copy()
        n[:, 2] = 0.0
        n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-9)
    across = np.abs(np.sum(delta * n[:, None, :], axis=-1))
    along2 = np.maximum(np.sum(delta**2, axis=-1) - across**2, 0)
    dist = np.sqrt(along2 + (p.anisotropy * across) ** 2)
    use = valid & (dist <= p.radius)
    if burnt is not None and burnt.any():                         # a sample cannot see a cell across a fault
        mi, ki = np.nonzero(use)
        blocked = crosses_fault(grid, burnt, cells[ok][mi, :2], sp[idx_c[mi, ki], :2])
        use[mi[blocked], ki[blocked]] = False
    w = np.where(use, 1.0 / np.maximum(dist, grid.cell / 2) ** p.power, 0.0)
    unit_codes = np.array([LAYERED.index(u) for u in s["unit"]])[idx_c]
    votes = np.zeros((len(w), len(LAYERED)))
    for j in range(len(LAYERED)):
        votes[:, j] = np.sum(np.where(unit_codes == j, w, 0.0), axis=1)
    total = votes.sum(axis=1)
    win = votes.argmax(axis=1)
    mapped = total > 0
    flat_u = np.full(ok.sum(), NO_DATA, dtype=np.uint8)
    flat_c = np.full(ok.sum(), np.nan)
    flat_u[mapped] = np.array([UNIT_INDEX[LAYERED[j]] for j in win[mapped]], dtype=np.uint8)
    flat_c[mapped] = votes[mapped, win[mapped]] / total[mapped]
    units.ravel()[np.flatnonzero(ok)] = flat_u
    conf.ravel()[np.flatnonzero(ok)] = flat_c
    okidx = np.flatnonzero(ok)
    for j in range(len(LAYERED)):
        prob[j].ravel()[okidx[mapped]] = votes[mapped, j] / total[mapped]
    return units, conf, prob


def smooth_units(prob: np.ndarray, mapped: np.ndarray, cell: float, p: Params) -> tuple[np.ndarray, np.ndarray,
                                                                                           np.ndarray]:
    """Smooth the layered-unit map: Gaussian-smooth each unit's probability, re-pick the winner, merge specks.

    Smoothing the probabilities (not the unit labels) keeps contacts where the evidence changes and only rounds
    their pixel steps; the mapped outline is smoothed the same way.

    Args:
        prob: probability per layered unit ``(n_units, ny, nx)`` from :func:`layered_units`.
        mapped: cells that had any vote.
        cell: cell size (m).
        p: parameters (``smooth``, ``min_patch_area``).

    Returns:
        ``(unit index per cell, confidence, new mapped mask)``.
    """
    w = mapped.astype(float)
    if p.smooth > 0:
        sig = p.smooth / cell
        den = ndimage.gaussian_filter(w, sig)
        ps = np.stack([ndimage.gaussian_filter(pr * w, sig) for pr in prob]) / np.maximum(den, 1e-9)
        mapped = den >= 0.5
    else:
        ps = prob
    win = ps.argmax(axis=0)
    tot = ps.sum(axis=0)
    conf = np.where(mapped, ps.max(axis=0) / np.maximum(tot, 1e-9), np.nan)
    lut = np.array([UNIT_INDEX[u] for u in LAYERED], dtype=np.uint8)
    units = np.where(mapped, lut[win], NO_DATA).astype(np.uint8)
    min_cells = int(p.min_patch_area / cell**2)
    if min_cells >= 2:
        from rasterio.features import sieve

        units = sieve(units, size=min_cells, mask=mapped, connectivity=4)
        units[~mapped] = NO_DATA
    return units, conf, mapped


def _round_mask(mask: np.ndarray, sigma_cells: float) -> np.ndarray:
    """Round a mask's corners and stair steps: Gaussian blur, keep >= 0.5 (straight edges stay where they are)."""
    if sigma_cells <= 0 or not mask.any():
        return mask
    return ndimage.gaussian_filter(mask.astype(float), sigma_cells) >= 0.5


def sample_footprint(grid: MapGrid, samples: pd.DataFrame, p: Params) -> np.ndarray:
    """Ground the map may cover: within ``edge_buffer`` of a sample, outline rounded, holes filled.

    Args:
        grid: map grid.
        samples: samples with ``x, y``.
        p: parameters (``edge_buffer``).

    Returns:
        Boolean mask.
    """
    seed = np.zeros(grid.shape, dtype=bool)
    if len(samples):
        r, c = _cell_of(grid, samples["x"].to_numpy(), samples["y"].to_numpy())
        seed[r, c] = True
    near = ndimage.distance_transform_edt(~seed) * grid.cell <= p.edge_buffer
    near = _round_mask(near, p.edge_buffer / 2 / grid.cell)
    return ndimage.binary_fill_holes(near) & np.isfinite(grid.z)


def fit_to_footprint(units: np.ndarray, footprint: np.ndarray, sigma_cells: float = 0.0) -> np.ndarray:
    """Clip the unit map to the footprint and fill footprint cells with no vote from the nearest mapped cell.

    Nearest-cell filling leaves straight (Voronoi) boundaries; with ``sigma_cells`` > 0 the filled cells are
    re-picked from Gaussian-smoothed unit shares, so their contacts are rounded like the rest of the map.
    """
    mapped = units != NO_DATA
    out = np.full_like(units, NO_DATA)
    if not mapped.any():
        return out
    idx = ndimage.distance_transform_edt(~mapped, return_distances=False, return_indices=True)
    filled = units[tuple(idx)]
    gap = footprint & ~mapped
    if sigma_cells > 0 and gap.any():
        codes = np.unique(filled[footprint])
        share = np.stack([ndimage.gaussian_filter((filled == k).astype(float), sigma_cells) for k in codes])
        filled = np.where(gap, codes[share.argmax(axis=0)], filled)
    out[footprint] = filled[footprint]
    return out


# ------------------------------------------------------------------------------------------------ intrusions


def intrusive_bodies(samples: pd.DataFrame, p: Params) -> pd.DataFrame:
    """Group intrusive samples into bodies and decide plug / dyke / sill.

    Args:
        samples: classified samples (``x, y, unit, form``).
        p: parameters.

    Returns:
        One row per body: ``unit, form, cx, cy, length, width, azimuth, n``.
    """
    rows = []
    for unit, g in samples[samples["unit"].isin(INTRUSIVE)].groupby("unit"):
        if len(g) < p.min_body_samples:
            continue
        xy = g[["x", "y"]].to_numpy(float)
        labels = np.ones(len(g), int) if len(g) == 1 else fcluster(linkage(xy, "single"), p.radius / 2,
                                                                   criterion="distance")
        for lab in np.unique(labels):
            m = labels == lab
            if m.sum() < p.min_body_samples:                       # lone sample: kept as a point, not a body
                continue
            pts, forms = xy[m], g["form"].to_numpy()[m]
            c = pts.mean(axis=0)
            if len(pts) >= 2:
                evals, evecs = np.linalg.eigh(np.cov((pts - c).T) + np.eye(2) * 1e-6)
                major = evecs[:, 1]
                sd_long, sd_short = np.sqrt(evals[1]), np.sqrt(evals[0])
                proj = (pts - c) @ major
                length = proj.max() - proj.min()
            else:
                major, sd_long, sd_short, length = np.array([0.0, 1.0]), 0.0, 0.0, 0.0
            hinted = [f for f in forms if f]
            elong = (sd_long + 1) / (sd_short + 1)
            form = max(set(hinted), key=hinted.count) if hinted else ("dyke" if elong >= p.dyke_elongation else "plug")
            az = float(np.degrees(np.arctan2(major[0], major[1])) % 180)
            if form in ("dyke", "sill"):
                width = max(p.dyke_width, 2 * sd_short)
                length = length + p.radius / 2 if m.sum() > 1 else max(4 * p.dyke_width, p.radius / 4)
            else:
                width = max(2 * 2 * sd_short, p.radius / 3)
                length = max(2 * 2 * sd_long, p.radius / 3)
            rows.append({"unit": unit, "form": form, "cx": c[0], "cy": c[1], "length": length, "width": width,
                         "azimuth": az, "n": int(m.sum())})
    return pd.DataFrame(rows, columns=["unit", "form", "cx", "cy", "length", "width", "azimuth", "n"])


def draw_bodies(grid: MapGrid, bodies: pd.DataFrame, units: np.ndarray) -> np.ndarray:
    """Draw intrusive bodies over the layered units (dykes as round-ended sheets, plugs as ellipses).

    Dykes and sills use a super-ellipse ``|2u/L|^4 + |2v/W|^2 <= 1``: near-parallel walls that close in rounded,
    slightly tapered ends, as a dyke pinches out, instead of a rectangle.

    Args:
        grid: map grid.
        bodies: output of :func:`intrusive_bodies`.
        units: unit raster to draw on (copied).

    Returns:
        New unit raster.
    """
    out = units.copy()
    X, Y = grid.centres()
    for b in bodies.itertuples():
        a = np.radians(b.azimuth)
        cx, cy, length, width = np.asarray([b.cx, b.cy, b.length, b.width], dtype=float)
        u = (X - cx) * np.sin(a) + (Y - cy) * np.cos(a)                # along the long axis
        v = (X - cx) * np.cos(a) - (Y - cy) * np.sin(a)                # across
        if b.form in ("dyke", "sill"):
            inside = (2 * u / length) ** 4 + (2 * v / width) ** 2 <= 1
        else:
            inside = (u / (length / 2)) ** 2 + (v / (width / 2)) ** 2 <= 1
        out[inside & np.isfinite(grid.z)] = UNIT_INDEX[str(b.unit)]
    return out


# ------------------------------------------------------------------------------------------------ cover


def cover_mask(grid: MapGrid, samples: pd.DataFrame, p: Params, accumulation: np.ndarray | None = None) -> np.ndarray:
    """Cover rule: alluvium along drainage (or gentle valley floors) plus cells around samples logged as cover.

    With a flow-accumulation raster, wadis carrying more than ``cover_stream_area`` upstream are cover; the
    channel widens with catchment size (1 cell, 2 cells beyond 10x, 3 cells beyond 100x) and only on gentle
    ground. Without it, gentle cells clearly below their surroundings are used.

    Args:
        grid: map grid.
        samples: classified samples.
        p: parameters.
        accumulation: upstream area per cell (m2), e.g. from :func:`exploregeo.engine.terrain.drainage`.

    Returns:
        Boolean cover mask.
    """
    gentle = grid.slope_deg() < p.cover_slope * 2
    if accumulation is not None:
        acc = np.nan_to_num(accumulation)
        mask = np.zeros(grid.shape, dtype=bool)
        for i, f in enumerate((1, 10, 100), start=1):                # round (Euclidean) widening, not diamonds
            line = acc >= p.cover_stream_area * f
            if line.any():
                mask |= ndimage.distance_transform_edt(~line) <= i + 0.5
        mask &= gentle
    else:
        relief = grid.relative_relief(p.relief_radius)
        mask = (relief < -p.cover_relief) & (grid.slope_deg() < p.cover_slope)
    mask = ndimage.binary_opening(mask, iterations=1)
    lab, n = ndimage.label(mask)
    if n:
        size = ndimage.sum(mask, lab, index=np.arange(1, n + 1))
        min_cells = max(4, int(p.cover_min_area / grid.cell**2))
        mask = np.isin(lab, 1 + np.flatnonzero(size >= min_cells))
    cov = samples[samples["unit"] == "cover"]
    if len(cov):
        r, c = _cell_of(grid, cov["x"].to_numpy(), cov["y"].to_numpy())
        seed = np.zeros_like(mask)
        seed[r, c] = True
        mask |= ndimage.distance_transform_edt(~seed) * grid.cell <= max(grid.cell, 50.0)   # discs, not diamonds
    mask = _round_mask(mask, 1.0)                                     # soften D8 stair steps along the wadis
    return mask & np.isfinite(grid.z)


# ------------------------------------------------------------------------------------------------ all together


def build_map(grid: MapGrid, samples: pd.DataFrame, readings: pd.DataFrame, faults, p: Params,
              accumulation: np.ndarray | None = None) -> MapResult:
    """Run the whole map: blocks -> layered units (V-rule) -> intrusions -> cover.

    Args:
        grid: map grid with DEM.
        samples: classified samples (``x, y, unit, form``).
        readings: layering orientation readings (may be empty).
        faults: GeoDataFrame of fault lines (may be None).
        p: parameters.
        accumulation: optional upstream-area raster (m2) for the cover rule.

    Returns:
        The map result.
    """
    notes = []
    s = samples[samples["unit"] != "unclassified"].copy()
    s["z"] = grid.sample_z(s["x"].to_numpy(), s["y"].to_numpy())
    s = s[np.isfinite(s["z"])]
    blocks = fault_blocks(grid, faults)
    r, c = _cell_of(grid, s["x"].to_numpy(), s["y"].to_numpy())
    s["block"] = blocks[r, c]
    notes.append(f"{len(s)} samples on the DEM, {0 if faults is None else len(faults)} faults used as barriers, "
                 f"{0 if readings is None else len(readings)} layering readings")
    mode, why = choose_mode(grid, readings, p)
    notes.append(f"Layered units: {'rule of Vs (3D on DEM)' if mode == 'v_rule' else 'strike-controlled (map view)'}"
                 f" - {why}")
    units, conf, prob = layered_units(grid, s, readings, fault_raster(grid, faults), p, mode)
    if p.smooth > 0 or p.min_patch_area > 0:
        units, conf, _ = smooth_units(prob, units != NO_DATA, grid.cell, p)
        notes.append(f"Smoothed: {p.smooth:g} m, patches under {p.min_patch_area / 1e4:g} ha merged")
    footprint = None
    if p.edge_buffer > 0:
        footprint = sample_footprint(grid, s, p)
        units = fit_to_footprint(units, footprint, max(p.smooth, p.edge_buffer / 2) / grid.cell)
        conf = np.where(footprint, conf, np.nan)
        notes.append(f"Map limit: {p.edge_buffer:g} m beyond the outermost samples, outline rounded")
    bodies = intrusive_bodies(s, p)
    units = draw_bodies(grid, bodies, units)
    cover = cover_mask(grid, s, p, accumulation)
    if footprint is not None:
        units[~footprint] = NO_DATA
        cover &= footprint
    notes.append("Cover: " + ("alluvium along DEM drainage" if accumulation is not None else "DEM valley floors"))
    units[cover] = UNIT_INDEX["cover"]
    conf[cover] = np.nan
    return MapResult(units, conf, blocks, bodies, s, notes)
