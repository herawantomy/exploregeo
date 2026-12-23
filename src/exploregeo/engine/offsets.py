"""Estimate the apparent offset of each fault from the samples on both sides.

For one fault, samples within a band on each side are projected onto the fault trace (along-strike position)
and binned into a categorical unit profile per side. The profile on one side is slid along the fault against
the other; the shift that makes the most bins agree is the **apparent strike separation** of the contacts.

Map data alone cannot tell strike-slip from dip-slip: the same separation can come from either. The result is
therefore reported as separation (positive = the far side moved in the fault's line direction), with the score
and the number of bins compared, and flagged ``unresolved`` when the evidence is weak.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def fault_offsets(faults, samples: pd.DataFrame, band: float = 400.0, bin_size: float = 50.0,
                  max_shift: float = 1500.0, min_bins: int = 6) -> pd.DataFrame:
    """Apparent separation per fault.

    Args:
        faults: GeoDataFrame of fault lines (projected CRS, metres).
        samples: samples with ``x, y, unit`` (layered units only are used).
        band: half-width of the band on each side of the fault (m).
        bin_size: along-strike bin (m).
        max_shift: largest shift tested (m).
        min_bins: minimum overlapping bins for a result.

    Returns:
        One row per fault: ``fault, separation_m, score, n_bins, status``.
    """
    from shapely.geometry import Point

    from exploregeo.engine.model import LAYERED

    s = samples[samples["unit"].isin(LAYERED)]
    pts = [Point(x, y) for x, y in zip(s["x"], s["y"], strict=True)]
    out = []
    for fid, geom in zip(faults.index, faults.geometry, strict=True):
        if geom is None or geom.is_empty or geom.length < 4 * bin_size:
            out.append((fid, np.nan, np.nan, 0, "too short"))
            continue
        line = geom if geom.geom_type == "LineString" else max(geom.geoms, key=lambda g: g.length)
        dist = np.array([line.distance(pt) for pt in pts])
        near = dist <= band
        if near.sum() < 2 * min_bins:
            out.append((fid, np.nan, np.nan, int(near.sum()), "too few samples"))
            continue
        along = np.array([line.project(pt) for pt, n in zip(pts, near, strict=True) if n])
        sub = s[near]
        side = np.array([_side(line, pt) for pt, n in zip(pts, near, strict=True) if n])
        nb = int(np.ceil(line.length / bin_size)) + 1
        prof = {sd: _profile(along[side == sd], sub["unit"].to_numpy()[side == sd], nb, bin_size) for sd in (-1, 1)}
        best = (np.nan, -1.0, 0)
        for k in range(-int(max_shift / bin_size), int(max_shift / bin_size) + 1):
            # compare bin i on one side with bin i + k on the other (no wrap-around)
            i0, i1 = max(0, -k), min(nb, nb - k)
            if i1 - i0 < min_bins:
                continue
            a, b = prof[-1][i0:i1], prof[1][i0 + k:i1 + k]
            both = (a != "") & (b != "")
            if both.sum() < min_bins:
                continue
            score = float(np.mean(a[both] == b[both]))
            if score > best[1] + 1e-9 or (abs(score - best[1]) < 1e-9 and abs(k) < abs(best[0] / bin_size)):
                best = (k * bin_size, score, int(both.sum()))
        status = "resolved" if best[1] >= 0.6 and best[2] >= min_bins else "unresolved"
        out.append((fid, best[0], best[1], best[2], status))
    return pd.DataFrame(out, columns=["fault", "separation_m", "score", "n_bins", "status"])


def _side(line, pt) -> int:
    d = line.project(pt)
    a = line.interpolate(max(d - 1.0, 0.0))
    b = line.interpolate(min(d + 1.0, line.length))
    cross = (b.x - a.x) * (pt.y - a.y) - (b.y - a.y) * (pt.x - a.x)
    return 1 if cross > 0 else -1


def _profile(along: np.ndarray, units: np.ndarray, nb: int, bin_size: float) -> np.ndarray:
    prof = np.full(nb, "", dtype=object)
    if len(along) == 0:
        return prof
    b = np.clip((along / bin_size).astype(int), 0, nb - 1)
    for i in np.unique(b):
        vals, counts = np.unique(units[b == i], return_counts=True)
        prof[i] = vals[int(np.argmax(counts))]
    return prof
