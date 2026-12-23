"""Draft a geological cross-section from an Exploregeo lithology map and a DEM.

The section line is sampled on the unit raster and the DEM. Each stretch of one unit along the ground becomes a
body bounded by two contacts that go down at the apparent dip of the layering in the section plane. Faults that
cross the line are drawn as lines (throw 0 until the geologist sets it). The result is a section document that
the offline editor (``app/static/section_editor.html``) opens for drawing, editing and export.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from exploregeo.core import UNITS

NO_DATA = 255

# Exploregeo map unit -> editor rock pattern
PATTERN_OF_UNIT = {
    "cover": "cover", "mafic_volcanic": "mafic_volcanic", "intermediate_volcanic": "intermediate_volcanic",
    "felsic_volcanic": "felsic_volcanic", "volcanic_unknown": "volcanic_unknown", "sedimentary": "sandstone",
    "metamorphic": "schist", "ultramafic_intrusive": "ultramafic_intrusive", "mafic_intrusive": "mafic_intrusive",
    "felsic_intrusive": "felsic_intrusive", "other_intrusive": "other_intrusive",
}
COLOUR_OF_UNIT = {
    "cover": "#f3eecb", "mafic_volcanic": "#4daf4a", "intermediate_volcanic": "#a6d96a",
    "felsic_volcanic": "#fdae61", "volcanic_unknown": "#c7c7a0", "sedimentary": "#f6e8a0",
    "metamorphic": "#9e9ac8", "ultramafic_intrusive": "#4a5d23", "mafic_intrusive": "#2e7d32",
    "felsic_intrusive": "#e7298a", "other_intrusive": "#8c510a",
}
TEMPLATE = Path(__file__).resolve().parent.parent / "app" / "static" / "section_editor.html"


def apparent_dip(dip: float, dip_direction: float, section_azimuth: float) -> tuple[float, int]:
    """Apparent dip of a plane in a vertical section.

    Args:
        dip: true dip (deg).
        dip_direction: true dip direction (deg).
        section_azimuth: azimuth of the section from start to end (deg).

    Returns:
        ``(apparent dip in deg, sense)``: sense +1 when the plane dips towards the section end, -1 towards the
        start, 0 when it is vertical in the section.
    """
    c = math.cos(math.radians(dip_direction - section_azimuth))
    if dip >= 89.999 or abs(c) < 1e-9:
        return 90.0, 0
    app = math.degrees(math.atan(math.tan(math.radians(dip)) * abs(c)))
    return app, (1 if c > 0 else -1)


def _sample(path: str | Path, xs: np.ndarray, ys: np.ndarray, nearest: bool) -> np.ndarray:
    import os

    import rasterio

    os.environ.setdefault("GDAL_PAM_ENABLED", "NO")                # never write .aux.xml next to source rasters
    with rasterio.open(path) as r:
        vals = np.array([v[0] for v in r.sample(zip(xs, ys, strict=True))], dtype=float)
        nod = r.nodata
    if nod is not None:
        vals[vals == nod] = np.nan
    return vals


def _decimate(pts: list[list[float]], max_n: int) -> list[list[float]]:
    if len(pts) <= max_n:
        return pts
    idx = np.unique(np.linspace(0, len(pts) - 1, max_n).round().astype(int))
    return [pts[i] for i in idx]


def section_from_map(units_tif: str | Path, dem_tif: str | Path, a: tuple[float, float], b: tuple[float, float], *,
                     depth: float = 300.0, step: float | None = None, dip: float = 85.0,
                     dip_direction: float = 270.0, faults=None, fault_name_field: str | None = None,
                     unit_labels: dict[str, str] | None = None, min_run: float = 25.0, lift: float | None = None,
                     title: str = "Cross-section A - A'", labels: tuple[str, str] = ("A", "A'")) -> dict:
    """Build a section document from a unit raster and a DEM.

    Args:
        units_tif: Exploregeo unit raster (value = index into ``UNITS``, 255 = unmapped).
        dem_tif: DEM in the same CRS.
        a: section start ``(x, y)``.
        b: section end ``(x, y)``.
        depth: how far below the lowest ground point the section goes (m).
        step: sampling step along the line (m); default half the unit-raster cell.
        dip: layering dip (deg).
        dip_direction: layering dip direction (deg).
        faults: optional GeoDataFrame of fault lines in the same CRS.
        fault_name_field: attribute used as the fault label.
        unit_labels: display names per unit key (e.g. the metamorphic rock name from the map run).
        min_run: stretches of one unit shorter than this (m) along the line join their neighbour.
        lift: bodies are drawn this far above the ground and cut by the topography (m); default at least
            ``REACH`` (5 km), so a block dropped on a fault, even by kilometres, brings rock down instead of a gap.
        title: section title.
        labels: end labels.

    Returns:
        Section document (``dict``) for :func:`write_editor`.
    """
    import rasterio

    with rasterio.open(units_tif) as r:
        cell = abs(r.transform.a)
        crs_name, epsg = _crs_info(r.crs)
    step = step or cell / 2
    ax, ay = a
    bx, by = b
    length = math.hypot(bx - ax, by - ay)
    az = math.degrees(math.atan2(bx - ax, by - ay)) % 360
    d = np.arange(0.0, length + step / 2, step)
    xs, ys = ax + (bx - ax) * d / length, ay + (by - ay) * d / length
    z = _sample(dem_tif, xs, ys, nearest=False)
    u = _sample(units_tif, xs, ys, nearest=True)
    ok = np.isfinite(z)
    if not ok.any():
        raise ValueError("the section line does not cross the DEM")
    z = np.interp(d, d[ok], z[ok])                                 # fill small DEM gaps along the line
    u = np.where(np.isfinite(u), u, NO_DATA).astype(int)
    cover_val = [i for i, m in enumerate(UNITS) if m.key == "cover"][0]
    is_cover = u == cover_val
    bedrock = u.copy()                                             # bedrock continues under the cover
    rock = ~is_cover
    if is_cover.any() and rock.any():
        from scipy import ndimage

        idx = ndimage.distance_transform_edt(~rock, return_distances=False, return_indices=True)[0]
        bedrock = u[idx]

    if lift is None:
        lift = max(2 * (float(z.max() - z.min()) + depth), REACH)
    runs = _runs(bedrock, d, step, min_run)
    runs += [r for r in _runs(np.where(is_cover, cover_val, NO_DATA), d, step, 0.0) if r[2] == cover_val]
    doc = _assemble(runs, d, z, step, cell, ax, ay, bx, by, length, az, depth, dip, dip_direction, faults,
                     fault_name_field, unit_labels, lift, title, labels)
    doc["line"].update(crs=crs_name, epsg=epsg)   # the map's CRS, for the caption and the 3D / drill-hole exports
    return doc


def _runs(u: np.ndarray, d: np.ndarray, step: float, min_run: float) -> list[list[int]]:
    """Stretches ``[i0, i1, value]`` of one value along the line; stretches under ``min_run`` join a neighbour."""
    runs = []
    s = 0
    for i in range(1, len(d) + 1):
        if i == len(d) or u[i] != u[s]:
            runs.append([s, i - 1, int(u[s])])
            s = i
    changed = True
    while changed and len(runs) > 1:
        changed = False
        for k, (i0, i1, _val) in enumerate(runs):
            if (d[i1] - d[i0] + step) < min_run:
                nb = k - 1 if k == len(runs) - 1 or (k > 0 and runs[k - 1][1] - runs[k - 1][0] >= runs[k + 1][1] - runs[k + 1][0]) else k + 1
                runs[nb][0], runs[nb][1] = min(runs[nb][0], i0), max(runs[nb][1], i1)
                runs.pop(k)
                changed = True
                break
        merged = [runs[0]]                                         # join equal neighbours after a merge
        for r in runs[1:]:
            if r[2] == merged[-1][2]:
                merged[-1][1] = r[1]
            else:
                merged.append(r)
        runs = merged
    return runs


def _crs_info(crs) -> tuple[str, int | None]:
    """Readable name and EPSG code of a raster CRS ("WGS 84 / UTM zone 38N", 32638); empty when unknown."""
    if crs is None:
        return "", None
    epsg = crs.to_epsg()
    try:
        from pyproj import CRS
        name = CRS.from_user_input(crs.to_wkt()).name
    except Exception:  # pyproj missing or an odd definition: fall back to the short form
        name = crs.to_string()
    return name, epsg


REACH = 5000.0   # m: drafted rock reaches this far above, below and past the section so faulted blocks stay full


def _assemble(runs, d, z, step, cell, ax, ay, bx, by, length, az, depth, dip, dip_direction, faults,
              fault_name_field, unit_labels, lift, title, labels) -> dict:
    app, sense = apparent_dip(dip, dip_direction, az)
    cot = 0.0 if sense == 0 else 1.0 / math.tan(math.radians(app))
    zbase = float(z.min()) - depth
    ztop = float(z.max())
    labels_u = unit_labels or {}

    def contact(dist: float, zs: float, zq: float) -> list[float]:
        """Point on the contact through (dist, zs) at elevation zq."""
        return [round(dist + sense * (zs - zq) * cot, 1), round(zq, 1)]

    rock_runs = [r for r in runs if r[2] != NO_DATA and r[2] < len(UNITS) and UNITS[r[2]].key != "cover"]
    first = min((r[0] for r in rock_runs), default=-1)
    last = max((r[1] for r in rock_runs), default=-1)
    objects: list[dict] = []
    for i0, i1, val in runs:
        if val == NO_DATA or val >= len(UNITS):
            continue
        key = UNITS[val].key
        dl = d[i0] - step / 2 if i0 > 0 else d[0] - 2 * cell
        dr = d[i1] + step / 2 if i1 < len(d) - 1 else d[-1] + 2 * cell
        if key != "cover" and i0 == first:                         # the end rocks run on past the frame
            dl = d[0] - REACH
        if key != "cover" and i1 == last:
            dr = d[-1] + REACH
        zl, zr = float(np.interp(dl, d, z)), float(np.interp(dr, d, z))
        top = [[round(float(x), 1), round(float(zz) + lift, 1)] for x, zz in zip(d[i0:i1 + 1], z[i0:i1 + 1], strict=True)]
        top = _decimate(top, 60)
        if key == "cover":                                         # cover: a thin skin on the ground
            th, up = 8.0, 10.0                                   # young cover only exists at today's surface
            skin = [[round(float(x), 1), round(float(zz) + up, 1)] for x, zz in zip(d[i0:i1 + 1], z[i0:i1 + 1], strict=True)]
            pts = [[round(dl, 1), round(zl + up, 1)]] + _decimate(skin, 60) + [[round(dr, 1), round(zr + up, 1)]]
            pts += [[p[0], round(p[1] - up - th, 1)] for p in reversed(pts)]
        else:
            deep = zbase - max(3 * (ztop - zbase), REACH)        # well below the frame, so faults can shift the bodies
            pts = [contact(dl, zl, zl + lift)] + top + [contact(dr, zr, zr + lift), contact(dr, zr, deep),
                                                        contact(dl, zl, deep)]
        objects.append({"id": f"b{len(objects)}", "kind": "body", "name": labels_u.get(key, UNITS[val].name),
                        "pattern": PATTERN_OF_UNIT.get(key, "plain"), "color": COLOUR_OF_UNIT.get(key, "#dddddd"),
                        "pts": pts, "smooth": False, "unit": key, "cover": key == "cover",
                        **({"stage": 999} if key == "cover" else {})})   # cover is younger than every fault: never cut
    # cover last (drawn over the bedrock)
    objects.sort(key=lambda o: o["cover"])

    if faults is not None and len(faults):
        from shapely.geometry import LineString, Point

        line = LineString([(ax, ay), (bx, by)])
        for k, row in faults.reset_index(drop=True).iterrows():
            g = row.geometry
            if g is None or g.is_empty:
                continue
            hit = line.intersection(g)
            pts = [hit] if isinstance(hit, Point) else list(getattr(hit, "geoms", []))
            for p in pts:
                if not isinstance(p, Point):
                    continue
                dist = line.project(p)
                zs = float(np.interp(dist, d, z))
                name = str(row[fault_name_field]) if fault_name_field and fault_name_field in row else f"F{k + 1}"
                objects.append({"id": f"f{k}_{len(objects)}", "kind": "fault", "name": name, "type": "normal",
                                "throw": 0, "smooth": False,
                                "pts": [[round(dist, 1), round(zs + 10, 1)], [round(dist, 1), round(zbase, 1)]]})

    topo = [[round(float(x), 1), round(float(zz), 1)] for x, zz in zip(d, z, strict=True)]
    objects.append({"id": "topo", "kind": "surface", "name": "Topography", "pts": _decimate(topo, 400),
                    "smooth": False})
    pad = max(20.0, 0.15 * (ztop - zbase))
    src = (f"Drafted by Exploregeo from the lithology map: line {ax:.0f},{ay:.0f} -> {bx:.0f},{by:.0f} "
           f"(azimuth {az:.0f} deg, {length:.0f} m); layering {dip:.0f}/{dip_direction:03.0f} = apparent dip "
           f"{app:.0f} deg in the section; faults drawn vertical with no throw - set their dip and throw.")
    # long, low sections open with a vertical exaggeration so the drawing is readable (height >= 1/4 of length)
    ve = max(1, round(length / (4 * (ztop + pad - zbase))))
    return {"id": f"sec_{ax:.0f}_{ay:.0f}_{bx:.0f}_{by:.0f}", "title": title, "labels": list(labels), "ve": ve,
            "frame": {"x0": 0, "x1": round(length, 1), "z0": round(zbase, 1), "z1": round(ztop + pad, 1)},
            "line": {"a": [ax, ay], "b": [bx, by], "azimuth": round(az, 1), "dip": 90},
            "source": src, "objects": objects}


def default_viewers() -> list[dict[str, str]]:
    """3D viewers set up on this computer: the JSON file named by ``EXPLOREGEO_VIEWERS``, else
    ``~/.exploregeo/viewers.json`` (a list of ``{"name": ..., "url": ...}``); empty when there is none."""
    import os

    path = Path(os.environ.get("EXPLOREGEO_VIEWERS", Path.home() / ".exploregeo" / "viewers.json"))
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    return [{"name": str(v.get("name") or v["url"]), "url": str(v["url"]).rstrip("/")}
            for v in data if isinstance(v, dict) and v.get("url")]


def write_editor(doc: dict | None, out: str | Path, viewers: list[dict[str, str]] | None = None) -> Path:
    """Write the offline section editor with a section document loaded (``None`` = blank section).

    Args:
        doc: section document, e.g. from :func:`section_from_map`.
        out: output ``.html`` path; open it in any browser (no internet needed).
        viewers: 3D viewers the editor can send sections to (``[{"name", "url"}]``); ``None`` = the ones set up
            on this computer (:func:`default_viewers`). See ``docs/viewer-protocol.md``.

    Returns:
        The written path.
    """
    html = TEMPLATE.read_text(encoding="utf-8")
    payload = "null" if doc is None else json.dumps(doc, separators=(",", ":")).replace("</", "<\\/")
    html = html.replace("/*__INIT_DOC__*/null", payload, 1)
    vs = default_viewers() if viewers is None else viewers
    html = html.replace("/*__VIEWERS__*/[]", json.dumps(vs, separators=(",", ":")).replace("</", "<\\/"), 1)
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html, encoding="utf-8")
    return out
