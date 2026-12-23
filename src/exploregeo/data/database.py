"""Read surface rock samples and trenches from a drillhole/surface database, read-only.

The SQL lives in a *layout* YAML (one per database product), so the code stays generic. Every query must be a
SELECT; the connection is opened read-only where the driver supports it. Trench intervals become points at
their mid-length, placed along the trench from its start point and azimuth.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml
from geotoolkit.common import ConfigError, DataError


@dataclass
class Layout:
    """Queries and settings for one database product.

    Attributes:
        name: product name, e.g. ``"My database"``.
        queries: SQL text per role (``projects_sql``, ``rock_sql`` ...); ``{project}`` is substituted.
        grid_to_epsg: maps a grid name stored in the database to an EPSG code.
        exclude_site_types: site types that are not in-situ rock (e.g. stockpiles).
        code_table: file name of the code table that belongs to this layout.
    """

    name: str
    queries: dict[str, str]
    grid_to_epsg: dict[str, int]
    exclude_site_types: list[str]
    code_table: str | None

    @classmethod
    def load(cls, path: str | Path) -> Layout:
        """Read a layout YAML.

        Args:
            path: layout file.

        Returns:
            The layout.

        Raises:
            ConfigError: the file is missing a required query.
        """
        cfg: dict[str, Any] = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
        queries = {k: v for k, v in cfg.items() if k.endswith("_sql")}
        for need in ("projects_sql", "rock_sql"):
            if need not in queries:
                raise ConfigError(f"layout {Path(path).name} has no {need}")
        for k, q in queries.items():
            if not q.lstrip().upper().startswith("SELECT"):
                raise ConfigError(f"layout query {k} must be a SELECT statement (read-only)")
        return cls(cfg.get("name", Path(path).stem), queries, cfg.get("grid_to_epsg", {}),
                   cfg.get("exclude_site_types", []), cfg.get("code_table"))


def _read(conn: Any, sql: str) -> pd.DataFrame:
    cur = conn.cursor()
    cur.execute(sql)
    cols = [c[0] for c in cur.description]
    return pd.DataFrame.from_records(cur.fetchall(), columns=cols)


def list_projects(conn: Any, layout: Layout) -> pd.DataFrame:
    """Projects that have rock samples with lithology.

    Args:
        conn: open DB-API connection.
        layout: database layout.

    Returns:
        Columns ``project`` and ``n`` (number of logged samples), largest first.
    """
    return _read(conn, layout.queries["projects_sql"]).sort_values("n", ascending=False, ignore_index=True)


def _robust_inliers(v: np.ndarray, k: float = 8.0) -> np.ndarray:
    med = np.nanmedian(v)
    mad = np.nanmedian(np.abs(v - med)) or 1.0
    return np.abs(v - med) <= k * 1.4826 * mad


def load_samples(conn: Any, layout: Layout, project: str, rock: bool = True,
                 trench: bool = True) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load rock samples and/or trench intervals as points.

    Args:
        conn: open DB-API connection (read-only).
        layout: database layout.
        project: project code (``DataSet``).
        rock: include point rock samples.
        trench: include trench intervals (mid-points along the trench).

    Returns:
        ``(samples, rejected)``: samples with columns ``source, site_id, x, y, code, description, epsg``;
        rejected rows with a ``reason`` column (non in-situ, no coordinates, coordinate outlier).

    Raises:
        DataError: nothing could be loaded.
    """
    p = {"project": project.replace("'", "''")}
    parts, rejected = [], []
    if rock:
        r = _read(conn, layout.queries["rock_sql"].format(**p))
        r["source"] = "rock"
        bad = r.get("site_type", pd.Series("", index=r.index)).astype(str).str.upper().isin(
            [s.upper() for s in layout.exclude_site_types])
        rejected.append(r[bad].assign(reason="not in-situ (site type)"))
        parts.append(r[~bad])
    if trench and "trench_site_sql" in layout.queries:
        parts.append(_trench_points(conn, layout, p))
    if not parts:
        raise DataError("choose rock samples, trenches or both")
    s = pd.concat(parts, ignore_index=True)
    s["code"] = s["code"].astype(str).str.strip()
    s = s[s["code"].ne("") & s["code"].ne("None")]
    nocoord = s["x"].isna() | s["y"].isna()
    rejected.append(s[nocoord].assign(reason="no coordinates"))
    s = s[~nocoord].astype({"x": float, "y": float})
    ok = _robust_inliers(s["x"].to_numpy()) & _robust_inliers(s["y"].to_numpy())
    rejected.append(s[~ok].assign(reason="coordinate outlier (likely typo)"))
    s = s[ok].copy()
    s["epsg"] = s.get("grid", pd.Series(dtype=str)).map(layout.grid_to_epsg)
    if s.empty:
        raise DataError(f"no usable samples for project {project}")
    cols = ["source", "site_id", "x", "y", "code", "description", "epsg"]
    for c in cols:
        if c not in s:
            s[c] = None
    return s[cols].reset_index(drop=True), pd.concat(rejected, ignore_index=True)


def _trench_points(conn: Any, layout: Layout, p: dict[str, str]) -> pd.DataFrame:
    site = _read(conn, layout.queries["trench_site_sql"].format(**p))
    surv = _read(conn, layout.queries["trench_survey_sql"].format(**p))
    geo = _read(conn, layout.queries["trench_geology_sql"].format(**p))
    if geo.empty or site.empty:
        return pd.DataFrame(columns=["source", "site_id", "x", "y", "code", "description", "grid"])
    az = (surv.dropna(subset=["azimuth"]).sort_values(["site_id", "length"])
          .groupby("site_id")["azimuth"].first())                         # straight trench from the first survey
    g = geo.merge(site, on="site_id", how="inner")
    g["az"] = g["site_id"].map(az)
    mid = (g["from_m"].astype(float) + g["to_m"].astype(float)) / 2
    rad = np.radians(g["az"].astype(float))
    g["x"] = g["x"].astype(float) + mid * np.sin(rad)
    g["y"] = g["y"].astype(float) + mid * np.cos(rad)
    g.loc[g["az"].isna(), ["x", "y"]] = np.nan                            # no azimuth -> no position
    g["site_id"] = g["site_id"].astype(str) + "@" + mid.round(1).astype(str)
    g["source"] = "trench"
    g["description"] = None
    return g[["source", "site_id", "x", "y", "code", "description", "grid"]]


def load_orientations(conn: Any, layout: Layout, project: str) -> pd.DataFrame:
    """Field orientation readings (foliation, contacts, bedding) if the layout has them.

    Args:
        conn: open DB-API connection.
        layout: database layout.
        project: project code.

    Returns:
        Columns ``type, dip, dip_direction, x, y`` (empty when unavailable).
    """
    if "orientation_sql" not in layout.queries:
        return pd.DataFrame(columns=["type", "dip", "dip_direction", "x", "y"])
    o = _read(conn, layout.queries["orientation_sql"].format(project=project.replace("'", "''")))
    return o.dropna(subset=["dip", "dip_direction", "x", "y"]).astype(
        {"dip": float, "dip_direction": float, "x": float, "y": float})


def load_drill_lithology(conn: Any, layout: Layout, project: str) -> pd.DataFrame:
    """Drill-hole lithology intervals with collar position, if the layout has ``drill_lith_sql``.

    Args:
        conn: open DB-API connection (read-only).
        layout: database layout.
        project: project code.

    Returns:
        Columns ``hole, x, y, from_m, to_m, code, texture, comments`` (empty when unavailable).
    """
    cols = ["hole", "x", "y", "from_m", "to_m", "code", "texture", "comments"]
    if "drill_lith_sql" not in layout.queries:
        return pd.DataFrame(columns=cols)
    return _read(conn, layout.queries["drill_lith_sql"].format(project=project.replace("'", "''")))
