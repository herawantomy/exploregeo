"""Name the metamorphic unit: sample rock names first, then the fabric logged in shallow drill holes beneath it.

Surface codes such as "metasediments" say a rock is metamorphic but not whether it is schist or phyllite. Drill
holes collared inside the mapped unit often say more: the protolith (rock code) and the fabric (texture codes,
comments such as "schistose", "phyllitic", "slaty"). This module counts both and proposes a name, always
stating where the name comes from.
"""

from __future__ import annotations

import re

import numpy as np
import pandas as pd

from exploregeo.core import UNITS
from exploregeo.engine.grid import MapGrid

FABRIC_WORDS = {"schist": r"schist\w*", "phyllite": r"phyllit\w*", "slate": r"slat(?:e|y|ic)\w*",
                "gneiss": r"gneiss\w*", "foliated": r"foliat\w*"}


def sample_names(samples: pd.DataFrame) -> dict[str, int]:
    """Metamorphic rock names among the samples, most common first."""
    m = samples[samples["unit"] == "metamorphic"]
    if "rock_name" not in m:
        return {}
    return {str(k): int(v) for k, v in m["rock_name"].replace("", "unspecified").value_counts().items()}


def drill_fabric(grid: MapGrid, units: np.ndarray, drill: pd.DataFrame, unit_key: str = "metamorphic",
                 depth: float = 30.0) -> dict:
    """What shallow drill logs say under a mapped unit.

    Args:
        grid: map grid.
        units: unit raster (index into ``UNITS``).
        drill: intervals with ``hole, x, y, from_m, to_m, code, texture, comments`` (collar x, y).
        unit_key: the mapped unit to look under.
        depth: only intervals starting above this depth (m).

    Returns:
        ``holes`` (count), ``codes`` (metres per rock code, top 6), ``fabric`` (count of fabric words and
        foliated texture codes in those intervals).
    """
    if drill is None or drill.empty:
        return {"holes": 0, "codes": {}, "fabric": {}}
    d = drill.dropna(subset=["x", "y"]).astype({"x": float, "y": float, "from_m": float, "to_m": float})
    ny, nx = grid.shape
    col = ((d["x"] - grid.x0) / grid.cell).astype(int)
    row = ((grid.y1 - d["y"]) / grid.cell).astype(int)
    inside = (col >= 0) & (col < nx) & (row >= 0) & (row < ny)
    target = next(i for i, u in enumerate(UNITS) if u.key == unit_key)
    on = np.zeros(len(d), dtype=bool)
    on[inside.to_numpy()] = units[row[inside], col[inside]] == target
    d = d[on & (d["from_m"] < depth)]
    if d.empty:
        return {"holes": 0, "codes": {}, "fabric": {}}
    metres = (d["to_m"] - d["from_m"]).groupby(d["code"].astype(str).str.upper()).sum()
    text = (d["comments"].fillna("").astype(str) + " ").str.lower().str.cat()
    fabric = {k: len(re.findall(rx, text)) for k, rx in FABRIC_WORDS.items()}
    fabric["foliated texture code"] = int(d["texture"].fillna("").astype(str).str.upper().isin(["FOL", "SCH"]).sum())
    return {"holes": int(d["hole"].nunique()), "codes": metres.sort_values(ascending=False).head(6).round(0).to_dict(),
            "fabric": {k: v for k, v in fabric.items() if v}}


def metamorphic_label(names: dict[str, int], drill: dict, code_desc: dict[str, str] | None = None) -> tuple[str, str]:
    """Legend label and explanation for the metamorphic unit.

    Named samples (schist, phyllite ...) win; if they are all unspecified, the drill-log fabric decides.
    Both names are given when both are present in real amounts.

    Args:
        names: output of :func:`sample_names`.
        drill: output of :func:`drill_fabric`.
        code_desc: optional ``{CODE: description}`` to spell out the drill protolith codes.

    Returns:
        ``(label, why)``.
    """
    total = sum(names.values()) or 1
    named = {k: v for k, v in names.items() if "unspecified" not in k and v / total >= 0.1}
    if named:
        label = " and ".join(sorted(named, key=lambda k: named[k], reverse=True))
        return f"Metamorphic - {label}", "from sample codes: " + ", ".join(f"{k} {v}" for k, v in names.items())
    fab = drill.get("fabric", {})
    hits = {k: fab.get(k, 0) for k in ("schist", "phyllite", "slate", "gneiss")}
    if sum(hits.values()) == 0:
        return "Metamorphic - unspecified", "sample codes do not name the rock; no drill fabric under the unit"
    top = sorted((k for k in hits if hits[k] > 0), key=lambda k: hits[k], reverse=True)
    best = [top[0]] + [k for k in top[1:] if hits[k] >= 0.3 * hits[top[0]]]
    name = " and ".join(best)
    codes = list(drill.get("codes", {}))[:2]
    proto = ", ".join((code_desc or {}).get(c, c) for c in codes)
    label = f"Metamorphic - {name}" + (f" (after {proto.lower()})" if proto else "")
    why = (f"sample codes unspecified ({', '.join(names)}); {drill['holes']} drill holes under the unit, top 30 m: "
           f"{', '.join(f'{k} {v}x' for k, v in fab.items())}; main logged rock {', '.join(codes)}")
    return label, why
