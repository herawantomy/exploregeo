"""The six-step workflow as one function: database -> project -> samples -> structures -> parameters -> map."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from exploregeo.classify.classifier import Classifier
from exploregeo.data import Layout, load_drill_lithology, load_orientations, load_samples
from exploregeo.engine.grid import grid_from_dem
from exploregeo.engine.model import Params, build_map
from exploregeo.engine.offsets import fault_offsets


@dataclass
class RunSettings:
    """Everything the user chooses in the app.

    Attributes:
        project: project code (step 2).
        rock: use rock samples (step 3).
        trench: use trenches (step 3).
        structure_files: interpreted structure shapefiles (step 4).
        dem: DEM GeoTIFF.
        params: model parameters (step 5).
        cell: map cell size (m) (step 5).
        scope_buffer: map extent = sample area + this buffer (m) (step 5).
        scope_trim: share of outlying samples left outside the map frame on each side (step 5).
        use_readings: use field layering readings when available (step 3).
        paper: layout paper size (step 6).
        orientation: ``landscape`` / ``portrait`` (step 6).
        formats: any of ``png``, ``pdf``, ``geopdf``, ``gis`` (step 6).
        code_descriptions: optional ``{CODE: description}`` from the database library, used in legend text.
    """

    project: str
    dem: str
    rock: bool = True
    trench: bool = True
    structure_files: list[str] = field(default_factory=list)
    params: Params = field(default_factory=Params)
    cell: float = 25.0
    scope_buffer: float = 300.0
    scope_trim: float = 0.02
    use_readings: bool = True
    paper: str = "A3"
    orientation: str = "landscape"
    formats: tuple[str, ...] = ("png", "pdf", "geopdf", "gis")
    code_descriptions: dict[str, str] = field(default_factory=dict)


def split_structures(files: list[str], epsg: int):
    """Read structure shapefiles and split lines into faults, contacts and dykes by their attributes.

    Args:
        files: shapefile paths.
        epsg: map CRS.

    Returns:
        ``(faults, contacts, dykes)`` GeoDataFrames (possibly empty).
    """
    import geopandas as gpd

    if not files:
        empty = gpd.GeoDataFrame(geometry=[], crs=f"EPSG:{epsg}")
        return empty, empty, empty
    g = pd.concat([gpd.read_file(f).to_crs(epsg) for f in files], ignore_index=True)
    g = gpd.GeoDataFrame(g, geometry="geometry", crs=f"EPSG:{epsg}")
    g = g[g.geom_type.isin(["LineString", "MultiLineString"])]
    text = g.drop(columns="geometry").fillna("").astype(str).agg(" ".join, axis=1).str.lower()
    is_dyke = text.str.contains(r"\bdike\b|\bdyke\b")
    is_contact = text.str.contains("contact|ctct") & ~is_dyke
    return g[~is_dyke & ~is_contact], g[is_contact], g[is_dyke]


def run(conn, layout_path: str | Path, code_table: str | Path | None, s: RunSettings,
        out_folder: str | Path) -> dict:
    """Run the full workflow and write the outputs.

    Args:
        conn: open read-only database connection.
        layout_path: database layout YAML.
        code_table: project code table YAML (or None for keyword rules only).
        s: run settings.
        out_folder: output folder.

    Returns:
        Summary with output paths, sample counts, unclassified codes and fault offsets.
    """
    from exploregeo.output.maps import map_layout, write_geopdf, write_polygons, write_rasters

    out = Path(out_folder)
    out.mkdir(parents=True, exist_ok=True)
    layout = Layout.load(layout_path)
    samples, rejected = load_samples(conn, layout, s.project, rock=s.rock, trench=s.trench)
    cls = Classifier.load(code_table)
    samples = cls.classify(samples)
    readings = load_orientations(conn, layout, s.project) if s.use_readings else pd.DataFrame()
    # scope: the main sample area (2-98 % of samples) plus a buffer, so a few far-off samples don't blow up the map
    q = samples[["x", "y"]].quantile([s.scope_trim, 1 - s.scope_trim])
    xmin, ymin = q.iloc[0] - s.scope_buffer
    xmax, ymax = q.iloc[1] + s.scope_buffer
    grid = grid_from_dem(s.dem, (xmin, ymin, xmax, ymax), s.cell)
    try:
        from exploregeo.engine.terrain import drainage

        acc = drainage(grid, workdir=out)["accumulation"]
    except Exception:                                                # WhiteboxTools missing -> valley-floor rule
        acc = None
    faults, contacts, dykes = split_structures(s.structure_files, grid.epsg)
    result = build_map(grid, samples, readings, faults, s.params, acc)
    from exploregeo.engine.evidence import drill_fabric, metamorphic_label, sample_names

    unit_labels: dict[str, str] = {}
    meta_why = ""
    if (samples["unit"] == "metamorphic").any():
        drill = drill_fabric(grid, result.units, load_drill_lithology(conn, layout, s.project))
        desc = dict(s.code_descriptions)
        if not desc and "code_library_sql" in layout.queries:
            cur = conn.cursor()
            cur.execute(layout.queries["code_library_sql"])
            desc = {str(c).upper(): str(d) for c, d in cur.fetchall() if c}
        unit_labels["metamorphic"], meta_why = metamorphic_label(sample_names(samples), drill, desc)
        result.notes.append(f"{unit_labels['metamorphic']}: {meta_why}")
    offsets = fault_offsets(faults, result.samples) if len(faults) else pd.DataFrame()

    title = f"{s.project} - automatic lithology map (draft)"
    lines = {"Contact (interpreted)": contacts, "Dyke (interpreted)": dykes}
    paths = {}
    if "png" in s.formats:
        paths["png"] = map_layout(grid, result, out / f"{s.project}_lithology_map.png", title=title, faults=faults,
                                  other_lines=lines, unit_labels=unit_labels, paper=s.paper,
                                  orientation=s.orientation)
    if "pdf" in s.formats:
        paths["pdf"] = map_layout(grid, result, out / f"{s.project}_lithology_map.pdf", title=title, faults=faults,
                                  other_lines=lines, unit_labels=unit_labels, paper=s.paper,
                                  orientation=s.orientation)
    if {"geopdf", "gis"} & set(s.formats):
        r = write_rasters(grid, result, out / "gis")
        paths.update({f"tif_{k}": v for k, v in r.items()})
        if "geopdf" in s.formats:
            paths["geopdf"] = write_geopdf(r["rgb"], out / f"{s.project}_lithology_map_georeferenced.pdf")
        if "gis" in s.formats:
            paths["gpkg"] = write_polygons(grid, result, out / "gis" / f"{s.project}_lithology.gpkg")

    samples.to_csv(out / "samples_classified.csv", index=False)
    rejected.to_csv(out / "samples_rejected.csv", index=False)
    result.bodies.to_csv(out / "intrusive_bodies.csv", index=False)
    if len(offsets):
        offsets.assign(**{c: faults.loc[offsets["fault"], c].to_numpy() for c in ("Feature", "Type", "Name")
                          if c in faults}).to_csv(out / "fault_offsets.csv", index=False)
    unclassified = samples.loc[samples["unit"] == "unclassified", "code"].value_counts().to_dict()
    summary = {
        "settings": {**{k: v for k, v in asdict(s).items() if k != "params"}, "params": asdict(s.params)},
        "samples_used": int(len(result.samples)), "samples_rejected": int(len(rejected)),
        "by_unit": samples["unit"].value_counts().to_dict(), "unclassified_codes": unclassified,
        "bodies": result.bodies[["unit", "form", "n"]].value_counts().reset_index().to_dict("records"),
        "offsets_resolved": int((offsets["status"] == "resolved").sum()) if len(offsets) else 0,
        "mapped_share": float(np.mean(result.units != 255)), "notes": result.notes, "unit_labels": unit_labels,
        "outputs": {k: str(v) for k, v in paths.items()},
    }
    (out / "run.json").write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")
    return summary
