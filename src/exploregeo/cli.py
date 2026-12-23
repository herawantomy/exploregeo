"""Command line: ``exploregeo demo | map | section | editor``.

Also registered as a geotoolkit extension (``geotoolkit exploregeo ...``) through :func:`register_cli`.
"""

from __future__ import annotations

import argparse
import json
import sys
import webbrowser
from pathlib import Path


def _connect(db: str):
    """Open a database read-only: SQLite / DuckDB file, or an ODBC connection string (``odbc:...``)."""
    if db.startswith("odbc:"):
        import pyodbc  # optional

        return pyodbc.connect(db[5:], readonly=True)
    p = Path(db)
    if p.suffix.lower() == ".duckdb":
        import duckdb  # optional

        return duckdb.connect(str(p), read_only=True)
    import sqlite3

    return sqlite3.connect(f"file:{p.as_posix()}?mode=ro", uri=True)


def _viewers(path: str | None):
    if path is None:
        return None
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    return [{"name": str(v.get("name") or v["url"]), "url": str(v["url"]).rstrip("/")} for v in data if v.get("url")]


def _cmd_demo(a: argparse.Namespace) -> int:
    from exploregeo.demo import run_demo

    s = run_demo(a.out)
    print(f"map:     {s['outputs'].get('png')}")
    print(f"section: {s['section_html']}")
    print(f"editor:  {s['editor_html']}")
    if a.open:
        webbrowser.open(Path(s["section_html"]).resolve().as_uri())
    return 0


def _cmd_map(a: argparse.Namespace) -> int:
    from exploregeo.pipeline import RunSettings, run

    s = RunSettings(project=a.project, dem=a.dem, structure_files=a.structures or [], cell=a.cell,
                    rock=not a.no_rock, trench=not a.no_trench, formats=tuple(a.formats))
    from contextlib import closing

    with closing(_connect(a.db)) as con:
        summary = run(con, a.layout, a.codes, s, a.out)
    print(json.dumps({k: summary[k] for k in ("samples_used", "by_unit", "unclassified_codes", "outputs")},
                     indent=2, default=str))
    return 0


def _cmd_section(a: argparse.Namespace) -> int:
    from exploregeo.section import section_from_map, write_editor

    faults = None
    if a.structures:
        import rasterio

        from exploregeo.pipeline import split_structures

        with rasterio.open(a.units) as r:
            epsg = r.crs.to_epsg()
        faults = split_structures(a.structures, epsg)[0]
    doc = section_from_map(a.units, a.dem, tuple(a.start), tuple(a.end), depth=a.depth, dip=a.dip,
                           dip_direction=a.dip_direction, faults=faults, title=a.title, labels=tuple(a.labels))
    out = write_editor(doc, a.out, viewers=_viewers(a.viewers))
    print(out)
    if a.open:
        webbrowser.open(out.resolve().as_uri())
    return 0


def _cmd_editor(a: argparse.Namespace) -> int:
    from exploregeo.section import write_editor

    out = write_editor(None, a.out, viewers=_viewers(a.viewers))
    print(out)
    if a.open:
        webbrowser.open(out.resolve().as_uri())
    return 0


def register_cli(sub) -> None:
    """Add the Exploregeo commands to an ``argparse`` subparsers object (also used by geotoolkit)."""
    d = sub.add_parser("demo", help="make a made-up area, map it, draft a section and write the editor")
    d.add_argument("out", nargs="?", default="exploregeo_demo", help="output folder (default exploregeo_demo)")
    d.add_argument("--open", action="store_true", help="open the drafted section in the browser")
    d.set_defaults(func=_cmd_demo)

    m = sub.add_parser("map", help="automatic lithology map from a sample database, a DEM and structures")
    m.add_argument("--db", required=True, help="SQLite / DuckDB file, or odbc:<connection string> (opened read-only)")
    m.add_argument("--layout", required=True, help="database layout YAML (the SELECT queries)")
    m.add_argument("--project", required=True, help="project code in the database")
    m.add_argument("--dem", required=True, help="DEM GeoTIFF")
    m.add_argument("--structures", nargs="*", help="interpreted structure line files (faults, contacts, dykes)")
    m.add_argument("--codes", help="project code table YAML (lithology codes -> rocks); optional")
    m.add_argument("--cell", type=float, default=25.0, help="map cell size in m (default 25)")
    m.add_argument("--no-rock", action="store_true", help="leave out point rock samples")
    m.add_argument("--no-trench", action="store_true", help="leave out trench intervals")
    m.add_argument("--formats", nargs="+", default=["png", "pdf", "geopdf", "gis"], help="png pdf geopdf gis")
    m.add_argument("--out", required=True, help="output folder")
    m.set_defaults(func=_cmd_map)

    s = sub.add_parser("section", help="draft a cross-section from a unit raster and a DEM, open it in the editor")
    s.add_argument("--units", required=True, help="unit raster from `exploregeo map` (gis/units.tif)")
    s.add_argument("--dem", required=True, help="DEM GeoTIFF in the same CRS")
    s.add_argument("--start", required=True, nargs=2, type=float, metavar=("X", "Y"), help="section start")
    s.add_argument("--end", required=True, nargs=2, type=float, metavar=("X", "Y"), help="section end")
    s.add_argument("--dip", type=float, default=85.0, help="layering dip (deg)")
    s.add_argument("--dip-direction", type=float, default=270.0, help="layering dip direction (deg)")
    s.add_argument("--depth", type=float, default=300.0, help="depth below the lowest ground point (m)")
    s.add_argument("--structures", nargs="*", help="structure line files; faults crossing the line are drawn")
    s.add_argument("--title", default="Cross-section A - A'")
    s.add_argument("--labels", nargs=2, default=["A", "A'"], metavar=("START", "END"))
    s.add_argument("--viewers", help="JSON list of 3D viewers [{name, url}] (default ~/.exploregeo/viewers.json)")
    s.add_argument("--out", required=True, help="output .html")
    s.add_argument("--open", action="store_true", help="open it in the browser")
    s.set_defaults(func=_cmd_section)

    e = sub.add_parser("editor", help="write a blank section editor (draw a section by hand)")
    e.add_argument("--out", default="section_editor.html", help="output .html")
    e.add_argument("--viewers", help="JSON list of 3D viewers [{name, url}] (default ~/.exploregeo/viewers.json)")
    e.add_argument("--open", action="store_true", help="open it in the browser")
    e.set_defaults(func=_cmd_editor)


def main(argv: list[str] | None = None) -> int:
    """Entry point of the ``exploregeo`` command."""
    from exploregeo import __version__

    ap = argparse.ArgumentParser(prog="exploregeo", description="Automatic geological maps and cross-sections.")
    ap.add_argument("--version", action="version", version=f"exploregeo {__version__}")
    register_cli(ap.add_subparsers(dest="command", required=True))
    a = ap.parse_args(argv)
    return int(a.func(a) or 0)


if __name__ == "__main__":
    sys.exit(main())
