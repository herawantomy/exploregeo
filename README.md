# Exploregeo

[![CI](https://github.com/herawantomy/exploregeo/actions/workflows/ci.yml/badge.svg)](https://github.com/herawantomy/exploregeo/actions/workflows/ci.yml)
![Python](https://img.shields.io/badge/python-3.11%20%E2%80%93%203.13-blue)
![Types](https://img.shields.io/badge/types-mypy-blue)
![License](https://img.shields.io/badge/license-MIT-green)

**Automatic geological maps and cross-sections for mineral exploration.**

**Try it in your browser, desktop or phone: <https://herawantomy.github.io/exploregeo/>** - the demo map, the
drafted demo section and a blank editor, no installation.

Exploregeo turns surface rock samples, a DEM and interpreted structures into a **draft lithology map**, drafts a
**cross-section** from that map, and opens it in an **offline section editor** in your browser, where you finish
the interpretation by hand and export it in real coordinates (DXF, Surpac STR) for 3D software.

![Demo lithology map](docs/images/demo_map.png)

## What it does

**Map** (`exploregeo map`)

* layered rocks (volcanic, sedimentary, metamorphic) follow the **rule of V's** - contacts are dipping planes cut
  by the topography, dip from field readings or fitted to the samples;
* intrusions follow the **intrusion rule** - dykes, sills and plugs as cross-cutting bodies of their own shape;
* faults from the structure layer split the area into blocks, and their **offsets** are solved from the samples;
* young **cover** (alluvium, colluvium) is placed along the DEM drainage;
* rock names are read from free-text descriptions or codes (universal rules, plus your own code table);
* outputs: PNG / PDF map layout, georeferenced PDF, GeoTIFF rasters and a GeoPackage of polygons.

**Section** (`exploregeo section`) - samples the map and the DEM along a line and drafts the section: topography,
units projected down at their apparent dip, cover, and the faults that cross the line.

**Section editor** - one HTML file, no internet and no installation needed:

![Section editor](docs/images/section_editor.jpg)

* draw layers, bodies, lines, faults, drill holes and the topography; curves, node editing, snapping;
* faults cut everything older and **drag the blocks**: slide along the fault, rigid, or rotate on a curved fault;
  the ground moves with the block (fault scarp) or stays at today's surface;
* **Fill** any closed area like a paint bucket, with **200+ rock patterns** in 15 groups (QAPF intrusives,
  porphyries, volcanics, carbonates, skarn, veins, breccias and fault rocks, ultramafics, cover ...), searchable;
* section position (start / end, azimuth, dip of the section plane, CRS) and a caption on the drawing;
* exports: **SVG**, **PNG**, **3D DXF** and **Surpac STR** in real Easting / Northing / RL, **drill holes to Excel**
  (hole ID, collar X Y Z, azimuth, dip, length, logged intervals), and **Send to 3D viewer** (see
  [viewer protocol](docs/viewer-protocol.md));
* light and dark theme; your work is kept in the browser and saved as `.json`;
* **works on phones and tablets** (iPhone / iPad Safari, Android Chrome): tap to draw, double-tap to finish,
  long-press a point to delete it, two fingers to zoom and pan; the tools move to a bar at the bottom and the
  properties open as a sheet. On a phone, use the [online editor](https://herawantomy.github.io/exploregeo/editor.html)
  (Safari: Share > Add to Home Screen) - phones do not run scripts in a local HTML file.

## Install

```bash
pip install "exploregeo[geo] @ git+https://github.com/herawantomy/exploregeo"
```

Python 3.11 - 3.13. The `geo` extra brings rasterio, geopandas and shapely (needed for maps and sections);
`drainage` adds WhiteboxTools for the cover rule (without it a valley-floor rule from the DEM is used).

## Quick start (made-up demo area)

```bash
exploregeo demo exploregeo_demo --open
```

This invents a 4 x 4 km area (DEM, 360 rock samples in an SQLite database, one fault), maps it, drafts an
east-west section and opens it in the editor. Nothing real is involved; the hidden geology is a volcanic -
sedimentary sequence dipping 35 degrees east, a granite plug, a valley with alluvium and a fault.

## Your own data

```bash
# 1. map: database (read-only) + DEM + structures
exploregeo map --db samples.sqlite --layout my_layout.yaml --project P1 --dem dem.tif \
               --structures faults.shp --out p1_map

# 2. section along a line, opened in the editor
exploregeo section --units p1_map/gis/units.tif --dem dem.tif --start 1000 5000 --end 4600 5000 \
                   --dip 35 --dip-direction 90 --structures faults.shp --out p1_section.html --open

# 3. or a blank editor to draw a section by hand
exploregeo editor --out section_editor.html --open
```

* **Database**: SQLite or DuckDB file, or any ODBC source (`--db "odbc:DSN=..."`), always opened read-only. The
  SQL lives in a small **layout** YAML - copy
  [`demo_sqlite.yaml`](src/exploregeo/data/layouts/demo_sqlite.yaml) and change the queries; see
  [database layouts](docs/database-layout.md).
* **Codes**: descriptions are classified by the universal rules; a project code table (`--codes`) maps your
  own lithology codes first.
* **Structures**: line files; lines whose attributes say *contact* or *dyke* are drawn as such, the rest are
  faults.

The same steps are available in Python: `exploregeo.pipeline.run`, `exploregeo.section.section_from_map` and
`exploregeo.section.write_editor`.

## Documentation

* [Section editor guide](docs/section-editor.md)
* [Database layouts](docs/database-layout.md)
* [3D viewer protocol](docs/viewer-protocol.md) - let any 3D viewer receive sections from the editor
* [Changelog](CHANGELOG.md)

## Status

Pre-release (0.x). The map and section engines have automated tests; the editor has been checked by hand in
Chrome (other modern browsers should work). Interfaces may still change before 1.0.

## Licence and citation

MIT - see [LICENSE](LICENSE). Maintainer: Tomy Herawan. If you use Exploregeo in your work, please cite it
(see [CITATION.cff](CITATION.cff)). Exploregeo can also be used as an extension of
[geotoolkit](https://github.com/herawantomy/geotoolkit).
