# Changelog

## 0.2.4 - 2026-12-23

- Editor: File > Reset to the original draft - back to the drafted section and the default view (Undo brings
  your changes back).
- Website: a Reset demo button on each demo view.

## 0.2.3 - 2026-12-23

- A tap or click outside closes whatever is open: File / Export menus, the phone properties sheet, the help box;
  that tap does nothing else (no fill, no drawing). The sheet also has a Close button.

## 0.2.2 - 2026-12-23

- Phones: one finger on empty space (or on anything not selected) pans the view, a tap selects; a fault block
  slides only when the finger starts next to the selected fault, so panning no longer drags blocks by accident.
- Phones: buttons no longer stay highlighted after a tap.

## 0.2.1 - 2026-12-23

- Section editor works on phones and tablets: touch drawing, double-tap, long-press, two-finger pinch zoom and pan,
  bottom tool bar and a properties sheet on narrow screens, and a Finish / Undo point / Cancel bar while drawing.
- Website on GitHub Pages (https://herawantomy.github.io/exploregeo/): demo map, demo section and a blank
  editor, rebuilt from the code on every push (`scripts/build_site.py`, made-up data only).
- The demo closes its SQLite database (Windows could not delete the demo folder).

## 0.2.0 - 2026-12-23

First public release.

### Map
- Automatic lithology map from rock samples, DEM and structures: rule of V's for layered rocks, intrusion rule,
  fault blocks with offsets solved from the samples, cover along the DEM drainage.
- Outputs: PNG / PDF layout, georeferenced PDF, GeoTIFF rasters, GeoPackage polygons, run summary.

### Section
- Draft cross-section from the map and the DEM: topography, units at their apparent dip, cover, faults crossing
  the line; drafted rock reaches 5 km around the section so large fault throws stay filled; the map CRS is kept.

### Section editor (offline HTML)
- Layers, bodies, lines, faults, drill holes, topography; curves, nodes, snapping, undo, autosave.
- Fault engine in the page: shapes are cut along faults and moved point by point (slide on the fault, rigid,
  or rotate on a curved fault); the ground moves with the block or stays at today's surface.
- Fill tool and 202 rock patterns in 15 groups with search; legend order (youngest on top).
- Section position (ends, azimuth, dip, CRS) and caption.
- Exports: SVG, PNG, 3D DXF, Surpac STR, drill holes to Excel, Send to 3D viewer (documented protocol).
- Light and dark theme.

### Command line
- `exploregeo demo | map | section | editor`; synthetic demo area; viewer list from
  `~/.exploregeo/viewers.json` or `--viewers`.
