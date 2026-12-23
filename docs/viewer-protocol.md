# 3D viewer protocol

The section editor can send a finished section to any 3D viewer that runs a small local web service. The viewer
then shows the section as a panel at its real position: rock units as filled faces, contacts and faults as
lines. This page is everything a viewer needs to implement.

## Telling the editor where the viewers are

* `exploregeo editor --viewers viewers.json` (or `section --viewers`) writes the list into the page, or
* put the list in `~/.exploregeo/viewers.json` (or a file named by the `EXPLOREGEO_VIEWERS` environment
  variable) and every page you write gets it, or
* add a viewer in the editor: **Export > 3D viewers...** (kept in that browser).

```json
[{"name": "My 3D viewer", "url": "http://127.0.0.1:8542"}]
```

**Export > Send to 3D viewer** asks each viewer `GET /api/sections`; the ones that answer are open. With one open
viewer the section goes there; with several, the editor asks which.

## Endpoints

| Method | Path | Body / answer |
|---|---|---|
| `GET` | `/api/sections` | `{"folder": "...", "sections": [<section>, ...]}` |
| `POST` | `/api/section` | a `<section>` (JSON). Answer `{"ok": true, "replaced": false}`; the same `id` replaces the earlier copy |
| `POST` | `/api/section/delete?id=<id>` | remove a section (a viewer may archive instead of delete) |

The editor runs on another origin (or as a file), so the service must answer CORS: allow the request's
`Origin` (`null`, `http://localhost:*`, `http://127.0.0.1:*`), methods `GET, POST, OPTIONS`, header
`Content-Type`, and reply `204` to `OPTIONS`. Bind to `127.0.0.1` unless you mean to share it.

## Section JSON

```jsonc
{
  "id": "sec_1000_5000_4600_5000",
  "title": "Section A - A'",
  "caption": "Section 1 000 E 5 000 N to 4 600 E 5 000 N - azimuth 090 - dip 90 (vertical)",
  "line": {"a": [1000, 5000], "b": [4600, 5000], "azimuth": 90, "dip": 90, "toward": "r", "rl": null,
           "crs": "WGS 84 / UTM zone 32N", "epsg": 32632},
  "frame": {"x0": 0, "x1": 3600, "z0": 250, "z1": 810},
  "sent": "2026-12-23T10:00:00Z",
  "shapes": [
    {"layer": "BODY_ANDESITE", "name": "Andesite", "color": "#c2e699", "closed": true,
     "pts": [[x, z], ...],               // section coordinates: metres from the start, RL
     "p3":  [[E, N, RL], ...]}            // the same points in real coordinates
  ]
}
```

* `layer` starts with `BODY_`, `FILL_`, `CONTACT_`, `LINE_`, `FAULT_`, `HOLE_`, `TOPOGRAPHY`, `SECTION_FRAME`
  or `SECTION_LINE`.
* `closed` shapes are simple polygons (cut cleanly along faults); draw them as filled faces. Triangulate them in
  section coordinates (`pts`) and use the matching `p3` vertices - the polygon is planar in the section plane.
* Everything is already cut by the faults, the ground and the section window, exactly as drawn in the editor.
