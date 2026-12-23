# Section editor

`exploregeo section ... --open` or `exploregeo editor --open` writes one HTML file and opens it. It works offline
in any modern browser; your work is kept in that browser and can be saved as `.json` (File > Save).

## Tools

| Group | Tools |
|---|---|
| Select & view | Select (V), Crop (C) |
| Ground | Topo (T), Orig. topo (ground stays at today's surface instead of moving with fault blocks) |
| Rock | Layer (L), Body (B), Line (K), Fill (G) |
| Structure & data | Fault (F), Hole (H) |
| Selected object | Below (copy a layer lower), Copy (Ctrl+D), Up / Down (draw order), Delete |

Press-and-drag draws freehand; double-click or Enter finishes; points snap to other lines (Alt = no snap).
While drawing, a bar offers **Finish**, **Undo point** and **Cancel**.

## Phones and tablets

| Mouse | Touch |
|---|---|
| click | tap |
| double-click | double-tap |
| right-click (delete a point, finish a line) | long-press |
| Ctrl + wheel (zoom) | pinch with two fingers |
| scroll | drag one finger on empty space, or two fingers |
| drag a fault block | start the drag next to the selected fault |

On a narrow screen the tools sit in a bar at the bottom and the right-hand panel opens as a sheet (the panel button in the header; Fill opens it by itself and closes it when you pick a pattern). Open the page from a web address: phone browsers do not run scripts in a local HTML file.

## Faults

A fault cuts everything drawn before it. Set the type and throw, or select the fault and **drag either side**.
Block motion: *stay on the fault* (default; on a curved fault every column keeps its base on the fault), *rigid
slide* (a curved fault opens a gap, filled with the dragged rock) or *rotate on the curve*.

## Patterns and legend

Fill (G) and the pattern palette offer 202 rock patterns in 15 groups with a search box. Dark rocks get a light
motif. The legend order is set in the Section panel (youngest on top).

## Section position and exports

With nothing selected, the Section panel holds the window, vertical exaggeration and the **section position**:
start / end Easting and Northing, azimuth, dip of the section plane and its direction, the RL the line lies at
and the coordinate system. The caption under the drawing shows them.

| Export | Content |
|---|---|
| SVG, PNG | the drawing |
| DXF (3D) | AutoCAD R12 3D polylines, one layer per unit / fault / contact, real E N RL |
| STR | Surpac string file: Y = Northing, X = Easting, Z = RL, one string number per layer |
| Drill holes (Excel) | Collars (hole ID, X, Y, Z, azimuth, dip, length, section, CRS, EPSG) and Intervals |
| Send to 3D viewer | see [viewer protocol](viewer-protocol.md) |

Everything is exported as drawn: after the faults, cut by the ground and the section window.
