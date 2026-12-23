"""Section draft from a unit raster + DEM, and the editor file."""

import json
import math

import numpy as np
import pytest

from exploregeo.core import UNITS
from exploregeo.section import apparent_dip, section_from_map, write_editor

rasterio = pytest.importorskip("rasterio")


def test_apparent_dip():
    assert apparent_dip(60, 90, 90) == pytest.approx((60.0, 1))           # section along dip direction
    assert apparent_dip(60, 270, 90)[1] == -1                              # dips towards the start
    app, s = apparent_dip(60, 0, 90)                                       # section along strike
    assert app == 90.0 and s == 0
    app, _ = apparent_dip(60, 135, 90)
    assert app == pytest.approx(math.degrees(math.atan(math.tan(math.radians(60)) * math.cos(math.radians(45)))))


def _raster(path, arr, nodata=None):
    from rasterio.transform import from_origin

    with rasterio.open(path, "w", driver="GTiff", height=arr.shape[0], width=arr.shape[1], count=1,
                       dtype=arr.dtype, crs="EPSG:32638", transform=from_origin(0, 1000, 10, 10),
                       nodata=nodata) as r:
        r.write(arr, 1)


def test_section_from_map(tmp_path):
    idx = {u.key: i for i, u in enumerate(UNITS)}
    units = np.full((100, 100), idx["felsic_volcanic"], np.uint8)
    units[:, 50:] = idx["mafic_volcanic"]
    units[:, 70:73] = idx["cover"]                                         # a valley floor on the mafic unit
    dem = np.tile(np.linspace(500, 600, 100), (100, 1)).astype("float32")
    _raster(tmp_path / "u.tif", units, 255)
    _raster(tmp_path / "d.tif", dem)
    doc = section_from_map(tmp_path / "u.tif", tmp_path / "d.tif", (5, 500), (995, 500), dip=60,
                           dip_direction=90, depth=200)
    bodies = [o for o in doc["objects"] if o["kind"] == "body"]
    names = [o["unit"] for o in bodies]
    assert names.count("felsic_volcanic") == 1 and names.count("mafic_volcanic") == 1   # bedrock runs under cover
    assert "cover" in names and names[-1] == "cover"                       # cover drawn last
    felsic = next(o for o in bodies if o["unit"] == "felsic_volcanic")
    xs = [p[0] for p in felsic["pts"]]
    assert max(xs) > 495 + 100                                             # contact leans east at depth (dip 60 E)
    assert any(o["kind"] == "surface" for o in doc["objects"])
    assert doc["frame"]["z0"] == pytest.approx(500 - 200, abs=2)
    out = write_editor(doc, tmp_path / "s.html")
    html = out.read_text(encoding="utf-8")
    assert "/*__INIT_DOC__*/" not in html
    start = html.index("const INIT_DOC = ") + len("const INIT_DOC = ")
    loaded = json.loads(html[start:html.index(";\n", start)])
    assert loaded["title"] == doc["title"]


def test_blank_editor(tmp_path):
    html = write_editor(None, tmp_path / "blank.html").read_text(encoding="utf-8")
    assert "const INIT_DOC = null;" in html
