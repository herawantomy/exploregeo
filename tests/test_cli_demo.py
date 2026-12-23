"""Command line, 3D-viewer settings in the editor page, and the made-up demo area end to end."""

import json

import pytest

from exploregeo.cli import main
from exploregeo.section import default_viewers, write_editor


def _viewers_in(html: str) -> list:
    start = html.index("const VIEWERS_BUILTIN = ") + len("const VIEWERS_BUILTIN = ")
    return json.loads(html[start:html.index(";\n", start)])


def test_editor_viewers_written(tmp_path):
    vs = [{"name": "My viewer", "url": "http://127.0.0.1:9000"}]
    html = write_editor(None, tmp_path / "e.html", viewers=vs).read_text(encoding="utf-8")
    assert _viewers_in(html) == vs
    assert "/*__VIEWERS__*/" not in html


def test_default_viewers_from_file(tmp_path, monkeypatch):
    f = tmp_path / "viewers.json"
    f.write_text(json.dumps([{"name": "A", "url": "http://127.0.0.1:9001/"}, {"name": "no url"}]), encoding="utf-8")
    monkeypatch.setenv("EXPLOREGEO_VIEWERS", str(f))
    assert default_viewers() == [{"name": "A", "url": "http://127.0.0.1:9001"}]
    monkeypatch.setenv("EXPLOREGEO_VIEWERS", str(tmp_path / "missing.json"))
    assert default_viewers() == []


def test_cli_editor(tmp_path):
    out = tmp_path / "blank.html"
    assert main(["editor", "--out", str(out)]) == 0
    assert "const INIT_DOC = null;" in out.read_text(encoding="utf-8")


def test_cli_version(capsys):
    with pytest.raises(SystemExit) as e:
        main(["--version"])
    assert e.value.code == 0 and "exploregeo" in capsys.readouterr().out


def test_demo_end_to_end(tmp_path):
    pytest.importorskip("rasterio")
    pytest.importorskip("geopandas")
    from exploregeo.demo import run_demo

    s = run_demo(tmp_path)
    assert s["samples_used"] == 360 and not s["unclassified_codes"]
    assert {"felsic_volcanic", "intermediate_volcanic", "mafic_volcanic", "felsic_intrusive", "cover"} <= set(s["by_unit"])
    html = (tmp_path / "demo_section.html").read_text(encoding="utf-8")
    start = html.index("const INIT_DOC = ") + len("const INIT_DOC = ")
    doc = json.loads(html[start:html.index(";\n", start)])
    assert doc["line"]["epsg"] == 32632
    assert [o["name"] for o in doc["objects"] if o["kind"] == "fault"] == ["F1"]       # the fault crosses the line
    assert any(o["kind"] == "body" for o in doc["objects"])
    assert _viewers_in(html) == []                                        # no viewer addresses in shared files
