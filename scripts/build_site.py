"""Build the GitHub Pages site: landing page, blank editor, demo section and demo map (all from the made-up area).

    python scripts/build_site.py _site
"""

from __future__ import annotations

import shutil
import sys
import tempfile
from pathlib import Path

from PIL import Image, ImageDraw

from exploregeo import __version__
from exploregeo.demo import run_demo
from exploregeo.section import write_editor

HERE = Path(__file__).resolve().parent.parent / "site"


def _icon(path: Path, size: int = 180) -> None:
    """Home-screen icon: three wavy strata on the Exploregeo blue."""
    im = Image.new("RGB", (size, size), "#1d5fa0")
    d = ImageDraw.Draw(im)
    for i in range(size):                                         # soft diagonal gradient
        d.line([(i, 0), (0, i)], fill=(47 - i // 12, 134 - i // 6, 212 - i // 5))
        d.line([(size - 1, i), (i, size - 1)], fill=(29, 95, 160))
    import math

    for k, y0 in enumerate((0.33, 0.5, 0.67)):
        pts = [(x, size * y0 + size * 0.05 * math.sin(x / size * 2 * math.pi * 1.5 + k)) for x in range(int(size * 0.14), int(size * 0.87))]
        d.line(pts, fill="white", width=max(3, size // 22), joint="curve")
    im.save(path)


def build(out: str | Path) -> Path:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        s = run_demo(tmp)
        shutil.copy(s["section_html"], out / "demo.html")
        im = Image.open(s["outputs"]["png"]).convert("RGB")
        im.thumbnail((1800, 1800))
        im.save(out / "demo_map.png", optimize=True)
    write_editor(None, out / "editor.html", viewers=[])
    (out / "index.html").write_text((HERE / "index.html").read_text(encoding="utf-8").replace("__VERSION__", f"v{__version__}"),
                                    encoding="utf-8")
    _icon(out / "icon-180.png")
    (out / ".nojekyll").write_text("", encoding="utf-8")
    return out


if __name__ == "__main__":
    print(build(sys.argv[1] if len(sys.argv) > 1 else "_site"))
