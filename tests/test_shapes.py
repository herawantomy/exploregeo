"""Shape rules: round-ended dykes, disc-shaped cover, rounded map outline."""

import numpy as np
import pandas as pd

from exploregeo.engine.grid import MapGrid
from exploregeo.engine.model import (
    INTRUSIVE,
    NO_DATA,
    UNIT_INDEX,
    Params,
    cover_mask,
    draw_bodies,
    fit_to_footprint,
    sample_footprint,
)


def _flat(n=200, cell=5.0):
    return MapGrid(0.0, n * cell, cell, np.zeros((n, n)), 32638)


def test_dyke_has_rounded_ends():
    g = _flat()
    unit = INTRUSIVE[0]
    bodies = pd.DataFrame([{"unit": unit, "form": "dyke", "cx": 500.0, "cy": 500.0, "length": 400.0,
                            "width": 40.0, "azimuth": 0.0, "n": 5}])
    out = draw_bodies(g, bodies, np.full(g.shape, NO_DATA, np.uint8))
    X, Y = g.centres()
    body = out == UNIT_INDEX[unit]
    assert body[np.abs(X - 500) < 3][np.abs(Y[np.abs(X - 500) < 3] - 500) < 3].all()     # centre filled
    corner = (np.abs(X - 518) < 3) & (np.abs(Y - 698) < 3)                               # rectangle corner
    assert not body[corner].any()


def test_cover_sample_is_a_disc():
    g = _flat()
    s = pd.DataFrame({"x": [500.0], "y": [500.0], "unit": ["cover"]})
    m = cover_mask(g, s, Params())
    X, Y = g.centres()
    r = np.hypot(X - 500, Y - 500)
    assert m[r < 40].all()
    assert not m[(np.abs(X - 500) > 40) & (np.abs(Y - 500) > 40)].any()                 # no square / diamond tips


def test_footprint_rounds_and_fills():
    g = _flat()
    xs, ys = np.meshgrid(np.arange(200, 801, 50.0), np.arange(200, 801, 50.0))
    s = pd.DataFrame({"x": xs.ravel(), "y": ys.ravel()})
    fp = sample_footprint(g, s, Params(edge_buffer=100))
    X, Y = g.centres()
    assert fp[(np.abs(X - 500) < 300) & (np.abs(Y - 500) < 300)].all()
    assert not fp[(X < 130) & (Y < 130)].any()                                          # rounded corner
    units = np.full(g.shape, NO_DATA, np.uint8)
    units[(np.abs(X - 500) < 250) & (np.abs(Y - 500) < 250)] = 3
    out = fit_to_footprint(units, fp, 4.0)
    assert (out[fp] == 3).all() and (out[~fp] == NO_DATA).all()
