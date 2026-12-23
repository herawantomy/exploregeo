"""Rule of V's geometry on a synthetic DEM: E-W valleys cut a N-S striking contact dipping 30 deg east."""

import numpy as np
import pandas as pd
import pytest

from exploregeo.engine.grid import MapGrid
from exploregeo.engine.planes import (
    contact_points,
    fit_plane,
    normal_to_dip,
    plane_normal,
    plane_trace,
    v_shift,
)


def valley_grid(cell=10.0, n=200):
    xs = (np.arange(n) + 0.5) * cell
    X, Y = np.meshgrid(xs, xs[::-1])
    z = 500 + 60 * np.cos(2 * np.pi * Y / 800)          # E-W ridges and valleys, 120 m relief
    return MapGrid(0.0, n * cell, cell, z, 32638)


@pytest.mark.parametrize("dip,ddir", [(30, 90), (60, 225), (85, 270), (10, 0), (90, 120)])
def test_normal_roundtrip(dip, ddir):
    d, a = normal_to_dip(plane_normal(dip, ddir))
    assert d == pytest.approx(dip, abs=1e-6)
    if dip < 90:
        assert a == pytest.approx(ddir, abs=1e-6)
    else:
        assert min(abs(a - ddir), abs(abs(a - ddir) - 180)) < 1e-6   # vertical: either side


def test_trace_makes_vs_and_fit_recovers_plane():
    g = valley_grid()
    centre = (1000.0, 1000.0, 500.0)
    lines = plane_trace(g, 30, 90, centre)
    assert lines
    pts = np.vstack([np.asarray(ln.coords) for ln in lines])
    z = g.sample_z(pts[:, 0], pts[:, 1])
    ok = np.isfinite(z)
    pts, z = pts[ok], z[ok]
    # rule of V's: dipping east, the trace sits farther east (down dip) in valleys than on ridges
    low, high = pts[z < np.percentile(z, 10), 0].mean(), pts[z > np.percentile(z, 90), 0].mean()
    assert low - high == pytest.approx(v_shift(np.percentile(z, 95) - np.percentile(z, 5), 30), rel=0.25)
    rng = np.random.default_rng(1)
    noisy = np.column_stack([pts[:, 0] + rng.normal(0, 3, len(pts)), pts[:, 1], z])
    f = fit_plane(noisy)
    assert f.dip == pytest.approx(30, abs=2)
    assert f.dip_direction == pytest.approx(90, abs=3)
    assert f.reliable


def test_collinear_points_are_not_reliable():
    p = np.column_stack([np.linspace(0, 1000, 20), np.linspace(0, 10, 20), np.full(20, 500.0)])
    assert not fit_plane(p).reliable


def test_v_shift():
    assert v_shift(100, 45) == pytest.approx(100)
    assert v_shift(100, 85) < 10


def test_contact_points_between_units():
    g = valley_grid()
    xs, ys = np.meshgrid(np.arange(50, 2000, 100.0), np.arange(50, 2000, 100.0))
    s = pd.DataFrame({"x": xs.ravel(), "y": ys.ravel()})
    s["unit"] = np.where(s["x"] < 1000, "sedimentary", "metamorphic")
    cp = contact_points(s, g, ["sedimentary", "metamorphic"], max_edge=150)
    assert len(cp) > 0
    assert cp["x"].between(940, 1060).all()
    assert set(cp["pair"]) == {"metamorphic | sedimentary"}


def test_patch_of_contact_points_is_not_a_contact():
    from exploregeo.engine.planes import fit_contacts

    g = valley_grid()
    rng = np.random.default_rng(3)
    xy = rng.uniform(400, 1600, (200, 2))                 # interleaved units: contacts everywhere in a patch
    cp = pd.DataFrame({"x": xy[:, 0], "y": xy[:, 1], "z": g.sample_z(xy[:, 0], xy[:, 1]), "pair": "a | b"})
    f = fit_contacts(cp, link=400)
    assert not f["reliable"].any()


def test_synthetic_contact_points_fit_end_to_end():
    from exploregeo.engine.planes import fit_contacts

    g = valley_grid(cell=10.0)
    lines = plane_trace(g, 30, 90, (1000.0, 1000.0, 500.0))
    pts = np.vstack([np.asarray(ln.coords) for ln in lines])[::3]
    cp = pd.DataFrame({"x": pts[:, 0], "y": pts[:, 1], "z": g.sample_z(pts[:, 0], pts[:, 1]),
                       "slope": 5.0, "pair": "a | b"}).dropna()
    f = fit_contacts(cp, link=400).iloc[0]
    assert f["reliable"] and abs(f["dip"] - 30) < 3
