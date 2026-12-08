import numpy as np

import propdesign as pd


def test_naca4412_geometry():
    af = pd.Airfoil.naca4("4412")
    assert abs(af.thickness - 0.12) < 2e-3
    (xu, yu), (xl, yl) = af.surfaces()
    camber = 0.5 * (np.interp(0.4, xu, yu) + np.interp(0.4, xl, yl))
    assert abs(camber - 0.04) < 2e-3
    assert af.resampled(30).x.size == 59


def test_polar_file_roundtrip(tmp_path, polars):
    p = polars.polars[3]
    q = pd.Polar.load(p.save(tmp_path / "p.dat"))
    assert q.re == p.re
    assert np.allclose(q.cl, p.cl, atol=1e-5)


def test_extrapolation_covers_full_circle_and_is_continuous(polars):
    for p in polars.polars:
        assert p.alpha[0] <= -179.0 and p.alpha[-1] >= 179.0
        lo, hi = p.stall
        for a in (lo, hi):
            i = int(np.argmin(np.abs(p.alpha - a)))
            assert abs(p.cl[i + 1] - p.cl[i]) < 0.35
            assert abs(p.cd[i + 1] - p.cd[i]) < 0.15
        assert np.all(p.cd > 0)


def test_reynolds_interpolation_hits_tabulated_polars(polars):
    for p in polars.polars:
        cl, cd = polars.evaluate(4.0, p.re)
        assert np.isclose(cl, np.interp(4.0, p.alpha, p.cl))
        assert np.isclose(cd, np.interp(4.0, p.alpha, p.cd))


def test_alpha_for_cl_inverts_lift_curve(polars):
    re = 2e5
    a = polars.alpha_for_cl(0.7, re)
    cl, _ = polars.evaluate(a, re)
    assert abs(cl - 0.7) < 1e-3
