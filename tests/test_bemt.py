import numpy as np

import propdesign as pd

AIR = pd.isa(0.0)


def test_static_point_converges_and_is_physical(apc10x7):
    op = apc10x7.solve(0.0, 5000.0, AIR)
    assert op.all_converged
    assert 0.08 < op.CT < 0.13
    assert 0.3 < op.figure_of_merit < 0.8


def test_efficiency_below_ideal_momentum_limit(apc10x7):
    for J in (0.3, 0.5, 0.65):
        op = apc10x7.solve(J * 5000 / 60 * apc10x7.diameter, 5000.0, AIR)
        Tc = 2 * op.T / (AIR.rho * op.V**2 * np.pi * apc10x7.radius**2)
        assert op.eta < 2.0 / (1.0 + np.sqrt(1.0 + Tc))


def test_thrust_falls_with_advance_ratio(apc10x7):
    m = apc10x7.sweep(np.linspace(0.1, 0.8, 8), 6000.0, AIR)
    assert np.all(np.diff(m.CT) < 0)


def test_against_uiuc_6000rpm(apc10x7):
    d = np.loadtxt(pd.DATA / "uiuc" / "apce_10x7_pg0816_6015.txt", skiprows=1)
    m = apc10x7.sweep(d[:, 0], 6015.0, pd.isa(220.0))
    rms = np.sqrt(np.mean((m.CT - d[:, 1]) ** 2)) / d[:, 1].max()
    assert rms < 0.12
    assert abs(np.nanmax(m.eta) - d[:, 3].max()) < 0.03


def test_coefficient_definitions(apc10x7):
    op = apc10x7.solve(10.0, 6000.0, AIR)
    assert np.isclose(op.CP, 2 * np.pi * op.CQ)
    assert np.isclose(op.eta, op.J * op.CT / op.CP)
