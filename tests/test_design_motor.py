import numpy as np
import pytest

import propdesign as pd
from propdesign import export

AIR = pd.from_density(1.2682)
POINT = dict(V=25.0, rpm=4000.0, thrust=10.33)


@pytest.fixture(scope="module")
def design(polars):
    return pd.design_mil(2, 0.508, 0.0762, pd.DesignPoint(air=AIR, **POINT), polars, cl_design=0.65)


def test_design_meets_target_and_bemt_agrees(design):
    assert np.isclose(design.thrust, POINT["thrust"], rtol=1e-6)
    op = design.rotor.solve(POINT["V"], POINT["rpm"], AIR)
    assert abs(op.T / design.thrust - 1) < 0.02
    assert abs(op.eta - design.efficiency) < 0.005


def test_manufacturable_tip_keeps_loading(design):
    rot = pd.manufacturable(design, air=AIR)
    assert rot.chord[-1] > 0.2 * design.chord.max()
    op = rot.solve(POINT["V"], POINT["rpm"], AIR)
    assert abs(op.T / design.thrust - 1) < 0.03


def test_motor_torque_balance(design):
    motor = pd.DCMotor(kv=145.0, resistance=0.042, no_load_current=1.5)
    pt = pd.Powertrain(design.rotor, motor, pd.Battery(cells=12), AIR)
    p = pt.at_throttle(20.0, 0.7)
    assert np.isclose(p.voltage, 0.7 * 44.4, rtol=1e-6)
    assert np.isclose(motor.kt * (p.current - 1.5), p.torque, rtol=1e-6)
    q = pt.for_thrust(25.0, 10.33)
    assert np.isclose(q.thrust, 10.33, rtol=1e-6)
    assert 0 < q.eta_total < q.eta_prop < 1


def test_quadratic_fit_recovers_exact_coefficients():
    J = np.linspace(0, 1, 30)
    f = export.fit_quadratic(J, 0.1 - 0.05 * J - 0.08 * J**2, 0.005 + 0.004 * J - 0.01 * J**2)
    assert np.allclose(f.CT, [0.1, -0.05, -0.08])
    assert np.allclose(f.CQ, [0.005, 0.004, -0.01])
    assert f.ct_rms < 1e-12


def test_cad_solid_is_valid(design):
    cad = pytest.importorskip("propdesign.cad")
    if cad.cq is None:
        pytest.skip("CadQuery not installed")
    model = cad.build_propeller(pd.manufacturable(design, air=AIR), pd.Airfoil.naca4("4412"))
    info = cad.check_solid(model)
    assert info["valid"] and info["n_solids"] == 1
    assert abs(info["bbox"][1] - 254.0) < 0.5
