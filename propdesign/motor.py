"""Brushless DC motor + propeller operating points.

The motor follows the standard three-constant model

    V_in = i R + Ke omega,     Q_shaft = Kt (i - i0),     Kt = Ke = 60 / (2 pi KV),

with the ESC treated as an ideal voltage chopper (V_in = throttle * V_battery).
This is the same model used by the propulsion block of the companion
UAV 6-DOF simulator, so operating points computed here carry over directly.
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from .atmosphere import Air
from .bemt import Rotor


@dataclass(frozen=True)
class DCMotor:
    kv: float                 # speed constant [rpm/V]
    resistance: float         # winding + ESC resistance [ohm]
    no_load_current: float    # [A]
    name: str = ""

    @property
    def kt(self) -> float:
        """Torque constant [N m/A], equal to the back-EMF constant [V s/rad]."""
        return 60.0 / (2.0 * np.pi * self.kv)

    def current(self, torque):
        return torque / self.kt + self.no_load_current

    def voltage(self, omega, current):
        return current * self.resistance + self.kt * omega


@dataclass(frozen=True)
class Battery:
    cells: int
    cell_voltage: float = 3.7      # nominal [V]
    capacity: float = 10.0         # [Ah]
    usable_fraction: float = 0.8

    @property
    def voltage(self) -> float:
        return self.cells * self.cell_voltage

    @property
    def energy(self) -> float:
        """Usable energy [J]."""
        return self.voltage * self.capacity * 3600.0 * self.usable_fraction


@dataclass
class PowertrainPoint:
    V: float
    rpm: float
    thrust: float
    torque: float
    current: float
    voltage: float
    throttle: float

    @property
    def omega(self):
        return self.rpm * np.pi / 30.0

    @property
    def shaft_power(self):
        return self.torque * self.omega

    @property
    def electrical_power(self):
        return self.voltage * self.current

    @property
    def eta_prop(self):
        return self.thrust * self.V / self.shaft_power if self.shaft_power > 0 else np.nan

    @property
    def eta_motor(self):
        return self.shaft_power / self.electrical_power

    @property
    def eta_total(self):
        return self.thrust * self.V / self.electrical_power


class Powertrain:
    def __init__(self, rotor: Rotor, motor: DCMotor, battery: Battery, air: Air = Air()):
        self.rotor, self.motor, self.battery, self.air = rotor, motor, battery, air

    def _point(self, V, omega, op=None):
        rpm = omega * 30.0 / np.pi
        op = op or self.rotor.solve(V, rpm, self.air)
        i = self.motor.current(op.Q)
        v = self.motor.voltage(omega, i)
        return PowertrainPoint(V=V, rpm=rpm, thrust=op.T, torque=op.Q, current=i,
                               voltage=v, throttle=v / self.battery.voltage)

    def at_throttle(self, V: float, throttle: float) -> PowertrainPoint:
        """Steady operating point where motor torque balances propeller torque."""
        v_in = throttle * self.battery.voltage
        m = self.motor

        def torque_balance(omega):
            i = (v_in - m.kt * omega) / m.resistance
            q_motor = m.kt * (i - m.no_load_current)
            return q_motor - self.rotor.solve(V, omega * 30.0 / np.pi, self.air).Q

        # no-load speed; above it the motor regenerates, which the model allows
        w0 = (v_in - m.no_load_current * m.resistance) / m.kt
        lo, hi = 0.05 * w0, w0
        while torque_balance(hi) > 0.0 and hi < 4.0 * w0:
            hi *= 1.25
        omega = brentq(torque_balance, lo, hi, xtol=1e-6)
        return self._point(V, omega)

    def for_thrust(self, V: float, thrust: float, rpm_bounds=(500.0, 30000.0)) -> PowertrainPoint:
        """Operating point that delivers `thrust` at speed V (throttle may exceed 1)."""
        lo, hi = (b * np.pi / 30.0 for b in rpm_bounds)
        f = lambda w: self.rotor.solve(V, w * 30.0 / np.pi, self.air).T - thrust
        omega = brentq(f, lo, hi, xtol=1e-6)
        return self._point(V, omega)

    def endurance(self, point: PowertrainPoint) -> float:
        """Flight time [s] on the usable battery energy at this operating point."""
        return self.battery.energy / point.electrical_power
