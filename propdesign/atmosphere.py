"""Air properties used by the rotor and motor models."""

from dataclasses import dataclass

import numpy as np

R_AIR = 287.053        # specific gas constant of dry air [J/(kg K)]
GAMMA = 1.4            # ratio of specific heats [-]
G0 = 9.80665           # standard gravity [m/s^2]


@dataclass(frozen=True)
class Air:
    """Density, dynamic viscosity and speed of sound of the free stream."""

    rho: float = 1.225      # density [kg/m^3]
    mu: float = 1.7894e-5   # dynamic viscosity [Pa s]
    a: float = 340.294      # speed of sound [m/s]

    @property
    def nu(self) -> float:
        """Kinematic viscosity [m^2/s]."""
        return self.mu / self.rho


def sutherland(T: float) -> float:
    """Dynamic viscosity of air from Sutherland's law [Pa s]."""
    return 1.458e-6 * T ** 1.5 / (T + 110.4)


def isa(h: float = 0.0, dT: float = 0.0) -> Air:
    """International Standard Atmosphere in the troposphere (h < 11 km).

    Parameters
    ----------
    h : geopotential altitude [m]
    dT : temperature offset from ISA [K]
    """
    if not 0.0 <= h < 11000.0:
        raise ValueError("isa() covers the troposphere only (0 <= h < 11 km)")
    T_isa = 288.15 - 0.0065 * h
    p = 101325.0 * (T_isa / 288.15) ** (G0 / (0.0065 * R_AIR))
    T = T_isa + dT
    return Air(rho=p / (R_AIR * T), mu=sutherland(T), a=float(np.sqrt(GAMMA * R_AIR * T)))


def from_density(rho: float, T: float = 288.15) -> Air:
    """Air at a prescribed density, with viscosity and sound speed taken at T."""
    return Air(rho=rho, mu=sutherland(T), a=float(np.sqrt(GAMMA * R_AIR * T)))
