"""Minimum induced loss propeller design (Adkins & Liebeck, 1994).

For a given flight speed, shaft speed and either thrust or shaft power, the
method returns the chord and pitch distributions that minimise the combined
induced and profile losses: the Betz condition, with Prandtl's tip-loss
factor and the section drag-to-lift ratio taken into account. Unlike the
earlier light-loading methods it remains accurate at the high disk loadings
of static-thrust-dominated UAV propellers.

Reference
---------
C. N. Adkins and R. H. Liebeck, "Design of optimum propellers", Journal of
Propulsion and Power 10 (5) (1994) 676-682.
"""

from dataclasses import dataclass, field

import numpy as np

from .atmosphere import Air
from .bemt import Rotor
from .polar import PolarSet


@dataclass
class DesignPoint:
    V: float                      # flight speed [m/s]
    rpm: float                    # shaft speed [rev/min]
    thrust: float = None          # required thrust [N]  (give thrust or power)
    power: float = None           # available shaft power [W]
    air: Air = field(default_factory=Air)

    def __post_init__(self):
        if (self.thrust is None) == (self.power is None):
            raise ValueError("specify exactly one of thrust or power")
        if self.V <= 0.0:
            raise ValueError("the design point needs forward speed (V > 0)")


@dataclass
class DesignResult:
    rotor: Rotor
    xi: np.ndarray
    chord: np.ndarray             # [m]
    beta: np.ndarray              # [deg]
    alpha: np.ndarray             # design angle of attack [deg]
    cl: np.ndarray
    re: np.ndarray
    phi: np.ndarray               # inflow angle [deg]
    W: np.ndarray                 # resultant velocity at the section [m/s]
    mach: np.ndarray
    zeta: float                   # displacement velocity ratio v'/V
    thrust: float                 # [N]
    power: float                  # [W]
    efficiency: float
    iterations: int

    def summary(self) -> str:
        return (f"zeta = {self.zeta:.4f}, T = {self.thrust:.3f} N, P = {self.power:.1f} W, "
                f"eta = {self.efficiency:.4f}, {self.iterations} iterations, "
                f"Re {self.re[1:-1].min():.3g}-{self.re.max():.3g}")


def design_mil(n_blades: int, diameter: float, hub_diameter: float, point: DesignPoint,
               polars: PolarSet, cl_design=0.7, n_stations: int = 41,
               mach_correction: bool = True, tol: float = 1e-10, max_iter: int = 200,
               name: str = "MIL design") -> DesignResult:
    """Adkins-Liebeck minimum induced loss design.

    Parameters
    ----------
    cl_design : design lift coefficient, either a constant or a function of
        xi = r/R. Choosing it below the maximum lift-to-drag value keeps a
        stall margin for the low-advance-ratio take-off and climb conditions.
    mach_correction : size the section incidence for the compressible lift
        (Prandtl-Glauert), consistent with the Rotor analysis model.
    """
    B = n_blades
    R = diameter / 2.0
    air = point.air
    V = point.V
    omega = point.rpm * np.pi / 30.0
    lam = V / (omega * R)

    s = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, n_stations)))
    xi = hub_diameter / diameter + (1.0 - hub_diameter / diameter) * s
    cl = np.broadcast_to(cl_design(xi) if callable(cl_design) else cl_design, xi.shape).astype(float)

    zeta = 0.0
    W = None
    for it in range(1, max_iter + 1):
        phi_t = np.arctan(lam * (1.0 + zeta / 2.0))
        f = B / 2.0 * (1.0 - xi) / np.sin(phi_t)
        F = 2.0 / np.pi * np.arccos(np.exp(-f))
        phi = np.arctan(np.tan(phi_t) / xi)
        x = xi / lam
        G = F * x * np.cos(phi) * np.sin(phi)
        Wc = 4.0 * np.pi * lam * G * V * R * zeta / (cl * B)
        re = np.maximum(air.rho * Wc / air.mu, 1.0)
        W = V / np.sin(phi) if W is None else W
        mach = W / air.a
        cl_2d = cl * np.sqrt(1.0 - np.minimum(mach, 0.7) ** 2) if mach_correction else cl
        alpha = polars.alpha_for_cl(cl_2d, re)
        _, cd = polars.evaluate(alpha, re)
        eps = cd / cl
        tphi = np.tan(phi)

        dI1 = 4.0 * xi * G * (1.0 - eps * tphi)
        dI2 = lam * (dI1 / (2.0 * xi)) * (1.0 + eps / tphi) * np.sin(phi) * np.cos(phi)
        dJ1 = 4.0 * xi * G * (1.0 + eps / tphi)
        dJ2 = (dJ1 / 2.0) * (1.0 - eps * tphi) * np.cos(phi) ** 2
        I1, I2, J1, J2 = (np.trapezoid(d, xi) for d in (dI1, dI2, dJ1, dJ2))

        if point.thrust is not None:
            Tc = 2.0 * point.thrust / (air.rho * V**2 * np.pi * R**2)
            disc = (I1 / (2.0 * I2)) ** 2 - Tc / I2
            if disc < 0.0:
                raise ValueError("thrust requirement exceeds what this rotor can deliver "
                                 "at the design point; raise rpm or diameter")
            zeta_new = I1 / (2.0 * I2) - np.sqrt(disc)
            Pc = J1 * zeta_new + J2 * zeta_new**2
        else:
            Pc = 2.0 * point.power / (air.rho * V**3 * np.pi * R**2)
            zeta_new = -J1 / (2.0 * J2) + np.sqrt((J1 / (2.0 * J2)) ** 2 + Pc / J2)
            Tc = I1 * zeta_new - I2 * zeta_new**2
        a = zeta / 2.0 * np.cos(phi) ** 2 * (1.0 - eps * tphi)
        W = V * (1.0 + a) / np.sin(phi)
        converged = abs(zeta_new - zeta) < tol
        zeta = zeta_new
        if converged:
            break
    else:
        raise RuntimeError("Adkins-Liebeck iteration did not converge")

    chord = Wc / W
    beta = alpha + np.degrees(phi)

    q = 0.5 * air.rho * V**2 * np.pi * R**2
    thrust, power = Tc * q, Pc * q * V
    rotor = Rotor(n_blades=B, radius=R, hub_radius=xi[0] * R, r=xi * R, chord=chord,
                  twist=beta, polars=polars, name=name, mach_correction=mach_correction)
    return DesignResult(rotor=rotor, xi=xi, chord=chord, beta=beta, alpha=alpha, cl=cl,
                        re=air.rho * W * chord / air.mu, phi=np.degrees(phi), W=W, mach=W / air.a,
                        zeta=float(zeta), thrust=float(thrust),
                        power=float(power), efficiency=float(Tc / Pc), iterations=it)


def manufacturable(design: DesignResult, tip_chord_ratio: float = 0.25,
                   blend_start: float = 0.6, air: Air = None, name: str = None) -> Rotor:
    """Rotor with a finite tip chord, ready for CAD and re-analysis.

    The optimum chord falls to zero at the tip, which cannot be built. Outboard
    of `blend_start` the chord is raised smoothly towards a floor of
    `tip_chord_ratio` times the maximum chord,

        c = sqrt(c_opt^2 + (w(xi) c_floor)^2),   w = smoothstep(blend_start -> 1),

    and those sections are re-twisted so that each carries its optimum lift
    c*cl unchanged: cl = cl_opt c_opt / c. The circulation distribution, and
    with it the minimum-induced-loss character of the design, is preserved;
    only the profile drag of the wider tip is added.
    """
    r0 = design.rotor
    air = air or Air()
    xi, c = design.xi, design.chord
    t = np.clip((xi - blend_start) / (1.0 - blend_start), 0.0, 1.0)
    w = t * t * (3.0 - 2.0 * t)
    c_new = np.sqrt(c**2 + (w * tip_chord_ratio * c.max()) ** 2)

    cl_new = design.cl * c / c_new
    re_new = air.rho * design.W * c_new / air.mu
    cl_2d = cl_new * np.sqrt(1.0 - np.minimum(design.mach, 0.7) ** 2) \
        if r0.mach_correction else cl_new
    alpha_new = r0.polars.alpha_for_cl(cl_2d, re_new)
    beta_new = np.where(w > 0, design.phi + alpha_new, design.beta)
    return Rotor(n_blades=r0.n_blades, radius=r0.radius, hub_radius=r0.hub_radius,
                 r=r0.r.copy(), chord=c_new, twist=beta_new, polars=r0.polars,
                 name=name or r0.name, tip_loss=r0.tip_loss, hub_loss=r0.hub_loss,
                 mach_correction=r0.mach_correction, n_elements=r0.n_elements)
