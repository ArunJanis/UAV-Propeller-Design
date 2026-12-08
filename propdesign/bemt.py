"""Blade element momentum theory for propellers.

The induction factors are eliminated in favour of the inflow angle phi, as in
Ning (2014). Multiplying Ning's propeller residual by sin(phi) gives

    R(phi) = sin^2 phi - lam sin phi cos phi - sigma'/(4F) (cn + lam ct),

with lam = V/(Omega r), sigma' = B c/(2 pi r), cn and ct the normal and
tangential force coefficients, and F the Prandtl tip/hub loss factor. R is
negative as phi -> 0+ (the section sits at its geometric pitch and produces
thrust) and positive at phi = pi/2, so a root is always bracketed in (0, pi/2].
The bracket holds at static thrust too (V = 0), where the classical
axial-induction iteration breaks down. Every blade element is solved at once
with a vectorised Illinois (modified regula falsi) iteration.

References
----------
S. A. Ning, "A simple solution method for the blade element momentum
equations with guaranteed convergence", Wind Energy 17 (2014) 1327-1345.
"""

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

from .atmosphere import Air
from .polar import PolarSet

EPS = 1e-6


@dataclass
class Rotor:
    """Fixed-pitch rotor geometry with its section aerodynamics.

    Geometry is given at arbitrary radial stations and interpolated (PCHIP)
    onto the blade elements used for the integration.
    """

    n_blades: int
    radius: float                 # tip radius R [m]
    hub_radius: float             # inboard end of the lifting blade [m]
    r: np.ndarray                 # definition stations [m]
    chord: np.ndarray             # [m]
    twist: np.ndarray             # pitch angle to the plane of rotation [deg]
    polars: PolarSet
    name: str = "rotor"
    tip_loss: bool = True
    hub_loss: bool = False        # off: a spinner closes the root, as on most UAV props
    mach_correction: bool = True  # Prandtl-Glauert factor on section lift
    n_elements: int = 40

    def __post_init__(self):
        self.r = np.asarray(self.r, float)
        self.chord = np.asarray(self.chord, float)
        self.twist = np.asarray(self.twist, float)
        self._build_elements()

    # ------------------------------------------------------------ geometry
    @property
    def diameter(self) -> float:
        return 2.0 * self.radius

    def _build_elements(self):
        # cosine spacing clusters elements at the hub and tip, where loads vary fastest
        s = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, self.n_elements + 1)))
        edges = self.hub_radius + (self.radius - self.hub_radius) * s
        self.r_el = 0.5 * (edges[1:] + edges[:-1])
        self.dr_el = np.diff(edges)
        self.c_el = PchipInterpolator(self.r, self.chord, extrapolate=True)(self.r_el)
        self.beta_el = PchipInterpolator(self.r, self.twist, extrapolate=True)(self.r_el)

    @classmethod
    def from_uiuc(cls, geom_file, diameter: float, polars: PolarSet, n_blades: int = 2,
                  hub_radius_ratio: float = None, **kwargs) -> "Rotor":
        """Rotor from a UIUC propeller-database geometry file (r/R, c/R, beta)."""
        d = np.loadtxt(geom_file, skiprows=1)
        R = diameter / 2.0
        hub = d[0, 0] if hub_radius_ratio is None else hub_radius_ratio
        name = kwargs.pop("name", Path(geom_file).stem.replace("_geom", ""))
        return cls(n_blades=n_blades, radius=R, hub_radius=hub * R, r=d[:, 0] * R,
                   chord=d[:, 1] * R, twist=d[:, 2], polars=polars, name=name, **kwargs)

    def solidity(self) -> float:
        """Thrust-weighted solidity  B * integral(c r^2 dr) / (pi R^4)."""
        return float(self.n_blades * np.sum(self.c_el * self.r_el**2 * self.dr_el)
                     / (np.pi * self.radius**4) * 3.0)

    def pitch_at(self, xi: float = 0.75) -> float:
        """Geometric pitch [m] at r/R = xi."""
        beta = np.radians(np.interp(xi * self.radius, self.r_el, self.beta_el))
        return float(2.0 * np.pi * xi * self.radius * np.tan(beta))

    # --------------------------------------------------------- aerodynamics
    def _loss(self, r, sphi):
        F = np.ones_like(r)
        B = self.n_blades
        if self.tip_loss:
            f = B / 2.0 * (self.radius - r) / (r * sphi)
            F = F * 2.0 / np.pi * np.arccos(np.clip(np.exp(-f), 0.0, 1.0))
        if self.hub_loss:
            f = B / 2.0 * (r - self.hub_radius) / (self.hub_radius * sphi)
            F = F * 2.0 / np.pi * np.arccos(np.clip(np.exp(-f), 0.0, 1.0))
        return np.maximum(F, 1e-8)

    def _coeffs(self, alpha_deg, re, mach):
        cl, cd = self.polars.evaluate(alpha_deg, re)
        if self.mach_correction:
            cl = cl / np.sqrt(1.0 - np.minimum(mach, 0.7) ** 2)
        return cl, cd

    def _residual(self, phi, lam, sigma, re, mach):
        sphi, cphi = np.sin(phi), np.cos(phi)
        alpha = self.beta_el - np.degrees(phi)
        cl, cd = self._coeffs(alpha, re, mach)
        cn = cl * cphi - cd * sphi
        ct = cl * sphi + cd * cphi
        F = self._loss(self.r_el, np.abs(sphi))
        return sphi**2 - lam * sphi * cphi - sigma / (4.0 * F) * (cn + lam * ct)

    def _solve_phi(self, lam, sigma, re, mach, tol=1e-12, max_iter=200):
        lo = np.full(self.r_el.shape, EPS)
        hi = np.full(self.r_el.shape, np.pi / 2.0)
        f_lo = self._residual(lo, lam, sigma, re, mach)
        f_hi = self._residual(hi, lam, sigma, re, mach)
        ok = np.sign(f_lo) != np.sign(f_hi)
        side = np.zeros(lo.shape, int)                  # Illinois bookkeeping
        x = 0.5 * (lo + hi)
        for _ in range(max_iter):
            x = np.where(ok, (lo * f_hi - hi * f_lo) / (f_hi - f_lo), x)
            fx = self._residual(x, lam, sigma, re, mach)
            same_lo = np.sign(fx) == np.sign(f_lo)
            # replace the endpoint on the same side as x; halve the other's residual
            # if that side has been kept twice in a row (Illinois modification)
            f_hi = np.where(same_lo & (side == -1), 0.5 * f_hi, f_hi)
            f_lo = np.where(~same_lo & (side == 1), 0.5 * f_lo, f_lo)
            lo = np.where(same_lo, x, lo)
            f_lo = np.where(same_lo, fx, f_lo)
            hi = np.where(~same_lo, x, hi)
            f_hi = np.where(~same_lo, fx, f_hi)
            side = np.where(same_lo, -1, 1)
            if np.all((np.abs(hi - lo) < tol) | (np.abs(fx) < tol) | ~ok):
                break
        return x, ok

    def solve(self, V: float, rpm: float, air: Air = Air(), passes: int = 3) -> "OperatingPoint":
        """Rotor loads at free-stream speed V [m/s] and shaft speed rpm.

        Reynolds and Mach numbers depend on the induced velocities, which in
        turn depend on the section coefficients; `passes` outer updates of
        Re and M make the coupling consistent.
        """
        omega = rpm * np.pi / 30.0
        r, c, B = self.r_el, self.c_el, self.n_blades
        lam = V / (omega * r)
        sigma = B * c / (2.0 * np.pi * r)
        W = np.hypot(V, omega * r)
        for _ in range(passes):
            re = air.rho * W * c / air.mu
            mach = W / air.a
            phi, ok = self._solve_phi(lam, sigma, re, mach)
            sphi, cphi = np.sin(phi), np.cos(phi)
            alpha = self.beta_el - np.degrees(phi)
            cl, cd = self._coeffs(alpha, re, mach)
            ct = cl * sphi + cd * cphi
            F = self._loss(r, np.abs(sphi))
            kp = sigma * ct / (4.0 * F * sphi * cphi)
            ap = kp / (1.0 + kp)
            W = omega * r * (1.0 - ap) / cphi
        cn = cl * cphi - cd * sphi
        q = 0.5 * air.rho * W**2 * c * B
        dT = np.where(ok, q * cn, 0.0)                  # per unit span [N/m]
        dQ = np.where(ok, q * ct * r, 0.0)              # [N m/m]
        T = float(np.sum(dT * self.dr_el))
        Q = float(np.sum(dQ * self.dr_el))
        return OperatingPoint(
            V=V, rpm=rpm, D=self.diameter, rho=air.rho, T=T, Q=Q,
            r=r, phi=np.degrees(phi), alpha=alpha, cl=cl, cd=cd, re=re, mach=mach, F=F,
            a=np.where(V > 0, (W * sphi - V) / max(V, EPS), np.nan), ap=ap,
            vi=W * sphi - V, W=W, dT=dT, dQ=dQ, converged=ok)

    def sweep(self, J, rpm: float, air: Air = Air()) -> "PerformanceMap":
        """Performance over advance ratios J at constant rpm."""
        n = rpm / 60.0
        points = [self.solve(j * n * self.diameter, rpm, air) for j in np.atleast_1d(J)]
        return PerformanceMap.from_points(points, label=f"{self.name}, {rpm:.0f} rpm")


@dataclass
class OperatingPoint:
    V: float
    rpm: float
    D: float
    rho: float
    T: float
    Q: float
    r: np.ndarray = field(repr=False)
    phi: np.ndarray = field(repr=False)
    alpha: np.ndarray = field(repr=False)
    cl: np.ndarray = field(repr=False)
    cd: np.ndarray = field(repr=False)
    re: np.ndarray = field(repr=False)
    mach: np.ndarray = field(repr=False)
    F: np.ndarray = field(repr=False)
    a: np.ndarray = field(repr=False)
    ap: np.ndarray = field(repr=False)
    vi: np.ndarray = field(repr=False)
    W: np.ndarray = field(repr=False)
    dT: np.ndarray = field(repr=False)
    dQ: np.ndarray = field(repr=False)
    converged: np.ndarray = field(repr=False)

    @property
    def n(self):
        return self.rpm / 60.0

    @property
    def omega(self):
        return self.rpm * np.pi / 30.0

    @property
    def P(self):
        return self.Q * self.omega

    @property
    def J(self):
        return self.V / (self.n * self.D)

    @property
    def CT(self):
        return self.T / (self.rho * self.n**2 * self.D**4)

    @property
    def CQ(self):
        return self.Q / (self.rho * self.n**2 * self.D**5)

    @property
    def CP(self):
        return self.P / (self.rho * self.n**3 * self.D**5)

    @property
    def eta(self):
        return self.T * self.V / self.P if self.P > 0 else np.nan

    @property
    def figure_of_merit(self):
        """Static figure of merit, CT^1.5 / (sqrt(pi/2) CP) in propeller coefficients."""
        return self.CT**1.5 / (self.CP * np.sqrt(np.pi / 2.0)) if self.CT > 0 else np.nan

    @property
    def all_converged(self):
        return bool(np.all(self.converged))


@dataclass
class PerformanceMap:
    J: np.ndarray
    CT: np.ndarray
    CP: np.ndarray
    CQ: np.ndarray
    eta: np.ndarray
    rpm: np.ndarray
    V: np.ndarray
    T: np.ndarray
    Q: np.ndarray
    label: str = ""

    @classmethod
    def from_points(cls, points, label=""):
        g = lambda k: np.array([getattr(p, k) for p in points])
        return cls(J=g("J"), CT=g("CT"), CP=g("CP"), CQ=g("CQ"), eta=g("eta"),
                   rpm=g("rpm"), V=g("V"), T=g("T"), Q=g("Q"), label=label)
