"""Airfoil coordinates: NACA 4-digit generator and Selig-format file I/O.

Coordinates are stored in Selig order: from the trailing edge along the upper
surface to the leading edge, then back along the lower surface.
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass
class Airfoil:
    name: str
    x: np.ndarray
    y: np.ndarray

    @classmethod
    def naca4(cls, code: str, n_side: int = 121, sharp_te: bool = False) -> "Airfoil":
        """NACA 4-digit section with cosine spacing.

        Parameters
        ----------
        code : four digits, e.g. "4412"
        n_side : points per surface, leading edge included once
        sharp_te : close the trailing edge (modified a4 coefficient)
        """
        code = code.strip()
        if len(code) != 4 or not code.isdigit():
            raise ValueError(f"not a NACA 4-digit code: {code!r}")
        m = int(code[0]) / 100.0
        p = int(code[1]) / 10.0
        t = int(code[2:]) / 100.0

        beta = np.linspace(0.0, np.pi, n_side)
        xc = 0.5 * (1.0 - np.cos(beta))
        a4 = -0.1036 if sharp_te else -0.1015
        yt = 5.0 * t * (0.2969 * np.sqrt(xc) - 0.1260 * xc - 0.3516 * xc**2
                        + 0.2843 * xc**3 + a4 * xc**4)
        if m > 0.0 and p > 0.0:
            fwd = xc < p
            yc = np.where(fwd, m / p**2 * (2 * p * xc - xc**2),
                          m / (1 - p) ** 2 * ((1 - 2 * p) + 2 * p * xc - xc**2))
            dyc = np.where(fwd, 2 * m / p**2 * (p - xc), 2 * m / (1 - p) ** 2 * (p - xc))
        else:
            yc = np.zeros_like(xc)
            dyc = np.zeros_like(xc)
        theta = np.arctan(dyc)
        xu, yu = xc - yt * np.sin(theta), yc + yt * np.cos(theta)
        xl, yl = xc + yt * np.sin(theta), yc - yt * np.cos(theta)
        x = np.concatenate([xu[::-1], xl[1:]])
        y = np.concatenate([yu[::-1], yl[1:]])
        return cls(name=f"NACA {code}", x=x, y=y)

    @classmethod
    def from_file(cls, path) -> "Airfoil":
        """Read a Selig-format coordinate file (name line, then x y pairs)."""
        path = Path(path)
        lines = path.read_text().strip().splitlines()
        name = lines[0].strip()
        xy = np.array([[float(v) for v in ln.split()[:2]] for ln in lines[1:] if ln.strip()])
        return cls(name=name, x=xy[:, 0], y=xy[:, 1])

    def write(self, path) -> Path:
        path = Path(path)
        with path.open("w") as f:
            f.write(f"{self.name}\n")
            for xi, yi in zip(self.x, self.y):
                f.write(f"{xi:10.6f} {yi:10.6f}\n")
        return path

    @property
    def i_le(self) -> int:
        return int(np.argmin(self.x))

    def surfaces(self):
        """Upper and lower surfaces, each ordered from leading to trailing edge."""
        i = self.i_le
        return (self.x[: i + 1][::-1], self.y[: i + 1][::-1]), (self.x[i:], self.y[i:])

    @property
    def thickness(self) -> float:
        """Maximum thickness to chord ratio."""
        (xu, yu), (xl, yl) = self.surfaces()
        xs = np.linspace(0.0, 1.0, 401)
        return float(np.max(np.interp(xs, xu, yu) - np.interp(xs, xl, yl)))

    def resampled(self, n_side: int) -> "Airfoil":
        """Same section with n_side cosine-spaced points per surface.

        Used to give every CAD section the same point count, which a smooth
        loft through the sections needs.
        """
        (xu, yu), (xl, yl) = self.surfaces()
        xs = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, n_side)))
        y_up = np.interp(xs, xu, yu)
        y_lo = np.interp(xs, xl, yl)
        x = np.concatenate([xs[::-1], xs[1:]])
        y = np.concatenate([y_up[::-1], y_lo[1:]])
        return Airfoil(self.name, x, y)
