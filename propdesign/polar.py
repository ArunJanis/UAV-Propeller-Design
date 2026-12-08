"""Section polars: storage, post-stall extrapolation and Reynolds interpolation.

A rotor blade sees angles of attack far outside the range XFOIL can converge:
past stall near the root at static thrust, and negative near the tip when the
propeller windmills. Each XFOIL polar is therefore extended to +/-180 deg with
the Viterna-Corrigan flat-plate model, anchored at the last converged point on
each side so that the two pieces join without a jump.
"""

from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np


@dataclass
class Polar:
    re: float
    alpha: np.ndarray            # [deg]
    cl: np.ndarray
    cd: np.ndarray
    cm: np.ndarray = None
    mach: float = 0.0
    ncrit: float = 9.0
    airfoil: str = ""
    source: str = ""
    is_extrapolated: bool = False
    stall: tuple = field(default=None, repr=False)   # (alpha_neg, alpha_pos) of the measured range

    def __post_init__(self):
        self.alpha = np.asarray(self.alpha, float)
        self.cl = np.asarray(self.cl, float)
        self.cd = np.asarray(self.cd, float)
        self.cm = np.zeros_like(self.alpha) if self.cm is None else np.asarray(self.cm, float)

    # ------------------------------------------------------------------ I/O
    def save(self, path) -> Path:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        header = "\n".join([
            f"airfoil: {self.airfoil}",
            f"re: {self.re:.0f}",
            f"mach: {self.mach:g}",
            f"ncrit: {self.ncrit:g}",
            f"source: {self.source}",
            "alpha_deg  cl  cd  cm",
        ])
        np.savetxt(path, np.column_stack([self.alpha, self.cl, self.cd, self.cm]),
                   fmt=["%8.3f", "%9.5f", "%9.6f", "%9.5f"], header=header)
        return path

    @classmethod
    def load(cls, path) -> "Polar":
        path = Path(path)
        meta = {}
        for ln in path.read_text().splitlines():
            if not ln.startswith("#"):
                break
            if ":" in ln:
                k, v = ln[1:].split(":", 1)
                meta[k.strip()] = v.strip()
        d = np.loadtxt(path)
        return cls(re=float(meta["re"]), alpha=d[:, 0], cl=d[:, 1], cd=d[:, 2], cm=d[:, 3],
                   mach=float(meta.get("mach", 0)), ncrit=float(meta.get("ncrit", 9)),
                   airfoil=meta.get("airfoil", ""), source=meta.get("source", ""))

    # ------------------------------------------------------------ cleaning
    def cleaned(self, cl_tol: float = 0.12) -> "Polar":
        """Remove isolated points that disagree with both neighbours.

        At low Reynolds numbers XFOIL occasionally converges to a spurious
        solution for a single angle inside an otherwise smooth sweep. Such a
        point sits far from the line through its two neighbours.
        """
        a, cl, cd = self.alpha, self.cl, self.cd
        keep = np.ones(a.size, bool)
        for i in range(1, a.size - 1):
            w = (a[i] - a[i - 1]) / (a[i + 1] - a[i - 1])
            cl_lin = (1 - w) * cl[i - 1] + w * cl[i + 1]
            cd_lin = (1 - w) * cd[i - 1] + w * cd[i + 1]
            if abs(cl[i] - cl_lin) > cl_tol or abs(cd[i] - cd_lin) > 0.5 * cd_lin:
                keep[i] = False
        return replace(self, alpha=a[keep], cl=cl[keep], cd=cd[keep], cm=self.cm[keep])

    # ------------------------------------------------------- extrapolation
    def _stall_indices(self, drop: float = 0.05):
        """Indices of negative and positive stall.

        Marching outwards from zero incidence, stall is the extreme of Cl
        reached before Cl falls back by more than `drop`. Converged XFOIL
        points beyond that are not trusted and are replaced by the
        extrapolation.
        """
        a, cl = self.alpha, self.cl
        i0 = int(np.argmin(np.abs(a)))
        i_pos = i0
        for i in range(i0, a.size):
            if cl[i] > cl[i_pos]:
                i_pos = i
            elif cl[i] < cl[i_pos] - drop:
                break
        i_neg = i0
        for i in range(i0, -1, -1):
            if cl[i] < cl[i_neg]:
                i_neg = i
            elif cl[i] > cl[i_neg] + drop:
                break
        return i_neg, i_pos

    def extrapolated(self, cd_max: float = None, aspect_ratio: float = 8.0,
                     step: float = 1.0) -> "Polar":
        """Extend the polar to -180..180 deg (Viterna & Corrigan, 1982).

        Parameters
        ----------
        cd_max : drag coefficient of the section broadside to the flow. If not
            given, Viterna's estimate 1.11 + 0.018 AR is used.
        aspect_ratio : blade aspect ratio used for that estimate.
        step : angle increment of the added points [deg].
        """
        if self.is_extrapolated:
            return self
        if cd_max is None:
            cd_max = 1.11 + 0.018 * min(aspect_ratio, 50.0)

        a, cl, cd = self.alpha, self.cl, self.cd
        i_neg, i_pos = self._stall_indices()
        a_pos, cl_pos, cd_pos = np.radians(a[i_pos]), cl[i_pos], cd[i_pos]
        a_neg, cl_neg, cd_neg = np.radians(-a[i_neg]), -cl[i_neg], cd[i_neg]
        cd_0 = float(np.min(cd))

        def viterna(alpha, a_s, cl_s, cd_s):
            """Viterna-Corrigan Cl and Cd for a_s < alpha <= 90 deg (radians)."""
            a1, b1 = cd_max / 2.0, cd_max
            a2 = (cl_s - cd_max * np.sin(a_s) * np.cos(a_s)) * np.sin(a_s) / np.cos(a_s) ** 2
            b2 = (cd_s - cd_max * np.sin(a_s) ** 2) / np.cos(a_s)
            s = np.sin(alpha)
            c = np.cos(alpha)
            return a1 * np.sin(2 * alpha) + a2 * c**2 / s, b1 * s**2 + b2 * c

        def one_side(alpha, a_s, cl_s, cd_s):
            """Cl, Cd for a_s < alpha <= 180 deg on one side of the polar (radians)."""
            alpha = np.asarray(alpha, float)
            out_cl = np.empty_like(alpha)
            out_cd = np.empty_like(alpha)
            m1 = alpha <= np.pi / 2
            out_cl[m1], out_cd[m1] = viterna(alpha[m1], a_s, cl_s, cd_s)
            # back side of the flat plate: mirrored, with 70 % of the lift
            m2 = (alpha > np.pi / 2) & (alpha <= np.pi - a_s)
            cl_m, cd_m = viterna(np.pi - alpha[m2], a_s, cl_s, cd_s)
            out_cl[m2], out_cd[m2] = -0.7 * cl_m, cd_m
            # reversed flow over the trailing edge: blend back to zero lift
            m3 = alpha > np.pi - a_s
            w = (np.pi - alpha[m3]) / a_s
            out_cl[m3] = -0.7 * cl_s * w
            out_cd[m3] = cd_0 + (cd_s - cd_0) * w
            return out_cl, out_cd

        a_hi = np.arange(np.ceil(a[i_pos] / step) * step, 180.0 + step / 2, step)
        a_hi = a_hi[a_hi > a[i_pos]]
        a_lo = np.arange(np.floor(a[i_neg] / step) * step, -180.0 - step / 2, -step)
        a_lo = a_lo[a_lo < a[i_neg]]

        cl_hi, cd_hi = one_side(np.radians(a_hi), a_pos, cl_pos, cd_pos)
        cl_lo, cd_lo = one_side(np.radians(-a_lo), a_neg, cl_neg, cd_neg)

        alpha = np.concatenate([a_lo[::-1], a[i_neg: i_pos + 1], a_hi])
        cl_new = np.concatenate([-cl_lo[::-1], cl[i_neg: i_pos + 1], cl_hi])
        cd_new = np.concatenate([cd_lo[::-1], cd[i_neg: i_pos + 1], cd_hi])
        cm_new = np.interp(alpha, a, self.cm, left=0.0, right=0.0)
        return replace(self, alpha=alpha, cl=cl_new, cd=cd_new, cm=cm_new,
                       is_extrapolated=True, stall=(a[i_neg], a[i_pos]))

    # -------------------------------------------------------------- queries
    def attached_branch(self):
        """Angles and Cl between negative and positive stall, Cl increasing."""
        lo, hi = self.stall if self.stall else (self.alpha[0], self.alpha[-1])
        m = (self.alpha >= lo) & (self.alpha <= hi)
        a, cl = self.alpha[m], self.cl[m]
        return a, np.maximum.accumulate(cl)

    def max_lift_to_drag(self):
        lo, hi = self.stall if self.stall else (self.alpha[0], self.alpha[-1])
        m = (self.alpha >= lo) & (self.alpha <= hi) & (self.cl > 0)
        ld = self.cl[m] / self.cd[m]
        i = int(np.argmax(ld))
        return float(self.alpha[m][i]), float(self.cl[m][i]), float(ld[i])


class PolarSet:
    """Polars of one airfoil at several Reynolds numbers.

    Coefficients are interpolated linearly in angle of attack and in log(Re).
    Outside the tabulated Reynolds range the nearest polar is used.
    """

    def __init__(self, polars, cd_max: float = None, aspect_ratio: float = 8.0):
        polars = sorted(polars, key=lambda p: p.re)
        self.polars = [p if p.is_extrapolated else p.extrapolated(cd_max, aspect_ratio)
                       for p in polars]
        self.re = np.array([p.re for p in self.polars])
        self.log_re = np.log(self.re)
        grid = np.unique(np.concatenate([p.alpha for p in self.polars]))
        self.alpha = grid
        self.cl_table = np.array([np.interp(grid, p.alpha, p.cl) for p in self.polars])
        self.cd_table = np.array([np.interp(grid, p.alpha, p.cd) for p in self.polars])
        self.airfoil = self.polars[0].airfoil

    @classmethod
    def load_dir(cls, folder, pattern: str = "*.dat", clean: bool = True, **kwargs) -> "PolarSet":
        files = sorted(Path(folder).glob(pattern))
        if not files:
            raise FileNotFoundError(f"no polar files matching {pattern} in {folder}")
        polars = [Polar.load(f) for f in files]
        return cls([p.cleaned() if clean else p for p in polars], **kwargs)

    def _weights(self, re):
        lr = np.log(np.clip(re, self.re[0], self.re[-1]))
        if self.re.size == 1:
            z = np.zeros(lr.shape, int)
            return z, z, np.zeros(lr.shape)
        j = np.clip(np.searchsorted(self.log_re, lr), 1, self.re.size - 1)
        w = (lr - self.log_re[j - 1]) / (self.log_re[j] - self.log_re[j - 1])
        return j - 1, j, w

    def evaluate(self, alpha_deg, re):
        """Cl and Cd at angles of attack [deg] and Reynolds numbers (broadcast)."""
        alpha_deg, re = np.broadcast_arrays(np.asarray(alpha_deg, float), np.asarray(re, float))
        shape = alpha_deg.shape
        a = ((alpha_deg.ravel() + 180.0) % 360.0) - 180.0
        r = re.ravel()
        i0, i1, w = self._weights(r)
        cl = np.zeros(a.size)
        cd = np.zeros(a.size)
        for k in np.unique(np.concatenate([i0, i1])):
            wk = np.where(i0 == k, 1.0 - w, 0.0) + np.where(i1 == k, w, 0.0)
            cl += wk * np.interp(a, self.alpha, self.cl_table[k])
            cd += wk * np.interp(a, self.alpha, self.cd_table[k])
        return cl.reshape(shape), cd.reshape(shape)

    def alpha_for_cl(self, cl, re):
        """Angle of attack [deg] giving lift coefficient cl on the attached branch."""
        cl, re = np.broadcast_arrays(np.asarray(cl, float), np.asarray(re, float))
        i0, i1, w = self._weights(re.ravel())
        per_polar = []
        for p in self.polars:
            a, c = p.attached_branch()
            c = c + np.arange(c.size) * 1e-9          # strictly increasing for interp
            per_polar.append(np.interp(cl.ravel(), c, a))
        per_polar = np.array(per_polar)
        idx = np.arange(cl.size)
        out = (1 - w) * per_polar[i0, idx] + w * per_polar[i1, idx]
        return out.reshape(cl.shape)

    def max_cl(self, re):
        i0, i1, w = self._weights(np.atleast_1d(np.asarray(re, float)))
        cmax = np.array([p.attached_branch()[1].max() for p in self.polars])
        return (1 - w) * cmax[i0] + w * cmax[i1]
