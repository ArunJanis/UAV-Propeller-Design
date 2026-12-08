"""Batch driver for Mark Drela's XFOIL.

XFOIL is run as a subprocess with its graphics disabled. Each polar is computed
as two sweeps that start from zero incidence, one towards positive and one
towards negative angles, so that each sweep marches from a converged attached
boundary layer. Points where XFOIL fails to converge are simply absent from
the output.
"""

import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .airfoil import Airfoil
from .polar import Polar


class XfoilNotFound(RuntimeError):
    pass


def find_xfoil(executable=None) -> str:
    """Locate the XFOIL executable: argument, $XFOIL_EXECUTABLE, then PATH."""
    candidates = [executable, os.environ.get("XFOIL_EXECUTABLE"), shutil.which("xfoil")]
    for c in candidates:
        if c and Path(c).exists():
            return str(c)
        if c and shutil.which(c):
            return shutil.which(c)
    raise XfoilNotFound(
        "XFOIL not found. Install it (see README) or set XFOIL_EXECUTABLE.")


@dataclass
class XfoilSettings:
    ncrit: float = 9.0        # e^N transition criterion (9 = clean wind tunnel)
    iterations: int = 200     # viscous Newton iterations per point
    panels: int = 200         # panel nodes after repaneling
    xtr_top: float = 1.0      # forced transition location, upper surface (1 = free)
    xtr_bot: float = 1.0      # forced transition location, lower surface (1 = free)


def _read_polar_file(path: Path) -> np.ndarray:
    if not path.exists():
        return np.empty((0, 5))
    lines = path.read_text().splitlines()
    try:
        start = next(i for i, ln in enumerate(lines) if ln.strip().startswith("---")) + 1
    except StopIteration:
        return np.empty((0, 5))
    rows = []
    for ln in lines[start:]:
        parts = ln.split()
        if len(parts) >= 5:
            try:
                rows.append([float(v) for v in parts[:5]])   # alpha CL CD CDp CM
            except ValueError:
                continue
    return np.array(rows) if rows else np.empty((0, 5))


def _script(af_file, out_file, re, mach, s: XfoilSettings, a0, a1, da) -> str:
    return "\n".join([
        "PLOP", "G F", "",
        f"LOAD {af_file}",
        "PPAR", f"N {s.panels}", "", "",
        "OPER",
        f"VISC {re:.0f}",
        f"MACH {mach:.4f}",
        "VPAR", f"N {s.ncrit:g}", f"XTR {s.xtr_top:g} {s.xtr_bot:g}", "",
        f"ITER {s.iterations}",
        "PACC", out_file, "",
        f"ASEQ {a0:g} {a1:g} {da:g}",
        "PACC", "",
        "QUIT", "",
    ])


def run_polar(airfoil: Airfoil, re: float, mach: float = 0.0,
              alpha_min: float = -12.0, alpha_max: float = 20.0, step: float = 0.5,
              settings: XfoilSettings = None, executable=None, timeout: float = 180.0) -> Polar:
    """Viscous polar of `airfoil` at one Reynolds number.

    Returns a Polar holding only the converged points; use Polar.extrapolated()
    to extend it to the full +/-180 deg range needed by the rotor model.
    """
    settings = settings or XfoilSettings()
    exe = find_xfoil(executable)
    data = []
    with tempfile.TemporaryDirectory(prefix="xf_") as tmp:
        tmp = Path(tmp)
        airfoil.write(tmp / "af.dat")
        sweeps = [("up.pol", 0.0, alpha_max, step), ("dn.pol", -step, alpha_min, -step)]
        for out, a0, a1, da in sweeps:
            script = _script("af.dat", out, re, mach, settings, a0, a1, da)
            try:
                subprocess.run([exe], input=script, text=True, cwd=tmp, timeout=timeout,
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            except subprocess.TimeoutExpired:
                pass                     # keep whatever was written before the hang
            data.append(_read_polar_file(tmp / out))
    d = np.vstack(data)
    if d.shape[0] < 8:
        raise RuntimeError(f"XFOIL returned only {d.shape[0]} converged points "
                           f"for {airfoil.name} at Re = {re:.3g}")
    order = np.argsort(d[:, 0])
    d = d[order]
    _, keep = np.unique(np.round(d[:, 0], 4), return_index=True)
    d = d[keep]
    return Polar(re=re, alpha=d[:, 0], cl=d[:, 1], cd=d[:, 2], cm=d[:, 4],
                 mach=mach, ncrit=settings.ncrit, airfoil=airfoil.name, source="XFOIL 6.99")


def run_polars(airfoil: Airfoil, reynolds, **kwargs):
    """Polars at several Reynolds numbers (sequential; each takes a few seconds)."""
    return [run_polar(airfoil, re, **kwargs) for re in reynolds]
