"""Export propeller data for flight simulators (MATLAB/Simulink, Octave) and CSV.

Two forms are written:

* quadratic fits CT(J), CQ(J) in the convention of Beard & McLain, which the
  companion UAV 6-DOF simulator uses (T = rho n^2 D^4 CT, Q = rho n^2 D^5 CQ);
* full tables of CT, CP, CQ and efficiency against J and rpm, for 2-D lookup
  tables where the quadratic is not accurate enough.
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.io import savemat

from .bemt import PerformanceMap


@dataclass
class QuadraticFit:
    CT: np.ndarray          # [CT0, CT1, CT2]
    CQ: np.ndarray          # [CQ0, CQ1, CQ2]
    J_range: tuple
    ct_rms: float           # RMS residual of the fit, in units of CT
    cq_rms: float
    ct_max_rel: float       # largest residual relative to max |CT| in the data
    cq_max_rel: float


def fit_quadratic(J, CT, CQ, weights=None) -> QuadraticFit:
    """Least-squares fit CT = CT0 + CT1 J + CT2 J^2 (same for CQ)."""
    J, CT, CQ = (np.asarray(v, float) for v in (J, CT, CQ))
    A = np.column_stack([np.ones_like(J), J, J**2])
    w = np.ones_like(J) if weights is None else np.asarray(weights, float)
    Aw = A * w[:, None]
    ct = np.linalg.lstsq(Aw, CT * w, rcond=None)[0]
    cq = np.linalg.lstsq(Aw, CQ * w, rcond=None)[0]
    r_ct = A @ ct - CT
    r_cq = A @ cq - CQ
    return QuadraticFit(CT=ct, CQ=cq, J_range=(float(J.min()), float(J.max())),
                        ct_rms=float(np.sqrt(np.mean(r_ct**2))),
                        cq_rms=float(np.sqrt(np.mean(r_cq**2))),
                        ct_max_rel=float(np.max(np.abs(r_ct)) / np.max(np.abs(CT))),
                        cq_max_rel=float(np.max(np.abs(r_cq)) / np.max(np.abs(CQ))))


def write_map_csv(path, maps):
    """Long-format CSV: one row per (rpm, J) point."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as f:
        f.write("rpm,J,V_mps,CT,CP,CQ,eta,thrust_N,torque_Nm\n")
        for m in maps:
            for k in range(m.J.size):
                f.write(f"{m.rpm[k]:.0f},{m.J[k]:.4f},{m.V[k]:.3f},{m.CT[k]:.6f},{m.CP[k]:.6f},"
                        f"{m.CQ[k]:.7f},{m.eta[k]:.5f},{m.T[k]:.4f},{m.Q[k]:.5f}\n")
    return path


def write_map_mat(path, maps, diameter: float, name: str, fit: QuadraticFit = None):
    """MATLAB .mat file with gridded tables (rows: rpm, columns: J)."""
    rpm = np.array([m.rpm[0] for m in maps])
    J = maps[0].J
    grid = lambda k: np.array([getattr(m, k) for m in maps])
    data = {"name": name, "D": diameter, "rpm": rpm, "J": J,
            "CT": grid("CT"), "CP": grid("CP"), "CQ": grid("CQ"), "eta": grid("eta")}
    if fit is not None:
        data.update({"CT_fit": fit.CT, "CQ_fit": fit.CQ, "J_fit_range": np.array(fit.J_range)})
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    savemat(str(path), {"prop": data}, do_compression=True)
    return Path(path)


def matlab_struct_lines(var: str, diameter: float, fit: QuadraticFit, comment: str) -> list:
    """MATLAB statements that set the simulator's propeller fields on struct `var`."""
    c0, c1, c2 = fit.CT
    q0, q1, q2 = fit.CQ
    return [
        f"    % {comment}",
        f"    {var}.Dprop = {diameter:.6f};",
        f"    {var}.CT0 = {c0: .6e};  {var}.CT1 = {c1: .6e};  {var}.CT2 = {c2: .6e};",
        f"    {var}.CQ0 = {q0: .6e};  {var}.CQ1 = {q1: .6e};  {var}.CQ2 = {q2: .6e};",
        f"    {var}.fitRangeJ = [{fit.J_range[0]:.4f} {fit.J_range[1]:.4f}];",
    ]
