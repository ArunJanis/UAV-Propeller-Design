"""Fly the new propellers in the 6-DOF simulator and plot the result.

If GNU Octave (or MATLAB on the PATH as `matlab`) and a copy of
UAV-6DOF-Flight-Simulator are available, matlab/compareInSimulator.m trims the
aircraft from 15 to 42 m/s with the stock propeller model and with the
lookup tables of the two new propellers. The simulator folder is taken from
$UAV_SIM_PATH, else ../UAV-6DOF-Flight-Simulator next to this repository.
Without them, the CSV/JSON kept in results/data are plotted.
"""

import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import propdesign as pd                                         # noqa: E402
from propdesign import plotting as pl                           # noqa: E402

DATA_OUT = pd.RESULTS / "data"
MATLAB = pd.ROOT / "matlab"
MAPS = ["maps/apc_type.mat", "maps/mil_design.mat"]
LABELS = {"stock": "Simulator stock model", "apc_type": "APC-type blade",
          "mil_design": "MIL design"}
COLORS = {"stock": pl.GRAY, "apc_type": pl.ORANGE, "mil_design": pl.BLUE}


def find_simulator():
    for c in (os.environ.get("UAV_SIM_PATH"), pd.ROOT.parent / "UAV-6DOF-Flight-Simulator"):
        if c and (Path(c) / "+uav" / "trim.m").exists():
            return Path(c).resolve()
    return None


def run_simulator(sim: Path) -> bool:
    maps = "{" + ", ".join(f"'{(MATLAB / m).as_posix()}'" for m in MAPS) + "}"
    code = (f"addpath('{MATLAB.as_posix()}'); "
            f"requirementsFromSimulator('{sim.as_posix()}', "
            f"'{(DATA_OUT / 'simulator_requirements.json').as_posix()}'); "
            f"compareInSimulator('{sim.as_posix()}', {maps}, '{DATA_OUT.as_posix()}');")
    if shutil.which("octave"):
        cmd = ["octave", "--no-gui", "--quiet", "--eval", code]
    elif shutil.which("matlab"):
        cmd = ["matlab", "-batch", code]
    else:
        return False
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
    print("\n".join(ln for ln in out.stdout.splitlines() if ln.strip()))
    if out.returncode != 0:
        print(out.stderr)
        raise RuntimeError("simulator comparison failed")
    return True


def load_sweep():
    rows = list(csv.DictReader(open(DATA_OUT / "simulator_sweep.csv")))
    out = {}
    for r in rows:
        d = out.setdefault(r["propeller"], {k: [] for k in r if k != "propeller"})
        for k in d:
            d[k].append(float(r[k]))
    return {k: {kk: np.array(vv) for kk, vv in v.items()} for k, v in out.items()}


def plot(sweep, summary):
    import matplotlib.pyplot as plt
    pl.style()
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.4), constrained_layout=True)
    for key in ("stock", "apc_type", "mil_design"):
        d = sweep[key]
        ok = d["feasible"] > 0.5
        for ax, y in ((axes[0], d["P_elec_W"]), (axes[1], d["throttle"])):
            ax.plot(d["V_mps"][ok], y[ok], color=COLORS[key], ls="--" if key == "stock" else "-",
                    label=LABELS[key])
        vmax = summary[key]["V_max"]
        axes[1].plot(vmax, 1.0, marker="o", color=COLORS[key], ms=6, ls="none")
    for key in ("stock", "mil_design"):
        p = summary[key]["P_cruise"]
        axes[0].annotate(f"{p:.0f} W", (25, p), xytext=(-46, 6) if key == "stock" else (8, -14),
                         textcoords="offset points", fontsize=8.5, color=COLORS[key])
    axes[0].axvline(25, color="#bbbbbb", lw=0.9)
    axes[0].set(xlabel="Airspeed [m/s]", ylabel="Battery power in level flight [W]")
    axes[0].set_title("Power required, trimmed 6-DOF model", loc="left")
    axes[0].legend(loc="upper left")
    axes[1].axhline(1.0, color="#999999", lw=0.8)
    axes[1].set(xlabel="Airspeed [m/s]", ylabel="Trim throttle [-]", ylim=(0, 1.08))
    axes[1].set_title("Throttle to hold level flight (dots: top speed)", loc="left")
    pl.suptitle(fig, "New propellers flown in UAV-6DOF-Flight-Simulator (MATLAB/Octave trim)")
    pl.save(fig, pd.RESULTS, "07_simulator_check")


def run():
    sim = find_simulator()
    ran = False
    if sim is not None:
        ran = run_simulator(sim)
    if not (DATA_OUT / "simulator_sweep.csv").exists():
        raise FileNotFoundError("no simulator results: set UAV_SIM_PATH and install Octave")
    summary = json.loads((DATA_OUT / "simulator_summary.json").read_text())
    plot(load_sweep(), summary)
    return summary, ran


if __name__ == "__main__":
    summary, ran = run()
    print("simulator run now" if ran else "plotted stored simulator results")
    for k, v in summary.items():
        print(f"{k:12s} cruise {v['P_cruise']:6.1f} W  throttle {v['throttle_cruise']:.3f}  "
              f"top speed {v['V_max']:.2f} m/s  climb {v['gamma_max_deg']:.2f} deg")
