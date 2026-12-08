"""Case study: a replacement propeller for the Aerosonde-class UAV.

The aircraft, motor and battery are those of the companion MATLAB project
(github.com/ArunJanis/UAV-6DOF-Flight-Simulator). Its 6-DOF trim gives the
thrust the propeller must deliver; the motor, ESC and battery stay as they
are, so the new propeller has to be a drop-in replacement.

Steps
  1. Requirements from the simulator trim and the stock propulsion model.
  2. Design space: Adkins-Liebeck MIL designs over design rpm and design Cl,
     each made manufacturable and evaluated on the real motor.
  3. Reference: the best propeller with the APC Thin Electric blade shape
     (chord scale and pitch offset optimised under the same constraints).
  4. Final design: geometry, loading, performance map, Ncrit sensitivity.
  5. Coefficients for the flight simulator and tables for lookup use.

Run:  python scripts/design_case_study.py
"""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import propdesign as pd                                         # noqa: E402
from propdesign import export, plotting as pl                   # noqa: E402

OUT = pd.RESULTS
DATA_OUT = OUT / "data"
MAPS = pd.ROOT / "matlab" / "maps"

# ---------------------------------------------------------------- aircraft & powertrain
AIR = pd.from_density(1.2682)            # the simulator's density (aerosondeParams.m)
MASS, G = 11.0, 9.81
WEIGHT = MASS * G
D_PROP = 20 * 0.0254                     # fixed by the airframe
MOTOR = pd.DCMotor(kv=145.0, resistance=0.042, no_load_current=1.5, name="145 KV outrunner")
BATTERY = pd.Battery(cells=12, cell_voltage=3.7, capacity=10.0)
HUB_RATIO = 0.15                         # aerodynamic root at r/R = 0.15 (spinner)

# stock propulsion model of the simulator (Beard & McLain quadratic fits)
STOCK = dict(CT=(0.09357, -0.06044, -0.1079), CQ=(0.005230, 0.004970, -0.01664))


def stock_point(V, throttle):
    """Operating point of the simulator's stock propulsion model (closed form)."""
    rho, D, m = AIR.rho, D_PROP, MOTOR
    v_in = throttle * BATTERY.voltage
    (q0, q1, q2), (t0, t1, t2) = STOCK["CQ"], STOCK["CT"]
    a = rho * D**5 * q0 / (2 * np.pi) ** 2
    b = rho * D**4 * q1 * V / (2 * np.pi) + m.kt**2 / m.resistance
    c = rho * D**3 * q2 * V**2 - m.kt * v_in / m.resistance + m.kt * m.no_load_current
    omega = (-b + np.sqrt(max(b * b - 4 * a * c, 0.0))) / (2 * a)
    n = omega / (2 * np.pi)
    J = V / (n * D)
    T = rho * n**2 * D**4 * (t0 + t1 * J + t2 * J**2)
    Q = rho * n**2 * D**5 * (q0 + q1 * J + q2 * J**2)
    i = (v_in - m.kt * omega) / m.resistance
    return pd.motor.PowertrainPoint(V=V, rpm=omega * 30 / np.pi, thrust=T, torque=Q,
                                    current=i, voltage=v_in, throttle=throttle)


def stock_for_thrust(V, T):
    from scipy.optimize import brentq
    th = brentq(lambda x: stock_point(V, x).thrust - T, 0.05, 1.5, xtol=1e-10)
    return stock_point(V, th)


# ---------------------------------------------------------------- requirements
@dataclass
class Requirements:
    V_cruise: float
    T_cruise: float          # thrust at the simulator's 25 m/s level trim
    V_max: float
    T_vmax: float            # thrust at the simulator's top level speed
    T_climb: float           # 10 deg climb at 25 m/s
    T_static: float          # take-off: static thrust >= 0.5 W
    I_max: float             # peak full-throttle current of the stock propeller, 0-32 m/s
    M_tip: float = 0.60


SIM_REQ = DATA_OUT / "simulator_requirements.json"


def requirements() -> Requirements:
    """Thrust targets from the simulator's trim (matlab/requirementsFromSimulator.m).

    The JSON file is produced by running the MATLAB/Octave function against the
    simulator; a copy is kept in results/data so the study runs without it.
    """
    r = json.loads(SIM_REQ.read_text())
    return Requirements(V_cruise=r["V_cruise"], T_cruise=r["T_cruise"], V_max=r["V_max"],
                        T_vmax=r["T_vmax"], T_climb=r["T_climb"], T_static=0.5 * WEIGHT,
                        I_max=r["I_max_stock"])


# ---------------------------------------------------------------- evaluation
FULL_THROTTLE_V = (0.0, 4.0, 8.0, 12.0, 16.0, 20.0, 25.0, 28.0, 32.0)


def evaluate(rotor: pd.Rotor, req: Requirements) -> dict:
    """Cruise power and every requirement for one propeller on the real powertrain.

    A high-pitch propeller draws its largest current at speed, not at rest, so
    the current limit is checked at full throttle across the speed range.
    """
    pt = pd.Powertrain(rotor, MOTOR, BATTERY, AIR)
    cr = pt.for_thrust(req.V_cruise, req.T_cruise)
    full = {V: pt.at_throttle(V, 1.0) for V in FULL_THROTTLE_V}
    st, cl, vm = full[0.0], full[req.V_cruise], full[req.V_max]
    i_peak = max(p.current for p in full.values())
    m_tip = max(p.omega for p in full.values()) * rotor.radius / AIR.a
    out = dict(P_cruise=cr.electrical_power, rpm_cruise=cr.rpm, throttle_cruise=cr.throttle,
               I_cruise=cr.current, eta_prop=cr.eta_prop, eta_motor=cr.eta_motor,
               eta_total=cr.eta_total, P_shaft_cruise=cr.shaft_power,
               T_static=st.thrust, I_static=st.current, rpm_static=st.rpm, I_peak=i_peak,
               T_climb=cl.thrust, T_vmax=vm.thrust, M_tip=m_tip,
               endurance_min=pt.endurance(cr) / 60.0)
    out["feasible"] = bool(cr.throttle <= 1.0 and st.thrust >= req.T_static
                           and i_peak <= req.I_max and cl.thrust >= req.T_climb
                           and vm.thrust >= req.T_vmax and m_tip <= req.M_tip)
    return out


def mil_rotor(rpm, cl, req, polars, name="MIL design"):
    d = pd.design_mil(2, D_PROP, HUB_RATIO * D_PROP,
                      pd.DesignPoint(V=req.V_cruise, rpm=rpm, thrust=req.T_cruise, air=AIR),
                      polars, cl_design=cl, name=name)
    return d, pd.manufacturable(d, air=AIR, name=name)


def apc_family_rotor(chord_scale, dbeta, polars):
    base = pd.Rotor.from_uiuc(pd.DATA / "uiuc" / "apce_10x7_geom.txt", D_PROP, polars)
    return pd.Rotor(2, base.radius, base.hub_radius, base.r, base.chord * chord_scale,
                    base.twist + dbeta, polars, name="APC-type blade")


def _eval_mil(args):
    rpm, cl, req, polars = args
    try:
        return evaluate(mil_rotor(rpm, cl, req, polars)[1], req)
    except (ValueError, RuntimeError):
        return None


def _eval_apc(args):
    dbeta, scale, req, polars = args
    try:
        return evaluate(apc_family_rotor(scale, dbeta, polars), req)
    except (ValueError, RuntimeError):
        return None


def sweep(fn, xs, ys, req, polars):
    """Evaluate fn over the grid ys x xs in parallel; returns P_cruise, feasibility, constraints."""
    jobs = [(x, y, req, polars) for y in ys for x in xs]
    with ProcessPoolExecutor() as pool:
        evals = list(pool.map(fn, jobs, chunksize=4))
    shape = (len(ys), len(xs))
    keys = ("I_peak", "T_static", "T_vmax", "T_climb")
    grid = np.array([e["P_cruise"] if e else np.nan for e in evals]).reshape(shape)
    feas = np.array([bool(e and e["feasible"]) for e in evals]).reshape(shape)
    cons = {k: np.array([e[k] if e else np.nan for e in evals]).reshape(shape) for k in keys}
    return grid, feas, cons


def envelope(rotor):
    """(J, CT, CQ, V, throttle) over the flight envelope, positive thrust only."""
    pt = pd.Powertrain(rotor, MOTOR, BATTERY, AIR)
    pts = []
    for V in np.arange(0.0, 34.1, 2.0):
        for th in np.arange(0.3, 1.001, 0.1):
            p = pt.at_throttle(V, th)
            if p.thrust > 0.0:
                op = rotor.solve(V, p.rpm, AIR)
                pts.append((op.J, op.CT, op.CQ, V, th))
    return np.array(pts)


def best_feasible(grid, feas, xs, ys):
    g = np.where(feas, grid, np.inf)
    i, j = np.unravel_index(np.argmin(g), g.shape)
    return ys[i], xs[j], g[i, j]


# ---------------------------------------------------------------- main study
def run():
    pl.style()
    req = requirements()
    ps9, ps5 = pd.load_polars(ncrit=9), pd.load_polars(ncrit=5)

    # 2. MIL design space, coarse then fine around the best feasible point
    rpms = np.arange(2500.0, 5501.0, 100.0)
    cls = np.round(np.arange(0.30, 0.901, 0.05), 2)
    grid, feas, cons = sweep(_eval_mil, rpms, cls, req, ps9)
    cl0, rpm0, _ = best_feasible(grid, feas, rpms, cls)
    rpms_f = np.arange(rpm0 - 100.0, rpm0 + 100.1, 20.0)
    cls_f = np.round(np.arange(cl0 - 0.05, cl0 + 0.0501, 0.01), 2)
    grid_f, feas_f, _ = sweep(_eval_mil, rpms_f, cls_f, req, ps9)
    cl_opt, rpm_opt, _ = best_feasible(grid_f, feas_f, rpms_f, cls_f)

    design, mil = mil_rotor(rpm_opt, cl_opt, req, ps9, name="MIL-20x")
    e_mil = evaluate(mil, req)

    # 3. best APC-type blade under the same constraints
    scales = np.round(np.arange(0.30, 1.001, 0.05), 2)
    dbetas = np.arange(-4.0, 14.1, 1.0)
    agrid, afeas, _ = sweep(_eval_apc, dbetas, scales, req, ps9)
    s0, db0, _ = best_feasible(agrid, afeas, dbetas, scales)
    scales_f = np.round(np.arange(s0 - 0.05, s0 + 0.0501, 0.01), 2)
    dbetas_f = np.arange(db0 - 1.0, db0 + 1.01, 0.25)
    agrid_f, afeas_f, _ = sweep(_eval_apc, dbetas_f, scales_f, req, ps9)
    s_opt, db_opt, _ = best_feasible(agrid_f, afeas_f, dbetas_f, scales_f)
    apc = apc_family_rotor(s_opt, db_opt, ps9)
    e_apc = evaluate(apc, req)

    # stock simulator model at the same requirements
    sc, ss = stock_for_thrust(req.V_cruise, req.T_cruise), stock_point(0.0, 1.0)
    e_stock = dict(P_cruise=sc.electrical_power, rpm_cruise=sc.rpm, throttle_cruise=sc.throttle,
                   I_cruise=sc.current, eta_prop=sc.eta_prop, eta_motor=sc.eta_motor,
                   eta_total=sc.eta_total, P_shaft_cruise=sc.shaft_power,
                   T_static=ss.thrust, I_static=ss.current, rpm_static=ss.rpm,
                   I_peak=max(stock_point(v, 1.0).current for v in FULL_THROTTLE_V),
                   T_climb=stock_point(25.0, 1.0).thrust, T_vmax=stock_point(32.0, 1.0).thrust,
                   M_tip=ss.omega * D_PROP / 2 / AIR.a,
                   endurance_min=BATTERY.energy / sc.electrical_power / 60.0, feasible=True)

    # 4. sensitivity to transition: same geometries with Ncrit = 5 polars
    sens = {}
    for key, rot in (("MIL", mil), ("APC", apc)):
        r5 = pd.Rotor(rot.n_blades, rot.radius, rot.hub_radius, rot.r, rot.chord, rot.twist, ps5)
        sens[key] = evaluate(r5, req)

    # design-point consistency: Adkins-Liebeck vs BEMT re-analysis of the same blade
    op_design = design.rotor.solve(req.V_cruise, rpm_opt, AIR)
    check = dict(AL_thrust=design.thrust, BEMT_thrust=op_design.T,
                 AL_eta=design.efficiency, BEMT_eta=op_design.eta)

    # performance maps
    map_rpms = [2000.0, 3000.0, 4000.0, 5000.0, 6000.0]
    J = np.round(np.arange(0.0, 1.1001, 0.02), 3)
    maps = [mil.sweep(J, r, AIR) for r in map_rpms]

    # 5. coefficients for the simulator, fitted over the motor-coupled envelope
    env = envelope(mil)
    fit = export.fit_quadratic(env[:, 0], env[:, 1], env[:, 2])
    env_apc = envelope(apc)
    fit_apc = export.fit_quadratic(env_apc[:, 0], env_apc[:, 1], env_apc[:, 2])

    results = dict(
        requirements=asdict(req),
        mil=dict(design_rpm=float(rpm_opt), cl_design=float(cl_opt), **e_mil,
                 pitch_75=mil.pitch_at(0.75), check=check, ncrit5=sens["MIL"]),
        apc=dict(chord_scale=float(s_opt), dbeta=float(db_opt), **e_apc,
                 pitch_75=apc.pitch_at(0.75), ncrit5=sens["APC"]),
        stock=e_stock,
        fit=dict(mil=asdict(fit), apc=asdict(fit_apc)),
    )
    artefacts = dict(req=req, design=design, mil=mil, apc=apc, maps=maps, env=env,
                     grid=(rpms, cls, grid, feas, cons), agrid=(dbetas, scales, agrid, afeas),
                     fit=fit, fit_apc=fit_apc, ps9=ps9)
    return results, artefacts


# ---------------------------------------------------------------- outputs
def write_tables(results, art):
    DATA_OUT.mkdir(parents=True, exist_ok=True)
    mil, design = art["mil"], art["design"]
    with open(DATA_OUT / "mil_geometry.csv", "w") as f:
        f.write("r_over_R,r_mm,chord_mm,c_over_R,beta_deg,cl_design,alpha_design_deg\n")
        cl_new = design.cl * design.chord / mil.chord
        for k in range(mil.r.size):
            f.write(f"{mil.r[k] / mil.radius:.4f},{mil.r[k] * 1e3:.2f},{mil.chord[k] * 1e3:.3f},"
                    f"{mil.chord[k] / mil.radius:.5f},{mil.twist[k]:.3f},{cl_new[k]:.4f},"
                    f"{mil.twist[k] - design.phi[k]:.3f}\n")
    export.write_map_csv(DATA_OUT / "mil_performance_map.csv", art["maps"])

    # 2-D lookup tables (rpm x J) for MATLAB/Simulink and matlab/propulsionTable.m
    J = np.round(np.arange(0.0, 1.6001, 0.02), 3)
    rpms = np.arange(1000.0, 7501.0, 500.0)
    for stem, rot, fit, label in (("mil_design", art["mil"], art["fit"], "MIL design"),
                                  ("apc_type", art["apc"], art["fit_apc"], "APC-type blade")):
        maps = [rot.sweep(J, r, AIR) for r in rpms]
        export.write_map_mat(MAPS / f"{stem}.mat", maps, D_PROP, label, fit)
    with open(DATA_OUT / "case_study.json", "w") as f:
        json.dump(results, f, indent=2, default=lambda o: o.tolist() if hasattr(o, "tolist") else o)
    rpms, cls, grid, feas, _ = art["grid"]
    with open(DATA_OUT / "design_space.csv", "w") as f:
        f.write("design_rpm,cl_design,P_cruise_W,feasible\n")
        for i, cl in enumerate(cls):
            for j, rpm in enumerate(rpms):
                f.write(f"{rpm:.0f},{cl:.2f},{grid[i, j]:.2f},{int(feas[i, j])}\n")


def plot_design_space(art, results):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    rpms, cls, grid, feas, cons = art["grid"]
    req = art["req"]
    fig, ax = plt.subplots(figsize=(8.2, 5.4), constrained_layout=True)
    levels = np.arange(np.floor(np.nanmin(grid) / 5) * 5, np.nanmin(grid) + 70, 5)
    cf = ax.contourf(rpms, cls, grid, levels=levels, cmap="Blues_r", extend="max")
    cs = ax.contour(rpms, cls, grid, levels=levels[::2], colors="white", linewidths=0.6)
    ax.clabel(cs, fmt="%.0f W", fontsize=7.5)
    ax.contourf(rpms, cls, (~feas).astype(float), levels=[0.5, 1.5], colors="none",
                hatches=["////"])
    lines = [("I_peak", req.I_max, pl.RED, "peak current = %.1f A" % req.I_max),
             ("T_static", req.T_static, pl.ORANGE, "static thrust = %.0f N" % req.T_static),
             ("T_vmax", req.T_vmax, pl.PURPLE, "thrust at 32 m/s = %.1f N" % req.T_vmax),
             ("T_climb", req.T_climb, pl.TEAL, "thrust for 10° climb = %.1f N" % req.T_climb)]
    handles = []
    for key, level, color, label in lines:
        z = cons[key]
        if np.nanmin(z) < level < np.nanmax(z):
            ax.contour(rpms, cls, z, levels=[level], colors=[color], linewidths=2.0)
            handles.append(Line2D([], [], color=color, lw=2.0, label=label))
    m = results["mil"]
    ax.plot(m["design_rpm"], m["cl_design"], marker="*", ms=16, color=pl.ORANGE,
            mec="white", mew=1.2, ls="none")
    ax.annotate(f"selected: {m['design_rpm']:.0f} rpm, $C_l$ = {m['cl_design']:.2f}\n"
                f"{m['P_cruise']:.1f} W at cruise",
                (m["design_rpm"], m["cl_design"]), xytext=(18, 18), textcoords="offset points",
                fontsize=8.5, color=pl.INK,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#bbbbbb", lw=0.6))
    handles.append(Patch(facecolor="none", hatch="////", edgecolor="#555555",
                         label="violates a requirement"))
    ax.legend(handles=handles, loc="upper right", frameon=True, framealpha=0.92)
    cb = fig.colorbar(cf, ax=ax, pad=0.02)
    cb.set_label("Battery power at 25 m/s cruise [W]")
    ax.set_xlabel("Design shaft speed [rpm]")
    ax.set_ylabel("Design lift coefficient $C_l$")
    ax.set_title("Design space: minimum-induced-loss blades on the 145 KV / 12S powertrain",
                 loc="left")
    ax.grid(False)
    pl.save(fig, OUT, "03_design_space")


def plot_geometry(art, results):
    import matplotlib.pyplot as plt

    mil, apc, design = art["mil"], art["apc"], art["design"]
    req = art["req"]
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.2), constrained_layout=True)
    xi = np.linspace(mil.hub_radius / mil.radius, 1.0, 200)
    from scipy.interpolate import PchipInterpolator
    for rot, color, label in ((mil, pl.BLUE, "MIL design (this work)"),
                              (apc, pl.ORANGE, "APC-type blade, best under same constraints")):
        c = PchipInterpolator(rot.r / rot.radius, rot.chord * 1e3)(xi)
        b = PchipInterpolator(rot.r / rot.radius, rot.twist)(xi)
        axes[0, 0].plot(xi, c, color=color, label=label)
        axes[0, 1].plot(xi, b, color=color)
    axes[0, 0].plot(design.xi, design.chord * 1e3, ":", color=pl.BLUE, lw=1.4,
                    label="MIL optimum before tip-chord limit")
    axes[0, 0].set(xlabel="r/R", ylabel="Chord [mm]")
    axes[0, 0].set_title("Chord", loc="left")
    axes[0, 0].legend(loc="lower left")
    axes[0, 1].set(xlabel="r/R", ylabel=r"Pitch angle $\beta$ [deg]")
    axes[0, 1].set_title("Twist", loc="left")

    rpm_c = results["mil"]["rpm_cruise"]
    op_c = mil.solve(req.V_cruise, rpm_c, AIR)
    rpm_s = results["mil"]["rpm_static"]
    op_s = mil.solve(0.0, rpm_s, AIR)
    x = op_c.r / mil.radius
    axes[1, 0].plot(x, op_c.dT, color=pl.BLUE, label=f"cruise, 25 m/s, {rpm_c:.0f} rpm")
    axes[1, 0].plot(x, op_s.dT, color=pl.TEAL, label=f"static, full throttle, {rpm_s:.0f} rpm")
    axes[1, 0].set(xlabel="r/R", ylabel="dT/dr [N/m]")
    axes[1, 0].set_title("Thrust loading (both blades)", loc="left")
    axes[1, 0].legend(loc="upper left")

    ax = axes[1, 1]
    ax.plot(x, op_c.alpha, color=pl.BLUE, label="cruise")
    ax.plot(x, op_s.alpha, color=pl.TEAL, label="static")
    stall = np.array([p.stall[1] for p in art["ps9"].polars])
    re_tab = art["ps9"].re
    ax.plot(x, np.interp(np.log(op_s.re), np.log(re_tab), stall), "--", color=pl.RED, lw=1.3,
            label="stall angle at local Re (XFOIL)")
    ax.set(xlabel="r/R", ylabel=r"Angle of attack [deg]")
    ax.set_title("Section incidence", loc="left")
    ax.legend(loc="upper right")
    ax2 = ax.twinx()
    ax2.grid(False)
    ax2.plot(x, op_c.re / 1e3, color=pl.GRAY, lw=1.0, ls="-.")
    ax2.set_ylabel("Re at cruise [thousand] (dash-dot)", color=pl.GRAY)
    ax2.tick_params(axis="y", colors=pl.GRAY)
    pl.suptitle(fig, "Blade geometry and loading")
    pl.save(fig, OUT, "04_blade_geometry")


def plot_performance(art, results):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), constrained_layout=True)
    for k, m in enumerate(art["maps"]):
        color = [pl.TEAL, pl.BLUE, pl.PURPLE, pl.ORANGE, pl.RED][k]
        ok = m.CT > -0.03
        axes[0].plot(m.J[ok], m.CT[ok], color=color, label=f"{m.rpm[0]:.0f} rpm")
        axes[1].plot(m.J[ok], m.CP[ok], color=color)
        pos = m.eta > 0
        axes[2].plot(m.J[pos], m.eta[pos], color=color)
    env = art["env"]
    axes[0].plot(env[:, 0], env[:, 1], ".", color=pl.GRAY, ms=3, label="powertrain envelope")
    f = art["fit"]
    Jf = np.linspace(0, env[:, 0].max(), 50)
    axes[0].plot(Jf, f.CT[0] + f.CT[1] * Jf + f.CT[2] * Jf**2, "--", color=pl.INK, lw=1.2,
                 label="quadratic fit over envelope")
    axes[1].plot(env[:, 0], 2 * np.pi * env[:, 2], ".", color=pl.GRAY, ms=3)
    axes[1].plot(Jf, 2 * np.pi * (f.CQ[0] + f.CQ[1] * Jf + f.CQ[2] * Jf**2), "--",
                 color=pl.INK, lw=1.2)
    for ax, lab, t in zip(axes, ("$C_T$", "$C_P$", r"$\eta$"), ("Thrust", "Power", "Efficiency")):
        ax.set_xlabel("Advance ratio $J$")
        ax.set_ylabel(lab)
        ax.set_title(t, loc="left")
        ax.axhline(0, color="#999999", lw=0.8)
    axes[0].legend(loc="lower left", fontsize=8)
    axes[2].set_ylim(0, 1.0)
    axes[0].set_ylim(-0.03, None)
    axes[1].set_ylim(-0.01, None)
    pl.suptitle(fig, "MIL propeller performance map (BEMT, Ncrit = 9); dashed: best quadratic in J")
    pl.save(fig, OUT, "05_performance_map")


def plot_powertrain(art, results):
    import matplotlib.pyplot as plt

    req = art["req"]
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6), constrained_layout=True,
                             gridspec_kw=dict(width_ratios=[1.15, 1]))
    V = np.arange(0.0, 36.01, 1.0)
    curves = {}
    for key, rot, color, label in (("mil", art["mil"], pl.BLUE, "MIL design"),
                                   ("apc", art["apc"], pl.ORANGE, "APC-type blade")):
        pt = pd.Powertrain(rot, MOTOR, BATTERY, AIR)
        T = [pt.at_throttle(v, 1.0).thrust for v in V]
        curves[key] = T
        axes[0].plot(V, T, color=color, label=label)
    T_stock = [stock_point(v, 1.0).thrust for v in V]
    axes[0].plot(V, T_stock, color=pl.GRAY, ls="--", label="simulator stock model")
    pts = [(0.0, req.T_static, "take-off"), (25.0, req.T_climb, "10° climb"),
           (32.0, req.T_vmax, "top speed"), (25.0, req.T_cruise, "cruise")]
    for v, t, lab in pts:
        axes[0].plot(v, t, marker="v" if lab != "cruise" else "o", color=pl.RED, ms=7,
                     ls="none")
        off = {"cruise": (6, -12), "take-off": (6, -14)}.get(lab, (6, 5))
        axes[0].annotate(lab, (v, t), xytext=off,
                         textcoords="offset points", fontsize=8, color=pl.RED)
    axes[0].set(xlabel="Airspeed [m/s]", ylabel="Thrust at full throttle [N]", ylim=(0, None))
    axes[0].set_title("Thrust available (triangles: minimum required)", loc="left")
    axes[0].legend(loc="upper right")

    # where the battery power goes at cruise
    ax = axes[1]
    names = ["Simulator\nstock model", "APC-type blade", "MIL design"]
    keys = ["stock", "apc", "mil"]
    useful = req.T_cruise * req.V_cruise
    y = np.arange(len(keys))
    for k, key in enumerate(keys):
        r = results[key]
        prop_loss = r["P_shaft_cruise"] - useful
        motor_loss = r["P_cruise"] - r["P_shaft_cruise"]
        left = 0.0
        for val, color, lab in ((useful, pl.TEAL, "useful power T·V"),
                                (prop_loss, pl.BLUE, "propeller loss"),
                                (motor_loss, pl.ORANGE, "motor loss")):
            ax.barh(y[k], val, left=left, color=color, height=0.55, edgecolor="white",
                    linewidth=2, label=lab if k == 0 else None)
            left += val
        ax.text(left + 4, y[k], f"{r['P_cruise']:.0f} W", va="center", fontsize=9, color=pl.INK)
    ax.set_yticks(y, names)
    ax.set_xlim(0, max(results[k]["P_cruise"] for k in keys) * 1.15)
    ax.set_xlabel("Battery power at 25 m/s cruise [W]")
    ax.set_title("Power budget at cruise", loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3)
    ax.grid(axis="y", visible=False)
    pl.save(fig, OUT, "06_powertrain")


def main():
    results, art = run()
    write_tables(results, art)
    plot_design_space(art, results)
    plot_geometry(art, results)
    plot_performance(art, results)
    plot_powertrain(art, results)
    return results, art


if __name__ == "__main__":
    results, _ = main()
    req = results["requirements"]
    print("requirements:", req)
    for key in ("stock", "apc", "mil"):
        r = results[key]
        print(f"{key:6s} P_cruise {r['P_cruise']:6.1f} W  rpm {r['rpm_cruise']:5.0f}  "
              f"throttle {r['throttle_cruise']:.3f}  eta_p {r['eta_prop']:.3f}  "
              f"eta_m {r['eta_motor']:.3f}  T_static {r['T_static']:5.1f} N  "
              f"I_peak {r['I_peak']:5.1f} A  T25 {r['T_climb']:5.1f}  T32 {r['T_vmax']:5.1f}  "
              f"endurance {r['endurance_min']:.1f} min")
    m = results["mil"]
    print("MIL design point:", m["design_rpm"], "rpm, cl", m["cl_design"], " check:", m["check"])
    print("APC-type:", results["apc"]["chord_scale"], results["apc"]["dbeta"])
    print("Ncrit 5:", {k: round(results[k]["ncrit5"]["P_cruise"], 1) for k in ("mil", "apc")})
    print("fit:", results["fit"]["mil"])
