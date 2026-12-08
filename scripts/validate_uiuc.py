"""Validate the BEMT model against UIUC wind-tunnel data for two APC propellers.

The measured blade geometry (chord and pitch at 18 stations) is analysed with
NACA 4412 section polars from XFOIL, at the rpm of each wind-tunnel run, and
compared with the measured thrust and power coefficients. The analysis is
repeated with two transition settings, Ncrit = 9 (quiet free stream) and
Ncrit = 5 (earlier transition), because at these blade Reynolds numbers
(2e4 to 9e4) transition is the dominant modelling uncertainty.

Data: J. B. Brandt and M. S. Selig, UIUC Propeller Data Site, Volume 1.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import propdesign as pd                                  # noqa: E402
from propdesign import plotting as pl                    # noqa: E402

UIUC = pd.DATA / "uiuc"
OUT = pd.RESULTS

PROPS = [
    dict(name="apce_10x7", label="APC Thin Electric 10x7", diameter=10 * 0.0254,
         runs=["pg0812_4007", "pg0814_5001", "pg0816_6015"], static="pg0811"),
    dict(name="apce_9x6", label="APC Thin Electric 9x6", diameter=9 * 0.0254,
         runs=["rd0988_4003", "rd0990_5000", "rd0992_6015"], static="rd0987"),
]
AIR = pd.isa(220.0)            # Urbana, IL; enters through the Reynolds number only


def zero_thrust_J(J, CT):
    s = np.where(np.diff(np.sign(CT)) < 0)[0]
    if s.size == 0:
        return np.nan
    i = s[0]
    return float(J[i] - CT[i] * (J[i + 1] - J[i]) / (CT[i + 1] - CT[i]))


def run():
    pl.style()
    import matplotlib.pyplot as plt

    polars = {9: pd.load_polars(ncrit=9), 5: pd.load_polars(ncrit=5)}
    rows, static_rows = [], []
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.6), constrained_layout=True)

    for ip, prop in enumerate(PROPS):
        geom = UIUC / f"{prop['name']}_geom.txt"
        rotors = {n: pd.Rotor.from_uiuc(geom, prop["diameter"], ps) for n, ps in polars.items()}
        ax_ct, ax_cp, ax_eta = axes[ip]
        for k, run_id in enumerate(prop["runs"]):
            d = np.loadtxt(UIUC / f"{prop['name']}_{run_id}.txt", skiprows=1)
            Jm, CTm, CPm, etam = d.T
            rpm = float(run_id.split("_")[1])
            color = pl.SERIES[k]
            J = np.linspace(0.02, Jm.max() + 0.06, 60)
            for ncrit, ls in ((9, "-"), (5, "--")):
                rot = rotors[ncrit]
                fine = rot.sweep(J, rpm, AIR)
                at = rot.sweep(Jm, rpm, AIR)
                ax_ct.plot(J, fine.CT, ls, color=color, lw=1.6)
                ax_cp.plot(J, fine.CP, ls, color=color, lw=1.6)
                ax_eta.plot(J, fine.eta, ls, color=color, lw=1.6)
                ct0 = CTm.max()
                cp0 = CPm.max()
                rows.append(dict(
                    propeller=prop["label"], rpm=rpm, ncrit=ncrit, points=Jm.size,
                    ct_rms_pct=100 * np.sqrt(np.mean((at.CT - CTm) ** 2)) / ct0,
                    cp_rms_pct=100 * np.sqrt(np.mean((at.CP - CPm) ** 2)) / cp0,
                    eta_peak_model=float(np.nanmax(fine.eta)),
                    eta_peak_test=float(etam.max()),
                    J0_model=zero_thrust_J(J, fine.CT),
                    J0_test=zero_thrust_J(Jm, CTm)))
            kw = dict(ls="none", marker="o", mfc="white", mec=color, mew=1.3, ms=5)
            ax_ct.plot(Jm, CTm, **kw, label=f"{rpm:.0f} rpm")
            ax_cp.plot(Jm, CPm, **kw)
            ax_eta.plot(Jm[etam > 0], etam[etam > 0], **kw)

        st = np.loadtxt(UIUC / f"{prop['name']}_static_{prop['static']}.txt", skiprows=1)
        for ncrit, rot in rotors.items():
            ops = [rot.solve(0.0, r, AIR) for r in st[:, 0]]
            ct = np.array([o.CT for o in ops])
            cp = np.array([o.CP for o in ops])
            static_rows.append(dict(
                propeller=prop["label"], ncrit=ncrit, rpm=st[:, 0], CT_test=st[:, 1],
                CP_test=st[:, 2], CT_model=ct, CP_model=cp,
                ct_mean_abs_pct=float(100 * np.mean(np.abs(ct / st[:, 1] - 1))),
                cp_mean_abs_pct=float(100 * np.mean(np.abs(cp / st[:, 2] - 1)))))

        for ax, ylab in zip(axes[ip], ("$C_T$", "$C_P$", r"$\eta$")):
            ax.set_xlabel("Advance ratio $J$")
            ax.set_ylabel(ylab)
            ax.axhline(0, color="#999999", lw=0.8)
        ax_ct.set_title(f"{prop['label']}: thrust", loc="left")
        ax_cp.set_title("power", loc="left")
        ax_eta.set_title("efficiency", loc="left")
        ax_eta.set_ylim(0, 0.9)
        ax_cp.set_ylim(bottom=-0.005)
        ax_ct.set_ylim(bottom=-0.02)

    from matplotlib.lines import Line2D
    handles, labels = axes[0, 0].get_legend_handles_labels()
    handles += [Line2D([], [], color=pl.INK, lw=1.6, ls="-"),
                Line2D([], [], color=pl.INK, lw=1.6, ls="--"),
                Line2D([], [], ls="none", marker="o", mfc="white", mec=pl.INK, mew=1.3)]
    labels += ["BEMT, XFOIL Ncrit = 9", "BEMT, XFOIL Ncrit = 5", "UIUC wind tunnel"]
    fig.legend(handles, labels, loc="outside lower center", ncol=6)
    pl.suptitle(fig, "BEMT against UIUC wind-tunnel measurements (measured blade geometry, NACA 4412 sections)")
    pl.save(fig, OUT, "01_uiuc_validation")

    # static thrust and power
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.0), constrained_layout=True)
    for ip, prop in enumerate(PROPS):
        color = pl.SERIES[ip]
        for s in (r for r in static_rows if r["propeller"] == prop["label"]):
            ls = "-" if s["ncrit"] == 9 else "--"
            axes[0].plot(s["rpm"], s["CT_model"], ls, color=color)
            axes[1].plot(s["rpm"], s["CP_model"], ls, color=color)
        kw = dict(ls="none", marker="o", mfc="white", mec=color, mew=1.3, ms=5)
        axes[0].plot(s["rpm"], s["CT_test"], **kw, label=prop["label"])
        axes[1].plot(s["rpm"], s["CP_test"], **kw)
    axes[0].set(xlabel="Shaft speed [rpm]", ylabel="Static $C_{T0}$", ylim=(0.06, 0.13))
    axes[1].set(xlabel="Shaft speed [rpm]", ylabel="Static $C_{P0}$", ylim=(0.035, 0.065))
    axes[0].set_title("Static thrust coefficient", loc="left")
    axes[1].set_title("Static power coefficient", loc="left")
    h, l = axes[0].get_legend_handles_labels()
    h += [Line2D([], [], color=pl.INK, ls="-"), Line2D([], [], color=pl.INK, ls="--")]
    l += ["BEMT, Ncrit = 9", "BEMT, Ncrit = 5"]
    fig.legend(h, l, loc="outside lower center", ncol=4)
    pl.save(fig, OUT, "02_static_validation")

    # tables
    (OUT / "data").mkdir(parents=True, exist_ok=True)
    keys = list(rows[0].keys())
    with open(OUT / "data" / "validation_uiuc.csv", "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(f"{r[k]:.4f}" if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")
    return rows, static_rows


if __name__ == "__main__":
    rows, static_rows = run()
    print(f"{'propeller':24s} {'rpm':>5s} {'Ncrit':>5s} {'CT rms%':>8s} {'CP rms%':>8s} "
          f"{'eta_pk':>7s} {'test':>6s} {'J0':>6s} {'test':>6s}")
    for r in rows:
        print(f"{r['propeller']:24s} {r['rpm']:5.0f} {r['ncrit']:5d} {r['ct_rms_pct']:8.1f} "
              f"{r['cp_rms_pct']:8.1f} {r['eta_peak_model']:7.3f} {r['eta_peak_test']:6.3f} "
              f"{r['J0_model']:6.3f} {r['J0_test']:6.3f}")
    for s in static_rows:
        print(f"static {s['propeller']:24s} Ncrit {s['ncrit']}: CT {s['ct_mean_abs_pct']:.1f}%  "
              f"CP {s['cp_mean_abs_pct']:.1f}%")
