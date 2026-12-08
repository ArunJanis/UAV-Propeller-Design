"""Run the full study and write results/summary.txt.

    python run_all.py

Steps: UIUC validation -> design study -> CAD export -> 6-DOF simulator check.
The simulator step needs GNU Octave (or MATLAB) and UAV-6DOF-Flight-Simulator
(see README); without them the stored simulator results are re-plotted.
"""

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

import design_case_study  # noqa: E402
import export_cad         # noqa: E402
import simulator_check    # noqa: E402
import validate_uiuc      # noqa: E402

DATA = ROOT / "results" / "data"


def summary_text(val_rows):
    c = json.loads((DATA / "case_study.json").read_text())
    s = json.loads((DATA / "simulator_summary.json").read_text())
    cad = json.loads((DATA / "cad.json").read_text())
    req, mil, apc, stock = c["requirements"], c["mil"], c["apc"], c["stock"]
    L = ["UAV PROPELLER DESIGN - SUMMARY", "=" * 30, "",
         "VALIDATION (UIUC wind tunnel, APC Thin Electric 10x7 and 9x6)",
         f"  {'propeller':24s} {'rpm':>5s} {'Ncrit':>5s} {'CT rms':>7s} {'CP rms':>7s} "
         f"{'eta pk':>7s} {'test':>6s}"]
    for r in val_rows:
        L.append(f"  {r['propeller']:24s} {r['rpm']:5.0f} {r['ncrit']:5d} {r['ct_rms_pct']:6.1f}% "
                 f"{r['cp_rms_pct']:6.1f}% {r['eta_peak_model']:7.3f} {r['eta_peak_test']:6.3f}")
    L += ["  (RMS errors as % of the static coefficient of each run)", "",
          "REQUIREMENTS (from the 6-DOF trim, stock propulsion model)",
          f"  cruise thrust at 25 m/s      {req['T_cruise']:7.2f} N",
          f"  10 deg climb at 25 m/s       {req['T_climb']:7.2f} N",
          f"  level flight at 32 m/s       {req['T_vmax']:7.2f} N",
          f"  static thrust (0.5 W)        {req['T_static']:7.2f} N",
          f"  peak full-throttle current   {req['I_max']:7.2f} A", "",
          "SELECTED DESIGN",
          f"  MIL blade designed at {mil['design_rpm']:.0f} rpm, Cl = {mil['cl_design']:.2f}, "
          f"NACA 4412, 2 blades, D = 20 in, pitch at 0.75R = {cad['pitch_75_in']:.1f} in",
          f"  Adkins-Liebeck vs BEMT at the design point: thrust "
          f"{100 * (mil['check']['BEMT_thrust'] / mil['check']['AL_thrust'] - 1):+.2f} %, "
          f"efficiency {mil['check']['BEMT_eta'] - mil['check']['AL_eta']:+.4f}",
          f"  CAD: single valid solid, {cad['volume'] / 1e3:.1f} cm^3, {cad['step']}", "",
          "CRUISE AT 25 m/s (BEMT + motor model; simulator trim in brackets)",
          f"  {'':26s} {'battery W':>10s} {'throttle':>9s} {'rpm':>6s} {'eta prop':>9s} "
          f"{'eta motor':>10s} {'endurance':>10s}"]
    for key, sk, name in (("stock", "stock", "simulator stock model"),
                          ("apc", "apc_type", "APC-type blade (resized)"),
                          ("mil", "mil_design", "MIL design")):
        r = c[key]
        L.append(f"  {name:26s} {r['P_cruise']:6.1f} ({s[sk]['P_cruise']:5.1f}) "
                 f"{r['throttle_cruise']:6.3f} {r['rpm_cruise']:7.0f} {r['eta_prop']:8.3f} "
                 f"{r['eta_motor']:10.3f} {r['endurance_min']:7.1f} min")
    L += ["  endurance: 12S 10 Ah pack, 80 % usable", "",
          "ENVELOPE (6-DOF trim, throttle <= 1)",
          f"  {'':26s} {'top speed':>10s} {'climb at 25 m/s':>16s} {'static T':>9s} {'peak I':>8s}"]
    for key, sk, name in (("stock", "stock", "simulator stock model"),
                          ("apc", "apc_type", "APC-type blade (resized)"),
                          ("mil", "mil_design", "MIL design")):
        L.append(f"  {name:26s} {s[sk]['V_max']:7.2f} m/s {s[sk]['gamma_max_deg']:12.1f} deg "
                 f"{c[key]['T_static']:7.1f} N {c[key]['I_peak']:6.1f} A")
    saving = 1 - mil["P_cruise"] / stock["P_cruise"]
    L += ["", f"Cruise battery power -{100 * saving:.1f} % against the stock model; "
              f"MIL vs resized APC-type blade: {mil['P_cruise'] - apc['P_cruise']:+.1f} W.",
          "Sensitivity, Ncrit = 5 polars: MIL "
          f"{mil['ncrit5']['P_cruise']:.1f} W, APC-type {apc['ncrit5']['P_cruise']:.1f} W."]
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    t0 = time.time()
    print("[1/4] UIUC validation")
    rows, _ = validate_uiuc.run()
    print("[2/4] design study")
    design_case_study.main()
    print("[3/4] CAD export")
    export_cad.run()
    print("[4/4] 6-DOF simulator check")
    simulator_check.run()
    text = summary_text(rows)
    (ROOT / "results" / "summary.txt").write_text(text)
    print(text)
    print(f"done in {time.time() - t0:.0f} s")
