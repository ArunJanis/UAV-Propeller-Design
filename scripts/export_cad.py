"""Solid model of the selected propeller: STEP, STL, section curves and a drawing sheet.

Reads the design point chosen by design_case_study.py, rebuilds the blade and
writes:
    results/cad/mil_propeller.step      single solid for SolidWorks, Fusion 360, CATIA
    results/cad/mil_propeller.stl       for printing or CAM
    results/cad/sections/*.txt          X Y Z section curves [mm]
    results/08_propeller_cad.png
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import propdesign as pd                                         # noqa: E402
from propdesign import cad                                      # noqa: E402
from design_case_study import DATA_OUT, mil_rotor, requirements  # noqa: E402

CAD_OUT = pd.RESULTS / "cad"
HUB = cad.HubSpec(diameter=40.0, bore=8.0, bolt_circle=0.0)


def run():
    r = json.loads((DATA_OUT / "case_study.json").read_text())["mil"]
    _, rotor = mil_rotor(r["design_rpm"], r["cl_design"], requirements(), pd.load_polars(ncrit=9))
    airfoil = pd.Airfoil.naca4("4412")
    model = cad.build_propeller(rotor, airfoil, HUB)
    info = cad.check_solid(model)
    step, stl = cad.export(model, CAD_OUT, "mil_propeller")
    for old in (CAD_OUT / "sections").glob("*.txt"):
        old.unlink()
    curves = cad.write_section_curves(rotor, airfoil, HUB, CAD_OUT / "sections")
    pitch_in = rotor.pitch_at(0.75) / 0.0254
    cad.render(model, pd.RESULTS / "08_propeller_cad.png", rotor, airfoil, HUB,
               title=f"MIL propeller, 20 x {pitch_in:.1f} in, NACA 4412 sections: "
                     "solid model exported to STEP")
    info.update(step=str(step.relative_to(pd.ROOT)), stl=str(stl.relative_to(pd.ROOT)),
                n_section_curves=len(curves), pitch_75_in=pitch_in,
                hub_diameter_mm=HUB.diameter, bore_mm=HUB.bore)
    (DATA_OUT / "cad.json").write_text(json.dumps(info, indent=2))
    return info


if __name__ == "__main__":
    info = run()
    print(f"solid valid: {info['valid']}, solids: {info['n_solids']}, "
          f"volume {info['volume'] / 1e3:.1f} cm^3, pitch at 0.75R {info['pitch_75_in']:.1f} in")
