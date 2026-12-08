# UAV Propeller Design

[![tests](https://github.com/ArunJanis/UAV-Propeller-Design/actions/workflows/tests.yml/badge.svg)](https://github.com/ArunJanis/UAV-Propeller-Design/actions/workflows/tests.yml)
![Python](https://img.shields.io/badge/Python-3.10%2B-2b5a9b)
![XFOIL](https://img.shields.io/badge/XFOIL-6.99-2a9d8f)
![CAD](https://img.shields.io/badge/CAD-STEP%20%7C%20STL-e07a1f)
![MATLAB/Octave](https://img.shields.io/badge/MATLAB%20%7C%20Octave-6--DOF%20coupling-73529e)
[![License: MIT](https://img.shields.io/badge/License-MIT-lightgrey.svg)](LICENSE)

Requirements-driven propeller design, from mission thrust to a CAD solid.
XFOIL section polars, a blade element momentum (BEMT) solver validated against
wind-tunnel data, Adkins-Liebeck minimum-induced-loss design, motor matching,
STEP/STL export, and lookup tables that fly the result in a MATLAB 6-DOF
simulator.

The case study designs a replacement propeller for the Aerosonde-class UAV of
[UAV-6DOF-Flight-Simulator](https://github.com/ArunJanis/UAV-6DOF-Flight-Simulator),
keeping its motor, ESC and battery.

![CAD model](results/08_propeller_cad.png)

## Results

Cruise at 25 m/s; endurance on the 12S 10 Ah pack with 80 % usable. Top speed
and climb come from the simulator's own trim with each propeller installed.

| | Stock simulator model | APC-type blade, resized | **MIL design (this work)** |
|---|---:|---:|---:|
| Battery power at cruise | 382.1 W | 356.7 W | **356.4 W** |
| Throttle / shaft speed | 0.774 / 4912 rpm | 0.628 / 3965 rpm | **0.626 / 3954 rpm** |
| Propeller / motor efficiency | 0.792 / 0.853 | 0.836 / 0.866 | **0.837 / 0.866** |
| Endurance | 55.8 min | 59.7 min | **59.8 min** |
| Top level speed (6-DOF trim) | 32.5 m/s | 41.3 m/s | **41.4 m/s** |
| Steepest climb at 25 m/s | 14.8 deg | 22.5 deg | **22.5 deg** |
| Static thrust | 84.6 N | 56.3 N | **55.6 N** |
| Peak full-throttle current | 40.4 A | 40.3 A | **40.3 A** |

**Selected propeller:** 20 x 17.3 in, two blades, NACA 4412, designed at
3960 rpm and Cl = 0.63, 43.3 cm³ solid. Geometry in
[`results/data/mil_geometry.csv`](results/data/mil_geometry.csv), CAD in
[`results/cad/`](results/cad).

What the study shows:

- **Matching the propeller to the motor is worth 6.7 % of cruise power and
  4 minutes of endurance.** The new propellers turn about 950 rpm slower with
  more pitch, so both the propeller and the motor (lower no-load loss) work
  closer to their best.
- **Blade shape is secondary at this loading.** An APC Thin Electric blade,
  resized and re-pitched under the same constraints, lands within 0.3 W of the
  MIL blade. The MIL method gets there in a single design pass with no
  reference geometry needed.
- **The binding constraint is motor current in flight, not at take-off.** A
  high-pitch propeller is stalled at rest and draws only 26 A there; its peak
  current comes at speed. A study that checks current only at take-off picks
  a higher-pitch blade that overloads the motor and ESC in fast flight.
- **A quadratic CT(J) is not enough for this blade.** The inboard sections stall
  at low advance ratio; the best quadratic misses thrust by up to 30 %. The
  propeller goes back into the simulator as a CT(J, rpm) / CQ(J, rpm) table.

The trade made: about 29 N less static thrust than the stock model, still above
the 54 N take-off requirement.

## Validation

The measured geometry of two APC Thin Electric propellers is analysed with
NACA 4412 polars at the rpm of each wind-tunnel run (UIUC Propeller Data Site,
Brandt & Selig). RMS errors are given as a percentage of the run's static
coefficient.

| Propeller | rpm | CT RMS, Ncrit 9 / 5 | CP RMS, Ncrit 9 / 5 | Peak eta, Ncrit 9 / 5 / test |
|---|---:|---:|---:|---:|
| APC 10x7 | 4007 | 17.7 / 4.5 % | 13.4 / 4.8 % | 0.613 / 0.729 / 0.680 |
| APC 10x7 | 5001 | 14.4 / 8.4 % | 16.8 / 5.5 % | 0.667 / 0.755 / 0.692 |
| APC 10x7 | 6015 | 9.7 / 5.0 % | 13.0 / 4.2 % | 0.708 / 0.776 / 0.704 |
| APC 9x6 | 4003 | 18.6 / 5.3 % | 16.2 / 6.5 % | 0.568 / 0.692 / 0.666 |
| APC 9x6 | 5000 | 30.2 / 13.7 % | 27.4 / 11.5 % | 0.622 / 0.721 / 0.675 |
| APC 9x6 | 6015 | 13.1 / 11.1 % | 14.4 / 8.2 % | 0.666 / 0.743 / 0.684 |

At these blade Reynolds numbers (2e4 to 9e4) the assumed transition point
decides the answer. Earlier transition (Ncrit = 5) reproduces thrust and power
closely but over-predicts peak efficiency by 0.03 to 0.07. Clean-flow
transition (Ncrit = 9) under-predicts at low rpm and converges on the test
data as Reynolds number rises; at 6000 rpm it matches the 10x7 peak
efficiency within 0.004. The design study runs at two to four times these
Reynolds numbers and uses Ncrit = 9, the conservative choice for efficiency.
Repeated with Ncrit = 5 it gives 343.9 W (MIL) and 344.7 W (APC-type), so the
conclusions do not change.

The 9x6 run at 5000 rpm covers only J > 0.54, where CT is small and relative
errors grow; its absolute CT error is comparable to the other runs.

## Figures

| | |
|---|---|
| ![](results/01_uiuc_validation.png) | ![](results/02_static_validation.png) |
| **1.** BEMT against UIUC wind-tunnel data | **2.** Static thrust and power coefficients |
| ![](results/03_design_space.png) | ![](results/04_blade_geometry.png) |
| **3.** Design space with requirement boundaries | **4.** Chord, twist, loading and incidence |
| ![](results/05_performance_map.png) | ![](results/06_powertrain.png) |
| **5.** Performance map and envelope of operation | **6.** Thrust available and cruise power budget |
| ![](results/07_simulator_check.png) | ![](results/08_propeller_cad.png) |
| **7.** Propellers flown in the 6-DOF simulator | **8.** Solid model exported to STEP |

Numbers behind every figure are in [`results/data/`](results/data) and
[`results/summary.txt`](results/summary.txt).

## Pipeline

```
 6-DOF trim (MATLAB/Octave) ──► thrust and current requirements
                                         │
 XFOIL polars ──► Viterna extension ──► │ Adkins-Liebeck MIL design ──► tip-chord limit
 (Re 3e4 - 1e6)                          │            │
                                         ▼            ▼
                         BEMT analysis + DC motor model ──► design-space search
                                                               │
                ┌──────────────────────────────────────────────┼──────────────────┐
                ▼                                              ▼                  ▼
     STEP / STL / section curves                  CT, CQ tables (.mat, .csv)   report
     (SolidWorks, Fusion 360, CATIA)              ──► 6-DOF simulator check
```

## Quick start

```bash
git clone https://github.com/ArunJanis/UAV-Propeller-Design.git
cd UAV-Propeller-Design
pip install -r requirements.txt
pytest -q                 # 15 tests, about 30 s
python run_all.py         # full study, about 4 min on two cores
```

The cached XFOIL polars in `data/polars` let everything except
`scripts/generate_polars.py` run without XFOIL. To regenerate them, install
XFOIL 6.99 (`sudo apt install xfoil` on Debian/Ubuntu; Windows binaries from
[MIT](https://web.mit.edu/drela/Public/web/xfoil/)) and set `XFOIL_EXECUTABLE`
if it is not on the PATH. The Debian build traps floating-point exceptions
and stops on some inviscid solutions; rebuilding it without
`-ffpe-trap=invalid,zero` fixes that.

The simulator step needs GNU Octave 7+ or MATLAB R2019b+ and a clone of the
simulator next to this repository, or its path in `UAV_SIM_PATH`. Without
them, `run_all.py` re-plots the simulator results stored in `results/data`.

### Using the library

```python
import propdesign as pd

air = pd.isa(0.0)
polars = pd.load_polars("naca4412", ncrit=9)

design = pd.design_mil(n_blades=2, diameter=0.508, hub_diameter=0.0762,
                       point=pd.DesignPoint(V=25.0, rpm=4000.0, thrust=10.3, air=air),
                       polars=polars, cl_design=0.65)
rotor = pd.manufacturable(design, air=air)

op = rotor.solve(V=25.0, rpm=4000.0, air=air)
print(op.T, op.P, op.eta)

motor = pd.DCMotor(kv=145, resistance=0.042, no_load_current=1.5)
point = pd.Powertrain(rotor, motor, pd.Battery(cells=12), air).for_thrust(25.0, 10.3)
print(point.electrical_power, point.throttle)
```

### Using the outputs

| Output | Tool | How |
|---|---|---|
| `results/cad/mil_propeller.step` | SolidWorks, Fusion 360, CATIA, Inventor | Open as a part: one closed solid, millimetres, thrust along +Z |
| `results/cad/mil_propeller.stl` | Slicers, CAM | 0.1 mm chordal tolerance |
| `results/cad/sections/*.txt` | SolidWorks | Insert > Curve > Curve Through XYZ Points, then loft natively |
| `matlab/maps/*.mat` | MATLAB / Simulink | `prop.CT`, `prop.CQ` over `prop.rpm` x `prop.J` for 2-D lookup tables |
| `matlab/propulsionTable.m` | UAV-6DOF-Flight-Simulator | Drop-in replacement for `uav.propulsion` when `P.propMap` is set |
| `results/data/*.csv` | Excel, any | Geometry, performance map, design space, validation |

## Repository layout

```
propdesign/              Python package
  airfoil.py               NACA 4-digit generator, Selig files
  xfoil.py                 batch XFOIL driver
  polar.py                 polars, Viterna extension, Re interpolation
  bemt.py                  rotor model and BEMT solver
  design.py                Adkins-Liebeck design, manufacturing limit
  motor.py                 DC motor, battery, operating points
  cad.py                   CadQuery solid, STEP/STL, drawing sheet
  export.py                MATLAB tables, quadratic fits, CSV
scripts/                 validation, design study, CAD export, simulator check
matlab/                  simulator coupling (MATLAB and Octave)
data/                    UIUC measurements, cached XFOIL polars
results/                 figures, tables, CAD
tests/                   pytest suite
docs/TECHNICAL_NOTES.md  equations, assumptions, references
```

## Method

Full equations and assumptions in [docs/TECHNICAL_NOTES.md](docs/TECHNICAL_NOTES.md).

- **Sections:** XFOIL 6.99, 200 panels, two sweeps from zero incidence, isolated
  non-physical points removed; Viterna-Corrigan beyond stall; linear in log(Re);
  Prandtl-Glauert lift correction.
- **BEMT:** Ning's single-residual formulation in the inflow angle, bracketed
  and solved for all elements at once (Illinois method). Converges at static
  thrust and in the windmill region; Prandtl tip loss; Re and Mach updated with
  the induced velocities.
- **Design:** Adkins-Liebeck with profile drag. The zero tip chord of the
  optimum is raised to 25 % of maximum chord and the tip is re-twisted to keep
  the optimum circulation.
- **Powertrain:** three-constant DC motor, ideal ESC, the same model the
  simulator uses.

## Limitations

Axisymmetric inflow with no airframe interference; no 3-D stall delay, so
static thrust of a stalled inboard blade relies on the post-stall model; one
airfoil family; the stock simulator propeller is a fitted textbook model, not
a measured one; structure, flutter and noise are not assessed. The STEP file
is meant to go through FEA before any part is made.

## References

1. C. N. Adkins, R. H. Liebeck, *Design of optimum propellers*, J. Propulsion and Power 10 (5), 1994.
2. S. A. Ning, *A simple solution method for the blade element momentum equations with guaranteed convergence*, Wind Energy 17, 2014.
3. L. A. Viterna, R. D. Corrigan, *Fixed pitch rotor performance of large horizontal axis wind turbines*, NASA CP-2230, 1982.
4. M. Drela, *XFOIL: an analysis and design system for low Reynolds number airfoils*, Springer, 1989.
5. J. B. Brandt, M. S. Selig, *Propeller performance data at low Reynolds numbers*, AIAA 2011-1255, 2011; UIUC Propeller Data Site.
6. R. W. Beard, T. W. McLain, *Small Unmanned Aircraft: Theory and Practice*, Princeton University Press, 2012.

## Author

**Arun Janakiraman**, B.Tech Aerospace Engineering, Amity University, Noida.
ORCID [0009-0000-1607-2373](https://orcid.org/0009-0000-1607-2373) ·
[GitHub](https://github.com/ArunJanis)

Released under the [MIT License](LICENSE). If you use this work, see
[CITATION.cff](CITATION.cff).
