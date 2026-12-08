# Technical notes

Equations, assumptions and numerical choices behind `propdesign`. Symbols:
B blades, R tip radius, r local radius, xi = r/R, c chord, beta pitch angle,
phi inflow angle, alpha = beta - phi, V flight speed, Omega shaft speed,
n = Omega/2pi, D = 2R, J = V/(nD).

## 1. Section aerodynamics

**XFOIL polars.** `propdesign/xfoil.py` runs XFOIL 6.99 in batch mode with
200 panels and 200 viscous iterations per point. Each polar is two sweeps
started at zero incidence (0 -> +22 deg and -0.5 -> -14 deg), so each sweep
marches from a converged attached boundary layer. Isolated points that sit
far off the line through their neighbours are removed (`Polar.cleaned`).

**Stall and post-stall.** Marching out from zero incidence, stall is the
extreme of Cl reached before Cl falls back by more than 0.05; converged XFOIL
points beyond it are discarded. From there to +/-180 deg the polar follows
Viterna and Corrigan (1982):

    Cl = A1 sin 2a + A2 cos^2 a / sin a,    Cd = B1 sin^2 a + B2 cos a,
    B1 = Cd_max,  A1 = B1 / 2,
    A2 = (Cl_s - Cd_max sin a_s cos a_s) sin a_s / cos^2 a_s,
    B2 = (Cd_s - Cd_max sin^2 a_s) / cos a_s,     Cd_max = 1.11 + 0.018 AR,

anchored separately at the positive and negative stall points, mirrored with
70 % lift past 90 deg and blended to zero lift at 180 deg.

**Reynolds and Mach.** Coefficients are interpolated linearly in alpha and in
log(Re) between tabulated polars, held at the end polars outside the range.
Lift is scaled by the Prandtl-Glauert factor 1/sqrt(1 - M^2) (M capped at 0.7),
in both the analysis and the design method.

**Transition.** The e^N amplification ratio Ncrit is the largest modelling
uncertainty at the blade Reynolds numbers of small propellers (2e4 to 1e5).
Two polar sets are shipped, Ncrit = 9 (quiet free stream, XFOIL default) and
Ncrit = 5 (earlier transition). The design study uses Ncrit = 9 and repeats
the final comparison with Ncrit = 5.

## 2. Blade element momentum theory

Momentum balance on an annulus, with the Prandtl factor F, gives

    a / (1 + a)  = k  = sigma' cn / (4 F sin^2 phi),
    a' / (1 - a') = k' = sigma' ct / (4 F sin phi cos phi),
    sigma' = B c / (2 pi r),  cn = Cl cos phi - Cd sin phi,  ct = Cl sin phi + Cd cos phi.

Eliminating a and a' (Ning, 2014) and multiplying by sin phi gives the
residual solved in `propdesign/bemt.py`:

    R(phi) = sin^2 phi - lambda sin phi cos phi - sigma'/(4F) (cn + lambda ct),
    lambda = V / (Omega r).

For a section at positive pitch, R < 0 as phi -> 0+ and R > 0 at phi = pi/2,
so a root is always bracketed. At V = 0 the residual reduces to k = 1, the
hover balance, so static thrust needs no special case. All blade elements are
solved together with a vectorised Illinois (modified regula falsi) iteration
to |R| < 1e-12. Re and M depend on the converged inflow, so the solve is
wrapped in three outer updates.

    F_tip = (2/pi) acos(exp(-B (R - r) / (2 r sin phi)))

The hub loss factor is available but off by default: the spinner closes the
root. Loads are integrated with the midpoint rule over 40 cosine-spaced
elements; geometry is interpolated onto them with PCHIP.

    dT/dr = 1/2 rho W^2 B c cn,   dQ/dr = 1/2 rho W^2 B c ct r,   W = Omega r (1 - a') / cos phi.

The last form of W stays valid at static thrust, where V(1 + a) is undefined.

Coefficients: CT = T/(rho n^2 D^4), CQ = Q/(rho n^2 D^5), CP = 2 pi CQ,
eta = J CT / CP, static figure of merit FM = CT^1.5 / (sqrt(pi/2) CP).

## 3. Minimum induced loss design

`design_mil` implements Adkins and Liebeck (1994) for a thrust or power
requirement. With the displacement velocity ratio zeta = v'/V,

    phi_t = atan(lambda (1 + zeta/2)),    tan phi = tan phi_t / xi,
    F = (2/pi) acos(exp(-B (1 - xi) / (2 sin phi_t))),
    G = F x cos phi sin phi,              x = Omega r / V,
    W c = 4 pi lambda G V R zeta / (Cl B),
    epsilon = Cd/Cl at the design Cl and local Re,

and the integrals I1, I2, J1, J2 of the paper give

    zeta = I1/(2 I2) - sqrt((I1/(2 I2))^2 - Tc/I2),    Pc = J1 zeta + J2 zeta^2,

iterated to |delta zeta| < 1e-10. The incidence for the design Cl is looked up
on the attached branch of the polar at the local Re and Mach number.

**Manufacturing limit at the tip.** The optimum chord vanishes at the tip.
`manufacturable` raises it outboard of r/R = 0.6 to a floor of 25 % of the
maximum chord, c = sqrt(c_opt^2 + (w c_floor)^2) with a smoothstep weight w,
and re-twists those sections so that each still carries its optimum lift
c Cl. The circulation distribution, and with it the minimum-induced-loss
character, is kept; the cost is the profile drag of the wider tip.

**Consistency check.** At the selected design point the independent BEMT
re-analysis of the A&L blade gives +0.8 % thrust and +0.001 efficiency.

## 4. Motor and powertrain

Brushless DC motor with ideal ESC, as in the companion 6-DOF simulator:

    V_in = throttle V_batt,   i = (V_in - Ke Omega) / R_m,   Q = Kt (i - i0),   Kt = Ke = 60/(2 pi KV).

`Powertrain.at_throttle` solves Q_motor(Omega) = Q_prop(Omega) with Brent's
method; `for_thrust` finds the shaft speed for a required thrust and returns
the current, voltage and throttle needed. Battery power is V_in i.

## 5. Design study

| Item | Value |
|---|---|
| Aircraft | Aerosonde model of UAV-6DOF-Flight-Simulator, 11 kg, rho = 1.2682 kg/m^3 |
| Powertrain | 145 KV, 0.042 ohm, i0 = 1.5 A, 12S (44.4 V), 10 Ah, 80 % usable |
| Fixed | D = 20 in, 2 blades, NACA 4412, aerodynamic root at r/R = 0.15 |
| Variables | design shaft speed 2500-5500 rpm, design Cl 0.30-0.90 |
| Objective | battery power at 25 m/s level cruise |
| Constraints | thrust for a 10 deg climb at 25 m/s and for level flight at 32 m/s at full throttle; static thrust >= 0.5 W; full-throttle current <= stock peak (40.4 A) at 0, 4, ..., 32 m/s; tip Mach <= 0.6 |

Coarse grid (100 rpm x 0.05 Cl), then a fine grid (20 rpm x 0.01 Cl) around
the best feasible point. The reference blade (UIUC APC Thin Electric 10x7
geometry scaled to 20 in) is optimised over a chord scale factor and a
uniform pitch offset under the same constraints.

## 6. Simulator coupling

Thrust targets come from the simulator's own trim
(`matlab/requirementsFromSimulator.m`). New propellers go back in as 2-D
tables CT(J, rpm), CQ(J, rpm) read by `matlab/propulsionTable.m`, which keeps
the interface of `uav.propulsion` and solves the torque balance on a bracket.
A quadratic CT(J), CQ(J) as used by the stock model is also fitted, but for
the designed blade its largest residual over the flight envelope is about
30 % of CT: the inboard sections stall at low J and the curve is not quadratic.

## 7. Known limitations

- Steady, axisymmetric inflow: no fuselage or wing blockage, no inflow angle.
- No 3-D stall delay: at static thrust the inboard blade is past stall and
  rests on the Viterna model.
- Single section family; the thickened root fairing in the CAD model is not
  represented aerodynamically (r/R < 0.15).
- The stock propeller of the simulator is a fitted textbook model, not a
  measured propeller.
- Blade strength, flutter and noise are not assessed. The STEP file is
  intended for structural FEA before manufacture.

## References

- C. N. Adkins, R. H. Liebeck, Design of optimum propellers, J. Propulsion and Power 10 (5) (1994) 676-682.
- S. A. Ning, A simple solution method for the blade element momentum equations with guaranteed convergence, Wind Energy 17 (2014) 1327-1345.
- L. A. Viterna, R. D. Corrigan, Fixed pitch rotor performance of large horizontal axis wind turbines, NASA CP-2230 (1982) 69-85.
- M. Drela, XFOIL: an analysis and design system for low Reynolds number airfoils, in: Low Reynolds Number Aerodynamics, Springer (1989) 1-12.
- J. B. Brandt, M. S. Selig, Propeller performance data at low Reynolds numbers, AIAA Paper 2011-1255 (2011).
- R. W. Beard, T. W. McLain, Small Unmanned Aircraft: Theory and Practice, Princeton University Press (2012).
