"""Solid model of a propeller for CAD (STEP) and printing/CNC (STL).

Built with CadQuery on the OpenCASCADE kernel. The STEP file opens as a
single solid in SolidWorks, Fusion 360, CATIA, Inventor and FreeCAD.

Frame: the rotation axis is +Z and points in the direction of thrust; blade 1
lies along +X and moves towards +Y, i.e. the propeller turns counter-clockwise
seen from the front (standard tractor rotation). Units are millimetres.

Each blade section is placed with

    P = r e_x + (x_pa - x) c e_c + y c e_n,
    e_c =  cos(beta) e_y + sin(beta) e_z     (trailing edge -> leading edge),
    e_n = -sin(beta) e_y + cos(beta) e_z     (towards the suction side),

where (x, y) are the unit-chord airfoil coordinates and x_pa is the pitch-axis
position as a fraction of chord.
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

from .airfoil import Airfoil
from .bemt import Rotor

try:
    import cadquery as cq
except ImportError:                     # CAD export is optional
    cq = None


@dataclass
class HubSpec:
    diameter: float = 40.0        # [mm]
    bore: float = 8.0             # motor shaft / adapter bore [mm]
    bolt_circle: float = 0.0      # pitch-circle diameter of mounting holes [mm], 0 = none
    bolt_diameter: float = 3.4    # clearance hole [mm]
    n_bolts: int = 4
    margin: float = 3.0           # axial overhang beyond the blade root [mm]
    chamfer: float = 1.0          # [mm]


def section_points(airfoil: Airfoil, r, chord, beta_deg, pitch_axis=0.30, thickness_scale=1.0):
    """3-D coordinates [mm] of one blade section (inputs in mm and degrees)."""
    b = np.radians(beta_deg)
    e_c = np.array([0.0, np.cos(b), np.sin(b)])
    e_n = np.array([0.0, -np.sin(b), np.cos(b)])
    x = airfoil.x[:, None]
    y = airfoil.y[:, None] * thickness_scale
    return np.array([r, 0.0, 0.0]) + (pitch_axis - x) * chord * e_c + y * chord * e_n


def blade_stations(rotor: Rotor, hub: HubSpec, n_span: int = 28, root_thickness: float = 0.24,
                   tip_round: float = 0.6):
    """Radii, chords, twists and thickness scales [mm, mm, deg, -] of the CAD sections.

    Inboard of the aerodynamic root the blade is carried into the hub with a
    thicker section of constant pitch (the root fairing). Over the outermost
    `tip_round` tip-chords the planform is closed with an elliptical tip.
    """
    R = rotor.radius * 1e3
    r_aero0 = rotor.hub_radius * 1e3
    c_fun = PchipInterpolator(rotor.r * 1e3, rotor.chord * 1e3)
    b_fun = PchipInterpolator(rotor.r * 1e3, rotor.twist)
    c_tip = float(c_fun(R))
    t_base = 0.12

    # root fairing: from inside the hub to the first aerodynamic station
    r_root = np.array([0.45, 0.75]) * hub.diameter / 2.0
    c0, b0 = float(c_fun(r_aero0)), float(b_fun(r_aero0))
    root = [(r, 0.85 * c0, b0, root_thickness / t_base) for r in r_root]

    # aerodynamic span, ending where the tip rounding starts
    r_cap = R - tip_round * c_tip
    s = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, n_span)))
    r_span = r_aero0 + (r_cap - r_aero0) * s
    k = np.clip((r_span - r_aero0) / (0.25 * (R - r_aero0)), 0.0, 1.0)
    t_scale = (root_thickness / t_base) * (1 - k) + 1.0 * k      # thicken towards the root
    span = [(r, float(c_fun(r)), float(b_fun(r)), ts) for r, ts in zip(r_span, t_scale)]

    # elliptical tip closure
    th = np.linspace(0.0, np.radians(80.0), 6)[1:]
    c_cap = float(c_fun(r_cap))
    cap = [(r_cap + (R - r_cap) * np.sin(t), c_cap * np.cos(t), float(b_fun(R)), 1.0) for t in th]
    return root + span + cap


def _wire(points):
    vecs = [cq.Vector(*p) for p in points]
    spline = cq.Edge.makeSpline(vecs)
    if (vecs[0] - vecs[-1]).Length > 1e-6:
        te = cq.Edge.makeLine(vecs[-1], vecs[0])
        return cq.Wire.assembleEdges([spline, te])
    return cq.Wire.assembleEdges([spline])


def build_blade(rotor: Rotor, airfoil: Airfoil, hub: HubSpec, pitch_axis=0.30, **kwargs):
    af = airfoil.resampled(45)
    wires = [_wire(section_points(af, r, c, b, pitch_axis, ts))
             for r, c, b, ts in blade_stations(rotor, hub, **kwargs)]
    return cq.Solid.makeLoft(wires, ruled=False)


def build_propeller(rotor: Rotor, airfoil: Airfoil, hub: HubSpec = HubSpec(),
                    pitch_axis: float = 0.30, **kwargs):
    """Single solid: hub plus rotor.n_blades lofted blades."""
    if cq is None:
        raise ImportError("CAD export needs CadQuery: pip install cadquery")
    blade = build_blade(rotor, airfoil, hub, pitch_axis, **kwargs)

    bb = blade.BoundingBox()
    z0, z1 = bb.zmin - hub.margin, bb.zmax + hub.margin
    body = (cq.Workplane("XY").workplane(offset=z0)
            .circle(hub.diameter / 2.0).extrude(z1 - z0)
            .edges().chamfer(hub.chamfer))
    for k in range(rotor.n_blades):
        body = body.union(cq.Workplane("XY").add(
            blade.rotate(cq.Vector(0, 0, 0), cq.Vector(0, 0, 1), 360.0 * k / rotor.n_blades)))

    cut = cq.Workplane("XY").workplane(offset=z0 - 1).circle(hub.bore / 2.0).extrude(z1 - z0 + 2)
    if hub.bolt_circle > 0 and hub.n_bolts > 0:
        ang = np.linspace(0, 2 * np.pi, hub.n_bolts, endpoint=False) + np.pi / hub.n_bolts
        pts = [(hub.bolt_circle / 2 * np.cos(a), hub.bolt_circle / 2 * np.sin(a)) for a in ang]
        cut = cut.union(cq.Workplane("XY").workplane(offset=z0 - 1).pushPoints(pts)
                        .circle(hub.bolt_diameter / 2.0).extrude(z1 - z0 + 2))
    return body.cut(cut)


def export(model, folder, stem: str, stl_tolerance: float = 0.1):
    """Write <stem>.step and <stem>.stl; returns the two paths."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    step = folder / f"{stem}.step"
    stl = folder / f"{stem}.stl"
    cq.exporters.export(model, str(step))
    cq.exporters.export(model, str(stl), tolerance=stl_tolerance, angularTolerance=0.2)
    return step, stl


def check_solid(model) -> dict:
    """Validity, volume [mm^3] and bounding box [mm] of the exported solid."""
    shape = model.val() if hasattr(model, "val") else model
    bb = shape.BoundingBox()
    return dict(valid=bool(shape.isValid()), n_solids=len(shape.Solids()),
                volume=float(shape.Volume()),
                bbox=(bb.xmin, bb.xmax, bb.ymin, bb.ymax, bb.zmin, bb.zmax))


def write_section_curves(rotor: Rotor, airfoil: Airfoil, hub: HubSpec, folder,
                         pitch_axis: float = 0.30, **kwargs):
    """One text file of X Y Z [mm] per blade section.

    SolidWorks reads these with Insert > Curve > Curve Through XYZ Points;
    Fusion 360 and CATIA import them as point sets or splines. Useful when the
    blade is to be re-lofted or modified natively in the CAD package.
    """
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    af = airfoil.resampled(45)
    paths = []
    for k, (r, c, b, ts) in enumerate(blade_stations(rotor, hub, **kwargs)):
        pts = section_points(af, r, c, b, pitch_axis, ts)
        path = folder / f"section_{k:02d}_r{r:06.1f}mm.txt"
        np.savetxt(path, pts, fmt="%.4f")
        paths.append(path)
    return paths


def _view(tri, normals, elev, azim):
    """Orthographic projection: 2-D polygons, depth order and Lambert shading."""
    e, a = np.radians(elev), np.radians(azim)
    eye = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])
    right = np.cross([0.0, 0.0, 1.0], eye) if abs(eye[2]) < 0.999 else np.array([1.0, 0.0, 0.0])
    right /= np.linalg.norm(right)
    up = np.cross(eye, right)
    front = normals @ eye > 0.0                  # back-face culling (outward normals)
    tri, normals = tri[front], normals[front]
    xy = np.stack([tri @ right, tri @ up], axis=-1)
    depth = (tri @ eye).mean(axis=1)
    light = 0.75 * eye + 0.45 * up + 0.35 * right
    light /= np.linalg.norm(light)
    lam = np.clip(normals @ light, 0.0, 1.0)
    base = np.array([0.169, 0.353, 0.608])
    colors = np.clip(base * (0.32 + 0.68 * lam)[:, None] + 0.30 * lam[:, None] ** 14, 0, 1)
    order = np.argsort(depth)
    return xy[order], colors[order]


def render(model, path, rotor: Rotor = None, airfoil: Airfoil = None, hub: HubSpec = HubSpec(),
           title: str = "", pitch_axis: float = 0.30):
    """Drawing sheet: shaded front view, isometric close-up and section stack.

    The tessellated solid is projected orthographically and painted back to
    front with matplotlib, so it renders headless without OpenGL.
    """
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    shape = model.val() if hasattr(model, "val") else model
    verts, tris = shape.tessellate(0.05, 0.1)
    V = np.array([[v.x, v.y, v.z] for v in verts])
    tri = V[np.array(tris)]
    nrm = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    nrm /= np.linalg.norm(nrm, axis=1, keepdims=True) + 1e-12
    R = np.abs(V[:, 0]).max()

    fig = plt.figure(figsize=(12, 7.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.62, 1.0], hspace=0.18, wspace=0.12)

    def panel(ax, elev, azim, label, xlim=None, ylim=None):
        xy, col = _view(tri, nrm, elev, azim)
        ax.add_collection(PolyCollection(xy, facecolors=col, edgecolors=col, linewidths=0.15))
        ax.autoscale_view()
        if xlim:
            ax.set_xlim(*xlim)
        if ylim:
            ax.set_ylim(*ylim)
        ax.set_aspect("equal")
        ax.set_axis_off()
        ax.set_title(label, fontsize=10, fontweight="bold", loc="left")

    ax = fig.add_subplot(gs[0, :])
    panel(ax, 90.0, -90.0, f"Front view, from ahead (rotation counter-clockwise), D = {2 * R:.0f} mm")
    ax = fig.add_subplot(gs[1, 0])
    xy, _ = _view(tri, nrm, 28.0, -58.0)
    pts = xy.reshape(-1, 2)
    panel(ax, 28.0, -58.0, "Hub and inboard blade, isometric",
          xlim=(-0.32 * R, 0.30 * R), ylim=(pts[:, 1].min() - 2, pts[:, 1].max() + 2))

    ax = fig.add_subplot(gs[1, 1])
    if rotor is not None and airfoil is not None:
        af = airfoil.resampled(45)
        st = blade_stations(rotor, hub)
        rs = np.array([s[0] for s in st])
        fr = (0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.98)
        pick = [int(np.argmin(np.abs(rs - f * R))) for f in fr]
        cmap = plt.get_cmap("Blues")
        for j, k in enumerate(pick):
            r, c, b, ts = st[k]
            p = section_points(af, r, c, b, pitch_axis, ts)
            ax.plot(p[:, 1], p[:, 2], color=cmap(0.35 + 0.6 * j / len(pick)), lw=1.4,
                    label=f"r/R = {r / R:.2f}")
        ax.set_aspect("equal")
        ax.set_xlabel("Y, direction of rotation [mm]")
        ax.set_ylabel("Z, thrust direction [mm]")
        ax.set_title("Section stack seen from the tip", fontsize=10, fontweight="bold", loc="left")
        ax.legend(fontsize=7.5, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False)
        ax.grid(True, color="#e3e6ea")
    else:
        ax.set_axis_off()
    if title:
        fig.suptitle(title, fontsize=12, fontweight="bold", y=0.99)
    fig.savefig(path, dpi=150, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    return Path(path)
