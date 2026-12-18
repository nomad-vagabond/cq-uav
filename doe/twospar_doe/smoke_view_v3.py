"""
Viewing helpers for the v3 smoke test (smoke_v3.ipynb): rebuild the smoke consoles from the
saved results, show them in the 3D viewer, and draw the section cuts and the part models
(METHODOLOGY_v3.md 2.3) that the DoE recorded for them.

All section drawings use the dataset frame: x along the chord from the local leading edge,
y normal to the chord, in mm.
"""

import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from run_doe_v2 import (StudyConfigV2, STAGES, PARTS, build_console, load_airfoil,   ## also sets up sys.path
                        DEFAULT_AIRFOIL, DEFAULT_AIRFOIL_GROUP, default_out_dir, check_airfoil)
from run_doe_v3 import cut_section, shear_geometry, _rectangle
from coupling import PART_SET, part_column
from datasets_v3 import COMPONENTS, PART_MODELS

import cadquery as cq
from OCP.BRepTools import BRepTools_WireExplorer
from OCP.TopAbs import TopAbs_REVERSED


SMOKE_RESULTS = os.path.join(HERE, "results", "v3_smoke")
INPUTS = ["c_r_mm", "L_mm", "TR", "tf_rel_root"]

## part colours: one categorical hue per component (validated default slots), chart chrome in greys
PART_COLORS = {"front": "#2f6fd6", "rear": "#d9822b", "foam": "#3aa676"}
INK, INK_2, GRID = "#191919", "#666666", "#e7e7e7"
CAD_COLORS = {"front": cq.Color(0.18, 0.44, 0.84, 0.45), "rear": cq.Color(0.85, 0.51, 0.17, 0.45),
              "foam": cq.Color(0.78, 0.80, 0.78, 0.25)}
CAD_SECTION_COLORS = {"front": cq.Color(0.18, 0.44, 0.84), "rear": cq.Color(0.85, 0.51, 0.17),
                      "foam": cq.Color(0.23, 0.65, 0.46)}


## Results
def smoke_results(airfoil=DEFAULT_AIRFOIL, group=DEFAULT_AIRFOIL_GROUP):
    """Smoke-results folder of run_doe_v3.py --smoke --airfoil <airfoil> (short names accepted)"""
    return default_out_dir("v3", check_airfoil(group, airfoil), smoke=True)


def load_smoke(results=SMOKE_RESULTS):
    """(config dict, consoles of all stages with a 'stage' column, stations of all stages)"""
    if not os.path.isdir(os.path.join(results, "main")):
        raise FileNotFoundError(f"No smoke results in {results}: run run_doe_v3.py --stage all --smoke first")
    consoles, stations, config = [], [], None
    for stage in STAGES:
        d = os.path.join(results, stage)
        if not os.path.isdir(d):
            continue
        with open(os.path.join(d, "config.json")) as f:
            config = config or json.load(f)
        consoles.append(pd.read_csv(os.path.join(d, "consoles.csv")).assign(stage=stage))
        stations.append(pd.read_csv(os.path.join(d, "stations.csv")).assign(stage=stage))
    consoles = pd.concat(consoles, ignore_index=True)
    consoles.insert(0, "console", [f"{s[0].upper()}{i}" for i, s in enumerate(consoles.stage)])
    stations = pd.concat(stations, ignore_index=True).merge(consoles[["console", "stage", *INPUTS]],
                                                            on=["stage", *INPUTS])
    return config, consoles, stations


def overview(consoles):
    """Table of the smoke consoles: inputs, spar thicknesses, CAD mass and centre of gravity"""
    cols = ["console", "stage", "c_r_mm", "L_mm", "TR", "tf_rel_root", "t_front_mm", "t_rear_mm",
            "mass_kg", "struct_mass_share", "z_cg_over_L", "x_cg_mm", "status", "runtime_s"]
    return consoles[cols].round(4).set_index("console")


def part_models(stations, console, eta):
    """The 14 part models of every component at one station (display names; rows = models)"""
    row = stations[(stations.console == console) & np.isclose(stations.eta, eta)].iloc[0]
    data = {COMPONENTS[k][0]: [row[part_column(k, n)] for n in PART_SET] for k in PARTS.values()}
    return pd.DataFrame(data, index=[PART_MODELS[n][0] for n in PART_SET])


## CAD
class SmokeConsoles:
    """Rebuilds smoke consoles on demand (the airfoil is loaded once)"""

    def __init__(self, config, consoles):
        fields = StudyConfigV2.__dataclass_fields__
        self.config = StudyConfigV2(**{k: v for k, v in config.items() if k in fields})
        self.consoles = consoles.set_index("console")
        self.airfoil = load_airfoil(self.config)
        self._cache = {}

    def __call__(self, console):
        if console not in self._cache:
            r = self.consoles.loc[console]
            c = self.config
            self._cache[console] = build_console(c, self.airfoil, 2 * r.L_mm, r.c_r_mm, r.TR, r.tf_rel_root * r.c_r_mm,
                                                 c.tr_over_tf, c.x_ch_front, c.x_ch_rear)
        return self._cache[console]

    def cut(self, console, eta):
        """(CompositeSection, {part name: [faces]}) at eta"""
        return cut_section(self(console), eta, self.config.end_rel_tol)


def console_assembly(console, etas=(), section_parts=None, offset=(0, 0, 0), name="", rel_tol=1e-6):
    """
    cq.Assembly of one console: translucent solids and opaque section faces at the given eta.
    offset moves the whole console (for side-by-side layouts).
    """
    assy = cq.Assembly(name=name or None, loc=cq.Location(cq.Vector(*offset)))
    for part, (body, _) in console.structural_parts().items():
        short = PARTS[part]
        assy.add(body, name=f"{short}", color=CAD_COLORS[short])
    for i, eta in enumerate(etas):
        _, faces = cut_section(console, eta, rel_tol)
        for part, fs in faces.items():
            short = PARTS[part]
            if section_parts and short not in section_parts:
                continue
            for j, f in enumerate(fs):
                assy.add(f, name=f"cut_{i}_{short}_{j}", color=CAD_SECTION_COLORS[short])
    return assy


def layout_assembly(build, consoles, etas=(0.0,), gap=60.0):
    """All given consoles side by side along x (root chord order), each with section faces at etas"""
    assy, x = cq.Assembly(name="smoke_consoles"), 0.0
    for console in consoles:
        con = build(console)
        assy.add(console_assembly(con, etas, offset=(x, 0, 0), name=console, rel_tol=build.config.end_rel_tol),
                 name=console)
        x += con.root_chord + gap
    return assy


## Section drawings
def _face_path(face, x0):
    """matplotlib Path of a planar face (outer wire and holes), shifted by -x0 along x"""
    verts, codes = [], []
    for wire in [face.outerWire(), *face.innerWires()]:
        pts = []
        explorer = BRepTools_WireExplorer(wire.wrapped)
        while explorer.More():          ## edges in wire order, each sampled from its start vertex
            edge = cq.Edge(explorer.Current())
            ts = np.linspace(0, 1, 60 if edge.geomType() != "LINE" else 2)
            ps = edge.positions(ts)
            if explorer.Orientation() == TopAbs_REVERSED:
                ps = ps[::-1]
            pts += [(p.x - x0, p.y) for p in ps[:-1]]
            explorer.Next()
        verts += pts + [pts[0]]
        codes += [Path.MOVETO] + [Path.LINETO] * (len(pts) - 1) + [Path.CLOSEPOLY]
    return Path(verts, codes)


def _draw_faces(ax, faces, x0, **kw):
    for f in faces:
        ax.add_patch(PathPatch(_face_path(f, x0), **kw))


def _cut_pieces(faces, region):
    out = []
    for f in faces:
        out += f.intersect(region).Faces()
    return out


def _cut_edges(faces, line):
    out = []
    for f in faces:
        out += f.intersect(line).Edges()
    return out


def plot_section(build, stations, console, eta):
    """
    Section of a smoke console at eta: the full section with every part's centroid, bounding
    box and the neutral axis, then one panel per part with the shear-model geometry:
    the area above the centroidal x-axis (Q upper), the area aft of the centroidal y-axis
    (Q aft), and the cuts along those axes whose lengths are b and h.
    """
    row = stations[(stations.console == console) & np.isclose(stations.eta, eta)].iloc[0]
    sec, faces = build.cut(console, eta)
    x_le, z = row.x_le_mm, sec.z

    fig = plt.figure(figsize=(12, 10.5), layout="constrained")
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.0, 2.2])
    ax = fig.add_subplot(gs[0, :])
    panels = {"foam": gs[1, :], "front": gs[2, 0], "rear": gs[2, 1]}
    for part, fs in faces.items():
        k = PARTS[part]
        _draw_faces(ax, fs, x_le, facecolor=PART_COLORS[k], alpha=0.35 if k == "foam" else 0.9,
                    edgecolor=PART_COLORS[k], linewidth=0.8)
        ax.add_patch(Rectangle((row[part_column(k, "x_min_mm")], row[part_column(k, "y_min_mm")]),
                               row[part_column(k, "x_max_mm")] - row[part_column(k, "x_min_mm")],
                               row[part_column(k, "y_max_mm")] - row[part_column(k, "y_min_mm")],
                               fill=False, edgecolor=PART_COLORS[k], linestyle=":", linewidth=1))
        ax.plot(row[part_column(k, "x_c_mm")], row[part_column(k, "y_c_mm")], marker="o", markersize=7,
                color=PART_COLORS[k], markeredgecolor="white", markeredgewidth=1.5, zorder=5)
    ax.axhline(row.y_na_mm, color=INK, linewidth=0.8, linestyle="--")
    ax.axvline(row.x_na_mm, color=INK, linewidth=0.8, linestyle="--")
    ax.annotate("neutral axis (plywood/XPS)", (row.x_na_mm, row.y_na_mm), xytext=(6, 6),
                textcoords="offset points", fontsize=8, color=INK_2)
    ax.set_aspect("equal")
    ax.autoscale_view()
    ax.set_xlabel("x from the local leading edge [mm]")
    ax.set_ylabel("y [mm]")
    airfoil = build.config.airfoil_name.split(" (")[0]
    ax.set_title(f"{airfoil}, {console}: cr = {row.c_r_mm:.4g} mm, TR = {row.TR:.3g}, tf/cr = {100*row.tf_rel_root:.3g} %, "
                 f"η = {eta:g} (chord {row.chord_mm:.1f} mm). Dots: part centroids; dotted: bounding boxes",
                 loc="left", fontsize=10)
    ax.legend(handles=[Line2D([], [], color=PART_COLORS[k], linewidth=6, label=COMPONENTS[k][0].replace("_", " "))
                       for k in PARTS.values()], loc="upper right", fontsize=8, frameon=False)

    for part, fs in faces.items():
        k = PARTS[part]
        a = fig.add_subplot(panels[k])
        xc, yc = row[part_column(k, "x_c_mm")] + x_le, row[part_column(k, "y_c_mm")]
        g = shear_geometry(fs, xc, yc, z)
        bb = [f.BoundingBox() for f in fs]
        x0, x1 = min(b.xmin for b in bb), max(b.xmax for b in bb)
        y0, y1 = min(b.ymin for b in bb), max(b.ymax for b in bb)
        pad = 0.1 * max(x1 - x0, y1 - y0) + 1.0
        upper = _cut_pieces(fs, _rectangle(x0 - pad, x1 + pad, yc, y1 + pad, z))
        aft = _cut_pieces(fs, _rectangle(xc, x1 + pad, y0 - pad, y1 + pad, z))
        b_cut = _cut_edges(fs, cq.Edge.makeLine(cq.Vector(x0 - pad, yc, z), cq.Vector(x1 + pad, yc, z)))
        h_cut = _cut_edges(fs, cq.Edge.makeLine(cq.Vector(xc, y0 - pad, z), cq.Vector(xc, y1 + pad, z)))

        _draw_faces(a, fs, x_le, facecolor="none", edgecolor=PART_COLORS[k], linewidth=1)
        _draw_faces(a, upper, x_le, facecolor=PART_COLORS[k], alpha=0.35, edgecolor="none")
        _draw_faces(a, aft, x_le, facecolor="none", edgecolor=PART_COLORS[k], hatch="////", linewidth=0, alpha=0.6)
        for e in b_cut:
            p = [e.startPoint(), e.endPoint()]
            a.plot([q.x - x_le for q in p], [q.y for q in p], color=INK, linewidth=2.5, solid_capstyle="butt")
        for e in h_cut:
            p = [e.startPoint(), e.endPoint()]
            a.plot([q.x - x_le for q in p], [q.y for q in p], color=INK_2, linewidth=2.5, solid_capstyle="butt")
        a.plot(xc - x_le, yc, marker="o", color=PART_COLORS[k], markeredgecolor="white", markersize=7, zorder=5)
        a.set_xlim(x0 - x_le - 0.05 * (x1 - x0), x1 - x_le + 0.05 * (x1 - x0))
        a.set_ylim(y0 - 0.05 * (y1 - y0), y1 + 0.05 * (y1 - y0))
        if k == "foam":
            a.set_aspect("equal")
        a.set_xlabel("x [mm]" + ("" if k == "foam" else " (stretched)"))
        sep = "  ·  " if k == "foam" else "\n"
        a.set_title(f"{COMPONENTS[k][0].replace('_', ' ')}: shear-model geometry\n"
                    f"Q upper = {g['Q_upper_mm3']:.4g} mm³ (shaded), b = {g['b_mm']:.4g} mm (black cut){sep}"
                    f"Q aft = {g['Q_aft_mm3']:.4g} mm³ (hatched), h = {g['h_mm']:.4g} mm (grey cut)",
                    loc="left", fontsize=8.5)
        stored = (row[part_column(k, "Q_upper_mm3")], row[part_column(k, "b_mm")],
                  row[part_column(k, "Q_aft_mm3")], row[part_column(k, "h_mm")])
        recomputed = (g["Q_upper_mm3"], g["b_mm"], g["Q_aft_mm3"], g["h_mm"])
        dev = max(abs(s / r - 1) for s, r in zip(stored, recomputed) if r)
        a.text(0.02, 0.02, f"vs. stations.csv: {dev:.1e}", transform=a.transAxes, fontsize=7.5, color=INK_2)
    return fig


## Spanwise models
def plot_component_models(stations, component, stage="main", airfoil=""):
    """
    All 14 models of one component against eta, one line per smoke console of the stage.
    Colour: root chord (light = smallest); line style: taper ratio; marker: tf/cr.
    """
    st = stations[stations.stage == stage]
    crs, trs, tfs = (sorted(st[c].unique()) for c in ("c_r_mm", "TR", "tf_rel_root"))
    shades = dict(zip(crs, np.linspace(0.35, 1.0, len(crs))))
    styles = dict(zip(trs, ["-", "--", ":", "-."]))
    markers = dict(zip(tfs, ["o", "s", "^", "D"]))
    base = np.array(matplotlib_rgb(PART_COLORS[component]))

    fig, axes = plt.subplots(4, 4, figsize=(13, 10), sharex=True)
    for ax, name in zip(axes.flat, PART_SET):
        col = part_column(component, name)
        for console, s in st.groupby("console"):
            s = s.sort_values("eta")
            r = s.iloc[0]
            color = 1 - shades[r.c_r_mm] * (1 - base)
            ax.plot(s.eta, s[col], linestyle=styles[r.TR], marker=markers[r.tf_rel_root], markersize=4,
                    color=color, linewidth=1.3)
        ax.set_title(PART_MODELS[name][0], loc="left", fontsize=9)
        if name.endswith(("mm2", "mm3", "mm4")) and (st[col] > 0).all():
            ax.set_yscale("log")
    for ax in axes.flat[len(PART_SET):]:
        ax.axis("off")
    for ax in axes[-1]:
        ax.set_xlabel("η")
    for ax in axes[-2, len(PART_SET) % 4:]:
        ax.xaxis.set_tick_params(labelbottom=True)
        ax.set_xlabel("η")
    handles = ([Line2D([], [], color=1 - shades[c] * (1 - base), linewidth=4, label=f"cr = {c:g} mm") for c in crs]
               + [Line2D([], [], color=INK_2, linestyle=styles[t], label=f"TR = {t:g}") for t in trs]
               + [Line2D([], [], color=INK_2, marker=markers[t], linestyle="none", label=f"tf/cr = {100*t:g} %")
                  for t in tfs])
    axes.flat[-1].legend(handles=handles, loc="center", frameon=False, fontsize=9)
    fig.suptitle(f"{airfoil + ', ' if airfoil else ''}{COMPONENTS[component][0].replace('_', ' ')}: the 14 primary "
                 f"models at the {stage} smoke consoles (log scale where all values are positive)", x=0.01, ha="left")
    fig.tight_layout()
    return fig


def matplotlib_rgb(hex_color):
    h = hex_color.lstrip("#")
    return [int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)]
