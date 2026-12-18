"""
Design of experiments v3 for the two-spar wing console: the part model set of every
structural part, including the shear-stress geometry (see METHODOLOGY_v3.md, sections 2.3
and 3.5).

Same grids, stages and console records as run_doe_v2.py. Every station additionally records,
for each part k (front, rear, foam), from the cut faces:

    Q_upper_k_mm3   first moment, about the part's centroidal axis parallel to x, of the
                    part's area above that axis
    b_k_mm          total width of the part along that axis (sum over its pieces)
    Q_aft_k_mm3     first moment, about the part's centroidal axis parallel to y, of the
                    part's area aft of that axis
    h_k_mm          total height of the part along that axis (sum over its pieces)

Results go to results/v3/<stage>/ (consoles.csv, stations.csv, config.json).

Usage (from the repository root):

    .venv14/bin/python doe/twospar_doe/run_doe_v3.py --stage all --workers 12
    .venv14/bin/python doe/twospar_doe/run_doe_v3.py --stage all --workers 12 --eta-spacing adaptive
    .venv14/bin/python doe/twospar_doe/run_doe_v3.py --stage all --smoke    # -> results/v3_smoke/
    .venv14/bin/python doe/twospar_doe/run_doe_v3.py --stage all --workers 12 --airfoil "NACA 2412"
                                                                            # -> results/v3_naca2412/
"""

import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from run_doe_v2 import (StudyConfigV2, GRIDS, ETA_SPACINGS, STAGES, PARTS, run_stage, load_airfoil,
                        section_record_v2, DEFAULT_AIRFOIL, DEFAULT_AIRFOIL_GROUP, default_out_dir, check_airfoil)                    ## run_doe_v2 also puts the repository on sys.path

import cadquery as cq
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from cquav.wing.composite_section import FaceProperties, PartSection, CompositeSection, section_faces


## Shear geometry of a part from its cut faces
def _rectangle(x0, x1, y0, y1, z):
    pts = [cq.Vector(x0, y0, z), cq.Vector(x1, y0, z), cq.Vector(x1, y1, z), cq.Vector(x0, y1, z)]
    return cq.Face.makeFromWires(cq.Wire.makePolygon(pts, close=True))


def _area_and_centroid(shape):
    props = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape.wrapped, props)
    c = props.CentreOfMass()
    return props.Mass(), c.X(), c.Y()


def _length(shape):
    props = GProp_GProps()
    BRepGProp.LinearProperties_s(shape.wrapped, props)
    return props.Mass()


def shear_geometry(faces, xc, yc, z):
    """
    Q_upper, b, Q_aft, h [mm^3, mm] of a part made of `faces` (planar, in the plane z),
    about its centroid (xc, yc) [mm]
    """
    bb = [f.BoundingBox() for f in faces]
    x0, x1 = min(b.xmin for b in bb), max(b.xmax for b in bb)
    y0, y1 = min(b.ymin for b in bb), max(b.ymax for b in bb)
    pad = 0.1 * max(x1 - x0, y1 - y0) + 1.0
    upper = _rectangle(x0 - pad, x1 + pad, yc, y1 + pad, z)
    aft = _rectangle(xc, x1 + pad, y0 - pad, y1 + pad, z)
    x_line = cq.Edge.makeLine(cq.Vector(x0 - pad, yc, z), cq.Vector(x1 + pad, yc, z))
    y_line = cq.Edge.makeLine(cq.Vector(xc, y0 - pad, z), cq.Vector(xc, y1 + pad, z))

    Q_upper = Q_aft = b = h = 0.0
    for f in faces:
        a, _, cy = _area_and_centroid(f.intersect(upper))
        Q_upper += a * (cy - yc) if a > 0 else 0.0
        a, cx, _ = _area_and_centroid(f.intersect(aft))
        Q_aft += a * (cx - xc) if a > 0 else 0.0
        b += _length(f.intersect(x_line))
        h += _length(f.intersect(y_line))

    return {"Q_upper_mm3": Q_upper, "b_mm": b, "Q_aft_mm3": Q_aft, "h_mm": h}


def cut_section(console, eta, rel_tol):
    """CompositeSection at eta and the raw cut faces of every part"""
    eps = rel_tol * console.length
    z = min(max(eta * console.length, eps), console.length - eps)
    faces, parts = {}, {}
    for name, (body, material) in console.structural_parts().items():
        faces[name] = section_faces(body, z)
        parts[name] = PartSection(name, material, [FaceProperties.from_face(f) for f in faces[name]])
    return CompositeSection(parts, z=z), faces


def station_v3(config, console, eta):
    """One station row: v2 record plus the shear geometry of every part"""
    chord = console.root_chord * (1 - (1 - console.tr) * eta)
    x_le = console.tip_chord_setback * eta
    sec, faces = cut_section(console, eta, config.end_rel_tol)
    rec = {"eta": eta, "z_mm": sec.z, "chord_mm": chord, "x_le_mm": x_le, **section_record_v2(sec, x_le)}
    for name, short in PARTS.items():
        xc = rec[f"x_c_{short}_mm"] + x_le                       ## back to the global frame of the faces
        yc = rec[f"y_c_{short}_mm"]
        for key, value in shear_geometry(faces[name], xc, yc, sec.z).items():
            q, unit = key.rsplit("_", 1)
            rec[f"{q}_{short}_{unit}"] = value
    return rec


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--stage", choices=[*STAGES, "all"], default="all")
    parser.add_argument("--smoke", action="store_true", help="a few extreme consoles -> results/v3_smoke/")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--out", default=None, help="results folder (default: results/v3/)")
    parser.add_argument("--grid", choices=list(GRIDS), default="compact", help="main-grid preset (default: compact)")
    parser.add_argument("--eta-spacing", choices=ETA_SPACINGS, default=None,
                        help="eta stations: graded (8 stations clustered towards the tip), uniform (constant step) "
                             "or adaptive (the 23 refined stations of the 2026-12-17 run); "
                             "default: the preset's")
    parser.add_argument("--n-eta", type=int, default=None, help="number of uniform eta stations (default: the preset's)")
    parser.add_argument("--airfoil", default=DEFAULT_AIRFOIL,
                        help=f"airfoil name in the cquav collection, root and tip (default: {DEFAULT_AIRFOIL!r})")
    parser.add_argument("--airfoil-group", default=DEFAULT_AIRFOIL_GROUP,
                        help=f"airfoil group in the cquav collection (default: {DEFAULT_AIRFOIL_GROUP!r})")
    args = parser.parse_args()
    args.airfoil = check_airfoil(args.airfoil_group, args.airfoil)

    config = StudyConfigV2.from_grid(args.grid, args.eta_spacing, args.n_eta).with_airfoil(args.airfoil, args.airfoil_group)
    if args.smoke:
        config = config.smoke()
    print(f"Grid {config.grid}: {len(config.root_chords_mm)} c_r x {len(config.taper_ratios)} TR x "
          f"{len(config.rel_spar_thicknesses)} tf_rel_root x {len(config.etas)} eta ({config.eta_spacing})", flush=True)
    out_dir = os.path.normpath(args.out or default_out_dir("v3", config.airfoil_name, args.smoke))
    print(f"Airfoil {config.airfoil_name} -> {os.path.relpath(out_dir)}", flush=True)

    airfoil = load_airfoil(config)
    stages = STAGES if args.stage == "all" else (args.stage,)
    n_failed = sum(run_stage(config, stage, out_dir, airfoil, workers=args.workers, station=station_v3)
                   for stage in stages)
    if n_failed:
        raise SystemExit(f"{n_failed} evaluations failed: see the status and error columns")


if __name__ == "__main__":
    main()
