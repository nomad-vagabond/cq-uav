"""
Section geometry of the structural parts along the span: the part model set of every part
(METHODOLOGY_v3.md 2.3), in mm units, x from the local leading edge, y from the chord line.

    SurrogateGeometry   SplineCloud 4D models (eta, c_r [mm], TR, tf/c_r)
    CadGeometry         CadQuery console cut at the stations (as the v3 DoE, run_doe_v3.station_v3)

Both return {part: {PART_SET name: array along eta}}.
"""

import time
from collections import OrderedDict
from functools import lru_cache

import numpy as np
from scipy.interpolate import PchipInterpolator

PART_SET = ("A_mm2", "x_c_mm", "y_c_mm", "Ix_mm4", "Iy_mm4", "Ixy_mm4",
            "x_min_mm", "x_max_mm", "y_min_mm", "y_max_mm",
            "Q_upper_mm3", "b_mm", "Q_aft_mm3", "h_mm")

## chord exponent of each quantity: q / c^p is nearly constant along the span (used to interpolate CAD stations)
CHORD_POWER = {"A_mm2": 2, "Ix_mm4": 4, "Iy_mm4": 4, "Ixy_mm4": 4, "Q_upper_mm3": 3, "Q_aft_mm3": 3}


@lru_cache(maxsize=None)
def load_splinecloud_model(uid, extrapolate=None):
    """SplineCloud model, loaded once per process"""
    import splinecloud as sc
    return sc.load_model(uid, extrapolate=extrapolate) if extrapolate else sc.load_model(uid)


class SurrogateGeometry:
    """Part geometry from the SplineCloud models of a console spec (loaded on first use)"""

    route = "surrogate"

    def __init__(self, spec):
        self.spec = spec
        self._models = None
        self.n_calls, self.time = 0, 0.0

    @property
    def models(self):
        if self._models is None:
            self._models = {key: load_splinecloud_model(uid) for key, uid in self.spec.geometry_models.items()}
        return self._models

    def sections(self, eta, c_r_mm, TR, tf_rel):
        t0 = time.perf_counter()
        eta = np.atleast_1d(np.asarray(eta, dtype=float))
        X = np.column_stack([eta, np.full_like(eta, c_r_mm), np.full_like(eta, TR), np.full_like(eta, tf_rel)])
        out = {k: {q: self.models[(k, q)].eval(X) for q in PART_SET} for k in self.spec.parts}
        self.n_calls, self.time = self.n_calls + 1, self.time + time.perf_counter() - t0
        return out


## CadQuery sections (ported from doe/twospar_doe/run_doe_v2.part_record and run_doe_v3.shear_geometry)
def _rectangle(cq, x0, x1, y0, y1, z):
    pts = [cq.Vector(x0, y0, z), cq.Vector(x1, y0, z), cq.Vector(x1, y1, z), cq.Vector(x0, y1, z)]
    return cq.Face.makeFromWires(cq.Wire.makePolygon(pts, close=True))


def _surface_props(shape):
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    props = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape.wrapped, props)
    c = props.CentreOfMass()
    return props.Mass(), c.X(), c.Y()


def _length(shape):
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    props = GProp_GProps()
    BRepGProp.LinearProperties_s(shape.wrapped, props)
    return props.Mass()


def shear_geometry(faces, xc, yc, z):
    """Q_upper, b, Q_aft, h [mm^3, mm] of a part made of `faces` (planar, in the plane z), about its centroid (xc, yc)"""
    import cadquery as cq
    bb = [f.BoundingBox() for f in faces]
    x0, x1 = min(b.xmin for b in bb), max(b.xmax for b in bb)
    y0, y1 = min(b.ymin for b in bb), max(b.ymax for b in bb)
    pad = 0.1 * max(x1 - x0, y1 - y0) + 1.0
    upper = _rectangle(cq, x0 - pad, x1 + pad, yc, y1 + pad, z)
    aft = _rectangle(cq, xc, x1 + pad, y0 - pad, y1 + pad, z)
    x_line = cq.Edge.makeLine(cq.Vector(x0 - pad, yc, z), cq.Vector(x1 + pad, yc, z))
    y_line = cq.Edge.makeLine(cq.Vector(xc, y0 - pad, z), cq.Vector(xc, y1 + pad, z))
    Q_upper = Q_aft = b = h = 0.0
    for f in faces:
        a, _, cy = _surface_props(f.intersect(upper))
        Q_upper += a * (cy - yc) if a > 0 else 0.0
        a, cx, _ = _surface_props(f.intersect(aft))
        Q_aft += a * (cx - xc) if a > 0 else 0.0
        b += _length(f.intersect(x_line))
        h += _length(f.intersect(y_line))
    return {"Q_upper_mm3": Q_upper, "b_mm": b, "Q_aft_mm3": Q_aft, "h_mm": h}


def part_record(faces, x_le_mm):
    """area, centroid (from the local leading edge and the chord line), second moments about the part's centroid,
    bounding box [mm]"""
    from cquav.wing.composite_section import FaceProperties
    fp = [FaceProperties.from_face(f) for f in faces]
    A = sum(f.area for f in fp)
    xc = sum(f.area * f.cx for f in fp) / A
    yc = sum(f.area * f.cy for f in fp) / A
    return {"A_mm2": A, "x_c_mm": xc - x_le_mm, "y_c_mm": yc,
            "Ix_mm4": sum(f.Ix + f.area * (f.cy - yc)**2 for f in fp),
            "Iy_mm4": sum(f.Iy + f.area * (f.cx - xc)**2 for f in fp),
            "Ixy_mm4": sum(f.Ixy + f.area * (f.cx - xc) * (f.cy - yc) for f in fp),
            "x_min_mm": min(f.xmin for f in fp) - x_le_mm, "x_max_mm": max(f.xmax for f in fp) - x_le_mm,
            "y_min_mm": min(f.ymin for f in fp), "y_max_mm": max(f.ymax for f in fp)}


def graded_stations(n, grading=1.7):
    """n stations clustered towards the tip, as the DoE's graded eta levels"""
    return 1 - (1 - np.linspace(0.0, 1.0, n))**grading


class CadGeometry:
    """
    Part geometry cut from the CadQuery console of a console spec.

    The sections of a straight-tapered console do not depend on its length, so one console is built
    per (c_r, TR, tf/c_r) at a reference length and cached (the finite differences in AR reuse it).
    """

    route = "numerical"

    def __init__(self, spec, numerics, cache_size=16):
        if spec.build_cad is None:
            raise ValueError(f"console {spec.name!r} has no CadQuery builder")
        self.spec, self.numerics = spec, numerics
        self._cache, self.cache_size = OrderedDict(), cache_size
        self.n_builds, self.time = 0, 0.0

    def _cut(self, c_r_mm, TR, tf_rel, stations):
        from cquav.wing.composite_section import section_faces
        t0 = time.perf_counter()
        console = self.spec.build_cad(c_r_mm, TR, tf_rel, self.numerics.cad_reference_length_mm)
        bodies = {self.spec.cad_parts[name]: body for name, (body, _) in console.structural_parts().items()}
        eps = self.numerics.cad_end_rel_tol * console.length
        recs = {k: {q: np.empty(len(stations)) for q in PART_SET} for k in bodies}
        for i, eta in enumerate(stations):
            x_le = console.tip_chord_setback * eta
            z = min(max(eta * console.length, eps), console.length - eps)
            for k, body in bodies.items():
                faces = section_faces(body, z)
                rec = part_record(faces, x_le)
                rec.update(shear_geometry(faces, rec["x_c_mm"] + x_le, rec["y_c_mm"], z))
                for q in PART_SET:
                    recs[k][q][i] = rec[q]
        self.n_builds, self.time = self.n_builds + 1, self.time + time.perf_counter() - t0
        return recs

    def sections(self, eta, c_r_mm, TR, tf_rel):
        eta = np.atleast_1d(np.asarray(eta, dtype=float))
        n = self.numerics.cad_stations
        stations = eta if n == 0 else graded_stations(n)
        key = (round(float(c_r_mm), 9), round(float(TR), 12), round(float(tf_rel), 12), tuple(np.round(stations, 12)))
        if key in self._cache:
            self._cache.move_to_end(key)
        else:
            self._cache[key] = self._cut(c_r_mm, TR, tf_rel, stations)
            if len(self._cache) > self.cache_size:
                self._cache.popitem(last=False)
        recs = self._cache[key]
        if n == 0:
            return {k: {q: v.copy() for q, v in p.items()} for k, p in recs.items()}
        c_st, c = c_r_mm * (1 - (1 - TR) * stations), c_r_mm * (1 - (1 - TR) * eta)
        p = lambda q: CHORD_POWER.get(q, 1)
        return {k: {q: PchipInterpolator(stations, v / c_st**p(q))(eta) * c**p(q) for q, v in rec.items()}
                for k, rec in recs.items()}
