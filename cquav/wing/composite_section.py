"""
Equivalent (transformed-section) properties of a multi-material beam cross-section.

The section lies in a plane z = const of the global coordinate system: x is the
chordwise and y the vertical (thickness) direction. Geometry is in [mm] as in the
CAD models; derived structural properties are returned in SI units.

Rigidities are taken about the modulus-weighted centroid (the neutral axis of
bending without axial force):

    x_na  = sum(E_k A_k x_k) / sum(E_k A_k)
    y_na  = sum(E_k A_k y_k) / sum(E_k A_k)
    EI_x  = sum(E_k (I_x,k  + A_k (y_k - y_na)^2))
    EI_y  = sum(E_k (I_y,k  + A_k (x_k - x_na)^2))
    EI_xy = sum(E_k (I_xy,k + A_k (x_k - x_na)(y_k - y_na)))

with I_x = int (y - y_c)^2 dA, I_y = int (x - x_c)^2 dA and I_xy = int (x - x_c)(y - y_c) dA
of every face about its own centroid.
"""

from dataclasses import dataclass, field

import cadquery as cq
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp


MM2_TO_M2 = 1e-6
MM4_TO_M4 = 1e-12
MM_TO_M = 1e-3


@dataclass
class FaceProperties:
    """Area properties of a planar face normal to z, about its own centroid [mm]."""
    area: float
    cx: float
    cy: float
    Ix: float
    Iy: float
    Ixy: float
    xmin: float
    xmax: float
    ymin: float
    ymax: float

    @classmethod
    def from_face(cls, face):
        props = GProp_GProps()
        BRepGProp.SurfaceProperties_s(face.wrapped, props)
        centre = props.CentreOfMass()
        ## OCC's matrix of inertia is taken about the centre of mass, with the
        ## products of inertia stored negated: M(1,2) = -int (x - x_c)(y - y_c) dA.
        ## For a face normal to z, M(1,1) = int (y - y_c)^2 dA and M(2,2) = int (x - x_c)^2 dA.
        matrix = props.MatrixOfInertia()
        bb = face.BoundingBox()

        return cls(
            area=props.Mass(), cx=centre.X(), cy=centre.Y(),
            Ix=matrix.Value(1, 1), Iy=matrix.Value(2, 2), Ixy=-matrix.Value(1, 2),
            xmin=bb.xmin, xmax=bb.xmax, ymin=bb.ymin, ymax=bb.ymax,
        )

    @property
    def corners(self):
        return [(self.xmin, self.ymin), (self.xmin, self.ymax),
                (self.xmax, self.ymin), (self.xmax, self.ymax)]


@dataclass
class PartSection:
    """All faces of one structural part (one material) in the section."""
    name: str
    material: object  ## cquav.materials.IsotropicMaterial (SI units)
    faces: list = field(default_factory=list)

    @property
    def E(self):
        return self.material.tensile_modulus

    @property
    def area(self):
        """[mm^2]"""
        return sum(f.area for f in self.faces)

    @property
    def linear_mass(self):
        """Mass per unit span [kg/m]"""
        return self.material.density * self.area * MM2_TO_M2

    @property
    def ymin(self):
        return min(f.ymin for f in self.faces) if self.faces else float("nan")

    @property
    def ymax(self):
        return max(f.ymax for f in self.faces) if self.faces else float("nan")

    @property
    def xmin(self):
        return min(f.xmin for f in self.faces) if self.faces else float("nan")

    @property
    def xmax(self):
        return max(f.xmax for f in self.faces) if self.faces else float("nan")


@dataclass
class CompositeSection:
    """
    Equivalent properties of a section made of several parts.

    Units: centroid [mm]; EI_x, EI_y, EI_xy [N*m^2]; EA [N]; linear_mass [kg/m].
    """
    parts: dict
    z: float = 0.0

    def __post_init__(self):
        faces = [(part.E, f) for part in self.parts.values() for f in part.faces]
        if not faces:
            raise ValueError(f"Empty section at z = {self.z}")

        EA_mm = sum(E * f.area for E, f in faces)
        self.x_na = sum(E * f.area * f.cx for E, f in faces) / EA_mm
        self.y_na = sum(E * f.area * f.cy for E, f in faces) / EA_mm
        self.EA = EA_mm * MM2_TO_M2

        self._EI_x_by_part = {}
        EI_x = EI_y = EI_xy = 0.0
        for name, part in self.parts.items():
            part_EI_x = 0.0
            for f in part.faces:
                dx, dy = f.cx - self.x_na, f.cy - self.y_na
                part_EI_x += part.E * (f.Ix + f.area * dy**2)
                EI_y += part.E * (f.Iy + f.area * dx**2)
                EI_xy += part.E * (f.Ixy + f.area * dx * dy)
            self._EI_x_by_part[name] = part_EI_x * MM4_TO_M4
            EI_x += part_EI_x

        self.EI_x = EI_x * MM4_TO_M4
        self.EI_y = EI_y * MM4_TO_M4
        self.EI_xy = EI_xy * MM4_TO_M4

    @property
    def linear_mass(self):
        """Mass per unit span [kg/m]"""
        return sum(part.linear_mass for part in self.parts.values())

    @property
    def EI_x_effective(self):
        """
        Flapwise rigidity under a pure moment M_x, accounting for the product term:
        the vertical curvature is M_x / EI_x_effective (equals EI_x when EI_xy = 0).
        """
        return (self.EI_x * self.EI_y - self.EI_xy**2) / self.EI_y

    def part_EI_x(self, name):
        """Contribution of a part to EI_x about the common neutral axis [N*m^2]"""
        return self._EI_x_by_part[name]

    def stress(self, x, y, E, M_x, M_y=0.0):
        """
        Axial bending stress [Pa] at the point (x, y) [mm] of a material with Young's
        modulus E [Pa], under the bending moments M_x, M_y [N*m] (unsymmetric bending,
        Megson's sign convention: positive M_x gives tension at y > y_na).
        """
        D = self.EI_x * self.EI_y - self.EI_xy**2
        dx = (x - self.x_na) * MM_TO_M
        dy = (y - self.y_na) * MM_TO_M

        return E * ((M_y*self.EI_x - M_x*self.EI_xy)*dx + (M_x*self.EI_y - M_y*self.EI_xy)*dy) / D

    def max_abs_stress(self, part_name, M_x, M_y=0.0):
        """Largest |stress| [Pa] over the bounding-box corners of the part's faces"""
        part = self.parts[part_name]
        return max(
            abs(self.stress(x, y, part.E, M_x, M_y))
            for f in part.faces for (x, y) in f.corners
        )


def section_faces(body, z):
    """
    Faces of all solids of `body` (cq.Workplane or cq.Shape) cut by the plane z = const.
    """
    shapes = body.vals() if isinstance(body, cq.Workplane) else [body]
    solids = [s for shape in shapes for s in shape.Solids()]
    plane = cq.Face.makePlane(basePnt=cq.Vector(0, 0, z), dir=cq.Vector(0, 0, 1))

    faces = []
    for solid in solids:
        faces.extend(solid.intersect(plane).Faces())

    return faces
