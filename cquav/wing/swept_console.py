from math import sin, cos, tan, sqrt, pi, exp, acos, asin, atan
from copy import deepcopy
from time import time

import numpy as np
from scipy.optimize import minimize_scalar, shgo, brentq, direct
import cadquery as cq
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
import matplotlib.pyplot as plt

from .wing_profile import AirfoilSection, ThreeChamberBoxedWingSection
from .aero import Wing
from .constants import AIR_DENSITY, STANDARD_GRAVITY


INCREASED_DRAG_FACTOR = 1.2


class SweptWingConsole(Wing):
    """ 
    Wing console of the tapered swept wing, reinforced with tree-pocket thin-walled support structure. 
    """
    
    def __init__(self, ccls_surface, span_efficiency, root_airfoil, tip_airfoil=None, alpha_init=0,
                 span=2000, sweep_angle=15, aspect_ratio=9, taper_ratio=0.75, dihedral=0, chord_align_factor=0.0,
                 shell_thickness=None, shell_type="inset", materials=None, box_thickness=None, box_type="internal"):

        """
            Initialization parametrs:
            ========================
            @span - full win span(two consoles), [mm]
            @sweep_angle - front edge sweep angle, [degrees]
            @aspect_ratio - full wing aspect ratio = (root chord)**2/(wing area)
            @taper_ratio - wing taper ratio = (tip chord)/(root chord)
            @dihedral - dihedral angle, [degrees]
            @shell_thickness - thikness of the wing consoleshell, [mm]. 
                               If shell_thickness == None - no shell will be constructed
            @shell_type - 'inset' or 'outset'. Inset shell preserves exact airfoil shape, outset shell wraps airfoil eternally
            @materials - dictionary with materials for each part of the wing structure in the next form:
                         {
                            "shell": <shell material instance>,
                            "foam": <foam material instance>,
                            "box": <box material instance"
                         }
        """

        super().__init__(ccls_surface, span_efficiency, sweep_angle, aspect_ratio, span, root_airfoil, 
                         taper_ratio=taper_ratio, dihedral=dihedral)

        tip_airfoil = tip_airfoil or root_airfoil

        self.alpha_init = alpha_init

        self.root_airfoil_section = AirfoilSection(root_airfoil, chord=self.root_chord, alpha_init=alpha_init)
        self.tip_airfoil_section = AirfoilSection(tip_airfoil, chord=self.tip_chord, alpha_init=alpha_init)

        self.tip_box_section = ThreeChamberBoxedWingSection(
            self.tip_airfoil_section, box_thickness=box_thickness, min_foam_thickness=1
        )

        self.box_thickness = box_thickness or self.tip_box_section.box_thickness

        self.root_box_section = ThreeChamberBoxedWingSection(
            self.root_airfoil_section, box_thickness=self.box_thickness, min_foam_thickness=1
        )

        self.length = 0.5 * span
        if sweep_angle is None:           
            self.tip_chord_setback = (self.root_airfoil_section.chord - self.tip_airfoil_section.chord) * chord_align_factor
            self.sweep_angle = atan(2*self.tip_chord_setback/self.span) * 180 / pi
        else:
            self.tip_chord_setback = tan(self.sweep_angle * pi / 180)*self.length

        self.shell_thickness = shell_thickness
        self.shell_type = shell_type
        self.box_type = box_type

        self.min_box_thickness = min(self.root_box_section.box_thickness, self.tip_box_section.box_thickness)
        self.materials = materials or {}
        self.box_material = None
        self.shell_material = None
        self.foam_material = None

        if materials:
            self.assign_materials(materials)

        self.build_geometry()
   
    def assign_materials(self, materials: dict):
        self.materials = materials
        if self.materials:
            if "box" in materials.keys():
                self.box_material = materials["box"]
            
            if "shell" in materials.keys():
                self.shell_material = materials["shell"]
                
            if "foam" in materials.keys():
                self.foam_material = materials["foam"]

    def update_geom_params(self, preserve_box_thickness=False):
        self.update_dimensions()
        self.update_aero_params()

        box_thickness = self.box_thickness if (self.box_thickness and preserve_box_thickness) else None
        self.tip_chord_setback = tan(self.sweep_angle * pi / 180)*self.length

        root_airfoil = self.root_airfoil_section.airfoil
        tip_airfoil = self.tip_airfoil_section.airfoil

        self.root_airfoil_section = AirfoilSection(root_airfoil, chord=self.root_chord, alpha_init=self.alpha_init)
        self.tip_airfoil_section = AirfoilSection(tip_airfoil, chord=self.tip_chord, alpha_init=self.alpha_init)

        self.tip_box_section = ThreeChamberBoxedWingSection(
            self.tip_airfoil_section, box_thickness=box_thickness
        )

        self.box_thickness = box_thickness or self.tip_box_section.box_thickness

        self.root_box_section = ThreeChamberBoxedWingSection(
            self.root_airfoil_section, box_thickness=self.box_thickness
        )

        self.length = 0.5 * self.span
        self.min_box_thickness = min(self.root_box_section.box_thickness, self.tip_box_section.box_thickness)

    def set_new_aspect_ratio(self, ar, preserve_box_thickness=False):
        print(f"Setting new aspect ratio. AR = {ar}")
        self.ar = ar
        self.update_geom_params(preserve_box_thickness=preserve_box_thickness)

    def set_new_span(self, span, preserve_box_thickness=False):
        print(f"Setting new span. Span = {span}")
        self.span = span
        self.update_geom_params(preserve_box_thickness=preserve_box_thickness)

    def build_geometry(self, length=None):         
        if length:
            self.length = length
        
        self.airfoil_body = self.build_airfoil_body()

        front_box_body = self.build_box_compartment_body(
            self.tip_box_section.front_section, self.root_box_section.front_section)
        
        central_box_body = self.build_box_compartment_body(
            self.tip_box_section.central_section, self.root_box_section.central_section)
        
        rear_box_body = self.build_box_compartment_body(
            self.tip_box_section.rear_section, self.root_box_section.rear_section)
        
        box_body = (
            cq.Workplane()
            .add(front_box_body.solids())
            .add(central_box_body.solids())
            .add(rear_box_body.solids())
            .combine()
        )

        self.front_box = self.build_box_compartment(front_box_body)
        self.central_box = self.build_box_compartment(central_box_body)
        self.rear_box = self.build_box_compartment(rear_box_body)
        
        self.box = (
            cq.Workplane()
            .add(self.front_box.solids())
            .add(self.central_box.solids())
            .add(self.rear_box.solids())
            .combine()
        )    
        
        if self.shell_thickness:
            if self.shell_type == "inset":
                self.linearized_inner_body = self.build_linearized_inner_body()
                ## internal foam - medium between box and shell
                self.foam = (
                    cq.Workplane()
                    .add(self.linearized_inner_body)
                    .cut(box_body)
                )
                self.shell = (
                    cq.Workplane()
                    .add(self.airfoil_body)
                    .cut(self.linearized_inner_body)
                )
                ## helper object to compute shell mass
                self.linearized_shell_body = self.build_linearized_shell_body(self.linearized_inner_body)
            
            elif self.shell_type == "outset":
                ## simple external shell - causes irregularities in external shape
                self.shell = self.build_outset_shell()
                ## foam with external surface of a proper airfoil shape
                self.foam = (
                    cq.Workplane()
                    .add(self.airfoil_body)
                    .cut(box_body)
                )
            else:
                raise ValueError("'@shell_type' should be either 'inset' or 'outset'")

        else:
            ## foam with external surface of a proper airfoil shape
            self.foam = (
                cq.Workplane()
                .add(self.airfoil_body)
                .cut(box_body)
            )

        if self.box_type == "merged":
            self.box = (
                cq.Workplane()
                .add(self.box)
                .union(self.foam)
            )
        
        x_ac, z_ac = self.console_lift_force_position()
        self.aero_center = (
            cq.Workplane()
            .workplane(offset=z_ac)
            .move(x_ac, 0)
            .sphere(5)
        )

        self.original_parts = {
            "box": self.box,
            "airfoil_body": self.airfoil_body,
        }

        if not self.box_type == "merged":
            self.original_parts['foam'] = self.foam

        self.transformed_parts = [
            "front_box",
            "central_box",
            "rear_box",
            "foam",
            "box",
            "airfoil_body",
            "aero_center"
        ]

        if self.shell_thickness:
            self.transformed_parts.append("shell")
            self.original_parts['shell'] = self.shell
            if self.shell_type == "inset":
                self.transformed_parts.append("linearized_inner_body")
                self.transformed_parts.append("linearized_shell_body")

    def build_airfoil_body(self):
        root_airfoil_section = self.root_airfoil_section.sketch.copy()
        tip_airfoil_section = self.tip_airfoil_section.sketch.copy()

        tip_chord_shift = cq.Vector(self.tip_chord_setback, 0, self.length)
        airfoil_body = (
            cq.Workplane()
            .placeSketch(
                root_airfoil_section, 
                tip_airfoil_section.moved(cq.Location(tip_chord_shift)))
            .loft()
        )

        return airfoil_body
    
    def build_linearized_shell_body(self, linearized_inner_body):
        root_profile_points = self.root_airfoil_section.profile_points
        if root_profile_points[0] != root_profile_points[-1]:
            root_profile_points = root_profile_points + [root_profile_points[0]]
            
        root_profile_section = cq.Sketch().polygon(root_profile_points)
        
        tip_profile_points = self.tip_airfoil_section.profile_points
        if tip_profile_points[0] != tip_profile_points[-1]:
            tip_profile_points = tip_profile_points + [tip_profile_points[0]]
            
        tip_profile_section = cq.Sketch().polygon(tip_profile_points)
        
        tip_chord_shift = cq.Vector(self.tip_chord_setback, 0, self.length)
        linearized_shell_body = (
            cq.Workplane()
            .placeSketch(
                root_profile_section, 
                tip_profile_section.moved(cq.Location(tip_chord_shift)))
            .loft()
            .cut(linearized_inner_body)
        )
      
        return linearized_shell_body
    
    def build_linearized_inner_body(self):
        root_profile_points = self.root_airfoil_section.profile_points
        if root_profile_points[0] != root_profile_points[-1]:
            root_profile_points = root_profile_points + [root_profile_points[0]]
            
        root_inner_section = (
            cq.Sketch()
            .polygon(root_profile_points)
            .wires()
            .offset(-self.shell_thickness, "i")
        )
        
        tip_profile_points = self.tip_airfoil_section.profile_points
        if tip_profile_points[0] != tip_profile_points[-1]:
            tip_profile_points = tip_profile_points + [tip_profile_points[0]]
            
        tip_inner_section = (
            cq.Sketch()
            .polygon(tip_profile_points)
            .wires()
            .offset(-self.shell_thickness, "i")
        )
        
        tip_chord_shift = cq.Vector(self.tip_chord_setback, 0, self.length)
        inner_body = (
            cq.Workplane()
            .placeSketch(
                root_inner_section, 
                tip_inner_section.moved(cq.Location(tip_chord_shift)))
            .loft()
        )
        
        return inner_body
    
    def build_box_compartment_body(self, tip_box_section, root_box_section):
        tip_chord_shift = cq.Vector(self.tip_chord_setback, 0, self.length)
        box_body = (
            cq.Workplane()
            .placeSketch(
                root_box_section, 
                tip_box_section.moved(cq.Location(tip_chord_shift)))
            .loft()
        )

        return box_body
    
    def build_box_compartment(self, box_body):
        box_compartment = (
            cq.Workplane()
            .add(box_body.solids())
            .combine()
            .faces(">Z or <Z")
            .shell(-self.min_box_thickness)
        )
        
        return box_compartment

    def build_outset_shell(self):
        shell = (
            cq.Workplane()
            .add(self.airfoil_body)
            .faces("%PLANE")
            .shell(self.shell_thickness)
        )

        return shell

    def translate(self, x_offset, y_offset, z_offset):
        for part_name in self.transformed_parts:
            part = getattr(self, part_name)
            translated = part.translate((x_offset, y_offset, z_offset))
            setattr(self, part_name, translated)

        ## outset shell is error prone and may not transform correctly
        if self.shell_thickness and self.shell_type == "outset":
            self.shell = self.build_outset_shell()

    def rotate_xyz(self, axis, angle):
        p1 = (0, 0, 0)
        if axis in ("X", "x"):
            p2 = (1, 0, 0)
        elif axis in ("Y", "y"):
            p2 = (0, 1, 0)
        elif axis in ("Z", "z"):
            p2 = (0, 0, 1)

        for part_name in self.transformed_parts:
            part = getattr(self, part_name)
            translated = part.rotate(p1, p2, angle)
            setattr(self, part_name, translated)

        ## outset shell is error prone and may not transform correctly
        if self.shell_thickness and self.shell_type == "outset":
            self.shell = self.build_outset_shell()

    def mirror(self, plane):
        for part_name in self.transformed_parts:
            part = getattr(self, part_name)
            translated = part.mirror(plane)
            setattr(self, part_name, translated)

        ## outset shell is error prone and may not transform correctly
        if self.shell_thickness and self.shell_type == "outset":
            self.shell = self.build_outset_shell()

    @property
    def moment_Yx(self):
        ## returns moment about absolute CS center in vertical plane
        box_mass = self.get_box_mass()
        foam_mass = self.get_foam_mass()
        shell_mass = self.get_shell_mass()

        box_moment = self.box.vals()[0].Center().x * 1e-3 * box_mass
        foam_moment = self.foam.vals()[0].Center().x * 1e-3 * foam_mass
        shell_moment = self.airfoil_body.vals()[0].Center().x * 1e-3 * shell_mass

        return box_moment + foam_moment + shell_moment

    @property
    def moment_Yz(self):
        ## returns moment about absolute CS center in vertical plane
        box_mass = self.get_box_mass()
        foam_mass = self.get_foam_mass()
        shell_mass = self.get_shell_mass()

        box_moment = self.box.vals()[0].Center().z * 1e-3 * box_mass
        foam_moment = self.foam.vals()[0].Center().z * 1e-3 * foam_mass
        shell_moment = self.airfoil_body.vals()[0].Center().z * 1e-3 * shell_mass

        return box_moment + foam_moment + shell_moment

    def get_aero_center(self):
        ac = self.aero_center.vals()[0].Center()
        
        return ac.x, ac.y, ac.z

    def xa(self):
        return self.get_aero_center()[0]

    ## Mass properties
    def get_components_mass(self, components, material):
        volume = 0
        
        for c in components:
            volume += c.solids().vals()[0].Volume()
            
        return volume * (1e-3)**3 * material.density
    
    def get_box_mass(self):
        return self.get_components_mass([self.box], self.box_material)
        
    def get_foam_mass(self):
        if self.box_type == "merged":
            return 0

        return self.get_components_mass([self.foam], self.foam_material)
                 
    def get_shell_mass(self, airfoil_body=None):
        ## computation of thin BREP volume is error-prone - in some cases produces wrong or negative results
        ## here a thin shell mass can be computed using outer area of the airoil body

        if not self.shell_thickness:
            return 0

        airfoil_body = airfoil_body or self.airfoil_body
        wetted_area = 0
        for f in airfoil_body.faces().vals():
            wetted_area += f.Area()

        for f in airfoil_body.faces("<Z or >Z").vals():
            wetted_area -= f.Area()

        shell_volume = wetted_area * self.shell_thickness
        shell_mass = 1e-9 * shell_volume * self.shell_material.density  
                  
        return shell_mass

    def get_console_mass(self):
        box_mass = self.get_box_mass()
        foam_mass = self.get_foam_mass()
        shell_mass = self.get_shell_mass()
                  
        if shell_mass > box_mass:
            print(f"Warning: poor design. Shell mass is higher than box mass ({shell_mass} > {box_mass})")
        
        return box_mass + foam_mass + shell_mass   

    @property
    def mass(self):
        return self.get_console_mass()

    def length_cut(self, offset, components="all", merge_result=False, group_on_workplane=True):
        if offset <= 0:
            raise ValueError("Offset should be positive")
            
        if components == "all":
            components = list(self.original_parts.values())
        elif type(components) == str:
            components = [self.original_parts[components]]

        max_chord = max(self.root_airfoil_section.chord, self.tip_airfoil_section.chord)

        max_x = max([shape.vals()[0].BoundingBox().xlen for shape in components])
        max_y = max([shape.vals()[0].BoundingBox().ylen for shape in components])

        cutbox = (
            cq.Workplane()
            .workplane(offset=offset)
            .rect(max_x*2.5, max_y*2.5) ## slighly increase required size of the cut box
            .extrude(self.length)
        )
        
        wp = cq.Workplane()
        sliced_components = []
        for component in components:
            component_cut = component.cut(cutbox)
            
            if merge_result:
                wp = wp.union(component_cut)
            else:
                wp = wp.add(component_cut.solids())
            
        if group_on_workplane or merge_result:
            return wp
            
        else:
            return sliced_components
        
    @classmethod
    def eval_section_inertia_moments(self, body, selector="start"):
        """
        Evaluates moments of inartia of the component section
        
        @body: cq.Workplane containing solid
        """
        
        ## convert verbose selector to proper CadQuery selector
        if selector == "start":
            selector = "<Z"
        elif selector == "end":
            selector = ">Z"
            
        section_occ = body.faces(selector).toOCC()
        
        properties = GProp_GProps()
        BRepGProp.SurfaceProperties_s(section_occ, properties)
        matrix_of_inertia = properties.MatrixOfInertia()
        
        Ixx, Iyy, Izz = matrix_of_inertia.Value(1,1), matrix_of_inertia.Value(2,2), matrix_of_inertia.Value(3,3)
        
        return Ixx, Iyy, Izz

    @classmethod
    def eval_body_slice_inertia_moments(self, body, height):
        """
        Evaluates moments of inartia of the component section
        
        @body: cq.Workplane containing solid
        """
                   
        section_occ = body.section(height).toOCC()
        properties = GProp_GProps()
        BRepGProp.SurfaceProperties_s(section_occ, properties)
        matrix_of_inertia = properties.MatrixOfInertia()
        
        Ixx, Iyy, Izz = matrix_of_inertia.Value(1,1), matrix_of_inertia.Value(2,2), matrix_of_inertia.Value(3,3)
        
        return Ixx, Iyy, Izz
    
    def eval_aero_midspan(self, alpha, velocity, n=100):
        """Calculates span offset where the total console lift force is applied"""
        
        root_airfoil = self.root_airfoil_section.airfoil
        tip_airfoil = self.tip_airfoil_section.airfoil
        
        alpha_ = self._alpha_actual(alpha, self.alpha_init)
        reynolds = self.eval_reynolds(velocity)

        cl_root = root_airfoil.eval_cl(alpha_, reynolds)
        cl_tip = tip_airfoil.eval_cl(alpha_, reynolds)
        cl_prev = cl_root

        dl = self.length / n
        Cl_area = 0
        Cl_mom = 0
        for i in range(1, n+1):
            ns = (dl*i - dl*0.5) / self.length
            ccls_i = self.ccls_surface(self.ar, ns)

            cl_i = (cl_root - cl_tip) * (self.length - dl*i) / self.length + cl_tip
            cl_i_avg = (cl_i + cl_prev) / 2

            Cl_area += cl_i_avg * ccls_i * dl
            Cl_mom +=  cl_i_avg * ccls_i * dl * (dl*i - dl*0.5)

        midspan = Cl_mom / Cl_area
        
        return midspan
        
    def eval_lift_force(self, alpha, velocity, delta=0, n=20, load_container=None,
            compute_weight_load=False, load_factor=1, g=STANDARD_GRAVITY):

        length = self.length * 1e-3
        dl = length / n
        root_airfoil = self.root_box_section.airfoil_section.airfoil
        tip_airfoil = self.tip_box_section.airfoil_section.airfoil

        alpha_ = self._alpha_actual(alpha, delta+self.alpha_init)
        c_dihedral = cos(self.dihedral * pi / 180)

        dyn_airpressure = 0.5 * AIR_DENSITY * velocity**2
        reynolds = self.eval_reynolds(velocity)

        cl_root = root_airfoil.eval_cl(alpha_, reynolds)
        cl_tip = tip_airfoil.eval_cl(alpha_, reynolds)

        cl_prev = cl_root
        root_chord = self.root_chord*1e-3

        ## compute aerodynamic load acting on each console slice along its length 
        Lift_force = 0  
        prev_cut_mass = 0

        if load_container is None:
            load_container = {}
        
        for i in range(1, n+1):
            ns = (dl*i - 0.5*dl) / length
            ccls_i = self.ccls_surface(self.ar, ns)

            cl_i = (cl_root - cl_tip) * (length - dl*i) / length + cl_tip
            cl_i_avg = (cl_i + cl_prev) / 2
            cl_prev = cl_i

            w_i = dyn_airpressure * cl_i_avg * ccls_i * c_dihedral * root_chord
            
            if compute_weight_load:
                current_cut_mass = self._eval_components_cut_masses(dl*i*1e3)
                console_section_specific_weight = (current_cut_mass - prev_cut_mass) * g * load_factor / dl
                w_i -= console_section_specific_weight
                prev_cut_mass = current_cut_mass
                
            load_container[i] = w_i
            Lift_force += w_i * dl
        
        return Lift_force
 
    def cl_slope(self, alpha1=0, alpha2=5, alpha_unit="degree"):
        ## accounts to possile variable airfoil

        velocity = 35 ## does not influense result
        dyn_airpressure = 0.5 * AIR_DENSITY * velocity**2
        k_dyn = dyn_airpressure * self.root_chord * self.length * 1e-6

        lift1 = self.eval_lift_force(alpha1, velocity, n=100)
        lift2 = self.eval_lift_force(alpha2, velocity, n=100)

        scale = 1 if alpha_unit == "degree" else 180/pi
        
        return scale * (lift2-lift1) / (k_dyn * (alpha2-alpha1))

    def _eval_components_cut_masses(self, root_section_offset, box_cut=None, foam_cut=None, airfoil_body_cut=None):       
        box_cut = box_cut or self.length_cut(root_section_offset, components='box')
        box_cut_mass = self.get_components_mass([box_cut], self.box_material)

        if not self.box_type == 'merged':
            foam_cut = foam_cut or self.length_cut(root_section_offset, components='foam')
            foam_cut_mass = self.get_components_mass([foam_cut], self.foam_material)
        else:
            foam_cut_mass = 0

        if self.shell_thickness:
            airfoil_body_cut = airfoil_body_cut or self.length_cut(root_section_offset, components='airfoil_body')
            shell_cut_mass = self.get_shell_mass(airfoil_body_cut)
        else:
            shell_cut_mass = 0

        return box_cut_mass + foam_cut_mass + shell_cut_mass

    def eval_drag_force(self, alpha, velocity, delta=0, n=20):
        ## calculate net drag force

        root_airfoil = self.root_box_section.airfoil_section.airfoil
        tip_airfoil = self.tip_box_section.airfoil_section.airfoil

        alpha_ = self._alpha_actual(alpha, delta+self.alpha_init)
        c_dihedral = cos(self.dihedral * pi / 180)

        dyn_airpressure = 0.5 * AIR_DENSITY * velocity**2
        reynolds = self.eval_reynolds(velocity)

        cd0_root = root_airfoil.eval_cd(alpha_, reynolds)
        cd0_tip = tip_airfoil.eval_cd(alpha_, reynolds)
        cd0_prev = cd0_root

        root_chord = self.root_chord * 1e-3
        tip_chord = self.tip_chord * 1e-3
        chord_prev = root_chord

        length = self.length * 1e-3
        dl = length / n

        zero_drag_force = 0

        for i in range(1, n+1):
            cd0_i = (cd0_root - cd0_tip) * (length - dl*i) / length + cd0_tip
            cd0_i_avg = (cd0_i + cd0_prev) / 2
            cd0_prev = cd0_i

            chord_i = (root_chord - tip_chord) * (length - dl*i) / length + tip_chord
            chord_i_avg = (chord_i + chord_prev) / 2
            chord_prev = chord_i

            drag0_i = dyn_airpressure * cd0_i_avg * chord_i_avg * dl
            zero_drag_force += drag0_i

        cdi = self.induced_drag_coefficient(alpha_)
        induced_drag_force = dyn_airpressure * cdi * self.area*0.5
        
        return (zero_drag_force + induced_drag_force) * INCREASED_DRAG_FACTOR

    def eval_bend_deflection(self, alpha, velocity, relative=False,
            delta=0, n=20, load_factor=1, compute_weight_load=True, g=STANDARD_GRAVITY, verbose=False,
            extra_tip_lift_force=0, extra_tip_lift_force_arm=0, extra_tip_g_force=0, extra_tip_g_force_arm=0):

        length = self.length * 1e-3
        extra_tip_lift_force_arm = extra_tip_lift_force_arm*1e-3
        extra_tip_g_force_arm = extra_tip_g_force_arm*1e-3

        ## calculate aerodynamic loads on the wingspan sections
        lift_force_eval_time = time()
        W = {}
        self.eval_lift_force(alpha, velocity, delta=delta, n=n, load_container=W)
        W[n+1] = 0
        if verbose:
            print("lift_force_eval_time:", time() - lift_force_eval_time)

        inertia_moments_eval_time = time()
        ## compute console longeron section moments of ineria and console specific weights
        I = {}
        E = self.box_material.tensile_modulus
        RMC = {}
        Ymax = {}
        prev_cut_mass = 0

        I[1] = self.eval_section_inertia_moments(self.original_parts['box'], selector="start")
        Ymax[1] = self._get_section_max_offsets(self.box, selector="start")[1]

        I_foam = self.eval_section_inertia_moments(self.original_parts['foam'], selector="start")
        I_shell = self.eval_section_inertia_moments(self.original_parts['shell'], selector="start")
        RMC[1] = E*I[1][0]/(self.foam_material.tensile_modulus*I_foam[0] + self.shell_material.tensile_modulus*I_shell[0] + E*I[1][0])

        # print("RMC[1]:", RMC[1])

        dl = length / n
        for i in range(1, n+1):
            box_cut = self.length_cut(dl*i*1e3, components='box')
            I[i+1] = self.eval_section_inertia_moments(box_cut, selector="end")

            # evaluate reduced moment coefficient
            foam_cut = self.length_cut(dl*i*1e3, components='foam')
            I_foam = self.eval_section_inertia_moments(foam_cut, selector="end")
            shell_cut = self.length_cut(dl*i*1e3, components='shell')
            I_shell = self.eval_section_inertia_moments(shell_cut, selector="end")
            RMC[i+1] = E*I[i+1][0]/(self.foam_material.tensile_modulus*I_foam[0] + self.shell_material.tensile_modulus*I_shell[0] + E*I[i+1][0])
            # print(f"RMC[{i+1}]:", RMC[i+1])

            Ymax[i+1] = self._get_section_max_offsets(box_cut, selector="end")[1]
            
            if compute_weight_load:
                current_cut_mass = self._eval_components_cut_masses(dl*i*1e3, box_cut=box_cut)
                console_section_specific_weight = (current_cut_mass - prev_cut_mass) * g * load_factor / dl
                W[i] -= console_section_specific_weight
                prev_cut_mass = current_cut_mass
                
        if verbose:
            print("inertia_moments_eval_time:", time() - inertia_moments_eval_time)

        delta_eval_time = time()
        ## integrate bend deflection caused by aerodynamic and weight loads, acting in opposite direction
        delta_sum = 0
        theta_prev = 0
        delta_prev = 0
        max_bend_stress = 0
        for i in range(1, n+1):
            Mi_extra_lift_start = (length - (i-1)*dl + extra_tip_lift_force_arm) * extra_tip_lift_force
            Mi_extra_lift_end = (length - (i)*dl + extra_tip_lift_force_arm) * extra_tip_lift_force
            Mi_extra_g_start = (length - (i-1)*dl + extra_tip_g_force_arm) * extra_tip_g_force
            Mi_extra_g_end = (length - (i)*dl + extra_tip_g_force_arm) * extra_tip_g_force

            Mi_start = Mi_extra_lift_start - Mi_extra_g_start
            Mi_end = Mi_extra_lift_end - Mi_extra_g_end

            for j in range(i, n+1):
                ## sum all momments starting from the begining of the current section to the tip
                Mi_start += (j-i) * W[j] * dl**2 + W[j] * dl**2 / 2
                ## sum all momments starting from the end of the current section to the tip
                Mi_end += (j-i) * W[j+1] * dl**2 + W[j+1] * dl**2 / 2

            Ixx_start = I[i][0] * (1e-3)**4
            Ixx_end = I[i+1][0] * (1e-3)**4
            RMC_avg = (RMC[i] + RMC[i+1])/2

            theta_i = dl * RMC_avg * (Mi_start/(E * Ixx_start) + Mi_end/(E * Ixx_end)) / 2
            delta_i = delta_prev + dl * (theta_prev + theta_i) / 2

            bend_stress = Mi_start * RMC[i] * Ymax[i]*(1e-3) / Ixx_start ## Pa
            max_bend_stress = max(max_bend_stress, bend_stress)

            theta_prev = theta_i
            delta_prev = delta_i

            delta_sum += delta_i

        if verbose:  
            print("delta_eval_time:", time() - delta_eval_time)
            print()

        if relative:
            return delta_sum / length, max_bend_stress*1e-6

        return delta_sum * 1e3, max_bend_stress*1e-6 ## [mm], [MPa]
    
    def _get_section_max_offsets(self, body, selector="end"):
        """
        Evaluates body section max offsets from the center point
        
        @body: cq.Workplane containing solid
        """

        ## convert verbose selector to proper CadQuery selector
        if selector == "start":
            selector = "<Z"
        elif selector == "end":
            selector = ">Z"
            
        section = body.faces(selector)
        center = section.val().Center()
        section_bb = section.val().BoundingBox()

        max_x_offset = max(
            abs(section_bb.xmin - center.x),
            abs(section_bb.xmax - center.x),
        )

        max_y_offset = max(
            abs(section_bb.ymin - center.y),
            abs(section_bb.ymax - center.y),
        )

        return max_x_offset, max_y_offset

    def get_longeron_wall_height(self, wall_rel_placement, offset):
        """
        @wall_rel_placement - relative wall placement along the chord
        @offset - offset from the root chord
        """
        root_wall_height = (self.root_airfoil_section.get_profile_height2(wall_rel_placement) - 
                            2 * self.root_box_section.min_foam_shell_thickness)
        
        tip_wall_height = (self.tip_airfoil_section.get_profile_height2(wall_rel_placement) - 
                           2 * self.root_box_section.min_foam_shell_thickness)
                
        offset_wall_height = root_wall_height - offset * (root_wall_height-tip_wall_height) / self.length
        
        return offset_wall_height
    
    def fit_span_to_required_lift(self, alpha, velocity, required_lift_force, 
            g=STANDARD_GRAVITY, load_factor=1, n=20, delta=0, adopt_result=True, compute_weight_load=True,
            span_min=200, span_max=8000, method="minimize", verbose=True, preserve_box_thickness=False
        ):
 
        def excess_lift_force(span):
            span = float(span)
            if span <= span_min or span >= span_max:
                return 1e6
            
            self.set_new_span(span, preserve_box_thickness=preserve_box_thickness)
            self.build_geometry()
            
            lift_force = self.eval_lift_force(alpha, velocity, 
                load_factor=load_factor, g=g, delta=delta, compute_weight_load=compute_weight_load,
            )

            error = lift_force*2 - required_lift_force
            if verbose:
                print(f"Current span: {span}")
                print(f"Mass: {self.get_console_mass()}, [kg]")
                print(f"Excess console lift force: {lift_force}, [N]")
                print(f"Lift force error: {error}, [N]")
                print()

            return abs(error)

        print(f"Finding span for the required lift force = {required_lift_force}")
        if method == "minimize":
            result = minimize_scalar(
                excess_lift_force, 
                bounds=[span_min, span_max], 
                method="bounded",
                options={"xatol": 1}
            )

            solved_span = result.x
        
        elif method == "shgo":
            result = shgo(
                excess_lift_force, 
                bounds=[(span_min, span_max)], 
                # options={"xatol": 0.001}
            )

            solved_span = result.x[0]

        if adopt_result:
            self.set_new_span(solved_span, preserve_box_thickness=preserve_box_thickness)
            self.build_geometry()
 
        print("==============================================")
        print("Wing console span selection result:\n", solved_span)
        
        return solved_span

    def print_summary(self, summary_dict):
        for section, params in summary_dict.items():
            print("--------------")
            print(f"{section}")
            print("--------------")
            for label, (value, unit) in params.items():
                print(f"{label}: {value} {unit}")
        print()

    def flatten_summary_dict_wide(self, summary_dict):
        flat_dict = {}
        for section, params in summary_dict.items():
            for label, (value, unit) in params.items():
                key = f"{label}{', ' + unit if unit else ''}"
                flat_dict[key] = value
        
        return flat_dict

    def stats(self, alpha, velocity, load_factor=1, g=STANDARD_GRAVITY, verbose=True):
        lift_force = self.eval_lift_force(alpha, velocity, load_factor=load_factor, g=g)
        drag_force = self.eval_drag_force(alpha, velocity)

        bend_deflection_rel, bend_stress = self.eval_bend_deflection(alpha, velocity, load_factor=load_factor, g=g, relative=True)
        center_of_pressure = self.console_lift_force_position()
        
        box_mass = self.get_box_mass()
        foam_mass = self.get_foam_mass()
        shell_mass = self.get_shell_mass()

        mass = box_mass + foam_mass + shell_mass
        weight = mass * g * load_factor

        stats_dict = {
            "Flight conditions": {
                "AoA": (alpha, "[degrees]"),
                "Velocity": (velocity, "[m/s]"),
                "Load factor": (load_factor, "")
            },
            "Wing geometry": {
                "Root chord": (self.root_box_section.chord, "[mm]"),
                "Tip chord": (self.tip_box_section.chord, "[mm]"),
                "Wing sweep angle": (self.sweep_angle, "[degrees]"),
                "Wing span": (self.span, "[mm]"),
                "Wing aspect ratio": (self.ar, ""),
                "Wing area": (self.area, "[m^2]")
            },
            "Mass breakdown": {
                "Console mass": (mass, "[kg]"),
                "Box mass": (box_mass, "[kg]"),
                "Relative box mass": (f"{100*box_mass/mass:.2f}", "[%]"),
                "Foam mass": (foam_mass, "[kg]"),
                "Relative foam mass": (f"{100*foam_mass/mass:.2f}", "[%]"),
                "Shell mass": (shell_mass, "[kg]"),
                "Relative shell mass": (f"{100*shell_mass/mass:.2f}", "[%]"),
                "Reinforcement box thickness": (self.min_box_thickness, "[mm]"),
                "Shell thickness": (self.shell_thickness, "[mm]"),
                "Relative bend deflection": (bend_deflection_rel * 100, "[%]"),
                "Max bend stress": (bend_stress, "[MPa]")
            },
            "Aerodynamics": {
                "Excess console lift force": (lift_force - weight, "[N]"),
                "Total console lift force": (lift_force, "[N]"),
                "Total console drag force": (drag_force, "[N]"),
                "Aerodynamic quality": (lift_force / drag_force, ""),
                "Lift to weight ratio": (lift_force / weight, ""),
                "Center of aerodynamic pressure (chord, span)": (center_of_pressure, "[mm, mm]")
            }
        }

        if verbose:
            self.print_summary(stats_dict)

        return stats_dict

        
        # print(f"AoA: {alpha}, [degrees]")
        # print(f"Velocity: {velocity}, [m/s]")
        # print(f"Load factor: {load_factor}")
        # print("--------------")
        # print(f"Root chord: {self.root_box_section.chord}, [mm]")
        # print(f"Tip chord: {self.tip_box_section.chord}, [mm]")
        # print(f"Wing sweep angle: {self.sweep_angle}, [degrees]")
        # print(f"Wing span: {self.span}, [mm]")
        # print(f"Wing aspect ratio: {self.ar}")
        # print(f"Wing area: {self.area}, [m^2]")
        # print("--------------")
        # print(f"Console mass: {mass}, [kg]")
        # print(f"Box mass: {box_mass}, [kg] ({100*box_mass/mass:.2f}%)")
        # print(f"Foam mass: {foam_mass}, [kg] ({100*foam_mass/mass:.2f}%)")
        # print(f"Shell mass: {shell_mass}, [kg] ({100*shell_mass/mass:.2f}%)")
        # print(f"Reinforcement box thickness: {self.min_box_thickness}, [mm]")
        # print(f"Shell thickness: {self.shell_thickness}, [mm]")
        # print(f"Relative bend deflection: {bend_deflection_rel*100}, [%]")
        # print(f"Max bend stress: {bend_stress}, [MPa]")
        # print("--------------")
        # print(f"Excess console lift force: {lift_force-weight}, [N]")
        # print(f"Total console lift force: {lift_force}, [N]")
        # print(f"Total console drag force: {drag_force}, [N]")
        # print(f"Aerodynamic quality: {lift_force/drag_force}")
        # print(f"Lift to weight ratio: {lift_force / weight}")
        # print(f"Center of aerodynamic pressure: {center_of_pressure}, [mm, mm]")
        # print()

    def plot_aero_forces_by_alpha(self, velocity, n=100):
        alpha_vals = np.linspace(0, self.alpha_max_lift()-self.alpha_init, n)
        LF_vals = [self.eval_lift_force(aoa, velocity)*2 for aoa in alpha_vals]
        DF_vals = [self.eval_drag_force(aoa, velocity)*2 for aoa in alpha_vals]
        LF_to_DF_vals = [LF_vals[i]/DF_vals[i] for i in range(len(alpha_vals))]

        fig, axs = plt.subplots(1, 3)
#         fig.tight_layout()

        axs[0].plot(alpha_vals, LF_vals)
        axs[0].set_title('Lift force')
        axs[0].grid()
        axs[1].plot(alpha_vals, DF_vals, 'tab:orange')
        axs[1].set_title('Drag force')
        axs[1].grid()
        axs[2].plot(alpha_vals, LF_to_DF_vals, 'tab:green')
        axs[2].set_title('Aerodynamic quality')
        axs[2].grid()
