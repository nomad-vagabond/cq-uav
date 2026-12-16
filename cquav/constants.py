import os
import math

from .materials import IsotropicMaterial

## Physical constants

AIR_DENSITY = 1.225 #[kg/m^3]
STANDARD_GRAVITY = 9.80665 ## [m/s]
AIR_KINEMATIC_VISCOSITY_SEA_LEVEL = 1.460*1e-5 ## [m^2/s]

DELTA_MAX = 0.1 ## relative wing tip displacement
G = 9.81 ## [m/s**2]
LOAD_FACTOR = 1.0


## Wing Geometry

CHORD_MIN = 50
CHORD_MAX = 1000
CHORD_DEFAULT = 260

SPAN_MIN = 50
SPAN_MAX = 5000
SPAN_DEFAULT = 900

INCREASED_DRAG_FACTOR = 1.2

VOLUME_INTEGRATION_TOLERANCE = 1e-6 ## relative tolerance of the adaptive CAD volume integration


VELOCITY = 42 #[m/s]
SPEED_OF_SOUND = 340 #[m/s]
MACH = VELOCITY/SPEED_OF_SOUND

DYN_AIR_PRESSURE = 0.5 * AIR_DENSITY * VELOCITY**2 ## dynamic pressure

CL_OVERESTIMATE_ERROR = 0.12 # XFOIL gives too optimistic result
CD_UNDERESTIMATE_ERROR = 0.14 # XFOIL gives too optimistic results


## Structural materials (SI units: density [kg/m^3], strength and moduli [Pa])

PLYWOOD = IsotropicMaterial(
    density=640, tensile_strength=34e6, tensile_modulus=7.0e9,
)

XPS_FOAM = IsotropicMaterial(
    density=30, tensile_modulus=25e6,  # https://www.mdpi.com/2073-4360/12/1/47
    # tensile_strength not set yet: the 1 kPa used in examples/twospar_wing.ipynb looks like a typo
)
