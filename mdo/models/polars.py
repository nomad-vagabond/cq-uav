"""XFOIL polars of the console's airfoil: SplineCloud surfaces c_l(alpha_2D [deg], Re) and c_d0(alpha_2D [deg], Re)"""

import numpy as np

from .geometry import load_splinecloud_model


class SurrogatePolars:
    def __init__(self, ids, extrapolate="linear"):
        self.ids, self.extrapolate = ids, extrapolate
        self._cl = self._cd0 = None

    def _load(self):
        if self._cl is None:
            ext = None if self.extrapolate == "none" else self.extrapolate
            self._cl = load_splinecloud_model(self.ids["cl"], ext)
            self._cd0 = load_splinecloud_model(self.ids["cd0"], ext)

    @property
    def alpha_domain(self):
        self._load()
        return self._cl.domain[0]

    @property
    def re_domain(self):
        self._load()
        return self._cl.domain[1]

    def cl(self, alpha_deg, Re):
        self._load()
        return self._cl.eval(np.column_stack(np.broadcast_arrays(alpha_deg, Re)))

    def cd0(self, alpha_deg, Re):
        self._load()
        return self._cd0.eval(np.column_stack(np.broadcast_arrays(alpha_deg, Re)))
