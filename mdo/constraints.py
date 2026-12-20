"""
Constraints: each maps an evaluation to the use u of a requirement (1: active, above 1: violated);
the optimizers see g = 1 - u >= 0.

    Strength(part, kind, strength, safety_factor, load_case)   SF sigma_peak / sigma_allow
    TipDeflection(limit, load_case)                            (w_tip / L) / limit
    LiftCapability(load_case)                                  n W / L(alpha_max)
    MinTipReynolds(re_min)                                     Re_min / Re_tip
    UpperBound(key, limit) / LowerBound(key, limit)            any evaluation entry, e.g. UpperBound("b", 2.5)

default_constraints(spec, config) builds the set of the notebook: strength of every part per its
criteria in the maneuver, tip deflection at n_deflection, lift capability and the tip Reynolds number.
"""

from .consoles.base import STRESS_KINDS


class Constraint:
    name = "constraint"

    def use(self, ev):
        raise NotImplementedError

    def g(self, ev):
        return 1.0 - self.use(ev)

    def __repr__(self):
        return f"{type(self).__name__}({self.name!r})"


class Strength(Constraint):
    def __init__(self, part, kind, strength, safety_factor=1.5, load_case="maneuver", label=None):
        if kind not in STRESS_KINDS:
            raise ValueError(f"unknown stress kind {kind!r}: {list(STRESS_KINDS)}")
        self.part, self.kind, self.strength, self.sf, self.load_case = part, kind, strength, safety_factor, load_case
        self.name = label or f"{part}: {STRESS_KINDS[kind]}"

    def use(self, ev):
        return self.sf * ev["cases"][self.load_case]["stress"][self.part][self.kind] / self.strength


class TipDeflection(Constraint):
    def __init__(self, limit=0.05, load_case="cruise"):
        self.limit, self.load_case = limit, load_case
        self.name = "tip deflection"

    def use(self, ev):
        return ev["cases"][self.load_case]["w_tip_rel"] / self.limit


class LiftCapability(Constraint):
    name = "lift capability"

    def __init__(self, load_case="maneuver"):
        self.load_case = load_case

    def use(self, ev):
        return 1.0 / (1.0 + ev["cases"][self.load_case]["lift_margin"])


class MinTipReynolds(Constraint):
    name = "Re tip"

    def __init__(self, re_min=1e5):
        self.re_min = re_min

    def use(self, ev):
        return self.re_min / ev["Re_tip"]


class UpperBound(Constraint):
    def __init__(self, key, limit, name=None):
        self.key, self.limit = key, limit
        self.name = name or f"{key} <= {limit:g}"

    def use(self, ev):
        return ev[self.key] / self.limit


class LowerBound(Constraint):
    def __init__(self, key, limit, name=None):
        self.key, self.limit = key, limit
        self.name = name or f"{key} >= {limit:g}"

    def use(self, ev):
        return self.limit / ev[self.key]


def default_constraints(spec, config):
    req, ms = config.requirements, config.mission
    strengths = config.strengths or spec.strengths
    out = []
    for part, kinds in spec.criteria.items():
        for kind in kinds:
            allow = strengths[part]["sigma" if kind == "von_mises" else kind]
            out.append(Strength(part, kind, allow, req.safety_factor, "maneuver", spec.stress_label(part, kind)))
    out += [TipDeflection(req.w_tip_max, ms.deflection_case), LiftCapability("maneuver"), MinTipReynolds(req.re_min)]
    return out
