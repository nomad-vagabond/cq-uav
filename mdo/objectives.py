"""
Objective functions: an Objective maps an evaluation (WingAnalysis.evaluate) to a number to minimise.

    Mass()                   wing mass [kg]
    Drag()                   cruise drag of the wing [N]
    ProfileDrag()            cruise profile drag [N]
    InverseLD()              D / W in cruise (minimising it maximises L/D)
    Span()                   wing span [m]
    WeightedSum(terms, reference)
                             sum_i w_i f_i / f_i(reference): the mixed objective of the notebook,
                             J = w m / m_ref + (1 - w) D / D_ref with the baseline as reference

make_objective("weighted", w_mass=0.5, reference=baseline_evaluation) builds the default ones by name;
new objectives subclass Objective and register(), or are passed to the problem directly.
"""

class Objective:
    name = "objective"
    label = "objective"
    unit = ""

    def value(self, ev):
        raise NotImplementedError

    def __call__(self, ev):
        return self.value(ev)

    def __repr__(self):
        return f"{type(self).__name__}()"


class Quantity(Objective):
    """an evaluation entry, optionally scaled"""

    def __init__(self, key, label=None, unit="", scale=1.0, name=None):
        self.key, self.scale = key, scale
        self.name, self.label, self.unit = name or key, label or key, unit

    def value(self, ev):
        return self.scale * ev[self.key]

    def __repr__(self):
        return f"{type(self).__name__}({self.key!r})"


class Mass(Quantity):
    def __init__(self):
        super().__init__("mass_wing", "wing mass", "kg", name="mass")


class Drag(Quantity):
    def __init__(self):
        super().__init__("drag", "cruise drag", "N", name="drag")


class ProfileDrag(Quantity):
    def __init__(self):
        super().__init__("drag_p", "cruise profile drag", "N", name="profile_drag")


class Span(Quantity):
    def __init__(self):
        super().__init__("b", "span", "m", name="span")


class InverseLD(Objective):
    name, label, unit = "inverse_ld", "D / W in cruise", ""

    def value(self, ev):
        return ev["drag"] / ev["W"]


class WeightedSum(Objective):
    """sum_i w_i f_i / ref_i; the references are the terms' values at a reference evaluation (or given numbers)"""

    name, label = "weighted", "J"

    def __init__(self, terms, reference=None):
        self.terms = [(obj, float(w)) for obj, w in terms]
        self.refs = [1.0] * len(self.terms)
        if reference is not None:
            self.normalize(reference)

    def normalize(self, reference):
        """reference: an evaluation, or a list of numbers (one per term)"""
        if isinstance(reference, dict):
            self.refs = [obj.value(reference) for obj, _ in self.terms]
        else:
            self.refs = [float(r) for r in reference]
        return self

    def value(self, ev):
        return sum(w * obj.value(ev) / ref for (obj, w), ref in zip(self.terms, self.refs))

    @property
    def weights(self):
        return {obj.name: w for obj, w in self.terms}

    def __repr__(self):
        return "WeightedSum(" + " + ".join(f"{w:g}·{obj.name}/{ref:.4g}" for (obj, w), ref in zip(self.terms, self.refs)) + ")"


_REGISTRY = {"mass": Mass, "drag": Drag, "profile_drag": ProfileDrag, "inverse_ld": InverseLD, "span": Span}


def register(name, factory):
    _REGISTRY[name] = factory


def names():
    return sorted(_REGISTRY) + ["weighted"]


def make_objective(name, reference=None, w_mass=0.5, terms=None):
    """
    By name: "mass", "drag", "profile_drag", "inverse_ld", "span", or "weighted". The weighted sum takes
    terms {name: weight} (default {"mass": w_mass, "drag": 1 - w_mass}) normalised by the reference evaluation.
    """
    if name == "weighted":
        terms = terms or {"mass": w_mass, "drag": 1.0 - w_mass}
        return WeightedSum([(_REGISTRY[k](), w) for k, w in terms.items()], reference)
    try:
        return _REGISTRY[name]()
    except KeyError:
        raise KeyError(f"unknown objective {name!r}; known: {names()}") from None


def weights_label(objective):
    if isinstance(objective, WeightedSum):
        return ", ".join(f"w_{k} = {w:g}" for k, w in objective.weights.items())
    return objective.label


__all__ = ["Objective", "Quantity", "Mass", "Drag", "ProfileDrag", "Span", "InverseLD", "WeightedSum",
           "make_objective", "register", "names", "weights_label"]
