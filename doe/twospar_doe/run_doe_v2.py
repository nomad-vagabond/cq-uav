"""
Design of experiments v2 for the two-spar wing console: explicit spanwise section and
console properties in SI units (see METHODOLOGY_v2.md, sections 2.7 and 3.4).

Every console is built from its root chord c_r, length L, taper ratio TR and relative spar
thickness tf_rel_root = t_front / c_r, and cut at the eta stations. Stages, each written to
results/v2/<stage>/ (consoles.csv, stations.csv, config.json):

    main        full factorial c_r x TR x tf_rel_root at the reference length L_ref
    size        corners of the main grid at other lengths (section properties must not
                depend on L)
    validation  Latin-hypercube consoles inside the box, never used for fitting

Usage (from the repository root):

    .venv14/bin/python doe/twospar_doe/run_doe_v2.py --stage all --workers 12
    .venv14/bin/python doe/twospar_doe/run_doe_v2.py --stage all --workers 12 --grid refined
    .venv14/bin/python doe/twospar_doe/run_doe_v2.py --stage all --workers 12 --eta-spacing adaptive
    .venv14/bin/python doe/twospar_doe/run_doe_v2.py --stage all --smoke    # -> results/v2_smoke/
"""

import argparse
import itertools
import json
import os
import sys
import time
import traceback
import warnings
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field, asdict, replace

import numpy as np
import pandas as pd
from scipy.stats import qmc

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from run_doe import MATERIALS, PARTS, SPAR_PARTS, build_console, load_airfoil     ## also puts the repository on sys.path

from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from cquav.constants import VOLUME_INTEGRATION_TOLERANCE
from cquav.wing.airfoil import load_airfoils_collection


STAGES = ("main", "size", "validation")

## inputs of every station row, in order
INPUTS = ("eta", "c_r_mm", "TR", "tf_rel_root")


## eta stations:
##   "graded"   n_eta stations eta = 1 - (1 - u)^1.7 with u uniform: clustered towards the tip, where
##              the foam's second moments (~ chord^4) change fastest on strongly tapered consoles
##              (METHODOLOGY_v3.md 3.5); 8 stations: 0, 0.231, 0.436, 0.614, 0.763, 0.881, 0.963, 1
##   "uniform"  n_eta stations, constant step
##   "adaptive" the 23 stations of the 2026-12-17 run: step 0.05 up to 0.9, then 0.025 to the tip
ETA_SPACINGS = ("graded", "uniform", "adaptive")
ETA_GRADING = 1.7

## airfoil of the family (root and tip), from cquav's airfoil collection; --airfoil selects another
DEFAULT_AIRFOIL_GROUP = "NACA 4 digit airfoils"
DEFAULT_AIRFOIL = "NACA 4412 (naca4412-il)"


def airfoil_slug(name):
    """Short folder-safe name: "NACA 2412 (naca2412-il)" -> "naca2412" """
    inner = name[name.find("(") + 1:name.rfind(")")] if "(" in name else name
    return inner.removesuffix("-il").replace(" ", "_").lower()


def default_out_dir(version, airfoil_name, smoke=False):
    """results/<version>[_<airfoil>][_smoke]: the default airfoil keeps the plain folder names"""
    name = version + ("" if airfoil_name == DEFAULT_AIRFOIL else f"_{airfoil_slug(airfoil_name)}")
    return os.path.join(HERE, "results", name + ("_smoke" if smoke else ""))


def check_airfoil(group, name):
    """
    Full collection name of the airfoil: the exact name, or a unique match of a short form such as
    "NACA 2412"; raises with the candidates otherwise
    """
    collection = load_airfoils_collection()
    if group not in collection:
        raise SystemExit(f"Unknown airfoil group {group!r}; groups: {', '.join(collection)}")
    if name in collection[group]:
        return name
    key = name.lower().replace(" ", "")
    close = [n for n in collection[group] if n.lower().replace(" ", "").startswith(key)
             or f"({key}" in n.lower().replace(" ", "")]
    if len(close) == 1:
        return close[0]
    raise SystemExit(f"Airfoil {name!r} not in group {group!r}"
                     + (f"; candidates: {', '.join(close)}" if close else ""))


def eta_levels(spacing="uniform", n_eta=8):
    if spacing == "graded":
        return [round(float(1 - (1 - u)**ETA_GRADING), 3) for u in np.linspace(0.0, 1.0, n_eta)]
    if spacing == "uniform":
        return [round(float(e), 6) for e in np.linspace(0.0, 1.0, n_eta)]
    if spacing == "adaptive":
        return [round(0.05 * i, 4) for i in range(19)] + [0.925, 0.95, 0.975, 1.0]
    raise ValueError(f"Unknown eta spacing {spacing!r}: use one of {ETA_SPACINGS}")


## main-grid presets (METHODOLOGY_v2.md 3.4); --grid selects one
GRIDS = {
    ## 8 c_r x 8 TR x 5 tf_rel_root x 8 eta (METHODOLOGY_v3.md 3.5): c_r geometric; TR levels that
    ## minimise the worst cubic-spline error of TR^4 (dense at both ends); eta graded towards the tip;
    ## 5 tf_rel_root levels fit as well as 8 (the responses are near-cubic in it)
    "compact": {
        "root_chords_mm": [150.0, 178.0, 212.0, 251.0, 298.0, 354.0, 421.0, 500.0],
        "taper_ratios": [0.2, 0.224, 0.289, 0.382, 0.512, 0.69, 0.856, 1.0],
        "rel_spar_thicknesses": [0.0025, 0.005, 0.01, 0.015, 0.02],
        "eta_spacing": "graded", "n_eta": 8,
    },
    ## the second v3 run (2026-12-18): geometric TR levels
    "compact_geometric": {
        "root_chords_mm": [150.0, 178.0, 212.0, 251.0, 298.0, 354.0, 421.0, 500.0],
        "taper_ratios": [0.2, 0.252, 0.317, 0.399, 0.502, 0.631, 0.795, 1.0],
        "rel_spar_thicknesses": [0.0025, 0.005, 0.01, 0.015, 0.02],
        "eta_spacing": "graded", "n_eta": 8,
    },
    ## the first v2-code compact layout (2026-12-18 v3 run): TR from 0.2 in steps of 0.1, uniform eta
    "compact_uniform": {
        "root_chords_mm": [150.0, 178.0, 212.0, 251.0, 298.0, 354.0, 421.0, 500.0],
        "taper_ratios": [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.85, 1.0],
        "rel_spar_thicknesses": [0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.0175, 0.02],
        "eta_spacing": "uniform", "n_eta": 8,
    },
    ## the 2026-12-17 run: 9 c_r x 11 TR x 8 tf_rel_root x 23 adaptive stations
    "refined": {
        "root_chords_mm": [150.0, 174.0, 203.0, 236.0, 274.0, 318.0, 370.0, 430.0, 500.0],
        "taper_ratios": [0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0],
        "rel_spar_thicknesses": [0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.0175, 0.02],
        "eta_spacing": "adaptive", "n_eta": 23,
    },
}


@dataclass
class StudyConfigV2:
    ## main grid (METHODOLOGY_v2.md 3.4)
    grid: str = "compact"
    root_chords_mm: list = field(default_factory=lambda: list(GRIDS["compact"]["root_chords_mm"]))
    taper_ratios: list = field(default_factory=lambda: list(GRIDS["compact"]["taper_ratios"]))
    rel_spar_thicknesses: list = field(default_factory=lambda: list(GRIDS["compact"]["rel_spar_thicknesses"]))
                                                                               ## tf_rel_root = t_front / c_r
    eta_spacing: str = GRIDS["compact"]["eta_spacing"]
    n_eta: int = GRIDS["compact"]["n_eta"]
    etas: list = field(default_factory=lambda: eta_levels(GRIDS["compact"]["eta_spacing"], GRIDS["compact"]["n_eta"]))
    reference_length_mm: float = 1000.0

    ## size check: corners at other lengths
    size_root_chords_mm: list = field(default_factory=lambda: [150.0, 500.0])
    size_taper_ratios: list = field(default_factory=lambda: [0.2, 1.0])
    size_rel_spar_thicknesses: list = field(default_factory=lambda: [0.0025, 0.02])
    size_lengths_mm: list = field(default_factory=lambda: [500.0, 2000.0])

    ## validation consoles (Latin hypercube; c_r log-uniform)
    n_validation: int = 20
    validation_seed: int = 2026
    validation_midpoints: bool = True     ## validation consoles also cut midway between the eta stations,
                                          ## so that the checks test the interpolation along eta

    ## family constants
    tr_over_tf: float = 0.5
    x_ch_front: float = 0.25
    x_ch_rear: float = 0.70
    airfoil_group: str = DEFAULT_AIRFOIL_GROUP
    airfoil_name: str = DEFAULT_AIRFOIL
    chord_align_factor: float = 0.25
    spar_material: str = "PLYWOOD"
    foam_material: str = "XPS_FOAM"
    end_rel_tol: float = 1e-6

    @classmethod
    def from_grid(cls, grid="compact", eta_spacing=None, n_eta=None):
        """Config for a grid preset; eta_spacing and n_eta override the preset's stations"""
        g = dict(GRIDS[grid])
        spacing = eta_spacing or g.pop("eta_spacing")
        n = n_eta or g.pop("n_eta")
        g.pop("eta_spacing", None), g.pop("n_eta", None)
        etas = eta_levels(spacing, n)
        return cls(grid=grid, eta_spacing=spacing, n_eta=len(etas), etas=etas, **g)

    def with_airfoil(self, name=None, group=None):
        return replace(self, airfoil_name=name or self.airfoil_name, airfoil_group=group or self.airfoil_group)

    def smoke(self):
        """A few extreme consoles; keeps the airfoil and the family constants"""
        return replace(self,
            root_chords_mm=[150.0, 500.0], taper_ratios=[0.2, 1.0], rel_spar_thicknesses=[0.0025, 0.02],
            grid="smoke", eta_spacing="custom", n_eta=4, etas=[0.0, 0.5, 0.975, 1.0], size_root_chords_mm=[150.0], size_taper_ratios=[0.2],
            size_rel_spar_thicknesses=[0.02], size_lengths_mm=[2000.0], n_validation=2)

    def validation_points(self):
        sample = qmc.LatinHypercube(d=3, seed=self.validation_seed).random(self.n_validation)
        lo = [np.log(min(self.root_chords_mm)), min(self.taper_ratios), min(self.rel_spar_thicknesses)]
        hi = [np.log(max(self.root_chords_mm)), max(self.taper_ratios), max(self.rel_spar_thicknesses)]
        p = qmc.scale(sample, lo, hi)
        return [(float(np.exp(a)), float(b), float(c)) for a, b, c in p]

    def tasks(self, stage):
        if stage == "main":
            grid = [(c, self.reference_length_mm, TR, t) for c, TR, t in itertools.product(
                self.root_chords_mm, self.taper_ratios, self.rel_spar_thicknesses)]
        elif stage == "size":
            grid = [(c, L, TR, t) for c, TR, t, L in itertools.product(
                self.size_root_chords_mm, self.size_taper_ratios, self.size_rel_spar_thicknesses,
                self.size_lengths_mm)]
        elif stage == "validation":
            grid = [(c, self.reference_length_mm, TR, t) for c, TR, t in self.validation_points()]
        else:
            raise ValueError(f"Unknown stage: {stage}")

        return [{"c_r_mm": c, "L_mm": L, "TR": TR, "tf_rel_root": t} for c, L, TR, t in grid]


## Section and console records
def part_record(part, x_le_mm):
    """Area, centroid (from the local leading edge and the chord line) and second moments about the part's own centroid [mm]"""
    A = sum(f.area for f in part.faces)
    xc = sum(f.area * f.cx for f in part.faces) / A
    yc = sum(f.area * f.cy for f in part.faces) / A
    Ix = sum(f.Ix + f.area * (f.cy - yc)**2 for f in part.faces)
    Iy = sum(f.Iy + f.area * (f.cx - xc)**2 for f in part.faces)
    Ixy = sum(f.Ixy + f.area * (f.cx - xc) * (f.cy - yc) for f in part.faces)

    return {"A_mm2": A, "x_c_mm": xc - x_le_mm, "y_c_mm": yc, "Ix_mm4": Ix, "Iy_mm4": Iy, "Ixy_mm4": Ixy,
            "x_min_mm": part.xmin - x_le_mm, "x_max_mm": part.xmax - x_le_mm,
            "y_min_mm": part.ymin, "y_max_mm": part.ymax}


def section_record_v2(sec, x_le_mm):
    rec = {}
    for name, short in PARTS.items():
        for key, value in part_record(sec.parts[name], x_le_mm).items():
            q, unit = key.rsplit("_", 1)
            rec[f"{q}_{short}_{unit}"] = value

    EI_spars = sum(sec.part_EI_x(name) for name in SPAR_PARTS)
    rec.update({
        "EA_N": sec.EA, "EIx_Nm2": sec.EI_x, "EIy_Nm2": sec.EI_y, "EIxy_Nm2": sec.EI_xy,
        "EIx_eff_Nm2": sec.EI_x_effective, "m_lin_kg_m": sec.linear_mass,
        "x_na_mm": sec.x_na - x_le_mm, "y_na_mm": sec.y_na,
        "spar_EI_share": EI_spars / sec.EI_x,
        "n_foam_faces": len(sec.parts["foam"].faces),
    })

    return rec


def mass_properties(console):
    """CAD mass [kg] and centre of gravity [mm] of the spars and the foam (adaptive volume integration)"""
    total_m = 0.0
    moment = np.zeros(3)
    by_group = {}
    for group, bodies, material in (("spars", [console.front_spar, console.rear_spar], console.spar_material),
                                    ("foam", [console.foam], console.foam_material)):
        m_group = 0.0
        for body in bodies:
            for solid in body.solids().vals():
                props = GProp_GProps()
                BRepGProp.VolumeProperties_s(solid.wrapped, props, VOLUME_INTEGRATION_TOLERANCE)
                m = props.Mass() * 1e-9 * material.density
                c = props.CentreOfMass()
                moment += m * np.array([c.X(), c.Y(), c.Z()])
                m_group += m
        by_group[group] = m_group
        total_m += m_group

    cg = moment / total_m
    return total_m, by_group["spars"], by_group["foam"], cg


def station_v2(config, console, eta):
    """One station row: section cut at eta, part geometry and CAD composite"""
    chord = console.root_chord * (1 - (1 - console.tr) * eta)
    x_le = console.tip_chord_setback * eta
    sec = console.eval_section_rigidity(eta * console.length, rel_tol=config.end_rel_tol)
    return {"eta": eta, "z_mm": sec.z, "chord_mm": chord, "x_le_mm": x_le, **section_record_v2(sec, x_le)}


def evaluate_console(config, airfoil, c_r_mm, L_mm, TR, tf_rel_root, station=None):
    """(console row, station rows); `station(config, console, eta)` evaluates one station (default: station_v2)"""
    station = station or station_v2
    t_front = tf_rel_root * c_r_mm
    console = build_console(config, airfoil, 2 * L_mm, c_r_mm, TR, t_front,
                            config.tr_over_tf, config.x_ch_front, config.x_ch_rear)

    stations = [station(config, console, eta) for eta in config.etas]

    mass, spars_mass, foam_mass, cg = mass_properties(console)
    st = pd.DataFrame(stations)
    mass_integral = float(np.trapezoid(st.m_lin_kg_m, st.z_mm * 1e-3))

    console_row = {
        "t_front_mm": t_front, "t_rear_mm": config.tr_over_tf * t_front, "tip_chord_mm": TR * c_r_mm,
        "mass_kg": mass, "spars_mass_kg": spars_mass, "foam_mass_kg": foam_mass,
        "m_per_L_kg_m": mass / (L_mm * 1e-3), "struct_mass_share": spars_mass / mass,
        "x_cg_mm": cg[0], "y_cg_mm": cg[1], "z_cg_mm": cg[2], "z_cg_over_L": cg[2] / L_mm,
        "mass_integral_kg": mass_integral, "mass_integral_rel_diff": mass_integral / mass - 1,
    }

    return console_row, stations


## Workers
_AIRFOIL = None


def _init_worker(airfoil):
    global _AIRFOIL
    _AIRFOIL = airfoil
    warnings.filterwarnings("ignore", category=UserWarning)


def run_task(config, params, station=None):
    t0 = time.time()
    row, stations = dict(params), []
    try:
        console_row, stations = evaluate_console(config, _AIRFOIL, **params, station=station)
        row.update(console_row)
        stations = [{**params, **s} for s in stations]
        row.update(status="ok", error="")
    except Exception as error:
        row.update(status="error", error=f"{type(error).__name__}: {error}".replace("\n", " ")[:300])
        traceback.print_exc()
    row["runtime_s"] = time.time() - t0

    return row, stations


def config_dict(config, stage):
    d = asdict(config)
    d["stage"] = stage
    d["materials"] = {name: asdict(m) for name, m in MATERIALS.items()}
    return d


def stage_config(config, stage):
    """The validation stage adds the midpoints between the eta stations (validation_midpoints)"""
    if stage != "validation" or not config.validation_midpoints:
        return config
    e = config.etas
    mids = [round((a + b) / 2, 6) for a, b in zip(e[:-1], e[1:])]
    return replace(config, etas=sorted(set(e) | set(mids)))


def run_stage(config, stage, out_dir, airfoil, workers=1, station=None):
    config = stage_config(config, stage)
    stage_dir = os.path.join(out_dir, stage)
    os.makedirs(stage_dir, exist_ok=True)
    tasks = config.tasks(stage)
    print(f"Stage {stage}: {len(tasks)} consoles -> {os.path.relpath(stage_dir)}", flush=True)

    t_start = time.time()
    rows, station_rows = [], []

    def record(i, row, stations):
        rows.append(row)
        station_rows.extend(stations)
        what = ", ".join(f"{k}={row[k]:.4g}" for k in ("c_r_mm", "L_mm", "TR", "tf_rel_root"))
        print(f"  [{i}/{len(tasks)}] {what}: {row['status']} in {row['runtime_s']:.1f}s"
              + ("" if row["status"] == "ok" else f"  {row['error']}"), flush=True)

    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, initargs=(airfoil,)) as pool:
            futures = [pool.submit(run_task, config, params, station) for params in tasks]
            for i, future in enumerate(futures, start=1):
                record(i, *future.result())
    else:
        _init_worker(airfoil)
        for i, params in enumerate(tasks, start=1):
            record(i, *run_task(config, params, station))

    with open(os.path.join(stage_dir, "config.json"), "w") as f:
        json.dump(config_dict(config, stage), f, indent=2)
    pd.DataFrame(rows).to_csv(os.path.join(stage_dir, "consoles.csv"), index=False)
    pd.DataFrame(station_rows).to_csv(os.path.join(stage_dir, "stations.csv"), index=False)

    n_failed = sum(r["status"] != "ok" for r in rows)
    print(f"Stage {stage}: {len(rows)} done in {(time.time() - t_start)/60:.1f} min, {n_failed} failed", flush=True)

    return n_failed


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--stage", choices=[*STAGES, "all"], default="all")
    parser.add_argument("--smoke", action="store_true", help="a few extreme consoles -> results/v2_smoke/")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--out", default=None, help="results folder (default: results/v2/)")
    parser.add_argument("--grid", choices=list(GRIDS), default="compact", help="main-grid preset (default: compact)")
    parser.add_argument("--eta-spacing", choices=ETA_SPACINGS, default=None,
                        help="eta stations: graded (8 stations clustered towards the tip), uniform (constant step) "
                             "or adaptive (the 23 refined stations of the 2026-12-17 run); "
                             "default: the preset's")
    parser.add_argument("--n-eta", type=int, default=None, help="number of uniform eta stations (default: the preset's)")
    parser.add_argument("--airfoil", default=DEFAULT_AIRFOIL,
                        help=f"airfoil name in the cquav collection (default: {DEFAULT_AIRFOIL!r})")
    parser.add_argument("--airfoil-group", default=DEFAULT_AIRFOIL_GROUP,
                        help=f"airfoil group in the cquav collection (default: {DEFAULT_AIRFOIL_GROUP!r})")
    args = parser.parse_args()
    args.airfoil = check_airfoil(args.airfoil_group, args.airfoil)

    config = StudyConfigV2.from_grid(args.grid, args.eta_spacing, args.n_eta).with_airfoil(args.airfoil, args.airfoil_group)
    if args.smoke:
        config = config.smoke()
    print(f"Grid {config.grid}: {len(config.root_chords_mm)} c_r x {len(config.taper_ratios)} TR x "
          f"{len(config.rel_spar_thicknesses)} tf_rel_root x {len(config.etas)} eta ({config.eta_spacing})", flush=True)
    out_dir = os.path.normpath(args.out or default_out_dir("v2", config.airfoil_name, args.smoke))
    print(f"Airfoil {config.airfoil_name} -> {os.path.relpath(out_dir)}", flush=True)

    airfoil = load_airfoil(config)
    stages = STAGES if args.stage == "all" else (args.stage,)
    n_failed = sum(run_stage(config, stage, out_dir, airfoil, workers=args.workers) for stage in stages)
    if n_failed:
        raise SystemExit(f"{n_failed} evaluations failed: see the status and error columns")


if __name__ == "__main__":
    main()
