"""
Design of experiments for the two-spar wing console: normalised section properties, spanwise
rigidity and mass (see METHODOLOGY.md, section 4).

Stages, each written to results/<stage>/:

    sections   prismatic sections (TR = 1, c = 1000 mm) over the local relative spar
               thickness tf_rel = t_front / c                      -> sections.csv
    spanwise   tapered consoles at the reference planform over (TR, tf_rel_root), cut at
               N_SPAN_STATIONS stations                             -> consoles.csv, stations.csv
    check      corner consoles at other areas and aspect ratios     -> consoles.csv, stations.csv
               (similarity check against stage spanwise)

The shape factors (rear/front thickness ratio, spar positions) are lists: a factor with
several levels is crossed with every stage's design and becomes a surrogate input.

Usage (from the repository root):

    .venv14/bin/python doe/twospar_doe/run_doe.py --stage all --workers 8
    .venv14/bin/python doe/twospar_doe/run_doe.py --stage sections
    .venv14/bin/python doe/twospar_doe/run_doe.py --stage all --smoke     # -> results/smoke/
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
from dataclasses import dataclass, field, asdict
from math import sqrt

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from cquav.constants import PLYWOOD, XPS_FOAM
from cquav.wing.airfoil import Airfoil, load_airfoils_collection
from cquav.wing.twospar_console import TwoSparWingConsole


## number of span stations of the tapered consoles, eta = 0 ... 1 uniformly spaced
N_SPAN_STATIONS = 21

MATERIALS = {"PLYWOOD": PLYWOOD, "XPS_FOAM": XPS_FOAM}

STAGES = ("sections", "spanwise", "check")

## part names in TwoSparWingConsole.structural_parts() -> short names in the results
PARTS = {"front_spar": "front", "rear_spar": "rear", "foam": "foam"}
SPAR_PARTS = ("front_spar", "rear_spar")

## shape-factor columns (constant unless several levels are configured)
SHAPE_FACTORS = ("tr_over_tf", "x_ch_front", "x_ch_rear")


def default_tf_rels():
    """0.05, 0.10, 0.15 %, then 0.2 ... 12 % in steps of 0.2 % (63 levels)"""
    fine = [0.0005, 0.0010, 0.0015]
    regular = [round(0.002 * i, 4) for i in range(1, 61)]
    return fine + regular


@dataclass
class StudyConfig:
    ## shape factors (lists: more than one level makes them surrogate inputs)
    rear_to_front_thicknesses: list = field(default_factory=lambda: [0.5])     ## tr_over_tf = t_rear / t_front
    front_spar_positions: list = field(default_factory=lambda: [0.25])         ## x_ch_front, chord fraction
    rear_spar_positions: list = field(default_factory=lambda: [0.7])           ## x_ch_rear, chord fraction

    ## stage "sections": prismatic specimen
    section_tf_rels: list = field(default_factory=default_tf_rels)             ## tf_rel = t_front / c
    section_chord_mm: float = 1000.0
    section_length_mm: float = 100.0

    ## stage "spanwise": reference planform
    reference_area: float = 0.75                                               ## S [m^2], whole wing
    reference_aspect_ratio: float = 8.0
    taper_ratios: list = field(default_factory=lambda: [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    rel_spar_thicknesses: list = field(default_factory=lambda: [
        0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.0175, 0.02])             ## tf_rel_root = t_front / c_r
    n_span_stations: int = N_SPAN_STATIONS

    ## stage "check": similarity in S and AR on the (TR, tf_rel_root) corners
    check_areas: list = field(default_factory=lambda: [0.25, 1.25])
    check_aspect_ratios: list = field(default_factory=lambda: [6.0, 12.0])
    check_taper_ratios: list = field(default_factory=lambda: [0.2, 1.0])
    check_rel_spar_thicknesses: list = field(default_factory=lambda: [0.0025, 0.02])

    ## fixed setup
    airfoil_group: str = "NACA 4 digit airfoils"
    airfoil_name: str = "NACA 4412 (naca4412-il)"
    chord_align_factor: float = 0.25        ## straight quarter-chord line
    spar_material: str = "PLYWOOD"
    foam_material: str = "XPS_FOAM"
    end_rel_tol: float = 1e-6               ## root and tip planes are cut this far (x length) inside

    @property
    def etas(self):
        return np.linspace(0.0, 1.0, self.n_span_stations)

    @property
    def shape_levels(self):
        """All (tr_over_tf, x_ch_front, x_ch_rear) combinations"""
        return list(itertools.product(
            self.rear_to_front_thicknesses, self.front_spar_positions, self.rear_spar_positions))

    def smoke(self):
        """A small configuration with the extremes of every stage"""
        return StudyConfig(
            rear_to_front_thicknesses=self.rear_to_front_thicknesses,
            front_spar_positions=self.front_spar_positions,
            rear_spar_positions=self.rear_spar_positions,
            section_tf_rels=[min(self.section_tf_rels), 0.01, max(self.section_tf_rels)],
            taper_ratios=[min(self.taper_ratios), max(self.taper_ratios)],
            rel_spar_thicknesses=[min(self.rel_spar_thicknesses), max(self.rel_spar_thicknesses)],
            check_areas=[min(self.check_areas)], check_aspect_ratios=[max(self.check_aspect_ratios)],
            check_taper_ratios=[min(self.check_taper_ratios)],
            check_rel_spar_thicknesses=[max(self.check_rel_spar_thicknesses)],
        )

    def tasks(self, stage):
        """List of (kind, parameters) to evaluate in a stage"""
        if stage == "sections":
            return [("section", {"tf_rel": t, "tr_over_tf": k, "x_ch_front": pf, "x_ch_rear": pr})
                    for (k, pf, pr) in self.shape_levels for t in self.section_tf_rels]

        if stage == "spanwise":
            grid = [(self.reference_area, self.reference_aspect_ratio, TR, tf_rel_root)
                    for TR in self.taper_ratios for tf_rel_root in self.rel_spar_thicknesses]
        elif stage == "check":
            grid = list(itertools.product(self.check_areas, self.check_aspect_ratios,
                                          self.check_taper_ratios, self.check_rel_spar_thicknesses))
        else:
            raise ValueError(f"Unknown stage: {stage}")

        return [("console", {"S": S, "AR": AR, "TR": TR, "tf_rel_root": t,
                             "tr_over_tf": k, "x_ch_front": pf, "x_ch_rear": pr})
                for (k, pf, pr) in self.shape_levels for (S, AR, TR, t) in grid]


def planform(S, TR, AR):
    """Span, semispan (console length), root and tip chord [mm] of the whole wing of area S [m^2]"""
    span = sqrt(AR * S) * 1e3
    root_chord = 2 * S * 1e6 / ((1 + TR) * span)

    return span, span / 2, root_chord, TR * root_chord


## Section evaluation
def section_record(sec, chord_mm, x_le_mm, spar, foam):
    """
    Dimensionless section quantities (METHODOLOGY.md 3.2, 3.3) of a CompositeSection
    whose leading edge is at x = x_le_mm and whose chord is chord_mm.

    Geometric moments in the chord frame x_ch = (x - x_LE)/c, y_ch = y/c (about the leading
    edge and the chord line), normalised by the local chord: A = A/c^2, Qx = int y_ch dA,
    Qy = int x_ch dA, Ix = int y_ch^2 dA, Iy = int x_ch^2 dA, Ixy = int x_ch y_ch dA, for
    each part, for the spars together and for the foam.
    """
    c = chord_mm
    rec = {}

    def moments(faces):
        a = sx = sy = jxx = jyy = jxy = 0.0
        for f in faces:
            dx = f.cx - x_le_mm
            a += f.area
            sx += f.area * dx
            sy += f.area * f.cy
            jxx += f.Iy + f.area * dx**2        ## int (x - x_le)^2 dA
            jyy += f.Ix + f.area * f.cy**2      ## int y^2 dA
            jxy += f.Ixy + f.area * dx * f.cy   ## int (x - x_le) y dA
        return {"A": a / c**2, "Qx": sy / c**3, "Qy": sx / c**3,
                "Ix": jyy / c**4, "Iy": jxx / c**4, "Ixy": jxy / c**4}

    groups = {short: sec.parts[name].faces for name, short in PARTS.items()}
    groups["spars"] = [f for name in SPAR_PARTS for f in sec.parts[name].faces]
    for group, faces in groups.items():
        for key, value in moments(faces).items():
            rec[f"{key}_{group}"] = value

    ## bounding boxes (extreme fibres) in local-chord units
    for name, short in PARTS.items():
        part = sec.parts[name]
        rec[f"x_ch_min_{short}"] = (part.xmin - x_le_mm) / c
        rec[f"x_ch_max_{short}"] = (part.xmax - x_le_mm) / c
        rec[f"y_ch_min_{short}"] = part.ymin / c
        rec[f"y_ch_max_{short}"] = part.ymax / c

    ## composite properties for the configured materials, foam-referenced (METHODOLOGY.md 3.3)
    c_m = c * 1e-3
    EI_ref = foam.tensile_modulus * c_m**4
    EI_spars = sec.part_EI_x("front_spar") + sec.part_EI_x("rear_spar")
    m_spars = sum(sec.parts[name].linear_mass for name in SPAR_PARTS)
    rec.update({
        "EIx": sec.EI_x / EI_ref,
        "EIy": sec.EI_y / EI_ref,
        "EIxy": sec.EI_xy / EI_ref,
        "EIx_eff": sec.EI_x_effective / EI_ref,
        "m_lin": sec.linear_mass / (foam.density * c_m**2),
        "EA": sec.EA / (foam.tensile_modulus * c_m**2),
        "x_ch_na": (sec.x_na - x_le_mm) / c,
        "y_ch_na": sec.y_na / c,
        "spar_EI_share": EI_spars / sec.EI_x,
        "spar_mass_share": m_spars / sec.linear_mass,
        "n_foam_faces": len(sec.parts["foam"].faces),
        ## dimensional values
        "EIx_Nm2": sec.EI_x, "EIy_Nm2": sec.EI_y, "EIxy_Nm2": sec.EI_xy,
        "EIx_eff_Nm2": sec.EI_x_effective, "EA_N": sec.EA, "m_lin_kg_m": sec.linear_mass,
    })

    return rec


## Workers: one airfoil per process
_AIRFOIL = None


def _init_worker(airfoil):
    global _AIRFOIL
    _AIRFOIL = airfoil
    warnings.filterwarnings("ignore", category=UserWarning)


def load_airfoil(config):
    data = load_airfoils_collection()[config.airfoil_group][config.airfoil_name]
    return Airfoil(data)


def build_console(config, airfoil, span, root_chord, TR, t_front, tr_over_tf, x_ch_front, x_ch_rear):
    """Geometry-only console (no aerodynamic metamodels)"""
    return TwoSparWingConsole(
        None, None, airfoil,
        span=span, root_chord=root_chord, taper_ratio=TR,
        sweep_angle=None, chord_align_factor=config.chord_align_factor,
        front_spar_rel_position=x_ch_front, front_spar_thickness=t_front,
        rear_spar_rel_position=x_ch_rear, rear_spar_thickness=tr_over_tf * t_front,
        shell_thickness=None,
        materials={
            "spar": MATERIALS[config.spar_material],
            "foam": MATERIALS[config.foam_material],
        },
    )


def evaluate_section(config, airfoil, tf_rel, tr_over_tf, x_ch_front, x_ch_rear):
    """Stage sections: one row"""
    c, length = config.section_chord_mm, config.section_length_mm
    console = build_console(config, airfoil, 2 * length, c, 1.0, tf_rel * c, tr_over_tf, x_ch_front, x_ch_rear)
    sec = console.eval_section_rigidity(0.5 * console.length)

    return {"chord_mm": c, **section_record(sec, c, 0.0, *materials(config))}


def evaluate_console(config, airfoil, S, AR, TR, tf_rel_root, tr_over_tf, x_ch_front, x_ch_rear):
    """Stages spanwise and check: (console row, list of station rows)"""
    span, length, c_r, c_tip = planform(S, TR, AR)
    t_front = tf_rel_root * c_r
    spar, foam = materials(config)
    console = build_console(config, airfoil, span, c_r, TR, t_front, tr_over_tf, x_ch_front, x_ch_rear)

    stations = []
    for eta in config.etas:
        c_rel = 1 - (1 - TR) * eta
        chord = c_r * c_rel
        x_le = console.tip_chord_setback * eta
        sec = console.eval_section_rigidity(eta * console.length, rel_tol=config.end_rel_tol)
        stations.append({
            "eta": eta, "z_mm": sec.z, "c_rel": c_rel, "tf_rel": tf_rel_root / c_rel,
            "chord_mm": chord, "x_le_mm": x_le,
            **section_record(sec, chord, x_le, spar, foam),
        })

    spars_mass = console.get_spars_mass()
    foam_mass = console.get_foam_mass()
    mass = spars_mass + foam_mass
    mass_integral = float(np.trapezoid(
        [s["m_lin_kg_m"] for s in stations], [s["z_mm"] * 1e-3 for s in stations]))
    c_r_m, length_m = c_r * 1e-3, length * 1e-3

    console_row = {
        "span_mm": span, "length_mm": length, "root_chord_mm": c_r, "tip_chord_mm": c_tip,
        "L_over_c_r": length / c_r,
        "t_front_mm": t_front, "t_rear_mm": tr_over_tf * t_front, "tf_rel_tip": tf_rel_root / TR,
        "mass_kg": mass, "spars_mass_kg": spars_mass, "foam_mass_kg": foam_mass,
        "spar_mass_share": spars_mass / mass,
        "mass_integral_kg": mass_integral, "mass_integral_rel_diff": mass_integral / mass - 1,
        "m_hat": mass / (foam.density * c_r_m**2 * length_m),
    }

    return console_row, stations


def materials(config):
    return MATERIALS[config.spar_material], MATERIALS[config.foam_material]


def run_task(config, kind, params, airfoil=None):
    """Evaluates one task: returns (row, station rows); failures are recorded, not raised"""
    airfoil = airfoil or _AIRFOIL
    t0 = time.time()
    row, stations = dict(params), []
    try:
        if kind == "section":
            row.update(evaluate_section(config, airfoil, **params))
        else:
            console_row, stations = evaluate_console(config, airfoil, **params)
            row.update(console_row)
            stations = [{**params, **s} for s in stations]
        row.update(status="ok", error="")
    except Exception as error:
        row.update(status="error", error=f"{type(error).__name__}: {error}".replace("\n", " ")[:300])
        traceback.print_exc()

    row["runtime_s"] = time.time() - t0

    return row, stations


## Stages
def config_dict(config, stage):
    d = asdict(config)
    d["stage"] = stage
    d["materials"] = {name: asdict(m) for name, m in MATERIALS.items()}
    return d


def run_stage(config, stage, out_dir, airfoil, workers=1):
    stage_dir = os.path.join(out_dir, stage)
    os.makedirs(stage_dir, exist_ok=True)
    tasks = config.tasks(stage)
    print(f"Stage {stage}: {len(tasks)} evaluations -> {os.path.relpath(stage_dir)}", flush=True)

    t_start = time.time()
    rows, station_rows = [], []

    def record(i, row, stations):
        rows.append(row)
        station_rows.extend(stations)
        what = ", ".join(f"{k}={row[k]:g}" for k in ("tf_rel", "S", "AR", "TR", "tf_rel_root") if k in row)
        print(f"  [{i}/{len(tasks)}] {what}: {row['status']} in {row['runtime_s']:.1f}s"
              + ("" if row["status"] == "ok" else f"  {row['error']}"), flush=True)

    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker,
                                 initargs=(airfoil,)) as pool:
            futures = [pool.submit(run_task, config, kind, params) for kind, params in tasks]
            for i, future in enumerate(futures, start=1):
                record(i, *future.result())
    else:
        _init_worker(airfoil)
        for i, (kind, params) in enumerate(tasks, start=1):
            record(i, *run_task(config, kind, params))

    with open(os.path.join(stage_dir, "config.json"), "w") as f:
        json.dump(config_dict(config, stage), f, indent=2)

    if stage == "sections":
        pd.DataFrame(rows).to_csv(os.path.join(stage_dir, "sections.csv"), index=False)
    else:
        pd.DataFrame(rows).to_csv(os.path.join(stage_dir, "consoles.csv"), index=False)
        pd.DataFrame(station_rows).to_csv(os.path.join(stage_dir, "stations.csv"), index=False)

    n_failed = sum(r["status"] != "ok" for r in rows)
    print(f"Stage {stage}: {len(rows)} done in {(time.time() - t_start)/60:.1f} min, "
          f"{n_failed} failed", flush=True)

    return n_failed


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--stage", choices=[*STAGES, "all"], default="all")
    parser.add_argument("--smoke", action="store_true", help="a few extreme points of every stage -> results/smoke/")
    parser.add_argument("--workers", type=int, default=1, help="number of worker processes")
    parser.add_argument("--out", default=None, help="results folder (default: results/, or results/smoke/ with --smoke)")
    args = parser.parse_args()

    config = StudyConfig()
    if args.smoke:
        config = config.smoke()
    out_dir = os.path.normpath(args.out or os.path.join(HERE, "results", "smoke" if args.smoke else ""))

    airfoil = load_airfoil(config)
    stages = STAGES if args.stage == "all" else (args.stage,)
    n_failed = sum(run_stage(config, stage, out_dir, airfoil, workers=args.workers) for stage in stages)
    if n_failed:
        raise SystemExit(f"{n_failed} evaluations failed: see the status and error columns")


if __name__ == "__main__":
    main()
