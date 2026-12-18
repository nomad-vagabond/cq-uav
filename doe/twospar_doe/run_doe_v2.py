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
from dataclasses import dataclass, field, asdict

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


STAGES = ("main", "size", "validation")

## inputs of every station row, in order
INPUTS = ("eta", "c_r_mm", "TR", "tf_rel_root")


def default_etas():
    """0, 0.05, ..., 0.90, then 0.925, 0.95, 0.975, 1 (23 stations, refined near the tip)"""
    return [round(0.05 * i, 4) for i in range(19)] + [0.925, 0.95, 0.975, 1.0]


@dataclass
class StudyConfigV2:
    ## main grid (METHODOLOGY_v2.md 3.4)
    root_chords_mm: list = field(default_factory=lambda: [150.0, 174.0, 203.0, 236.0, 274.0, 318.0, 370.0, 430.0, 500.0])  ## 9 geometric levels
    taper_ratios: list = field(default_factory=lambda: [0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    rel_spar_thicknesses: list = field(default_factory=lambda: [
        0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.0175, 0.02])            ## tf_rel_root = t_front / c_r
    etas: list = field(default_factory=default_etas)
    reference_length_mm: float = 1000.0

    ## size check: corners at other lengths
    size_root_chords_mm: list = field(default_factory=lambda: [150.0, 500.0])
    size_taper_ratios: list = field(default_factory=lambda: [0.2, 1.0])
    size_rel_spar_thicknesses: list = field(default_factory=lambda: [0.0025, 0.02])
    size_lengths_mm: list = field(default_factory=lambda: [500.0, 2000.0])

    ## validation consoles (Latin hypercube; c_r log-uniform)
    n_validation: int = 20
    validation_seed: int = 2026

    ## family constants
    tr_over_tf: float = 0.5
    x_ch_front: float = 0.25
    x_ch_rear: float = 0.70
    airfoil_group: str = "NACA 4 digit airfoils"
    airfoil_name: str = "NACA 4412 (naca4412-il)"
    chord_align_factor: float = 0.25
    spar_material: str = "PLYWOOD"
    foam_material: str = "XPS_FOAM"
    end_rel_tol: float = 1e-6

    def smoke(self):
        return StudyConfigV2(
            root_chords_mm=[150.0, 500.0], taper_ratios=[0.2, 1.0], rel_spar_thicknesses=[0.0025, 0.02],
            etas=[0.0, 0.5, 0.975, 1.0], size_root_chords_mm=[150.0], size_taper_ratios=[0.2],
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


def evaluate_console(config, airfoil, c_r_mm, L_mm, TR, tf_rel_root):
    t_front = tf_rel_root * c_r_mm
    console = build_console(config, airfoil, 2 * L_mm, c_r_mm, TR, t_front,
                            config.tr_over_tf, config.x_ch_front, config.x_ch_rear)

    stations = []
    for eta in config.etas:
        chord = c_r_mm * (1 - (1 - TR) * eta)
        x_le = console.tip_chord_setback * eta
        sec = console.eval_section_rigidity(eta * console.length, rel_tol=config.end_rel_tol)
        stations.append({"eta": eta, "z_mm": sec.z, "chord_mm": chord, "x_le_mm": x_le,
                         **section_record_v2(sec, x_le)})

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


def run_task(config, params):
    t0 = time.time()
    row, stations = dict(params), []
    try:
        console_row, stations = evaluate_console(config, _AIRFOIL, **params)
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


def run_stage(config, stage, out_dir, airfoil, workers=1):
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
            futures = [pool.submit(run_task, config, params) for params in tasks]
            for i, future in enumerate(futures, start=1):
                record(i, *future.result())
    else:
        _init_worker(airfoil)
        for i, params in enumerate(tasks, start=1):
            record(i, *run_task(config, params))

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
    args = parser.parse_args()

    config = StudyConfigV2()
    if args.smoke:
        config = config.smoke()
    out_dir = os.path.normpath(args.out or os.path.join(HERE, "results", "v2_smoke" if args.smoke else "v2"))

    airfoil = load_airfoil(config)
    stages = STAGES if args.stage == "all" else (args.stage,)
    n_failed = sum(run_stage(config, stage, out_dir, airfoil, workers=args.workers) for stage in stages)
    if n_failed:
        raise SystemExit(f"{n_failed} evaluations failed: see the status and error columns")


if __name__ == "__main__":
    main()
