"""
Full-factorial study of the two-spar wing console: section rigidity EI(eta) and mass.

See PLAN.md in this folder. For every configuration (S, TR, AR, tau) the script builds a
geometry-only TwoSparWingConsole, cuts it at N_SPAN_STATIONS planes along the span and
writes:

    results/config.json    the study setup
    results/summary.csv    one row per configuration
    results/ei_curves.csv  one row per configuration and station

The run is resumable: configurations already in summary.csv with status "ok" are skipped,
failed ones are retried.

Usage (from the repository root):

    .venv14/bin/python doe/twospar_doe/run_doe.py              # full grid
    .venv14/bin/python doe/twospar_doe/run_doe.py --smoke      # 16 corner points -> results/smoke/
    .venv14/bin/python doe/twospar_doe/run_doe.py --workers 4  # parallel (processes)
"""

import argparse
import csv
import itertools
import json
import os
import sys
import time
import traceback
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field, asdict
from math import sqrt

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from cquav.constants import PLYWOOD, XPS_FOAM
from cquav.wing.airfoil import Airfoil, load_airfoils_collection
from cquav.wing.twospar_console import TwoSparWingConsole


## number of span stations, eta = 0 ... 1 uniformly spaced
N_SPAN_STATIONS = 21

MATERIALS = {"PLYWOOD": PLYWOOD, "XPS_FOAM": XPS_FOAM}


@dataclass
class StudyConfig:
    ## factors
    areas: list = field(default_factory=lambda: [0.25, 0.5, 0.75, 1.0, 1.25])           ## S [m^2], whole wing
    taper_ratios: list = field(default_factory=lambda: [0.2, 0.4, 0.6, 0.8, 1.0])       ## TR
    aspect_ratios: list = field(default_factory=lambda: [6, 8, 10, 12])                 ## AR
    rel_spar_thicknesses: list = field(default_factory=lambda: [0.0025, 0.005, 0.01, 0.015, 0.02])  ## tau = t_front / c_r

    ## design: "full" (all factor combinations) or "reduced" (all (TR, AR, tau) at
    ## reference_area, plus the (TR, AR, tau) corners at the other areas; PLAN.md 2.1)
    design: str = "full"
    reference_area: float = 0.75

    ## fixed setup
    airfoil_group: str = "NACA 4 digit airfoils"
    airfoil_name: str = "NACA 4412 (naca4412-il)"
    chord_align_factor: float = 0.25      ## straight quarter-chord line
    front_spar_rel_position: float = 0.25
    rear_spar_rel_position: float = 0.7
    rear_to_front_thickness: float = 0.5
    spar_material: str = "PLYWOOD"
    foam_material: str = "XPS_FOAM"
    n_span_stations: int = N_SPAN_STATIONS
    end_rel_tol: float = 1e-6             ## root and tip planes are cut this far (x length) inside

    @property
    def etas(self):
        return np.linspace(0.0, 1.0, self.n_span_stations)

    def configurations(self, smoke=False):
        """List of (S, TR, AR, tau) tuples"""
        factors = [self.areas, self.taper_ratios, self.aspect_ratios, self.rel_spar_thicknesses]
        corners = lambda levels: [min(levels), max(levels)]

        if smoke:
            return list(itertools.product(*[corners(f) for f in factors]))

        if self.design == "full":
            return list(itertools.product(*factors))

        if self.design == "reduced":
            main = [(self.reference_area, *rest) for rest in itertools.product(*factors[1:])]
            check_areas = [S for S in self.areas if S != self.reference_area]
            check = [(S, *rest) for S in check_areas
                     for rest in itertools.product(*[corners(f) for f in factors[1:]])]
            return main + check

        raise ValueError(f"Unknown design: {self.design}")


def planform(S, TR, AR):
    """Span, semispan, root and tip chord [mm] of the whole wing of area S [m^2]"""
    span = sqrt(AR * S) * 1e3
    root_chord = 2 * S * 1e6 / ((1 + TR) * span)

    return span, span / 2, root_chord, TR * root_chord


SUMMARY_COLUMNS = [
    "S", "TR", "AR", "tau", "status", "runtime_s",
    "span_mm", "semispan_mm", "root_chord_mm", "tip_chord_mm",
    "t_front_mm", "t_rear_mm", "t_front_to_tip_chord",
    "mass_kg", "spars_mass_kg", "foam_mass_kg", "spar_mass_share",
    "mass_section_integral_kg", "mass_integral_rel_diff",
    "mass_nd",
    "EI_x_root_Nm2", "EI_x_mid_Nm2", "EI_x_tip_Nm2",
    "EI_x_root_nd", "EI_x_mid_nd", "EI_x_tip_nd",
    "spar_EI_share_root",
    "error",
]

CURVE_COLUMNS = [
    "S", "TR", "AR", "tau", "eta", "z_mm", "chord_mm",
    "x_na_mm", "y_na_mm",
    "EI_x_Nm2", "EI_y_Nm2", "EI_xy_Nm2", "EI_x_eff_Nm2", "EA_N",
    "EI_x_nd", "EI_y_nd", "EI_xy_nd",
    "EI_x_front_spar_Nm2", "EI_x_rear_spar_Nm2", "EI_x_foam_Nm2", "spar_EI_share",
    "A_front_spar_mm2", "A_rear_spar_mm2", "A_foam_mm2",
    "m_lin_kg_m", "m_lin_spars_kg_m", "m_lin_foam_kg_m", "m_lin_nd",
    "front_spar_y_top_mm", "front_spar_y_bot_mm",
    "rear_spar_y_top_mm", "rear_spar_y_bot_mm",
    "foam_y_top_mm", "foam_y_bot_mm",
    "n_foam_faces",
]


## worker state: one airfoil per process
_AIRFOIL = None


def _init_worker(airfoil):
    global _AIRFOIL
    _AIRFOIL = airfoil
    warnings.filterwarnings("ignore", category=UserWarning)


def load_airfoil(config):
    data = load_airfoils_collection()[config.airfoil_group][config.airfoil_name]
    return Airfoil(data)


def build_console(config, airfoil, S, TR, AR, tau):
    span, _, root_chord, _ = planform(S, TR, AR)
    t_front = tau * root_chord

    return TwoSparWingConsole(
        None, None, airfoil,
        span=span, aspect_ratio=AR, taper_ratio=TR,
        sweep_angle=None, chord_align_factor=config.chord_align_factor,
        front_spar_rel_position=config.front_spar_rel_position,
        front_spar_thickness=t_front,
        rear_spar_rel_position=config.rear_spar_rel_position,
        rear_spar_thickness=config.rear_to_front_thickness * t_front,
        shell_thickness=None,
        materials={
            "spar": MATERIALS[config.spar_material],
            "foam": MATERIALS[config.foam_material],
        },
    )


def evaluate(config, S, TR, AR, tau, airfoil=None):
    """Evaluates one configuration: returns (summary row, list of curve rows)"""
    airfoil = airfoil or _AIRFOIL
    t0 = time.time()
    key = {"S": S, "TR": TR, "AR": AR, "tau": tau}
    span, semispan, root_chord, tip_chord = planform(S, TR, AR)
    t_front = tau * root_chord
    summary = {
        **key, "span_mm": span, "semispan_mm": semispan,
        "root_chord_mm": root_chord, "tip_chord_mm": tip_chord,
        "t_front_mm": t_front, "t_rear_mm": config.rear_to_front_thickness * t_front,
        "t_front_to_tip_chord": t_front / tip_chord,
    }

    try:
        console = build_console(config, airfoil, S, TR, AR, tau)
        spar = MATERIALS[config.spar_material]
        foam = MATERIALS[config.foam_material]

        ## normalisation (PLAN.md 5.3): root chord in [m], foam properties
        c_r = root_chord * 1e-3
        EI_ref = foam.tensile_modulus * c_r**4
        m_lin_ref = foam.density * c_r**2
        mass_ref = foam.density * c_r**3

        curves = []
        for eta in config.etas:
            sec = console.eval_section_rigidity(eta * console.length, rel_tol=config.end_rel_tol)
            p = sec.parts
            EI_spars = sec.part_EI_x("front_spar") + sec.part_EI_x("rear_spar")
            curves.append({
                **key, "eta": eta, "z_mm": sec.z,
                "chord_mm": root_chord * (1 - (1 - TR) * eta),
                "x_na_mm": sec.x_na, "y_na_mm": sec.y_na,
                "EI_x_Nm2": sec.EI_x, "EI_y_Nm2": sec.EI_y, "EI_xy_Nm2": sec.EI_xy,
                "EI_x_eff_Nm2": sec.EI_x_effective, "EA_N": sec.EA,
                "EI_x_nd": sec.EI_x / EI_ref, "EI_y_nd": sec.EI_y / EI_ref, "EI_xy_nd": sec.EI_xy / EI_ref,
                "EI_x_front_spar_Nm2": sec.part_EI_x("front_spar"),
                "EI_x_rear_spar_Nm2": sec.part_EI_x("rear_spar"),
                "EI_x_foam_Nm2": sec.part_EI_x("foam"),
                "spar_EI_share": EI_spars / sec.EI_x,
                "A_front_spar_mm2": p["front_spar"].area,
                "A_rear_spar_mm2": p["rear_spar"].area,
                "A_foam_mm2": p["foam"].area,
                "m_lin_kg_m": sec.linear_mass,
                "m_lin_spars_kg_m": p["front_spar"].linear_mass + p["rear_spar"].linear_mass,
                "m_lin_foam_kg_m": p["foam"].linear_mass,
                "m_lin_nd": sec.linear_mass / m_lin_ref,
                "front_spar_y_top_mm": p["front_spar"].ymax, "front_spar_y_bot_mm": p["front_spar"].ymin,
                "rear_spar_y_top_mm": p["rear_spar"].ymax, "rear_spar_y_bot_mm": p["rear_spar"].ymin,
                "foam_y_top_mm": p["foam"].ymax, "foam_y_bot_mm": p["foam"].ymin,
                "n_foam_faces": len(p["foam"].faces),
            })

        spars_mass = console.get_spars_mass()
        foam_mass = console.get_foam_mass()
        mass = spars_mass + foam_mass
        mass_integral = float(np.trapezoid(
            [c["m_lin_kg_m"] for c in curves], [c["z_mm"] * 1e-3 for c in curves]))

        mid = curves[len(curves) // 2]
        summary.update({
            "status": "ok",
            "mass_kg": mass, "spars_mass_kg": spars_mass, "foam_mass_kg": foam_mass,
            "spar_mass_share": spars_mass / mass,
            "mass_section_integral_kg": mass_integral,
            "mass_integral_rel_diff": mass_integral / mass - 1,
            "mass_nd": mass / mass_ref,
            "EI_x_root_Nm2": curves[0]["EI_x_Nm2"], "EI_x_mid_Nm2": mid["EI_x_Nm2"],
            "EI_x_tip_Nm2": curves[-1]["EI_x_Nm2"],
            "EI_x_root_nd": curves[0]["EI_x_nd"], "EI_x_mid_nd": mid["EI_x_nd"],
            "EI_x_tip_nd": curves[-1]["EI_x_nd"],
            "spar_EI_share_root": curves[0]["spar_EI_share"],
            "error": "",
        })

    except Exception as error:
        curves = []
        summary.update({
            "status": "error",
            "error": f"{type(error).__name__}: {error}".replace("\n", " ")[:300],
        })
        traceback.print_exc()

    summary["runtime_s"] = time.time() - t0

    return summary, curves


def _evaluate_task(config, S, TR, AR, tau):
    return evaluate(config, S, TR, AR, tau)


## Results files
def config_key(row):
    return tuple(round(float(row[k]), 9) for k in ("S", "TR", "AR", "tau"))


def read_csv(path):
    if not os.path.exists(path):
        return []
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path, columns, rows):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def append_csv(path, columns, rows):
    with open(path, "a", newline="") as f:
        csv.DictWriter(f, fieldnames=columns).writerows(rows)


def prepare_results(out_dir, config):
    """
    Keeps the finished ("ok") configurations of an earlier run and returns their keys.
    Failed configurations are dropped, so they are evaluated again.
    """
    os.makedirs(out_dir, exist_ok=True)
    config_path = os.path.join(out_dir, "config.json")
    summary_path = os.path.join(out_dir, "summary.csv")
    curves_path = os.path.join(out_dir, "ei_curves.csv")

    config_dict = asdict(config)
    config_dict["materials"] = {name: asdict(m) for name, m in MATERIALS.items()}
    if os.path.exists(config_path):
        with open(config_path) as f:
            previous = json.load(f)
        if previous != config_dict:
            raise SystemExit(
                f"{config_path} holds a different study setup: use another --out folder "
                "or remove the old results.")

    with open(config_path, "w") as f:
        json.dump(config_dict, f, indent=2)

    done_rows = [r for r in read_csv(summary_path) if r.get("status") == "ok"]
    done = {config_key(r) for r in done_rows}
    curve_rows = [r for r in read_csv(curves_path) if config_key(r) in done]

    write_csv(summary_path, SUMMARY_COLUMNS, done_rows)
    write_csv(curves_path, CURVE_COLUMNS, curve_rows)

    return done, summary_path, curves_path


def run(config, out_dir, smoke=False, workers=1):
    done, summary_path, curves_path = prepare_results(out_dir, config)
    todo = [c for c in config.configurations(smoke=smoke) if config_key(dict(zip(("S", "TR", "AR", "tau"), c))) not in done]
    total = len(todo) + len(done)
    print(f"{len(done)} configurations done, {len(todo)} to evaluate -> {out_dir}", flush=True)
    if not todo:
        return

    airfoil = load_airfoil(config)
    t_start = time.time()
    n_failed = 0

    def record(i, summary, curves):
        nonlocal n_failed
        append_csv(summary_path, SUMMARY_COLUMNS, [summary])
        append_csv(curves_path, CURVE_COLUMNS, curves)
        n_failed += summary["status"] != "ok"
        elapsed = time.time() - t_start
        eta_s = elapsed / i * (len(todo) - i)
        print(f"[{len(done) + i}/{total}] S={summary['S']} TR={summary['TR']} AR={summary['AR']} "
              f"tau={summary['tau']}: {summary['status']} in {summary['runtime_s']:.1f}s"
              + (f"  mass {summary['mass_kg']:.3f} kg, EI_x root {summary['EI_x_root_Nm2']:.1f} N*m^2"
                 if summary["status"] == "ok" else f"  {summary['error']}")
              + f"  (remaining ~{eta_s/60:.1f} min)", flush=True)

    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker,
                                 initargs=(airfoil,)) as pool:
            futures = [pool.submit(_evaluate_task, config, *c) for c in todo]
            for i, future in enumerate(as_completed(futures), start=1):
                record(i, *future.result())
    else:
        _init_worker(airfoil)
        for i, c in enumerate(todo, start=1):
            record(i, *evaluate(config, *c))

    print(f"Finished {len(todo)} configurations in {(time.time() - t_start)/60:.1f} min, "
          f"{n_failed} failed", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--smoke", action="store_true", help="evaluate only the 16 corner points of the four factors")
    parser.add_argument("--design", choices=["full", "reduced"], default="full")
    parser.add_argument("--workers", type=int, default=1, help="number of worker processes")
    parser.add_argument("--out", default=None, help="results folder (default: results/, or results/smoke/ with --smoke)")
    args = parser.parse_args()

    config = StudyConfig(design=args.design)
    out_dir = args.out or os.path.join(HERE, "results", "smoke" if args.smoke else "")
    run(config, os.path.normpath(out_dir), smoke=args.smoke, workers=args.workers)


if __name__ == "__main__":
    main()
