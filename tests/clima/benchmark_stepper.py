"""Optional full RCE regression survey. Run from an installed build.

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python tests/clima/benchmark_stepper.py --jobs 4 > results.csv

Use --backend adding to compare solvers on the original grid. Add
--grid centered to change the thermal source and upper boundary as well.

Inputs and comparison temperatures come from the 3259e8b research branch.
For one volatile the references use its single-species integrator. Mixed
cases use the curved rainout path. Different detected roots merit investigation.
"""
import argparse
import csv
from functools import partial
from multiprocessing import get_context
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from photochem.clima import RCEOptions
from test_stepper import model, check_column

REASONS = ("cycle", "iteration_limit", "linear_solve", "orientation", "predicted_change",
           "reconstruction", "temperature_change", "temperature_error")
DIAGNOSTICS = ("rejected", "linear_solves", "jacobian_columns", "max_constraint_iterations", *REASONS)


def run(row, backend="legacy", grid="double"):
    start = perf_counter()
    try:
        n = int(row["nz"])
        c = model(layers=n, backend=backend, grid=grid)
        c.rad.photon_scale_factor = float(row["star"])
        options = RCEOptions(max_dlnp=float(row["dlnp"]))
        p = np.zeros(7)
        p[:3] = 1.e6 * np.array([row[k] for k in ("water_bar", "carbon_bar", "nitrogen_bar")], float)
        ts = float(row["initial_K"])
        # Get the pressure grid with surface condensation already applied.
        c.initialize_stepper(p, ts, np.full(n, ts), options=options)
        initial = np.maximum(float(row["floor_K"]), ts * (c.P / c.P_surf)**float(row["exponent"]))
        c.destroy_stepper()
        r = c.solve_rce(p, ts, initial, options=options)
        check_column(c, r, 2 if grid == "double" else 1)
        delta = c.T_surf - float(row["reference_K"])
        return [r.status, r.steps, r.radiation_calls, r.flux_error, c.T_surf, delta,
                round(perf_counter() - start, 3), "", r.rejected, r.linear_solves, r.jacobian_columns,
                r.max_constraint_iterations, *(r.rejections[key] for key in REASONS)]
    except Exception as exc:
        return ["error", "", "", "", "", "", "", repr(exc)] + [""] * len(DIAGNOSTICS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--backend", choices=["legacy", "adding"], default="legacy")
    parser.add_argument("--grid", choices=["double", "single", "centered"], default="double")
    parser.add_argument("--suite", choices=["standard", "random", "held", "mixed"])
    args = parser.parse_args()
    if args.grid == "centered" and args.backend != "adding":
        parser.error("--grid centered requires --backend adding")
    with Path(__file__).with_name("rce_cases.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if not args.suite or r["suite"] == args.suite]
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow([*rows[0], "status", "steps", "calls", "residual", "Ts", "delta_K", "seconds", "error", *DIAGNOSTICS])
    failed = 0
    with get_context("spawn").Pool(args.jobs) as pool:
        for row, result in zip(rows, pool.imap(partial(run, backend=args.backend, grid=args.grid), rows)):
            out.writerow([*row.values(), *result])
            sys.stdout.flush()
            failed += result[0] != "converged"
    if failed:
        sys.exit(f"{failed} of {len(rows)} runs failed")
