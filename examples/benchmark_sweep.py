"""Benchmark fixed-mesh deep-water sweeps with an optional prior Wavebody build."""

# ruff: noqa: E402

import argparse
import os
import platform
import subprocess
from collections import defaultdict
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter

# Set native thread limits before loading Fortran, NumPy or SciPy.
for variable in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[variable] = "1"

import capytaine as cpt
import numpy as np
from capytaine.bem.problems_and_results import DiffractionResult, RadiationResult
from threadpoolctl import threadpool_info, threadpool_limits

from validate_wec import (
    GRAVITY,
    MODES,
    RHO,
    capytaine_body,
    cylinder,
    ellipsoid,
    read_sweep_csv,
    write_sweep_mesh,
)


def measure(operation, repeats):
    operation()  # Warm up libraries and filesystem caches.
    samples = []
    for _ in range(repeats):
        start = perf_counter()
        result = operation()
        samples.append(perf_counter() - start)
    return median(samples), result


def capytaine_sweep(triangles, frequencies):
    body = capytaine_body(triangles)
    problems = []
    for omega in frequencies:
        settings = dict(body=body, omega=float(omega), rho=RHO, g=GRAVITY)
        problems.extend(
            cpt.RadiationProblem(**settings, radiating_dof=mode) for mode in MODES
        )
        problems.append(cpt.DiffractionProblem(**settings, wave_direction=0.0))

    solver = cpt.BEMSolver(method="indirect")
    results = solver.solve_all(
        problems, n_jobs=1, n_threads=1, keep_details=False, progress_bar=False
    )
    by_frequency = defaultdict(dict)
    for result in results:
        if isinstance(result, RadiationResult):
            key = result.radiating_dof
        elif isinstance(result, DiffractionResult):
            key = "excitation"
        else:
            raise RuntimeError(f"Capytaine solve failed: {result}")
        by_frequency[result.omega][key] = result

    mass = np.empty((len(frequencies), 6, 6))
    damping = np.empty_like(mass)
    force = np.empty((len(frequencies), 6), dtype=complex)
    for index, omega in enumerate(frequencies):
        solved = by_frequency[omega]
        for column, mode in enumerate(MODES):
            result = solved[mode]
            mass[index, :, column] = [result.added_mass[dof] for dof in MODES]
            damping[index, :, column] = [result.radiation_damping[dof] for dof in MODES]
        excitation = {
            record["influenced_dof"]: record["diffraction_force"]
            + record["Froude_Krylov_force"]
            for record in solved["excitation"].records
        }
        force[index] = [excitation[mode] for mode in MODES]
    return mass, damping, force


def relative_errors(trial, reference, length):
    modes = np.array([1.0] * 3 + [length] * 3)
    matrix = np.outer(modes, modes)
    errors = []
    for actual, expected, scale in zip(trial, reference, (matrix, matrix, modes)):
        assert np.isfinite(actual).all() and np.isfinite(expected).all()
        actual, expected = actual / scale, expected / scale
        errors.append(np.max(abs(actual - expected)) / np.max(abs(expected)))
    return errors


def benchmark(label, triangles, frequencies, length, args):
    print(
        f"{label}, {len(triangles)} panels, {len(frequencies)} frequencies", flush=True
    )
    with TemporaryDirectory() as directory:
        mesh = Path(directory) / "body.gdf"
        write_sweep_mesh(mesh, triangles)

        def wavebody(binary, *options):
            command = [
                binary,
                *options,
                "csv",
                mesh,
                str(RHO),
                "0",
                *(repr(float(omega)) for omega in frequencies),
            ]
            return read_sweep_csv(
                subprocess.check_output(command, text=True), frequencies
            )

        reference_time, reference = measure(
            lambda: capytaine_sweep(triangles, frequencies), args.repeats
        )
        print(f"  Capytaine API    {reference_time:.4f} s", flush=True)
        candidate_time, candidate = measure(lambda: wavebody(args.binary), args.repeats)
        print(f"  Wavebody CLI     {candidate_time:.4f} s", flush=True)
        errors = relative_errors(candidate, reference, length)
        print(
            "  A / B / excitation differences vs. Capytaine:",
            " / ".join(f"{error:.3%}" for error in errors),
            flush=True,
        )
        if max(errors) > 0.015:
            raise RuntimeError("same-mesh coefficient difference exceeds 1.5%")
        if args.baseline:
            original_time, original = measure(
                lambda: wavebody(args.baseline), args.repeats
            )
            print(f"  Baseline CLI     {original_time:.4f} s", flush=True)
            print(
                f"  Wavebody speedup {original_time / candidate_time:.2f}×", flush=True
            )
            error = max(relative_errors(candidate, original, length))
            print(f"  Max scaled difference vs. baseline: {error:.3g}", flush=True)
            if error > 1e-11:
                raise RuntimeError(
                    "sweep optimization changed the baseline coefficients"
                )
        if args.tabulated:
            table_time, table = measure(
                lambda: wavebody(args.binary, "--tabulated"), args.repeats
            )
            print(f"  Tabulated CLI    {table_time:.4f} s", flush=True)
            error = max(relative_errors(table, candidate, length))
            print(
                f"  Max scaled tabulation difference vs. direct: {error:.3g}",
                flush=True,
            )
            if error > 1e-5:
                raise RuntimeError(
                    "tabulated sweep differs from direct by more than 1e-5"
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, help="release frequency_sweep executable")
    parser.add_argument("--baseline", type=Path, help="pre-optimization executable")
    parser.add_argument(
        "--tabulated", action="store_true", help="also compare interpolation"
    )
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--points", type=int, default=6)
    args = parser.parse_args()
    if args.repeats < 1 or args.points < 2:
        parser.error("use at least one repeat and two frequencies")

    print(
        f"{platform.platform()}, Python {platform.python_version()}, "
        f"Capytaine {cpt.__version__}"
    )
    print(f"One thread, median of {args.repeats} runs after one warm-up", flush=True)
    with threadpool_limits(limits=1):
        benchmark(
            "Submerged ellipsoid",
            ellipsoid(3),
            np.linspace(0.8, 5.6, args.points),
            1.2,
            args,
        )
        benchmark(
            "Surface-piercing cylinder",
            cylinder(1.0, 0.5, 32, 6, 4),
            np.linspace(0.65, 4.8, args.points),
            1.0,
            args,
        )
        pools = {
            pool["internal_api"]: pool["num_threads"] for pool in threadpool_info()
        }
        print("Detected native threadpools:", pools, flush=True)
        if any(count != 1 for count in pools.values()):
            raise RuntimeError("a detected native threadpool was not single-threaded")


if __name__ == "__main__":
    main()
