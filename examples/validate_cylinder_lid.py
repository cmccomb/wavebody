"""Compare a heaving cylinder with an explicit submerged lid in both solvers."""

import argparse
import csv
from pathlib import Path

import numpy as np

from validate_wec import (
    GRAVITY,
    HEAVE,
    RHO,
    capytaine_coefficients,
    cylinder,
    cylinder_response,
    rust_coefficients,
)

RADIUS, DRAFT = 1.0, 0.5
PTO, WAVE_AMPLITUDE = 1500.0, 0.05
IRREGULAR_FREQUENCY = 5.204
NEAR_IRREGULAR = np.round(np.linspace(4.95, 5.45, 21), 4)
FULL_SWEEP = np.unique(
    np.round(
        np.r_[
            np.linspace(0.65, 5.65, 21),
            np.arange(2.4, 3.91, 0.1),
            3.059,
            NEAR_IRREGULAR,
        ],
        4,
    )
)
QUANTITIES = ("added mass", "damping", "complex excitation", "complex RAO", "power")
MATCH_TOLERANCE = 0.005


def lid_disk(depth, azimuth_count, radial_count):
    angles = 2 * np.pi * np.arange(azimuth_count) / azimuth_count
    origin = np.array([0.0, 0.0, -depth])
    spokes = np.column_stack((np.cos(angles), np.sin(angles), np.zeros_like(angles)))
    # The disk follows the hull's azimuths and fits inside its polygon.
    radii = np.linspace(0.0, 0.99 * RADIUS, radial_count + 1)
    rings = [origin + radius * spokes for radius in radii[1:]]
    panels = []
    for i in range(azimuth_count):
        j = (i + 1) % azimuth_count
        panels.append((origin, rings[0][j], rings[0][i]))
        for inner, outer in zip(rings[:-1], rings[1:]):
            panels.extend(
                ((inner[i], inner[j], outer[j]), (inner[i], outer[j], outer[i]))
            )
    return np.asarray(panels)


def cases():
    coarse = cylinder(RADIUS, DRAFT, 16, 3, 2)
    fine = cylinder(RADIUS, DRAFT, 32, 6, 4)
    yield "fine", fine, lid_disk(0.04, 32, 4), FULL_SWEEP
    yield "coarse", coarse, lid_disk(0.04, 16, 2), FULL_SWEEP
    yield "coarse-lid", fine, lid_disk(0.04, 32, 2), NEAR_IRREGULAR
    yield "shallow-lid", fine, lid_disk(0.02, 32, 4), NEAR_IRREGULAR
    yield "no-lid", fine, None, NEAR_IRREGULAR


def response(frequencies, coefficients):
    area = np.pi * RADIUS**2
    return cylinder_response(
        frequencies,
        coefficients,
        RHO * area * DRAFT,
        RHO * GRAVITY * area,
        PTO,
        WAVE_AMPLITUDE,
    )


def normalized_errors(actual, reference):
    return np.array(
        [
            np.max(abs(values - target)) / np.max(abs(target))
            for values, target in zip(actual, reference)
        ]
    )


def format_errors(errors):
    return ", ".join(
        f"{quantity} {error:.3%}" for quantity, error in zip(QUANTITIES, errors)
    )


def run(binary, destination, *, tabulated=False):
    results = {}
    for label, hull, lid, frequencies in cases():
        count = len(lid) if lid is not None else 0
        depth = -lid[0, 0, 2] if lid is not None else 0.0
        print(f"{label}: {len(hull)} hull panels, {count} lid panels", flush=True)
        reference = response(
            frequencies,
            capytaine_coefficients(
                hull,
                frequencies,
                [HEAVE],
                True,
                lid=lid,
            ),
        )
        actual = response(
            frequencies,
            rust_coefficients(
                binary,
                hull,
                frequencies,
                lid=lid,
                tabulated=tabulated,
            ),
        )
        if lid is not None:
            errors = normalized_errors(actual, reference)
            print(f"  Matched-mesh errors: {format_errors(errors)}", flush=True)
            assert np.all(errors < MATCH_TOLERANCE), (label, format_errors(errors))
            assert np.all(actual[1] >= 0), "negative heave radiation damping"
        index = np.flatnonzero(frequencies == 5.20).item()
        print(
            f"  B33 at 5.20 rad/s: {actual[1][index]:.2f} / {reference[1][index]:.2f} N s/m",
            flush=True,
        )
        results[label] = (len(hull), count, depth, frequencies, actual, reference)

    _, _, _, frequencies, fine, fine_reference = results["fine"]
    peak = np.argmax(fine[-1])
    capy_peak = np.argmax(fine_reference[-1])
    print(f"Wavebody peak {fine[-1][peak]:.3f} W at {frequencies[peak]:.3f} rad/s")
    print(
        f"Capytaine peak {fine_reference[-1][capy_peak]:.3f} W at {frequencies[capy_peak]:.3f} rad/s"
    )
    for label in ("coarse", "coarse-lid", "shallow-lid"):
        _, _, _, grid, values, _ = results[label]
        fine_subset = [series[np.searchsorted(frequencies, grid)] for series in fine]
        print(
            f"{label} versus fine Wavebody: {format_errors(normalized_errors(values, fine_subset))}"
        )

    solver_name = "Wavebody (tabulated)" if tabulated else "Wavebody"
    write_csv(results, destination / "cylinder-lid-validation.csv", solver_name)
    plot(results, destination / "cylinder-lid-validation.png", solver_name)


def write_csv(results, path, solver_name):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "case",
                "solver",
                "hull_panels",
                "lid_panels",
                "lid_depth_m",
                "omega_rad_s",
                "added_mass_kg",
                "radiation_damping_Ns_m",
                "excitation_re_N_per_m",
                "excitation_im_N_per_m",
                "heave_rao_re",
                "heave_rao_im",
                "mean_pto_power_W",
            ]
        )
        for label, (hull, lid, depth, grid, actual, reference) in results.items():
            for solver, data in ((solver_name, actual), ("Capytaine", reference)):
                for omega, a, b, f, x, power in zip(grid, *data):
                    writer.writerow(
                        [
                            label,
                            solver,
                            hull,
                            lid,
                            depth,
                            omega,
                            a,
                            b,
                            f.real,
                            f.imag,
                            x.real,
                            x.imag,
                            power,
                        ]
                    )


def plot(results, path, solver_name):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figure, (power, damping) = plt.subplots(
        1, 2, figsize=(11, 4.2), layout="constrained"
    )
    _, _, _, grid, actual, reference = results["fine"]
    near = np.isin(grid, NEAR_IRREGULAR)
    _, _, _, no_lid_grid, no_lid, _ = results["no-lid"]
    for label, series, color, style, width in [
        (solver_name, actual, "#17539a", "-", 2.2),
        ("Capytaine", reference, "#28292b", "--", 1.5),
    ]:
        power.plot(grid, series[-1], style, color=color, linewidth=width, label=label)
        damping.plot(
            grid[near],
            series[1][near],
            style,
            color=color,
            linewidth=width,
            label=f"{label}, with lid",
        )
    damping.plot(
        no_lid_grid, no_lid[1], ":", color="#a74d33", label=f"{solver_name}, no lid"
    )
    damping.axvline(IRREGULAR_FREQUENCY, color="#777777", linewidth=0.9, alpha=0.65)
    damping.text(
        IRREGULAR_FREQUENCY - 0.008,
        0.03,
        "5.204 rad/s estimate",
        transform=damping.get_xaxis_transform(),
        ha="right",
        fontsize=9,
        color="#545454",
    )
    power.set(title="Absorbed power", ylabel="Mean PTO power (W)", ylim=(0, None))
    damping.set(
        title="Damping near the irregular frequency", ylabel="Heave damping (N s/m)"
    )
    for axis in (power, damping):
        axis.set_xlabel("Angular frequency (rad/s)")
        axis.grid(alpha=0.18)
        axis.spines[["right", "top"]].set_visible(False)
        axis.legend(frameon=False)
    figure.savefig(path, dpi=180)
    plt.close(figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output_directory", type=Path)
    parser.add_argument(
        "--tabulated", action="store_true", help="use Wavebody's experimental kernel"
    )
    args = parser.parse_args()
    args.output_directory.mkdir(parents=True, exist_ok=True)
    run(args.binary.resolve(), args.output_directory, tabulated=args.tabulated)
