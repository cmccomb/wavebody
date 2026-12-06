"""Compare finite-frequency hydrodynamics and a linear heaving-cylinder WEC."""

import argparse
import csv
import subprocess
import tempfile
from pathlib import Path

import capytaine as cpt
import numpy as np

from check_capytaine import test_mesh

RHO = 1025.0
GRAVITY = 9.80665
MODES = ("Surge", "Sway", "Heave", "Roll", "Pitch", "Yaw")
HEAVE = 2


def ellipsoid(level):
    if level == 2:
        return test_mesh()
    scale, offset = np.array([1.2, 0.8, 0.6]), np.array([0.25, -0.4, -1.15])
    sphere = (test_mesh() - offset) / scale

    def midpoint(a, b):
        vertex = a + b
        return vertex / np.linalg.norm(vertex)

    panels = []
    for a, b, c in sphere:
        ab, bc, ca = midpoint(a, b), midpoint(b, c), midpoint(c, a)
        panels.extend([(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)])
    return np.asarray(panels) * scale + offset


def cylinder(radius, draft, azimuth_count, radial_count, vertical_count):
    angles = np.arange(azimuth_count) * (2.0 * np.pi / azimuth_count)
    radial = np.column_stack((np.cos(angles), np.sin(angles), np.zeros_like(angles)))
    bottom = np.array([0.0, 0.0, -draft])
    rings = [r * radial + bottom for r in np.linspace(0.0, radius, radial_count + 1)]
    levels = [
        radius * radial + [0.0, 0.0, z]
        for z in np.linspace(-draft, 0.0, vertical_count + 1)
    ]
    panels = []
    for i in range(azimuth_count):
        j = (i + 1) % azimuth_count
        panels.append((bottom, rings[1][j], rings[1][i]))
        for inner, outer in zip(rings[1:-1], rings[2:]):
            panels.extend(
                [(inner[i], inner[j], outer[j]), (inner[i], outer[j], outer[i])]
            )
        for lower, upper in zip(levels[:-1], levels[1:]):
            panels.extend(
                [(lower[i], lower[j], upper[j]), (lower[i], upper[j], upper[i])]
            )
    return np.asarray(panels)


def write_sweep_mesh(mesh, triangles):
    with mesh.open("w") as stream:
        stream.write(f"Validation mesh\n1.0 {GRAVITY}\n0 0\n{len(triangles)}\n")
        panels = triangles[:, [0, 1, 2, 2], :].reshape(-1, 3)
        np.savetxt(stream, panels, fmt="%.17g")


def read_sweep_csv(output, frequencies):
    data = np.loadtxt(output.splitlines()[1:], delimiter=",").reshape(
        len(frequencies), 6, 6, 7
    )
    assert np.allclose(data[:, 0, 0, 0], frequencies, atol=0, rtol=1e-14)
    return data[..., 3], data[..., 4], data[:, :, 0, 5] + 1j * data[:, :, 0, 6]


def rust_coefficients(binary, triangles, frequencies, *, lid=None, tabulated=False):
    with tempfile.TemporaryDirectory() as directory:
        mesh = Path(directory) / "body.gdf"
        write_sweep_mesh(mesh, triangles)
        command = [binary]
        if tabulated:
            command.append("--tabulated")
        if lid is not None:
            lid_mesh = Path(directory) / "lid.gdf"
            write_sweep_mesh(lid_mesh, lid)
            command.extend(("--lid", lid_mesh))
        command.extend((
            "csv",
            mesh,
            str(RHO),
            "0",
            *(repr(float(w)) for w in frequencies),
        ))
        output = subprocess.check_output(command, text=True)
    return read_sweep_csv(output, frequencies)


def capytaine_mesh(triangles):
    vertices, indices = np.unique(triangles.reshape(-1, 3), axis=0, return_inverse=True)
    mesh = cpt.Mesh(vertices=vertices, faces=indices.reshape(-1, 3))
    assert mesh.nb_faces == len(triangles)
    return mesh


def capytaine_body(triangles, *, lid=None):
    return cpt.FloatingBody(
        mesh=capytaine_mesh(triangles),
        lid_mesh=capytaine_mesh(lid) if lid is not None else None,
        dofs=cpt.rigid_body_dofs(rotation_center=[0, 0, 0]),
    )


def capytaine_coefficients(triangles, frequencies, radiating, excitation, *, lid=None):
    body = capytaine_body(triangles, lid=lid)
    solver = cpt.BEMSolver(method="indirect")
    mass = np.full((len(frequencies), 6, 6), np.nan)
    damping = mass.copy()
    force = np.full((len(frequencies), 6), np.nan, dtype=complex)
    for i, omega in enumerate(frequencies):
        settings = dict(body=body, omega=float(omega), rho=RHO, g=GRAVITY)
        for j in radiating:
            problem = cpt.RadiationProblem(**settings, radiating_dof=MODES[j])
            result = solver.solve(problem, keep_details=False)
            mass[i, :, j] = [result.added_mass[mode] for mode in MODES]
            damping[i, :, j] = [result.radiation_damping[mode] for mode in MODES]
        if excitation:
            result = solver.solve(
                cpt.DiffractionProblem(**settings, wave_direction=0.0),
                keep_details=False,
            )
            total = {
                record["influenced_dof"]: record["diffraction_force"]
                + record["Froude_Krylov_force"]
                for record in result.records
            }
            force[i] = [total[mode] for mode in MODES]
    return mass, damping, force


def radiation_check(binary, destination):
    frequencies = np.array([0.8, 1.5, 2.5, 3.2, 4.5, 5.6])
    # Combine blocks of unlike units using the longest semiaxis as a length scale.
    dof_scale = np.array([1.0] * 3 + [1.2] * 3)
    scale = np.outer(dof_scale, dof_scale)
    with (destination / "finite-frequency-radiation.csv").open(
        "w", newline=""
    ) as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "panels",
                "omega_rad_s",
                "force_mode",
                "motion_mode",
                "wavebody_added_mass",
                "capytaine_added_mass",
                "wavebody_radiation_damping",
                "capytaine_radiation_damping",
            ]
        )
        for level in (2, 3):
            triangles = ellipsoid(level)
            print(f"Ellipsoid, {len(triangles)} panels", flush=True)
            a, b, _ = rust_coefficients(binary, triangles, frequencies)
            reference_a, reference_b, _ = capytaine_coefficients(
                triangles, frequencies, range(6), False
            )
            for k, omega in enumerate(frequencies):
                errors = [
                    np.linalg.norm((matrix[k] - reference[k]) / scale)
                    / np.linalg.norm(reference[k] / scale)
                    for matrix, reference in ((a, reference_a), (b, reference_b))
                ]
                mass, damping = a[k] / scale, b[k] / scale
                reciprocity = [
                    np.linalg.norm(matrix - matrix.T) / np.linalg.norm(matrix)
                    for matrix in (mass, damping)
                ]
                eigenvalues = np.linalg.eigvalsh((damping + damping.T) / 2)
                least_damping = eigenvalues.min() / eigenvalues.max()
                print(
                    f"  omega={omega:g}  A/B error={errors[0]:.3%}/{errors[1]:.3%}  "
                    f"reciprocity={reciprocity[0]:.3%}/{reciprocity[1]:.3%}  "
                    f"min/max B eigenvalue={least_damping:.3e}",
                    flush=True,
                )
                for i in range(6):
                    for j in range(6):
                        writer.writerow(
                            [
                                len(triangles),
                                omega,
                                MODES[i],
                                MODES[j],
                                a[k, i, j],
                                reference_a[k, i, j],
                                b[k, i, j],
                                reference_b[k, i, j],
                            ]
                        )
                assert max(errors) < 0.015, (omega, errors)
                assert max(reciprocity) < 0.035, (omega, reciprocity)
                assert least_damping > -1e-5, (omega, least_damping)


def cylinder_response(frequencies, coefficients, mass, restoring, pto, wave_amplitude):
    a, b, excitation = coefficients
    a, b, excitation = a[:, HEAVE, HEAVE], b[:, HEAVE, HEAVE], excitation[:, HEAVE]
    impedance = restoring - frequencies**2 * (mass + a) - 1j * frequencies * (b + pto)
    response = excitation / impedance
    velocity = -1j * frequencies * wave_amplitude * response
    average_power = 0.5 * pto * abs(velocity) ** 2
    wave_input = 0.5 * (wave_amplitude * excitation * velocity.conj()).real
    np.testing.assert_allclose(
        wave_input, average_power + 0.5 * b * abs(velocity) ** 2, atol=1e-10
    )
    return a, b, excitation, response, average_power


def cylinder_check(binary, destination):
    # WAMIT TEST01 geometry with an illustrative linear PTO to a fixed reference.
    radius, draft = 1.0, 0.5
    mass = RHO * np.pi * radius**2 * draft
    restoring = RHO * GRAVITY * np.pi * radius**2
    pto, wave_amplitude = 1500.0, 0.05
    frequencies = np.unique(
        np.r_[
            # Stay below the first irregular-frequency warning for TEST01.
            np.linspace(0.65, 5.20, 18),
            np.arange(2.4, 3.91, 0.1),
            2 * np.pi / np.array([8.971402, 2.006403]),
        ]
    )
    results = {}
    for resolution in [(16, 3, 2), (32, 6, 4)]:
        triangles = cylinder(radius, draft, *resolution)
        print(f"Cylinder, {len(triangles)} panels", flush=True)
        rust = rust_coefficients(binary, triangles, frequencies)
        reference = capytaine_coefficients(triangles, frequencies, [HEAVE], True)
        rust, reference = [
            cylinder_response(frequencies, data, mass, restoring, pto, wave_amplitude)
            for data in (rust, reference)
        ]
        errors = [
            np.max(abs(wavebody - capy)) / np.max(abs(capy))
            for wavebody, capy in zip(rust, reference)
        ]
        print(
            f"  max-normalized A, B, excitation, RAO, power errors: "
            f"{', '.join(f'{error:.3%}' for error in errors)}",
            flush=True,
        )
        peak = int(np.argmax(rust[-1]))
        print(
            f"  sampled peak: {rust[-1][peak]:.3f} W at {frequencies[peak]:.3f} rad/s",
            flush=True,
        )
        results[len(triangles)] = rust, reference
        assert max(errors) < 0.055, errors
        assert np.all(rust[1] >= 0), "negative heave radiation damping"

    with (destination / "heaving-cylinder-power.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "panels",
                "solver",
                "omega_rad_s",
                "period_s",
                "added_mass_kg",
                "radiation_damping_Ns_m",
                "excitation_re_N_m",
                "excitation_im_N_m",
                "heave_rao_m_m",
                "heave_phase_deg",
                "mean_pto_power_W",
            ]
        )
        for count, pair in results.items():
            for solver_name, (a, b, f, response, power) in zip(
                ("Wavebody", "Capytaine"), pair
            ):
                for omega, av, bv, fv, xv, pv in zip(
                    frequencies, a, b, f, response, power
                ):
                    writer.writerow(
                        [
                            count,
                            solver_name,
                            omega,
                            2 * np.pi / omega,
                            av,
                            bv,
                            fv.real,
                            fv.imag,
                            abs(xv),
                            np.angle(xv, deg=True),
                            pv,
                        ]
                    )

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (power_axis, heave_axis) = plt.subplots(2, 1, figsize=(8.6, 5.8), sharex=True)
    coarse, fine = sorted(results)
    comparisons = [
        (results[coarse][0], f"Wavebody · {coarse} panels", "#9a472b", ":", 1.7),
        (results[fine][0], f"Wavebody · {fine} panels", "#17539a", "-", 2.6),
        (results[fine][1], f"Capytaine · {fine} panels", "#23262a", "--", 1.4),
    ]
    for data, label, color, style, width in comparisons:
        power_axis.plot(
            frequencies, data[-1], style, color=color, label=label, linewidth=width
        )
        heave_axis.plot(frequencies, abs(data[-2]), style, color=color, linewidth=width)
    power_axis.set_ylabel("Mean PTO power (W)")
    heave_axis.set_ylabel("Heave amplitude /\nwave amplitude")
    heave_axis.set_xlabel("Angular frequency (rad/s)")
    for axis in (power_axis, heave_axis):
        axis.set_ylim(bottom=0)
        axis.grid(alpha=0.20)
        axis.spines[["right", "top"]].set_visible(False)
    power_axis.legend(frameon=False, loc="upper right")
    fig.subplots_adjust(left=0.14, right=0.97, bottom=0.12, top=0.81, hspace=0.18)
    fig.text(0.14, 0.94, "Heaving cylinder power curve", fontsize=18, weight="bold")
    fig.text(
        0.14,
        0.885,
        "1 m radius · 0.5 m draft · 0.05 m wave amplitude · 1,500 N s/m PTO",
        fontsize=10,
    )
    fig.savefig(destination / "heaving-cylinder-power.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("radiation", "cylinder"))
    parser.add_argument("binary", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    args.output_directory.mkdir(parents=True, exist_ok=True)
    if args.case == "radiation":
        radiation_check(args.binary.resolve(), args.output_directory)
    else:
        cylinder_check(args.binary.resolve(), args.output_directory)
