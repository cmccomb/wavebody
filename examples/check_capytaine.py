"""Compare the CLI's two WAMIT blocks with Capytaine 3.0.0 on the same mesh."""

import subprocess
import sys
import tempfile
from pathlib import Path

import capytaine as cpt
import numpy as np


def test_mesh():
    """Triangulate a submerged, offset ellipsoid from an octahedron."""
    equator = np.array([[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]])
    top = np.array([0, 0, 1])
    bottom = -top
    faces = []
    for first, second in zip(equator, np.roll(equator, -1, axis=0)):
        faces.extend([(top, first, second), (bottom, second, first)])

    def midpoint(a, b):
        return (a + b) / np.linalg.norm(a + b)

    for _ in range(2):
        refined = []
        for a, b, c in faces:
            ab, bc, ca = midpoint(a, b), midpoint(b, c), midpoint(c, a)
            refined.extend([(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)])
        faces = refined

    return np.array(faces) * [1.2, 0.8, 0.6] + [0.25, -0.4, -1.15]


def main(executable):
    length, density = 2.3, 1025.0
    origin = [0, 0, 0]
    triangles = test_mesh()
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "ellipsoid.gdf"
        with path.open("w") as gdf:
            gdf.write(f"Offset ellipsoid\n{length} 9.81\n0 0\n{len(triangles)}\n")
            for a, b, c in triangles:
                np.savetxt(gdf, [a, b, c, c], fmt="%.17g")
        output = subprocess.check_output([executable, path, str(density)], text=True)

    vertices, indices = np.unique(
        triangles.reshape(-1, 3), axis=0, return_inverse=True
    )
    mesh = cpt.Mesh(vertices=vertices, faces=indices.reshape(-1, 3))
    body = cpt.FloatingBody(mesh=mesh, dofs=cpt.rigid_body_dofs(rotation_center=origin))
    assert mesh.nb_faces == len(triangles)
    modes = ["Surge", "Sway", "Heave", "Roll", "Pitch", "Yaw"]
    green_function = cpt.Delhommeau(tabulation_nr=0, tabulation_nz=0)
    solver = cpt.BEMSolver(green_function=green_function, method="indirect")

    rows = np.loadtxt(output.splitlines())
    assert rows.shape == (72, 4)
    for period, omega in [(-1, 0.0), (0, np.inf)]:
        dimensional = np.full((6, 6), np.nan)
        for _, i, j, coefficient in rows[rows[:, 0] == period]:
            i, j = int(i), int(j)
            scale = density * length ** (3 + (i > 3) + (j > 3))
            dimensional[i - 1, j - 1] = coefficient * scale
        reference = []
        for mode in modes:
            problem = cpt.RadiationProblem(
                body=body, omega=omega, rho=density, radiating_dof=mode
            )
            result = solver.solve(problem)
            reference.append([result.added_mass[force] for force in modes])
        reference = np.array(reference).T

        relative_error = np.linalg.norm(dimensional - reference) / np.linalg.norm(reference)
        print(f"omega={omega:g}, {len(triangles)} panels, relative matrix error={relative_error:.3e}")
        assert relative_error < 1e-3


if __name__ == "__main__":
    main(sys.argv[1])
