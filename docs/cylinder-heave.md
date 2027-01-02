# Cylinder heave coefficient sweep

Compute the added mass and radiation damping of the bundled surface-piercing
cylinder, plot both against wave period, and export the coefficients for a
downstream motion model. Run the commands from the repository root with Rust
1.89 or newer. The plotting example requires Python 3 and Matplotlib.

## 1. Inspect the wetted mesh

```sh
cargo run --locked --release --example inspect_gdf -- examples/data/cylinder.gdf
```

The example cylinder has radius 1 m and draft 0.5 m. Check the following
lines in the mesh report before running a solve:

- `Triangles (after symmetry expansion): 144`
- `ULEN: 1` (the WAMIT reference length in metres)
- `Gravity: 9.80665`
- `z bounds: -0.5 to 0`
- `Highest vertex relative to free surface (z = 0): +0`, with no warning

The triangular wetted mesh ends at the mean free surface, `z = 0`, with
positive `z` upwards. If a different mesh extends above that datum, review
its coordinates before solving; the inspector does not reposition it.

## 2. Solve and plot the dimensional coefficients

Use seawater density 1025 kg/m³, incident heading 0 degrees, and angular
frequencies 1, 2, and 3 rad/s. The example writes dimensional radiation
coefficients and complex excitation to CSV:

```sh
cargo run --locked --release --example frequency_sweep -- \
  csv examples/data/cylinder.gdf 1025 0 1 2 3 > sweep.csv
```

Each frequency produces 36 rows (six force modes × six motion modes).
The CSV uses zero-based mode indices in surge, sway, heave, roll, pitch,
and yaw order, so select `force_mode = motion_mode = 2` for heave/heave.
The angular frequency `ω` corresponds to a period `T = 2π/ω` seconds.

The following Python code prints the table and saves the two curves to
`heave.png`, with the periods sorted in ascending order.

```python
import csv
import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

with open("sweep.csv", newline="", encoding="utf-8") as stream:
    heave = sorted(
        (math.tau / float(row["omega"]),
         float(row["added_mass"]),
         float(row["radiation_damping"]))
        for row in csv.DictReader(stream)
        if row["force_mode"] == row["motion_mode"] == "2"
    )

assert len(heave) == 3
print("Period (s) | Added mass (kg) | Damping (N s/m)")
for period, mass, damping in heave:
    print(f"{period:.6f} | {mass:.6f} | {damping:.6f}")

periods, masses, damping = zip(*heave)
fig, axes = plt.subplots(2, 1, sharex=True)
axes[0].plot(periods, masses, marker="o")
axes[0].set_ylabel("Added mass (kg)")
axes[1].plot(periods, damping, marker="o")
axes[1].set_ylabel("Radiation damping (N s/m)")
axes[1].set_xlabel("Period (s)")
fig.tight_layout()
fig.savefig("heave.png", dpi=150)
```

Compare the printed coefficients with this reference for the bundled mesh
and settings above (small floating-point differences are expected):

| Angular frequency (rad/s) | Period (s) | Added mass (kg) | Radiation damping (N s/m) |
| ---: | ---: | ---: | ---: |
| 3 | 2.094395 | 1563.361329 | 1334.775780 |
| 2 | 3.141593 | 1938.218005 | 1293.441680 |
| 1 | 6.283185 | 2396.390226 | 363.096831 |

## 3. Export and check WAMIT Option 1

Export the same frequencies, mesh, density, and heading argument (heading
affects the CSV excitation, but not the radiation coefficients):

```sh
cargo run --locked --release --example frequency_sweep -- \
  wamit examples/data/cylinder.gdf 1025 0 1 2 3 > sweep.1
```

In WAMIT Option 1, positive-period rows contain the period, two **one-based**
mode indices, nondimensional added mass, and nondimensional radiation
damping. Heave/heave is therefore row/column `3, 3`, not `2, 2`. The initial
four-column blocks at periods `-1` and `0` are the zero- and infinite-frequency
added masses, respectively; they are not part of the three finite-frequency
samples.

For translations such as heave, Wavebody divides dimensional added mass by
`ρL³` and damping by `ρωL³`, where `L` is the GDF's ULEN. At `ω = 2 rad/s`
(`T = π s`), multiply the exported heave values by those factors to recover
the dimensional coefficients. Compare against the CSV rather than the
rounded display table:

```python
import csv
import math

rho, length, omega = 1025.0, 1.0, 2.0
period = math.tau / omega
mass_scale = rho * length**3

with open("sweep.csv", newline="", encoding="utf-8") as stream:
    (csv_row,) = (
        row for row in csv.DictReader(stream)
        if row["force_mode"] == row["motion_mode"] == "2"
        and float(row["omega"]) == omega
    )

with open("sweep.1", encoding="utf-8") as stream:
    (wamit_row,) = (
        fields for fields in (line.split() for line in stream)
        if len(fields) == 5 and fields[1:3] == ["3", "3"]
        and math.isclose(float(fields[0]), period, rel_tol=1e-10)
    )

mass = float(wamit_row[3]) * mass_scale
damping = float(wamit_row[4]) * mass_scale * omega
assert math.isclose(mass, float(csv_row["added_mass"]), rel_tol=1e-9, abs_tol=1e-8)
assert math.isclose(damping, float(csv_row["radiation_damping"]), rel_tol=1e-9, abs_tol=1e-8)
print(f"WAMIT dimensional check at {period:.6f} s: {mass:.6f} kg, {damping:.6f} N s/m")
```

The successful check shows that the exported heave coefficients and the
dimensional table agree at the selected period. See the
[export conventions](numerical-method.md#wamit-export) for mixed and
rotational modes, which use different reference-length powers.

## 4. Use your own mesh

Replace `examples/data/cylinder.gdf` in the inspector and both export commands
with your GDF, `1025` with the fluid density in kg/m³, and `1 2 3` with your
positive angular frequencies in rad/s. Keep metres as the mesh length unit
and use the actual ULEN from the inspector in the WAMIT conversion check.
Adjust the number of expected rows and the selected frequency in the Python
examples to match the new sweep.

The tutorial illustrates the solver and interchange format, not validation
of a particular motion model. Review the
[numerical method](numerical-method.md) and
[cylinder validation](wec-validation.md) before relying on coefficients for
a different geometry or frequency range.
