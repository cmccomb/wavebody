# Wavebody

<p align="center">
  <img src="docs/floaty-crab.svg" alt="Floaty Crab, the Wavebody mascot" width="240">
</p>

A native Rust boundary-element library for linear wave–body hydrodynamics.
The project aims to compute the core first-order quantities available in
Nemoh and WAMIT. Capytaine provides an independent numerical reference, and
the WAMIT text formats provide an interoperability target.

Requires **Rust 1.89 or newer**. Run this command from your Rust project.

```sh
cargo add wavebody@0.1.0
```

See the [API documentation](https://docs.rs/wavebody) and [changelog](CHANGELOG.md).

## Heaving-cylinder quickstart

The bundled example generates a CSV of heave amplitude and mean absorbed
power.

```sh
cargo install wavebody --version 0.1.0 --locked --example heaving_cylinder
heaving_cylinder > power.csv
```

The example uses the 144-panel hull and 48-panel lid from the
[matched-lid cylinder validation](docs/wec-validation.md#matched-lid-cylinder-sweep).
It models a 1 m radius cylinder with a 0.5 m draft in regular waves of
0.05 m amplitude and a linear power take-off damper of 1,500 N·s/m. The
sampled power peaks at about 20.94 W at 3.059 rad/s. The validation compares
the results with Capytaine and shows how mesh resolution and lid depth
affect the response near the first irregular frequency.

From a source checkout, run `cargo run --release --example heaving_cylinder`.

## Deep-water hydrodynamics

`wavebody` solves radiation and linear wave excitation for a single rigid
body in infinite depth. It returns 6×6 added-mass and radiation-damping
matrices, optional complex excitation, and the two exact added-mass limits.
It accepts a triangular wetted mesh or a low-order WAMIT `.gdf` file.

```sh
cargo run --release --example hemisphere
cargo run --release -- path/to/hull.gdf 1025 > hull.1
cargo run --release --example frequency_sweep -- wamit path/to/hull.gdf 1025 0 1.5 2.0 2.5 > radiation.1
```

Install the `wavebody` CLI with `cargo install wavebody --version 0.1.0 --locked`.
It writes the two limiting blocks of a WAMIT Option 1 file. For positive
frequencies, use the Rust API or the bundled `frequency_sweep` example.
The example appends added mass and damping at the requested
angular frequencies in rad/s. Use `csv` in place of `wamit` for dimensional
coefficients and complex excitation at the heading specified in degrees
(the `0` above). See the [heaving-cylinder WEC example](docs/wec-validation.md)
for the matched-solver comparison and power curve.

For a surface-piercing hull, an explicit submerged lid can regularize the
positive-frequency solve near irregular frequencies. Supply a separate GDF
in the same coordinate system, with its triangles in a horizontal plane
below the waterline and their normals pointing down.

```sh
cargo run --release --example frequency_sweep -- --lid lid.gdf csv hull.gdf 1025 0 5.1 5.2 5.3
```

For repeated positive-frequency solves, prepare the wetted mesh once with
`FrequencySweep::new` and call `solve(omega, heading)` for each sample. The
frequency sweep example uses this path for multi-frequency requests. The
prepared sweep stores two real influence matrices, about `16 N²` bytes
for `N` panels, in addition to the working matrices for a solve.

`FrequencySweep::solve_tabulated` and the example's `--tabulated` flag
enable experimental interpolation of the deep-water wave term. See
[frequency sweep performance](docs/sweep-performance.md) for timings,
coefficient differences, and the benchmark command.

The CLI takes fluid density in the mass and length units of the geometry.
Use kg/m³ for geometry in metres. It assumes the GDF datum already puts the
mean free surface at `z = 0` and uses the GDF origin as the rotation center.
The library accepts an explicit rotation center. Use the complete wetted
hull, with normals pointing into the fluid. The mesh can end at the waterline.
The GDF reader expands x/y symmetry planes and splits quadrilaterals along
their first-to-third-vertex diagonal. Trim surfaces or reposition body-frame
coordinates before solving if the GDF comes from a run that sets those
parameters separately.

```rust
use wavebody::wamit::read_gdf;
use wavebody::{FrequencyLimit, Point, solve_added_mass};

fn surge_added_mass(gdf: &[u8]) -> Result<f64, Box<dyn std::error::Error>> {
    let geometry = read_gdf(gdf)?;
    let added_mass = solve_added_mass(
        &geometry.triangles,
        FrequencyLimit::Zero,
        1025.0,
        Point::origin(),
    )?;
    Ok(added_mass.coefficients()[0][0])
}
```

## Numerical method

The indirect formulation distributes constant sources on flat triangles and
enforces the normal-velocity boundary condition at triangle centroids. The
kernel is `-1/(4πr)` plus a reflected image at zero frequency and minus that
image at infinite frequency. Edge integrals and signed solid angles evaluate
the Rankine contribution, with a fluid-side jump of `+1/2` in the normal
derivative. At finite frequency, the complex outgoing-wave term is integrated
with centroid quadrature after extracting both Rankine contributions. One
dense LU factorization solves the six radiation modes and, when requested,
the diffraction problem for one incident heading.

`FrequencySweep::with_lid` includes the lid in matrix assembly with zero
normal-velocity data for radiation and diffraction. Pressure forces and
moments are integrated over the hull. Choose lid coverage, depth, and mesh
resolution for the frequency band being studied.

The solver integrates surface potential against each generalized normal
velocity. Rows correspond to force or moment and columns to prescribed
motion, both in surge, sway, heave, roll, pitch, yaw order. The Rust API
returns the dimensional matrix without imposing reciprocity. WAMIT output
divides by `ρL³`, `ρL⁴`, or `ρL⁵` for translation, mixed, or rotation blocks.
Positive-frequency damping is divided by an additional factor of `ω`.

## Validation

The Rust integration tests compare four configurations against potential-flow
solutions for a sphere and ellipsoids. They cover all six rigid-body modes
across the two frequency limits, including rotational inertia, symmetry
zeros, and nonzero translation–rotation coupling. See
[analytical cases and results](docs/validation.md) for the formulas, error
definitions, and the two-family mesh convergence study. The study evaluates
four resolutions per family and exports the individual coefficients as CSV.
The finite-frequency checks compare the full radiation matrices on a submerged
ellipsoid and the heave response and power of a cylinder with Capytaine 3.0.0.
The [matched-lid cylinder sweep](docs/wec-validation.md#matched-lid-cylinder-sweep)
uses Capytaine 3.1.0 and crosses the first estimated irregular frequency.

```sh
cargo test --locked --all-targets
cargo test --locked --release --test analytical mesh_refinement_study -- --ignored --nocapture
cargo build --release
uv run --python 3.12 --with capytaine==3.0.0 examples/check_capytaine.py target/release/wavebody
```

## Next solver milestones

1. Export excitation and hydrostatic coefficients for a WEC-Sim model.
2. Add coupled-body radiation and excitation for a two-body point absorber,
   then extend the validated range to finite water depth.

## References

- First-order radiation and diffraction scope. [Nemoh documentation](https://lheea.gitlab.io/Nemoh/description.html)
- Source formulation and free-surface kernel limits. [Capytaine theory](https://capytaine.org/stable/theory_manual/theory.html), [infinite-depth Green function](https://capytaine.org/v3.0.0/theory_manual/inf_depth_green_function.html)
- Low-order geometry and coefficient conventions. [WAMIT geometry](https://www.wamit.com/manual7.x/html/images/wamit_v75manualch6.html), [normalization](https://www.wamit.com/manual7.x/html/wamit_v75manualch3.html), [numeric output](https://www.wamit.com/manual7.x/html/wamit_v75manualch5.html)
- Analytical panel integrals and solid angle. [Wilton et al.](https://usncursi.org/archive/aps-ursi/2020/pdfs/1237.pdf), [van Oosterom](https://link.springer.com/article/10.1007/s11517-011-0837-9)
- Full-sphere analytical added mass. [MIT Hydrodynamics](https://web.mit.edu/2.016/www/handouts/Added_Mass_Derivation_050916.pdf)
