# Wavebody

A native Rust boundary-element library for linear wave–body hydrodynamics.
The project aims to compute the core first-order quantities available in
Nemoh and WAMIT. Capytaine provides an independent numerical reference, and
the WAMIT text formats provide an interoperability target.

Requires **Rust 1.89 or newer**. Use a local path dependency for another
project. See [CHANGELOG.md](CHANGELOG.md) for changes.

## First implementation

`wavebody` computes the 6×6 added-mass matrix of a single rigid body in infinite
depth at zero and infinite wave frequency. It accepts a triangular wetted
mesh or a low-order WAMIT `.gdf` file and can write the two limiting blocks of a
WAMIT Option 1 (`.1`) file. The file contains period, row mode, column mode,
and nondimensional added mass, with `-1` for infinite period and `0` for zero
period. A complete wave-response analysis also needs positive-frequency
radiation and excitation data.

```sh
cargo run --release --example hemisphere
cargo run --release -- path/to/hull.gdf 1025 > hull.1
```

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
derivative. A dense LU factorization solves six right-hand sides per limit.

The solver integrates surface potential against each generalized normal
velocity. Rows correspond to force or moment and columns to prescribed
motion, both in surge, sway, heave, roll, pitch, yaw order. The Rust API
returns the dimensional matrix without imposing reciprocity. WAMIT output
divides by `ρL³`, `ρL⁴`, or `ρL⁵` for translation, mixed, or rotation blocks.

## Validation

The Rust integration tests compare four configurations against potential-flow
solutions for a sphere and ellipsoids. They cover all six rigid-body modes
across the two frequency limits, including rotational inertia, symmetry
zeros, and nonzero translation–rotation coupling. See
[analytical cases and results](docs/validation.md) for the formulas, error
definitions, and the two-family mesh convergence study. The study evaluates
four resolutions per family and exports the individual coefficients as CSV.

```sh
cargo test --locked --all-targets
cargo test --locked --release --test analytical mesh_refinement_study -- --ignored --nocapture
cargo build --release
uv run --python 3.12 --with capytaine==3.0.0 examples/check_capytaine.py target/release/wavebody
```

## Next solver milestones

1. Evaluate the outgoing-wave Green function and its gradient at finite
   frequency in deep water. Compare frequency sweeps of radiation added
   mass and damping with Capytaine on the existing mesh.
2. Add incident-wave forcing, diffraction, and Froude–Krylov loads. Extend
   WAMIT export to the positive-frequency rows of `.1` and to `.3`.
3. Add Nemoh mesh input, hydrostatic restoring coefficients, and a
   surface-piercing benchmark. Add finite-depth support after the
   deep-water reference cases pass.

## References

- First-order radiation and diffraction scope. [Nemoh documentation](https://lheea.gitlab.io/Nemoh/description.html)
- Source formulation and free-surface kernel limits. [Capytaine theory](https://capytaine.org/stable/theory_manual/theory.html), [infinite-depth Green function](https://capytaine.org/v3.0.0/theory_manual/inf_depth_green_function.html)
- Low-order geometry and coefficient conventions. [WAMIT geometry](https://www.wamit.com/manual7.x/html/images/wamit_v75manualch6.html), [normalization](https://www.wamit.com/manual7.x/html/wamit_v75manualch3.html), [numeric output](https://www.wamit.com/manual7.x/html/wamit_v75manualch5.html)
- Analytical panel integrals and solid angle. [Wilton et al.](https://usncursi.org/archive/aps-ursi/2020/pdfs/1237.pdf), [van Oosterom](https://link.springer.com/article/10.1007/s11517-011-0837-9)
- Full-sphere analytical added mass. [MIT Hydrodynamics](https://web.mit.edu/2.016/www/handouts/Added_Mass_Derivation_050916.pdf)
