[![CI](https://github.com/cmccomb/wavebody/actions/workflows/tests.yml/badge.svg)](https://github.com/cmccomb/wavebody/actions/workflows/tests.yml)
[![Crates.io](https://img.shields.io/crates/v/wavebody.svg)](https://crates.io/crates/wavebody)
[![docs.rs](https://docs.rs/wavebody/badge.svg)](https://docs.rs/wavebody)

# Wavebody

<p align="center">
  <img src="docs/wavebody-lockup.svg" alt="Floaty Crab beside the orange Wavebody wordmark" width="500">
</p>

**First-order wave–body hydrodynamics in Rust.**

Wavebody is an MIT-licensed boundary-element library and CLI for one rigid body
in deep water. It computes 6×6 added-mass and radiation-damping matrices,
complex wave excitation, and the zero- and infinite-frequency added-mass
limits. Use a triangular wetted mesh or a low-order WAMIT `.gdf` file.

## Get started

Requires Rust 1.89 or newer. Add the library to your Rust project.

```sh
cargo add wavebody
```

Compute heave added mass and damping at 3 rad/s. Save the
[bundled cylinder hull](examples/data/cylinder.gdf) as `hull.gdf` or supply
your own WAMIT geometry in metres.

```rust
use std::{fs::File, io::BufReader};
use wavebody::{Point, solve_frequency, wamit::read_gdf};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let hull = read_gdf(BufReader::new(File::open("hull.gdf")?))?;
    let result = solve_frequency(
        &hull.triangles,
        3.0,
        1025.0,
        hull.gravity,
        Point::origin(),
        Some(0.0),
    )?;
    let heave = 2;
    let added_mass = result.added_mass()[heave][heave];
    let damping = result.radiation_damping()[heave][heave];
    println!("Heave added mass is {added_mass:.1} kg.");
    println!("Heave radiation damping is {damping:.1} N s/m.");
    Ok(())
}
```

## Inspect a GDF mesh

Check the geometry's bounds, panel count after symmetry expansion, and waterline
datum before solving. Run from a source checkout with Cargo:

```sh
cargo run --locked --example inspect_gdf -- examples/data/cylinder.gdf
```

Replace the bundled file path with your own GDF. The example reports coordinates
as supplied, warns if any vertex is above the assumed free surface at `z = 0`,
and does not move the mesh or run a solve.

## Heaving-cylinder example

Run the bundled wave energy converter example from a source checkout.

```sh
cargo run --locked --release --example heaving_cylinder > power.csv
```

The example sweeps a cylinder with a submerged lid and a linear power
take-off damper. The CSV reports heave amplitude and mean absorbed power.
On the bundled 144-panel hull and 48-panel lid, peak power is 20.94 W at
3.059 rad/s. The example can also be installed with
`cargo install wavebody --locked --example heaving_cylinder` and run with
`heaving_cylinder > power.csv`.

## WAMIT export

```sh
cargo install wavebody --locked
wavebody hull.gdf 1025 > hull.1
```

The installed CLI writes the zero- and infinite-frequency added-mass blocks
in WAMIT Option 1 format. The `frequency_sweep` example also writes
positive-frequency radiation coefficients in `.1` format, or dimensional
radiation and complex excitation in CSV. See the
[export commands and conventions](docs/numerical-method.md#wamit-export).
[Follow the cylinder heave sweep tutorial](docs/cylinder-heave.md) for a complete mesh-to-coefficients example.

## Validation

The plot compares Wavebody with Capytaine 3.1.0 on a matched 608-panel hull
and 224-panel lid. The two solvers peak at 3.059 rad/s with 21.222 W and
21.221 W, respectively. The lid keeps heave damping positive across the
sampled band around the first irregular frequency.
[Meshes, settings, and reproduction commands](docs/wec-validation.md#matched-lid-cylinder-sweep)

![Matched-lid cylinder benchmark. Wavebody and Capytaine power curves overlap, and the lid removes the negative damping observed on the open hull near 5.3 rad/s.](docs/cylinder-lid-validation.png)

- [Analytical validation](docs/validation.md) covers sphere and ellipsoid
  solutions and mesh convergence at the two added-mass limits.
- [Finite-frequency validation](docs/wec-validation.md) compares ellipsoid
  radiation and cylinder heave and power with Capytaine.
- [Sweep benchmarks](docs/sweep-performance.md) report timings and coefficient
  differences for direct quadrature and opt-in tabulation.
- [Numerical method and conventions](docs/numerical-method.md) documents mesh
  requirements, lid placement, and coefficient normalization.

## Roadmap

The next milestones are excitation and hydrostatic export for WEC-Sim, coupled
radiation and excitation for a two-body point absorber, and finite water depth.

## Feedback and citation

For questions and numerical discrepancies, open a [GitHub issue](https://github.com/cmccomb/wavebody/issues).
Include the Wavebody version, mesh, and solve settings so others can reproduce
the result. Cite the [release](https://github.com/cmccomb/wavebody/releases)
or commit used in published analyses. See the [changelog](CHANGELOG.md) and
[MIT license](LICENSE).
