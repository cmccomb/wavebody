# Numerical method and conventions

Wavebody solves first-order radiation and diffraction for a single rigid
body in infinite depth. Capytaine provides an independent numerical reference,
and WAMIT text formats provide an interoperability target.
[Nemoh description](https://lheea.gitlab.io/Nemoh/description.html)

## Mesh and coordinates

With metres as the geometry length unit, supply density in kg/m³ and
gravity in m/s². Put the mean free surface at `z = 0` with positive `z` up.
Use the complete wetted hull with normals pointing into the fluid. The
mesh can end at the waterline.

The low-order WAMIT GDF reader expands x/y symmetry planes and splits
quadrilaterals along their first-to-third-vertex diagonal. Trim surfaces
or reposition body-frame coordinates before solving if the GDF comes
from a run that sets those parameters separately. The CLI uses the GDF
origin as the rotation center. The library accepts an explicit center.
[WAMIT geometry](https://www.wamit.com/manual7.x/html/images/wamit_v75manualch6.html)

## Boundary-element formulation

The indirect formulation distributes constant sources on flat triangles and
enforces the normal-velocity boundary condition at triangle centroids. The
kernel is `-1/(4πr)` plus a reflected image at zero frequency and minus that
image at infinite frequency. Edge integrals and signed solid angles evaluate
the Rankine contribution, with a fluid-side jump of `+1/2` in the normal
derivative. At finite frequency, the complex outgoing-wave term is integrated
with centroid quadrature after extracting both Rankine contributions. One
dense LU factorization solves the six radiation modes and, when requested,
the diffraction problem for one incident heading.
[Capytaine theory](https://capytaine.org/stable/theory_manual/theory.html),
[infinite-depth Green function](https://capytaine.org/stable/theory_manual/inf_depth_green_function.html),
[Wilton et al.](https://confcats-event-sessions.s3.amazonaws.com/ursi-nrsm2022/papers/1056.pdf),
[van Oosterom and Strackee](https://ieeexplore.ieee.org/document/4125714)

For repeated positive-frequency solves, prepare the wetted mesh with
`FrequencySweep::new` and call `solve` for each sample. The prepared sweep
stores two real influence matrices, about `16 N²` bytes for `N` panels
including any lid, in addition to the working matrices for a solve.
`FrequencySweep::solve_tabulated` and the example's `--tabulated` flag
enable experimental interpolation of the deep-water wave term.
[Sweep benchmarks](sweep-performance.md)

For a surface-piercing hull, supply a separate submerged lid mesh in the
same coordinate system. Place its triangles in a horizontal plane below the
waterline and inside the hull, with downward-facing normals. Select lid
coverage, depth, and resolution for the frequency band being studied.
`FrequencySweep::with_lid` prescribes zero normal velocity on the lid for
radiation and diffraction and integrates pressure over the wetted hull.
[Matched-lid cylinder sweep](wec-validation.md#matched-lid-cylinder-sweep)

## Coefficient conventions

The solver integrates surface potential against each generalized normal
velocity. Rows correspond to force or moment and columns to prescribed
motion, both in surge, sway, heave, roll, pitch, yaw order. The Rust API
returns dimensional matrices without imposing reciprocity. Excitation is
complex force or moment per unit incident wave amplitude, with phase
`exp(-iωt)` and zero incident phase at the global origin. API heading is
the wave propagation direction measured in radians from +x toward +y.

## WAMIT export

The CLI writes the zero- and infinite-frequency added-mass blocks in
WAMIT Option 1 format. From a source checkout, run `frequency_sweep` to
append positive-frequency added mass and damping at frequencies in rad/s.

```sh
cargo run --locked --release --example frequency_sweep -- \
  wamit examples/data/cylinder.gdf 1025 0 1.5 2.0 2.5 > radiation.1
```

Use CSV for dimensional radiation coefficients and complex excitation.
The CLI heading argument is in degrees. Use CSV when supplying a lid.

```sh
cargo run --locked --release --example frequency_sweep -- \
  --lid examples/data/cylinder_lid.gdf csv examples/data/cylinder.gdf \
  1025 0 5.1 5.2 5.3 > coefficients.csv
```

WAMIT output divides by `ρL³`, `ρL⁴`, or `ρL⁵` for translation, mixed,
or rotation blocks. Positive-frequency damping is divided by an additional
factor of `ω`.
[WAMIT normalization](https://www.wamit.com/manual7.x/html/wamit_v75manualch3.html),
[numeric output](https://www.wamit.com/manual7.x/html/wamit_v75manualch5.html)
