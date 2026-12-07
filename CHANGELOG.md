# Changelog

## 0.1.0

- Compute zero- and infinite-frequency added-mass limits, finite-frequency
  radiation, and first-order wave excitation for a single rigid body in
  deep water.
- Read low-order WAMIT GDF geometry and write WAMIT Option 1 added mass and
  radiation damping.
- Reuse frequency-independent panel integrals in fixed-mesh sweeps. Use
  direct quadrature by default and opt into experimental wave-kernel
  interpolation for repeated solves.
- Accept an explicit submerged lid for positive-frequency sweeps. Compare
  heave coefficients and absorbed power against Capytaine through the
  cylinder's first irregular frequency.
- Include a runnable heaving-cylinder power example, analytical sphere
  and ellipsoid cases, and mesh-convergence and sweep benchmarks.
- License the library and CLI under MIT and support Rust 1.89 or newer.
