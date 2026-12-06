# Changelog

## Unreleased

- Accept an explicit submerged lid for finite-frequency sweeps and validate
  heave coefficients and absorbed power through the cylinder's first irregular frequency.
- Reuse frequency-independent panel integrals across a fixed-mesh frequency
  sweep and evaluate the deep-water wave kernel once per centroid pair.
- Add an opt-in tabulated wave term and a fixed-mesh sweep benchmark against
  Capytaine.

- Solve deep-water radiation and wave excitation at positive frequencies and
  write WAMIT Option 1 added-mass and damping coefficients.
- Compare the full radiation matrices with Capytaine and benchmark the
  regular-wave heave and mean PTO power of a surface-piercing cylinder.
- Rename the library and command-line tool to `wavebody`.
- Add analytical checks for three surface-piercing geometries and for a
  rotated ellipsoid evaluated about an offset reference point.
- Add a four-resolution mesh convergence study over octahedral and
  cubed-sphere meshes, with coefficient CSV output and log–log plots.
- Add MIT licensing and continuous integration on Linux, macOS, and Windows,
  including the minimum supported Rust toolchain.

## 0.1.0

- Solve the zero- and infinite-frequency added-mass limits for a rigid body in
  infinite depth using a triangular wetted mesh.
- Read low-order WAMIT GDF geometry and write the limiting blocks of a WAMIT
  Option 1 file.
- Compare both 6×6 matrices with Capytaine on a submerged ellipsoid.
