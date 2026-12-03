# Analytical validation

## Free-surface images

The wetted mesh is the lower half of an ellipsoid centered on the mean
free surface. At zero frequency the potential has zero normal derivative
at the surface. A full-body potential even in `z` satisfies that condition.
At infinite frequency the potential itself vanishes on the surface. An
odd full-body potential satisfies that condition.

| Frequency limit | Parity | Analytical 3×3 block |
| --- | --- | --- |
| Zero | Even | Surge, sway, yaw |
| Infinite | Odd | Heave, roll, pitch |

Within the listed block, the analytic surface integrand is even. Each
coefficient for the lower half is therefore half of its full-body value.
The tests check only these two 3×3 blocks. Other entries of the two 6×6
matrices require separate reference solutions. [Capytaine infinite-depth Green function](https://capytaine.org/v3.0.0/theory_manual/inf_depth_green_function.html)

## Reference coefficients

The unit-radius hemisphere has translational added mass `ρπ/3` in the
tested modes and zero added inertia about its center. At `ρ = 1025 kg/m³`,
each nonzero coefficient is `1073.377 kg`. [MIT sphere derivation](https://web.mit.edu/2.016/www/handouts/Added_Mass_Derivation_050916.pdf)

For semiaxes `a₁, a₂, a₃`, let `M = (2/3)πρa₁a₂a₃` be the displaced
fluid mass of the lower half. The analytical translational and rotational
diagonal entries about axis `i` in its valid parity block are

```math
T_i=M\frac{\alpha_i}{2-\alpha_i},\qquad
I_i=M\frac{(a_j^2-a_k^2)^2 H_{jk}}
               {5[2-(a_j^2+a_k^2)H_{jk}]}.
```

Here `j, k` are the other two axes and the factors come from Lamb's
ellipsoid integrals.

```math
\begin{aligned}
\Delta(s)&=\sqrt{\prod_{\ell=1}^3(a_\ell^2+s)},\quad V_a=a_1a_2a_3,\\
\alpha_i&=V_a\int_0^\infty\frac{ds}{(a_i^2+s)\Delta(s)},\\
H_{jk}&=V_a\int_0^\infty\frac{ds}{(a_j^2+s)(a_k^2+s)\Delta(s)}.
\end{aligned}
```

The test quadrature substitutes `s = t⁻² − 1` and applies composite
Simpson integration over `0 ≤ t ≤ 1`. A separate assertion checks the
implementation against the closed-form sphere and prolate surge factors.
Using the pair integral directly gives zero added inertia when the two
transverse semiaxes are equal. [Bateman, NACA Report 164, §II](https://ntrs.nasa.gov/api/citations/19800006783/downloads/19800006783.pdf#page=3) · [Tuckerman, NACA Report 210](https://ntrs.nasa.gov/citations/19930091277)

The rotated case turns the hull 0.45 rad about `z` and evaluates moments
about `r = (0.35, −0.25, 0) m` relative to the body center. Its analytical
matrix uses `A = Jᵀ A₀ J`, where `J` first maps the linear velocity at
the reference point to `v + r × ω` at the body center and then rotates
both velocities into the ellipsoid's principal axes. The horizontal
offset preserves the required parity within each block. The transformation
introduces nonzero off-diagonal terms and tests both entries of each
reciprocal pair.

## Analytical regression checks

Each mesh is an octahedron hemisphere with successive triangle subdivision,
projection to a unit sphere, and scaling along the semiaxes. Entries below
are maximum relative errors over nonzero reference coefficients in the two
analytical blocks. The tests check zero coefficients separately, scaling
translation, mixed, and rotation entries by `M`, `ML`, and `ML²`,
respectively, with `L` the longest semiaxis.

| Configuration | Semiaxes (m) | 64 panels | 256 panels | 1,024 panels |
| --- | --- | ---: | ---: | ---: |
| Hemisphere | 1.00, 1.00, 1.00 | 2.609% | 3.488% | 2.293% |
| Prolate half spheroid | 1.55, 0.85, 0.85 | 3.658% | 3.505% | 2.291% |
| Triaxial half ellipsoid | 1.50, 1.00, 0.65 | 3.890% | 3.627% | 2.332% |
| Rotated half ellipsoid, offset reference | 1.50, 1.00, 0.65 | 28.009% | 8.795% | 2.801% |

The hemisphere exposes a nonmonotonic result on the two coarser meshes.
The largest normalized residual among the analytical zeros was `3.42e-5`
at 256 panels and `4.03e-6` at 1,024 panels. At 1,024 panels all cases
improve over 256 panels and pass the 3% tolerance on nonzero coefficients.

```sh
cargo test --locked --test analytical
cargo test --locked --release --test analytical mesh_refinement_study -- --ignored --nocapture
```

## Two-family mesh convergence study

The full study uses octahedral subdivision at 64, 256, 1,024, and 4,096
panels and cubed-sphere meshes at 48, 192, 768, and 3,072 panels. The second
family grids the lower half of a cube, divides each square into four
triangles around its center, then projects the vertices to the sphere and
scales them to the same ellipsoid. Both studies refine the geometry and the
boundary-element discretization together.

The mesh spacing is `h = sqrt(S_h / N)`, where `S_h` is the computed panel
area and `N` is the panel count. Define `L` as the longest semiaxis. The
relative matrix error is the Frobenius norm of the difference divided
by the Frobenius norm of the reference, after scaling each entry by
`M`, `ML`, or `ML²` as above. This calculation uses the 18 entries
across the two analytical blocks, including the analytical zeros. For two
successive meshes, the observed slope is
`p = log(error_coarse / error_fine) / log(h_coarse / h_fine)`.
The CSV retains signed coefficients and gives individual relative error
when the reference is nonzero. [NASA Glenn guide to spatial convergence](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html)

| Case | Octahedral fine error | Octahedral fine-pair slope | Cubed-sphere fine error | Cubed-sphere fine-pair slope |
| --- | ---: | ---: | ---: | ---: |
| Hemisphere | 1.281% | 0.84 | 1.571% | 0.79 |
| Prolate half spheroid | 1.277% | 0.84 | 1.580% | 0.78 |
| Triaxial half ellipsoid | 1.286% | 0.85 | 1.560% | 0.77 |
| Rotated half ellipsoid, offset reference | 1.287% | 0.85 | 1.558% | 0.77 |

On all eight sequences the matrix error rises from the first mesh to the
second, then falls on both subsequent refinements. The fine-pair slopes
characterize the tested resolutions. Establishing an asymptotic order
would require further refinement. In the rotated case, the coarsest
cubed-sphere mesh has 1.466% matrix error and 53.927% error in the
infinite-frequency pitch/roll coefficient. At 3,072 panels the latter
falls to 2.319%. On the finest octahedral meshes, the worst individual
error across all cases is 1.412%.

```sh
cargo run --locked --release --example mesh_convergence > mesh-convergence.csv
uv run --python 3.12 --with matplotlib==3.11.2 examples/plot_mesh_convergence.py mesh-convergence.csv mesh-convergence.png
```

Pass a level count from 1 to 3 after `--` for a shorter run. The four-level
study ran in about two minutes on Oliver.

## Independent solver comparison

On the same 128-triangle submerged, offset ellipsoid mesh, the full 6×6
matrices agree with Capytaine 3.0.0 to 0.0194% at zero frequency and 0.0100%
at infinite frequency in relative Frobenius norm. This numerical
cross-check reads a GDF with non-unit length scale through the CLI and
dimensionalizes both exported WAMIT blocks before comparing.

```sh
cargo build --locked --release
uv run --python 3.12 --with capytaine==3.0.0 examples/check_capytaine.py target/release/wavebody
```
