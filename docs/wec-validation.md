# Finite-frequency radiation and heaving-cylinder power

## Radiation benchmark

Wavebody keeps the analytical direct and reflected Rankine panel integrals
and evaluates the outgoing-wave correction at the source centroid. It
integrates the dimensionless principal value using angular quadrature and
includes the outgoing pole analytically. Kernel tests check independent
exponential-integral quadrature values, the gradient, the free-surface
condition, and both frequency limits. [Deep-water Green function](https://capytaine.org/v3.0.0/theory_manual/inf_depth_green_function.html) · [Exponential integrals](https://dlmf.nist.gov/6)

The submerged ellipsoid has semiaxes `(1.2, 0.8, 0.6) m`, a center at
`(0.25, −0.4, −1.15) m`, and moments evaluated at the global origin. The
benchmark compares Capytaine 3.0.0 and Wavebody at six frequencies from
0.8 to 5.6 rad/s on identical 128- and 512-triangle meshes. It records
every matrix entry. For summary errors, it scales mixed and rotational
entries by the longest semiaxis and its square before computing the
relative Frobenius norm. The script also measures reciprocity and the
smallest eigenvalue of the symmetrized damping matrix. Capytaine warns
that the coarse mesh may underresolve the shortest wavelength. Agreement
on that mesh measures implementation consistency.

| Triangles | Largest added-mass difference | Largest damping difference |
| ---: | ---: | ---: |
| 128 | 0.025% | 0.177% |
| 512 | 0.052% | 0.040% |

The largest scaled reciprocity residual over the sweep was 0.288% for
damping and 0.034% for added mass. The smallest damping eigenvalue was
about `−2.9e−7` times its matrix's largest eigenvalue. The solver returns
the raw collocation matrices.

## Heave and power model

The cylinder uses the geometry of WAMIT TEST01, with a 1 m radius and
0.5 m draft in infinite depth. The benchmark constrains the body to heave
and adds a linear PTO damper of 1,500 N s/m to a fixed reference. Fluid
density is 1,025 kg/m³, gravity is 9.80665 m/s², and the regular incident
wave amplitude is 0.05 m. The mass and hydrostatic stiffness use the exact
cylinder volume and waterplane area. The hydrodynamic comparison uses
Capytaine on matching triangular meshes with 144 and 608 panels.
[WAMIT TEST01](https://www.wamit.com/manual7.x/html/wamit_v75manualap1.html) · [WEC-Sim theory](https://wec-sim.github.io/WEC-Sim/main/theory/theory.html)

With the `exp(−iωt)` convention, the complex heave response per unit wave
amplitude is

```math
H(\omega)=
\frac{F_{\mathrm{exc},3}(\omega)}
{\rho g\pi R^2-\omega^2[m+A_{33}(\omega)]-i\omega[B_{33}(\omega)+b_{\mathrm{PTO}}]}.
```

Here $F_{\mathrm{exc},3}$ includes Froude–Krylov and diffraction forces.
For incident amplitude $a$, the velocity phasor is $v=-i\omega aH$.
The mean absorbed mechanical power is $\tfrac12 b_{\mathrm{PTO}}|v|^2$.
The example checks that the mean excitation work equals the sum of
radiated and PTO power at every frequency.

The band 0.65–5.20 rad/s covers resonance and stays below the first
irregular-frequency warning observed for the cylinder. The result is
mechanical power in an idealized regular wave with an inviscid fluid,
heave-only motion, and a fixed linear damper.

## Power results

The 608-panel run peaks at **20.998 W** on the sampled grid, at
**3.059 rad/s** (2.054 s period). Capytaine gives 20.995 W at the same
frequency. The corresponding heave amplitude is 0.0547 m. The maximum
pointwise difference in power is 0.048% of Capytaine's peak power on the
matched 608-panel mesh. Across the two Wavebody resolutions, the maximum
curve difference is 2.98% of the 608-panel peak.

On 608 panels, the largest differences in added mass, radiation damping,
complex excitation, and complex heave response were 0.044%, 0.161%,
0.039%, and 0.054% of each Capytaine quantity's maximum magnitude over
the sweep, respectively. The CSV includes both excitation components and
heave phase at each of the 36 frequencies.

An additional sensitivity check put a Capytaine lid 0.04 m below the
waterline on the 608-panel cylinder. At the sampled power peak, the lid
run gives 21.031 W versus 20.998 W from Wavebody. At 5.20 rad/s, heave
radiation damping changes from 148 N s/m in Wavebody to 234 N s/m in the
Capytaine lid run. Use the high-frequency tail with care near the
estimated irregular frequency of 5.204 rad/s. Matched-mesh agreement
between unregularized solves can conceal this sensitivity.

## Reproduce

```sh
cargo build --locked --release --example frequency_sweep
uv run --python 3.12 --with capytaine==3.0.0 examples/validate_wec.py \
  radiation target/release/examples/frequency_sweep output
uv run --python 3.12 --with capytaine==3.0.0 --with matplotlib==3.11.2 \
  examples/validate_wec.py cylinder target/release/examples/frequency_sweep output
```

The script generates the meshes, runs both solvers, and writes a radiation
CSV, a heave and power CSV, and a power-curve figure.

## Matched-lid cylinder sweep

Wavebody and Capytaine 3.1.0 solve the same triangular wetted hull and
submerged disk. The lid radius is 0.99 m, with vertices aligned to the
azimuths of the 1 m radius hull to keep the disk inside its polygonal
boundary. Its normals point down. Both solvers prescribe zero normal
velocity on the disk for radiation and diffraction and integrate
pressure over the wetted hull. [Capytaine lid documentation](https://capytaine.org/stable/user_manual/body.html)

The sweep retains the same draft, density, incident amplitude and fixed
PTO damping as the original power example. The main cases use a lid
0.04 m below the waterline and sample 0.65–5.65 rad/s. The grid spacing
is 0.025 rad/s from 4.95 to 5.45 rad/s around the first estimated
irregular frequency of 5.204 rad/s. On the 608-panel hull, the study
also varies the lid discretization from 224 to 96 panels, moves the lid
to 0.02 m depth, and repeats the near-frequency band with the open hull.

Both solvers peak at the sampled 3.059 rad/s on the 608-panel hull with
the 224-panel lid. Wavebody gives 21.222 W and Capytaine gives 21.221 W.
Over the full sweep, each quantity's maximum absolute difference divided
by its maximum reference magnitude is 0.040% for added mass, 0.034% for
damping, 0.009% for complex excitation, 0.032% for complex heave response,
and 0.038% for absorbed power. All tested matched-lid mesh cases pass the
0.5% tolerance on those quantities.

| Hull panels | Lid panels | Lid depth (m) | Wavebody damping at 5.20 rad/s (N s/m) | Capytaine damping at 5.20 rad/s (N s/m) |
| ---: | ---: | ---: | ---: | ---: |
| 608 | 224 | 0.04 | 223.21 | 222.93 |
| 144 | 48 | 0.04 | 220.27 | 220.98 |
| 608 | 96 | 0.04 | 233.48 | 233.51 |
| 608 | 224 | 0.02 | 236.99 | 236.83 |
| 608 | 0 |  | 147.83 | 150.29 |

Both open-hull solves give negative radiation damping at 5.30 rad/s
on this grid (−242 N s/m in Wavebody and −235 N s/m in Capytaine).
With the lid, damping stays positive at all sampled frequencies.

On the 608-panel hull, coarsening the lid or halving its depth changes
Wavebody damping by up to 3.43% or 5.10%, respectively, when normalized
by the fine-lid peak damping over 4.95–5.45 rad/s. Refining the combined
hull and lid changes the power curve by up to 3.02% of the fine-case
peak over the full sweep. Capytaine reports panel-resolution warnings
on the coarse meshes at the upper frequencies. The matched-mesh
agreement establishes solver consistency, with lid design and
discretization still contributing uncertainty in the high-frequency tail.

Run the comparison with the release example and pinned reference solver.

```sh
cargo build --locked --release --example frequency_sweep
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  uv run --python 3.12 --with capytaine==3.1.0 --with matplotlib==3.11.2 \
  examples/validate_cylinder_lid.py target/release/examples/frequency_sweep output
```

The script writes `cylinder-lid-validation.csv` with the complex heave
excitation and response, radiation coefficients, and absorbed power. The
figure `cylinder-lid-validation.png` shows the full power band and the
local effect of the lid on radiation damping.

The reference Wavebody sweep uses direct quadrature. Add `--tabulated` and
choose a separate output directory to compare the experimental
[tabulated wave kernel](sweep-performance.md) against the same Capytaine
cases. The CSV records which Wavebody path produced the results. In the
fine case, tabulation changed damping by at most 0.00041% and power by at
most 0.00010% using the same normalization against direct Wavebody.
The largest change across all four lidded cases was 0.0022% in damping
for the 0.02 m lid depth.
