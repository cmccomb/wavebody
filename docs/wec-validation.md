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
