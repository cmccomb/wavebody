# Fixed-mesh frequency sweeps

`FrequencySweep` computes the direct and reflected Rankine integrals once
for a wetted mesh. At each frequency, it evaluates the centroid wave
correction once per panel pair and uses one LU factorization for the six
radiation modes and optional diffraction solve. Caching uses two real
matrices, or `16 N²` bytes for `N` panels, beyond the working matrices.

The experimental tabulated path builds a 129×257 table from direct
quadrature once per process. Its coordinates are the dimensionless
summed depth and horizontal separation, both scaled by wavenumber. Cubic
interpolation covers summed depths from 0.002 to 16 and separations up
to 8. Direct quadrature covers points outside that range and the
shallow near-axis corner. Both paths evaluate the extracted logarithm
analytically. The table uses about 1 MiB.

## Benchmark

The benchmark uses a submerged ellipsoid and a surface-piercing cylinder,
with six rigid-body radiation modes and one incident-wave heading per
frequency. Both solvers use identical triangular meshes, fluid properties,
moment origin, and frequency grids. The cylinder grid ends at 4.8 rad/s,
below the estimated irregular frequency of 5.204 rad/s. See the
[cylinder validation](wec-validation.md) for results near that frequency.

```sh
cargo build --locked --release --example frequency_sweep
uv run --python 3.12 --with capytaine==3.1.0 --with threadpoolctl \
  examples/benchmark_sweep.py target/release/examples/frequency_sweep \
  --tabulated
```

Add `--points 24` to use a denser frequency grid and `--baseline` with
the path to a prior Wavebody release executable for a before-and-after
comparison. The script runs both solvers single-threaded and reports
median wall time after one warm-up. Capytaine is called through its
Python batch API in an already-started interpreter. Its timings include
mesh and problem setup and coefficient extraction. Wavebody runs as a
fresh process each time, so its timings include GDF input, CSV output
and parsing, and table construction for the tabulated path.

The reported coefficient differences scale moments and rotations by the
reference length and divide the maximum absolute difference by the maximum
reference magnitude over all frequencies and modes for each quantity. The
interpolation check compares against direct Wavebody quadrature on the
same mesh. These are sampled same-mesh comparisons.

### Apple M1 results

Release build, one thread, six frequencies and three measured runs per
configuration. The original Wavebody is commit `68056d7`. Times are
seconds per sweep.

| Geometry | Panels | Original Wavebody CLI | Direct sweep CLI | Tabulated sweep CLI | Capytaine 3.1 API |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ellipsoid | 512 | 7.315 | 2.373 | 0.614 | 0.694 |
| Cylinder | 608 | 8.096 | 2.808 | 1.185 | 0.770 |

The direct sweeps differed from the original by at most `3.2e-16` after
scaling. The largest scaled differences from interpolation were
`4.83e-6` on the ellipsoid and `1.02e-6` on the cylinder. Differences
between the direct sweeps and Capytaine reached 0.042%. The small timing
margin on the ellipsoid and the different interfaces make that run
insufficient to establish a general speed lead.

A 24-frequency run used the same frequency bands with two measured
sweeps per configuration.

| Geometry | Direct sweep CLI (s) | Tabulated sweep CLI (s) | Capytaine 3.1 API (s) | Max scaled interpolation difference |
| --- | ---: | ---: | ---: | ---: |
| Ellipsoid | 8.485 | 1.672 | 2.067 | `4.52e-6` |
| Cylinder | 12.562 | 3.347 | 2.782 | `8.40e-7` |

For the six-frequency CLI runs, macOS `/usr/bin/time -l` measured peak
resident memory of 10.48, 14.52, and 15.53 MiB for the original, direct,
and tabulated ellipsoid runs. The cylinder used 13.88, 19.69, and
20.61 MiB, respectively.
