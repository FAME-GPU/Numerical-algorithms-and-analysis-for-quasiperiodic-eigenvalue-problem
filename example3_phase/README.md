# Example 3. Sensitivity to material phase

This example compares the variation of the PM and PM+RQ eigenvalue estimates as the material phase changes. Each estimate uses the same PM field at a given phase. The phase range measures sensitivity to the phase, independently of absolute spectral accuracy.

## Compute and plot Figure 3

In this directory, run

```matlab
run_example3
plot_example3
```

For separate 1D and 2D calculations, run the following commands in sequence.

```matlab
run_example3(1)
run_example3(2)
plot_example3
```

The calculation writes tables to `results/` and restart files to `checkpoints/`. Rerunning an interrupted calculation with unchanged parameters reuses complete range-study checkpoints. The dense 1D scan is recomputed by `run_example3(1)`. Run one calculation at a time in each copy of this directory.

To plot on a different machine, copy the complete `results/` directory beside `plot_example3.m` and run `plot_example3`. Only a restart requires the checkpoints.

| Panel | Quantity | Output in `figures/` |
| --- | --- | --- |
| 3(a) | 1D B1 upper branch at `N = 7`, change from zero phase | `compact_example3_phase_scan_1d.pdf` |
| 3(b) | 2D branch B at `N = 6`, change from zero phase | `compact_example3_phase_scan_2d.pdf` |
| 3(c) | Maximum range over four 1D branches for `N = 2:8` | `compact_example3_phase_spread_1d.pdf` |
| 3(d) | Maximum range over two 2D branches for `N = 2:6` | `compact_example3_phase_spread_2d.pdf` |

Each panel also has a PNG version. The phase range is the difference between the largest and smallest sampled eigenvalues on a branch. The dashed gray lines combine estimates of numerical evaluation errors and algebraic residuals. They do not certify the spectral error.

## Models and branch selection

The 1D coefficient is `epsilon(r) = 2 + exp(0.5*cos(sqrt(2)*r) + 1.3*cos(sqrt(5)*r + phi))`. The B1 and B2 branches use `k = [0; 0.5]` and `k = [0.5; 0]`, respectively.

The 2D coefficient is the product of two copies of the 1D coefficient in the rotated coordinates of Example 1. Both branches use `k = [0; 0.5; 0; 0.5]`. At zero phase and `N = 2` the code forms the sum and difference of the two resonant Fourier modes. Their tensor products initialize branches A and B in the full 4D eigenproblem. The computed eigenfield is unrestricted. No saved starting vectors are needed.

At larger truncations the code continues the branches by mass-weighted overlap. For each phase it uses the translated zero-phase mode as a starting direction and checks the residual and overlap before saving a result.

## Parameters and outputs

- `phase_remote_config.m` sets the Fourier resolutions, phase counts and numerical tolerances. The PM material grid uses `Q = 2*N`.
- `phase_data.csv` contains the 37 phases per branch and the separate closure point at `2*pi`. The closure point has `Included = 0` and is excluded from the ranges.
- `phase_scan_1d_N7.csv` contains the denser 161-phase B1 upper scan and its closure point.
- The physical window half-width is `L = 131072` in 1D. The rotated 2D window has half-widths `L` and `1.25*L`. The sample spacing is `0.02` and the FD step is `1e-7`. Equivalent Fourier sums evaluate the RQs without constructing the full physical grid.
