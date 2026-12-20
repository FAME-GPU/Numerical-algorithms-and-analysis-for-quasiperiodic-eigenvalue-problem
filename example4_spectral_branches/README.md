# Example 4. Spectral branches and periodic supercell bands

Figure 4 compares periodically repeated supercell bands in gray with the frequencies `sqrt(lambda_RQ)` obtained from the reconstructed fields in blue. The supercell overlay provides a qualitative comparison.

## Compute and plot Figure 4

In this directory, run

```matlab
run_example4
```

The function computes and plots both panels. To run each dimension separately and redraw the results, use

```matlab
run_example4(1)
run_example4(2)
plot_example4
```

| Panel | Model | File in `figures/` |
| --- | --- | --- |
| 4(a) | 1D quasiperiodic medium with a 2D embedding | `compact_example4_bands_1d.pdf` |
| 4(b) | 2D quasiperiodic medium with a 4D embedding | `compact_example4_bands_2d.pdf` |

PNG versions are also generated. The calculation writes to `computed/1D/` and `computed/2D/`. Within each directory, `results/` contains `bands.csv`, `supercell.csv`, `summary.csv` and `bands.mat`. Restart files and reconstruction checks are in `diagnostics/`. Rerun the same command to resume an interrupted calculation. Use a fresh output directory if you change the model.

## Parameters

The model definitions are in `example4_config_1d.m` and `example4_config_2d.m`.

| Parameter | 1D | 2D |
| --- | --- | --- |
| Fourier truncation `N` | 20 | 8 |
| Material samples per lifted coordinate | 40 | 16 |
| Quasiperiodic path points / eigenpairs | 200 / 30 | 500 / 20 |
| Supercell grid | 4000 | 60 by 60 |
| Supercell path points / eigenpairs | 100 / 80 | 30 / 500 |
| Physical RQ points | 4000 on `[0.01,40]` | 100 by 100 on `[-1.98,0]^2` |
| FD step | 0.01 | 0.02 |

`e4_solve` uses the FFT mass action and a reciprocal generalized eigensolve, handling the zero mode at Gamma explicitly. `e4_physical` evaluates the centered FD symbol and the real part of the weighted quotient. Negative estimates remain signed in the tables and have no real plotted frequency.

The full 2D reconstruction basis alone requires about 10.5 GB before temporary arrays. The paper calculations used 64 GB of RAM.
