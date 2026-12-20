# Physical-space Rayleigh quotient postprocessing for quasiperiodic Helmholtz problems

MATLAB functions for the four numerical examples in the paper. The projection method (PM) uses `Q = 2*N` samples per lifted coordinate. PM+RQ retains the PM Fourier coefficients and estimates the eigenvalue from the mass-weighted mean of the real parts of the physical-space pointwise Rayleigh quotients.

## Getting started

The repository contains only MATLAB functions and documentation. **Compute the results before plotting.** No precomputed tables, eigenvectors or figures are distributed. Keep the four example folders together. Example 2 reuses the rational-cell reference calculation from Example 1.

Open the repository root in MATLAB. For a quick numerical check with small matrices, run

```matlab
cd example1_accuracy
check_example1
cd ../example2_cost_memory
check_example2
cd ..
```

For all four examples and the ten figure panels, run

```matlab
plot_all_figures('compute')
```

This is a full computation. The reference integrations and larger 2D eigenproblems can take many hours. Each example saves its own results and exports PDF and PNG panels to its `figures/` directory. To redraw the panels after completing the calculations, run

```matlab
plot_all_figures
```

## Individual examples

Run the commands below from the corresponding example directory. Each link opens the instructions for that example.

| Figure | Example | Compute | Plot existing results |
| --- | --- | --- | --- |
| 1(a,b) | [Eigenvalue accuracy and window stability](example1_accuracy/README.md) | `run_example1` | `plot_example1` |
| 2(a,b) | [Time at matched accuracy and peak memory](example2_cost_memory/README.md) | `run_example2` | `plot_example2` |
| 3(a–d) | [Sensitivity to material phase](example3_phase/README.md) | `run_example3` | `plot_example3` |
| 4(a,b) | [Spectral branches and supercell bands](example4_spectral_branches/README.md) | `run_example4` | `plot_example4` |

Examples 1 and 4 also plot their results automatically. To display the window statistics, run `run_example1('summary')` in Example 1. For the optional peak-memory comparison, run `run_memory_study` in Example 2 after the timing study. This separate measurement launches fresh MATLAB processes on Windows and is excluded from the figure commands.

## Requirements and numerical interpretation

- The paper used MATLAB R2026a on a computer with 64 GB of RAM. Calculations and plotting use base MATLAB. Only the optional memory measurements require Windows and its .NET process counters.
- Each example keeps its MATLAB functions in a single directory. Use one example at a time, without adding the entire directory tree to the MATLAB path.
- The finite-window estimator is `real(sum(conj(u).*f))/sum(epsilon.*abs(u).^2)`. Physical sampling spacing and finite-difference step are independent. Some routines use equivalent Fourier sums to evaluate the estimator on large windows.
- Reference resolutions are empirical. Timings, peak memory and very small phase variations can depend on the computer and MATLAB release.
