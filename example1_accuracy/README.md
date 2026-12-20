# Example 1. Eigenvalue accuracy and window stability

This example compares PM and physical-space real-part RQ estimates from the same Fourier field on four tracked branches. The material grid is `Q = 2*N` throughout.

## Compute and plot Figure 1

In this directory, run

```matlab
run_example1
run_example1('summary')
```

The first call builds any missing reference tables, solves both problems, evaluates the RQs on three translated windows, and exports both panels. The second reports the largest differences between windows and the finite-difference error bounds.

To run each dimension separately and then draw the figure, use

```matlab
run_example1('1d')
run_example1('2d')
plot_example1
```

| Panel | Quantity | File in `figures/` |
| --- | --- | --- |
| 1(a) | 1D maximum absolute reference difference, `N = 2:6` | `compact_example1_accuracy_1d.pdf` |
| 1(b) | 2D maximum absolute reference difference, `N = 2:5` | `compact_example1_accuracy_2d.pdf` |

Each panel also has a PNG version. `plot_example1` reads the two local accuracy tables and the reference summary. It performs no eigensolves. To check the FFT mass action and direct versus Gram evaluation without computing the references, run `check_example1`.

## Reference calculation

On the first run, the code constructs the periodic approximants, solves for their gap edges by Prüfer-angle shooting, and checks the extrapolation under integration refinement. The last two approximants also test predictions from a shorter sequence. This calculation can be expensive. Subsequent runs reuse the reference tables under `computed/reference/`.

To repeat the initial calculation and run the refinement checks explicitly, use

```matlab
run_example1('reference_initial')
run_example1('reference')
```

The refinement also uses per-cell checkpoints in `generated/reference_validation/`. Start from a clean copy for a completely fresh calculation after changing model parameters. The shaded region and open markers show differences below the empirical reference resolution of `1e-8`. Differences at this scale do not establish an accuracy ranking.

## Model and output

The 1D coefficient is `epsilon(r) = 2 + exp(0.5*cos(sqrt(2)*r) + 1.3*cos(sqrt(5)*r))`. The 2D coefficient is the sum of two copies in orthogonally rotated coordinates. The four selected product branches inherit the corresponding 1D reference values.

The initial Fourier modes are identified by Bragg-pair weights and continued toward smaller truncations by mass-weighted overlap. The full 4D generalized eigenproblem at `N = 5` has dimension 10,000 and requires substantial memory.

Physical midpoint spacings are `0.01` in 1D and `1/64` in rotated 2D coordinates. The finite-difference step is selected from a fourth-derivative bound. The Gram formulas evaluate finite-window sums without building the full physical grid.

The local `computed/` directory contains the accuracy tables and window values and summaries for both dimensions. Additional checks, window histories and field coefficients are written to `generated/`.
