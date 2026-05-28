# Source Code for "A Novel Computational and Analytical Framework for 2D Quasiperiodic Helmholtz Eigenvalue Problems via the Projection Method"

This repository contains the MATLAB implementation for the paper
"A Novel Computational and Analytical Framework for 2D Quasiperiodic Helmholtz Eigenvalue Problems via the Projection Method".

The code is designed to help readers reproduce the numerical experiments and figures presented in the manuscript, including quasiperiodic coefficient visualization, projected eigenfunction reconstruction, pointwise Rayleigh quotient validation, smoothing treatment for discontinuous media, and comparison between supercell bands and projected spectral branches.

## Requirements

    Software: MATLAB.
    Recommended version: MATLAB R2024a or later.
    Dependencies: No external commercial toolboxes are required.

## Directory Structure and Paper Correspondence

The repository is organized to map directly to the numerical experiments and figures in the manuscript.

### Main MATLAB Scripts

The following scripts are located in the main code directory and correspond to the figures in the paper.

Figure 1: Visualization of the 1D-to-2D quasiperiodic coefficient generation
    Visualization_of_1Dto2D_coef.m
        Generates the two-dimensional periodic coefficient on the torus and its projection onto the one-dimensional physical space.
        This script reproduces the visualization of the 2D periodic coefficient and the corresponding projected 1D quasiperiodic medium shown in Figure 1.

Figure 2(a) and Figure 3(a): 1D-to-2D reconstructed eigenfunction and pointwise Rayleigh quotients
    Local_ratio_1Dto2D.m
        Solves the 1D-to-2D embedded Helmholtz eigenvalue problem using the projected Fourier-pseudospectral method.
        Reconstructs the projected 1D eigenfunction in the physical domain.
        Computes the pointwise Rayleigh quotients and their weighted expectation for the reconstructed eigenfunction.
        This script reproduces Figure 2(a) and Figure 3(a).

Figure 2(b), Figure 2(c), and Figure 3(b): 2D-to-4D reconstructed eigenfunction and pointwise Rayleigh quotients
    Local_ratio_2Dto4D.m
        Solves the 2D-to-4D embedded Helmholtz eigenvalue problem using the projected Fourier-pseudospectral method.
        Reconstructs the projected 2D eigenfunction in the physical domain.
        Computes the pointwise Rayleigh quotients and their weighted expectation on the two-dimensional physical sampling grid.
        This script reproduces Figure 2(b), Figure 2(c), and Figure 3(b).

Figure 4: Visualization of discontinuous quasiperiodic media
    Visualization_of_2Dto4D_disc.m
        Visualizes the discontinuous quasiperiodic coefficient generated from a four-dimensional periodic embedded coefficient.
        Produces representative 3D slices of the 4D periodic coefficient and the projected 2D quasiperiodic medium.
        This script reproduces Figure 4.

Figure 5(a): Shell-wise RMS Fourier amplitude
    Shell_wise_RMS.m
        Computes the shell-wise root-mean-square Fourier amplitudes of smooth, discontinuous, and smoothed embedded coefficients.
        This script is used to illustrate the Fourier decay behavior of the coefficients and to show the effect of smoothing on high-frequency Fourier modes.
        This script reproduces Figure 5(a).

Figure 5(b): Pointwise Rayleigh quotient validation under different smoothing widths
    Ratio_with_smoothing_width.m
        Solves the projected eigenvalue problems for smoothed discontinuous media with different smoothing widths.
        Reconstructs the corresponding low-dimensional eigenfunctions and evaluates them against the original discontinuous low-dimensional operator.
        Computes the projected eigenvalues, the weighted expectations of pointwise Rayleigh quotients, and the weighted standard deviations.
        This script reproduces Figure 5(b).

Figure 6(a): Band comparison for the 1D-to-2D projected problem
    Fractal_1Dto2D.m
        Computes the projected spectral branches for the 1D quasiperiodic Helmholtz eigenvalue problem.
        Compares the projected spectral branches with folded bands obtained from rational supercell approximants.
        This script reproduces Figure 6(a).

Figure 6(b): Band comparison for the 2D-to-4D projected problem
    Fractal_2Dto4D.m
        Computes the projected spectral branches for the 2D quasiperiodic Helmholtz eigenvalue problem.
        Compares the projected spectral branches with folded bands obtained from rational supercell approximants.
        This script reproduces Figure 6(b).

## Description of Numerical Experiments

The numerical experiments in the manuscript are organized as follows.

### Example 1: Quasiperiodic structure of reconstructed eigenfunctions

This example demonstrates how periodic embedded eigenfunctions are projected back to the original physical domain and become quasiperiodic functions. The corresponding scripts are:

    Visualization_of_1Dto2D_coef.m
    Local_ratio_1Dto2D.m
    Local_ratio_2Dto4D.m

### Example 2: Validation of the pointwise Rayleigh quotient estimator

This example validates the proposed pointwise Rayleigh quotient estimator. The reconstructed low-dimensional eigenfunctions are substituted into the original finite-difference validation operators, and the weighted expectations of the pointwise Rayleigh quotients are compared with the projected eigenvalues. The corresponding scripts are:

    Local_ratio_1Dto2D.m
    Local_ratio_2Dto4D.m

### Example 3: Smoothing and validation for discontinuous quasiperiodic media

This example investigates the role of smoothing for discontinuous quasiperiodic coefficients. The Fourier decay of the coefficient is analyzed through shell-wise RMS amplitudes, and the reconstructed eigenfunctions are evaluated using the original discontinuous low-dimensional operator. The corresponding scripts are:

    Visualization_of_2Dto4D_disc.m
    Shell_wise_RMS.m
    Ratio_with_smoothing_width.m

### Example 4: Band folding and projected spectral branches

This example compares supercell band structures with projected spectral branches. The purpose is to show that the projected spectral method provides a direct reconstruction of quasiperiodic spectral branches and avoids the dense repeated band folding caused by finite periodic supercell approximants. The corresponding scripts are:

    Fractal_1Dto2D.m
    Fractal_2Dto4D.m

## How to Run

1. Open MATLAB and navigate to the root directory of this repository.

2. Add the root directory and all subfolders to the MATLAB path. This can be done by running:

       addpath(genpath(pwd));

3. Run the MATLAB scripts corresponding to the figures you want to reproduce. For example:

       Visualization_of_1Dto2D_coef
       Local_ratio_1Dto2D
       Local_ratio_2Dto4D
       Visualization_of_2Dto4D_disc
       Shell_wise_RMS
       Ratio_with_smoothing_width
       Fractal_1Dto2D
       Fractal_2Dto4D

4. The scripts will generate the corresponding figures used in the manuscript.

## Notes

1. Some scripts, especially those involving the 2D-to-4D projected spectral problem and band-structure computation, may require relatively large memory and longer running time due to the high-dimensional Fourier discretization.

2. The pointwise Rayleigh quotient validation uses a large number of physical sampling points to stabilize the weighted expectation. Therefore, the corresponding scripts may take longer to run than simple visualization scripts.

3. The supercell band calculations in Figure 6 are used only for comparison. The proposed projected spectral method should not be interpreted as a conventional band-unfolding procedure; it directly reconstructs quasiperiodic spectral branches from the higher-dimensional embedded eigenpairs and pointwise Rayleigh quotient estimators.

4. Numerical parameters such as the Fourier truncation number, the Bloch wave vector, the physical sampling mesh size, and the smoothing width can be modified in the corresponding scripts.

## Citation

If you use this code, please cite the associated manuscript:

"A Novel Computational and Analytical Framework for 2D Quasiperiodic Helmholtz Eigenvalue Problems via the Projection Method"