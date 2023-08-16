# TRT-Deconvolution

## Description

MATLAB algorithm to performs a deconvolution of thermal response test (TRT) data to recover a short-term transfer function defined at the outlet of the ground heat exchanger (GHE).

The deconvolution methodology is an optimization-based approach that sets the values of nodes on the transfer function by minimizing a multi-objective function. The nodes of the transfer function are then interpolated to obtain a transfer function defined with constant time-steps. For more information, interested readers are refered to the scientific articles in the following section. The corresponding email of the author is: gabriel.dion@polymtl.ca.

## How to use the algorithm

To use the deconvolution algorithm, only the borehole outlet temperature and the heating power induced in the circulating fluid are required. The algorithm works with data that have constant time steps. It is the user's responsability to ensure that there is no gap in the data, or that they are filled with appropriate values.

The example provided in `Main_Deconv_TRT.m` show appropriate usage of the `DeconvFct.m` script.

## Reference for this work

Dion, G., Pasquier, P., & Marcotte, D. (2022). Deconvolution of experimental thermal response test data to recover short-term g-function. Geothermics, 100, 102302. https://doi.org/10.1016/j.geothermics.2021.102302
