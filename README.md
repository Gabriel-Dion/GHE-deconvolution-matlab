# TRT-Deconvolution

## Description

This algorithm, based on MATLAB and PYTHON performs a deconvolution of thermal response test (TRT) data to recover a short-term transfer function. The algorithm works on single or double U-loop ground heat exchanger (GHE) or on standing column well. It is also validated against various types of heating power profile.

The deconvolution methodology is an optimization-based approach that sets the values of nodes on the transfer function by minimizing a multi-objective function. The nodes of the transfer function are then interpolated to obtain a full time scale transfer function. For more information, interested readers are refered to the scientific articles in the following section. The corresponding email of the author is: gabriel.dion@polymtl.ca.

## Reference for this work

Dion, G., Pasquier, P., & Marcotte, D. (2022). Deconvolution of experimental thermal response test data to recover short-term g-function. Geothermics, 100, 102302. https://doi.org/10.1016/j.geothermics.2021.102302

@article{dion_deconvolution_2022,
	title = {Deconvolution of experimental thermal response test data to recover short-term g-function},
	volume = {100},
	issn = {0375-6505},
	url = {https://www.sciencedirect.com/science/article/pii/S0375650521002583},
	doi = {https://doi.org/10.1016/j.geothermics.2021.102302},
	journal = {Geothermics},
	author = {Dion, Gabriel and Pasquier, Philippe and Marcotte, Denis},
	year = {2022},
	keywords = {Ground heat exchanger, Short-term -function, Temperature response deconvolution, Thermal Response Test},
	pages = {102302},
}
