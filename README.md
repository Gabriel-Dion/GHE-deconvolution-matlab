# TRT-Deconvolution
## Description
This repository presents an algorithm based in MATLAB (counterpart in python [here](https://github.com/Gabriel-Dion/GHE-deconvolution-python)) to perform a deconvolution of temperature signal at the outlet of Ground Heat exchanger (GHE) to recover a short-term transfer function.

The deconvolution methodology is an optimization-based approach that iterates on the values of nodes on the transfer function. To achieve that, a multi-objective function that aims to fit the reconstructed and experimental, as well as provide a smooth transfer function shape is minimized. The nodes of the transfer function are then interpolated to obtain a transfer function defined with constant time-steps. For more details on the algorithm, interested readers are refered to the scientific articles linked in this document.

## How to use the algorithm
To use the deconvolution algorithm, only the borehole outlet temperature and the heating power induced in the circulating fluid are required. Hence, the algorithm works with data from working ground source heat pump system, speciafically using the ground load and the GHE outlet temperature, and with data from a thermal response test.

## Conditions to have stable deconvolution
- Data must have constant time steps. It is the user's responsability to ensure that there is no gap in the data, or that they are filled/interpolated with appropriate values. The [pchip](https://www.mathworks.com/help/matlab/ref/pchip.html) interpolator is used within the algorithm, and is thus recommended to amend inconstant time steps.
- The algorithm works (in it's current form) with stationary data, meaning that the operating conditions (i.e., circulating flow rate) are maintained constant through time.
- The `DeconvFct.m` file contains the main functions used to perform deconvolution, there are optionnal inputs that can be changed to ensure correct results.

## Example provided
- `ExampleConvolution.m` presents a simple example of how to apply convolution in the spectral domain (Marcotte & Pasquier, 2008).
- `ExampleDeconvolution.m` provideds an example of how to apply deconvolution in stationary conditions (Dion & al. 2022).

## Reference for this work
Corresponding email of the author: gabriel.dion@polymtl.ca

Dion, G., Pasquier, P., & Marcotte, D. (2022). Deconvolution of experimental thermal response test data to recover short-term g-function. Geothermics, 100, 102302. https://doi.org/10.1016/j.geothermics.2021.102302

Marcotte, D., & Pasquier, P. (2008). Fast fluid and ground temperature computation for geothermal ground-loop heat exchanger systems. Geothermics, 37(6), 651–665. https://doi.org/10.1016/j.geothermics.2008.08.003
