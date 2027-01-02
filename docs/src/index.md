# Amalthea.jl Documentation

[Amalthea.jl](https://github.com/vdiego28/Amalthea.jl) simulates
nonlinear optical pulse propagation in waveguides and free space.
It builds on [Luna.jl](https://github.com/LupoLab/Luna.jl) and adds a
native Rust solver. The default installation runs on the CPU.

## Run a simulation

1. Follow [Installation and configuration](installation.md) to install
   Julia and Amalthea, build from source or enable optional CUDA support.
   For a standalone Python environment, see [Julia-free Python](python_native.md).
2. Try the [quickstart](https://github.com/vdiego28/Amalthea.jl#quickstart)
   and use [the simple interface](interface.md) to choose the pulse,
   propagation geometry and nonlinear responses.
3. Inspect the [saved fields](modules/Output.md),
   [process spectra and pulses](modules/Processing.md) or
   [plot the results](modules/Plotting.md).
   Use [parameter scans](scans.md) to vary the inputs across runs.

## Choose a physical model

The [numerical model](model/model.md) describes the propagation equation.
Read about [modal decompositions](model/modal_decompositions.md) to choose
between a mode average and a spatial projection. See
[nonlinear responses](model/nonlinear_responses.md) and [input noise](model/noise.md)
for the physical assumptions behind the calculation.
