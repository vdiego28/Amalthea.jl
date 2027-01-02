# Plotting.jl

Load `PyPlot` to enable the plotting extension. For a multimode result,
pass the distances in metres. Each distance selects the nearest saved
plane. For example, to compare six modes at two interior positions
in a 15 mm guide, use

```julia
using Amalthea, PyPlot
planes = [5e-3, 10e-3]
Plotting.time_1D(output, planes; modes=1:6)
Plotting.spec_1D(output, planes; modes=1:6)
```

Colour identifies the mode within a figure. Line style identifies the
distance. Omit `modes` to plot all modes, or pass `modes=:sum` for
summed power or spectral energy density. The time-domain sum requires
`y=:Pt`.

For mixtures, `Plotting.stats(output; species=(:Ar, :Kr))` labels
the first two density rows when the input gases were argon and
krypton in that order. Omit `species` for numbered labels. The
statistics have their own positions, which may be more closely
spaced than the saved fields.

```@autodocs
Modules = [Plotting]
```
