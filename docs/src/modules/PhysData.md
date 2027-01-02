# PhysData.jl

Use `PhysData.register_material!("materials.toml")` to load one or
more materials into the current Julia session. Each table name becomes
the symbol used to look up that material. The following synthetic
glass has a constant refractive index of 1.5.

```toml
[FileGlass]
type = "glass"
B = [1.25]
C = [0.0]
n2 = 1.4e-20
```

The equivalent Julia registration is

```julia
using Amalthea
glass = (type=:glass, B=[1.25], C=[0.0], n2=1.4e-20)
PhysData.register_material!(:FileGlass, glass)
```

Gas tables use `type = "gas"` by default. Use
`ionisation_potential_eV` in the file for the ionisation potential
in electronvolts and `quantum_numbers` for the integer array.

```@autodocs
Modules = [PhysData]
```
