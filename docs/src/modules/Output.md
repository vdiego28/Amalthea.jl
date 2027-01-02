# Output.jl

For a writable `HDF5Output`, the dataset path includes the selected
group and the optional `meta` prefix. For example, to record a pressure
under `meta/fill` and later correct that value, use

```julia
output("pressure_bar", 1.0; meta=true, group="fill")
output("pressure_bar", 1.5; meta=true, group="fill", force=true)
```

An existing dataset triggers a warning by default. For a dictionary
with any duplicate dataset the entire write is skipped. With
`force=true`, the specified datasets can change type or shape while
other members of the group remain intact. A dataset cannot replace a
group. `Utils.save_dict_h5` raises an error on a duplicate by default.
Its `rmold=true` option replaces the whole file.

```@autodocs
Modules = [Output]
```
