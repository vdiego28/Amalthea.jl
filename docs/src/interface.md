# The simple interface

Use `prop_capillary` for a gas-filled capillary and `prop_gnlse` for
the generalised nonlinear Schrödinger equation. For capillary plasma
with PPT or ADK, use the carrier-resolved field (`envelope=false`).
For an envelope calculation, leave plasma off.

With the default in-memory output, `output["z"]` lists the saved
positions in metres. The last dimension of `output["Eω"]` indexes
these positions. A multimode simulation also has a mode dimension
between frequency and position. To examine the solver's internal
steps, use `output["stats"]["z"]` with the default statistics enabled.

```@autodocs
Modules = [Interface]
```
## Pulse types for input to `prop_capillary`
```@autodocs
Modules = [Pulses]
```
