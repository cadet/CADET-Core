# API reference

The reference is generated from the documentation comments in the C++ source code.
Each page introduces one part of CADET-Core and documents the interfaces through which it is used or extended.

A simulation is assembled as a hierarchy of models.
The model system connects unit operations; a unit operation transports its bulk liquid and can host particles; a particle transports its pore liquid and hosts binding:

- {doc}`api/simulation`: simulator and model system
  - {doc}`api/unit_operations`: bulk transport operators
    - {doc}`api/particle_models`: particle diffusion operators
      - {doc}`api/binding_models`

{doc}`api/reaction_models` attach to unit operations (bulk liquid) and to particles (pore liquid, solid, and across both).
{doc}`api/exchange_models` couple the channels of the multichannel transport model, and {doc}`api/parameter_dependences` let a model parameter depend on states or on other parameters.
{doc}`api/c_api` gives programs in other languages access to the simulator.

```{toctree}
:hidden:
:maxdepth: 1

api/simulation
api/c_api
api/unit_operations
api/particle_models
api/binding_models
api/reaction_models
api/exchange_models
api/parameter_dependences
```
