# Unit operations

A unit operation contributes its states and residual equations to the model system, which the time integrator solves as one DAE.
Every unit operation implements {cpp:class}`cadet::IUnitOperation`; most derive from {cpp:class}`cadet::model::UnitOperationBase`, which handles the parameter configuration.
Column models delegate the transport of their bulk liquid to a convection-dispersion operator and their particle phases to {doc}`particle_models`, one per particle type.

The steps for adding a unit operation are described in {ref}`model-expansion`.

## Interface

```{doxygenclass} cadet::IUnitOperation
:members:
:undoc-members:
```

## Base class

```{doxygenclass} cadet::model::UnitOperationBase
:members:
:protected-members:
```

## Bulk transport operators

A convection-dispersion operator combines the transport model of the bulk liquid (axial, radial or frustum flow) with its spatial discretization (finite volumes or discontinuous Galerkin).
The one-dimensional operators share the following interface.

```{doxygenclass} cadet::model::parts::IConvectionDispersionOperatorBase1D
:members:
:undoc-members:
```
