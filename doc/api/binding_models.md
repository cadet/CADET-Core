# Binding models

A binding model describes the exchange between the mobile and the stationary phase in a particle or bulk volume.
Every binding model implements {cpp:class}`cadet::model::IBindingModel`; most derive from {cpp:class}`cadet::model::BindingModelBase`, which handles the common configuration.

## Interface

```{doxygenclass} cadet::model::IBindingModel
:members:
:undoc-members:
```

## Base class

```{doxygenclass} cadet::model::BindingModelBase
:members:
:protected-members:
```
