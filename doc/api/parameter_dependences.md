# Parameter dependences

A parameter dependence replaces a constant model parameter by a function, either of the states ({cpp:class}`cadet::model::IParameterStateDependence`) or of other parameters ({cpp:class}`cadet::model::IParameterParameterDependence`).
An example of the latter is a dispersion coefficient that depends on the flow velocity.

## Dependence on states

```{doxygenclass} cadet::model::IParameterStateDependence
:members:
:undoc-members:
```

```{doxygenclass} cadet::model::ParameterStateDependenceBase
:members:
:protected-members:
```

## Dependence on other parameters

```{doxygenclass} cadet::model::IParameterParameterDependence
:members:
:undoc-members:
```

```{doxygenclass} cadet::model::ParameterParameterDependenceBase
:members:
:protected-members:
```
