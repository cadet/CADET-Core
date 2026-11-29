# Simulation

A program that embeds CADET-Core builds a model system with {cpp:class}`cadet::IModelBuilder`, configures it from a {cpp:class}`cadet::IParameterProvider` and runs it with {cpp:class}`cadet::ISimulator`.
The model system ({cpp:class}`cadet::IModelSystem`) connects the unit operations and assembles their equations into one DAE.
A {cpp:class}`cadet::ISolutionRecorder` receives the solution while the simulator integrates.

## Simulator

```{doxygenclass} cadet::ISimulator
:members:
:undoc-members:
```

## Model builder

```{doxygenclass} cadet::IModelBuilder
:members:
:undoc-members:
```

## Model system

```{doxygenclass} cadet::IModelSystem
:members:
:undoc-members:
```

## Parameter provider

```{doxygenclass} cadet::IParameterProvider
:members:
:undoc-members:
```

## Solution recorder

```{doxygenclass} cadet::ISolutionRecorder
:members:
:undoc-members:
```
