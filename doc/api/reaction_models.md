# Reaction models

A dynamic reaction model adds reaction terms to one phase: the liquid (bulk or pore liquid), the solid, or across liquid and solid.
Every reaction model implements {cpp:class}`cadet::model::IDynamicReactionModel`; most derive from {cpp:class}`cadet::model::DynamicReactionModelBase`, which handles the common parameter configuration.
Unit operations and particle models hold their reaction models in a {cpp:struct}`cadet::model::ReactionSystem`, which groups them by phase.

## Interface

```{doxygenclass} cadet::model::IDynamicReactionModel
:members:
:undoc-members:
```

## Base class

```{doxygenclass} cadet::model::DynamicReactionModelBase
:members:
:protected-members:
```

## Reaction system

```{doxygenstruct} cadet::model::ReactionSystem
:members:
```
