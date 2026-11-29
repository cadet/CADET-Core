# Particle models

A particle model describes the pore liquid and the solid phase of one particle type and hosts its binding and reaction models.
Column models and the stirred tank hold one {cpp:class}`cadet::model::IParticleModel` per particle type.
The transport inside the particle is delegated to a particle diffusion operator, which combines the diffusion model with its spatial discretization.

## Interface

```{doxygenclass} cadet::model::IParticleModel
:members:
:undoc-members:
```

## Particle diffusion operators

```{doxygenclass} cadet::model::parts::ParticleDiffusionOperatorBase
:members:
```
