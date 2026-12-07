(reaction-models)=
# Reaction models

Reaction models describe the (net) fluxes $f_{\mathrm{react}}(c)$ of a
reaction mechanism.

In this kind of mechanism, the fluxes are typically defined as a function of the concentration of the components involved in the reaction and the reaction parameters.

In CADET, reaction models are defined for each phase of a unit operation separately, i.e., for the liquid phase and solid phase.
For more information on the interface specification, see {ref}`ffreaction`.

CADET features the following reaction model types:

- {ref}`mass-action-law-model`
- {ref}`michaelis-menten-kinetics-model`

It is possible to combine reaction models within the same phase.

## Cross phase reaction models

If a reaction is defined between a liquid phase and a solid phase, the net fluxes of the reaction are defined
as a function of the concentrations in the respective phases, and the reaction is called a cross phase reaction.

CADET features the following cross phase reaction types:

- {ref}`mass-action-law-model-cross-phase`

Further details on the interface specification are provided in {ref}`the corresponding section <ffreaction>`.

## Application examples

Historically, a chromatography system is modeled as a reaction system without considering any transport phenomenon. We also introduce some reaction-based models that can be solved in CADET:

- {ref}`thomas-model`
- {ref}`rate-constant-distribution-theory`

More specialized models are also implemented:

> - {doc}`activated_sludge_model`

(rapid-equilibrium-reactions)=
## Reactions in rapid equilibrium

A reaction that is much faster than the surrounding transport can be treated as being in rapid equilibrium (quasi-stationary) by setting the corresponding entry of `IS_KINETIC` to $0$, see {ref}`ffreactioniskinetic`.
Its net flux $\varphi_j$ is then no longer integrated in time; instead it becomes an unknown that is fixed by the vanishing rate condition $\varphi_j(c) = 0$.

Since the unknown fluxes have to be eliminated from the mass balances, the equations of the participating components are reformulated in terms of *conserved moieties*.
Let $S$ be the stoichiometric matrix of the phase, so that its reaction source term reads $S \varphi(c)$, and let $S_{\mathrm{re}}$ collect the columns of $S$ that belong to the rapid-equilibrium reactions.
The rows of the conservation matrix $M$ span the left null space of $S_{\mathrm{re}}$, that is, $M S_{\mathrm{re}} = 0$, so multiplying the phase equation by $M$ removes the unknown fluxes.
The mass balances of the participating components are thereby replaced by

$$
\begin{aligned}
    M \frac{\partial c}{\partial t} &= M \left[ \mathcal{T}(c) + S_{\mathrm{kin}} \varphi_{\mathrm{kin}}(c) \right], \\
    0 &= \varphi_j(c) \qquad \text{for every rapid-equilibrium reaction } j,
\end{aligned}
$$

where $\mathcal{T}$ denotes the transport terms of the hosting phase and the index $\mathrm{kin}$ refers to the remaining kinetic reactions.
Components that participate in no rapid-equilibrium reaction keep their original equation, as their rows of $M$ are unit vectors.
Boundary conditions of the hosting phase are multiplied by $M$ as well.

The reformulated system is a DAE, so the initial values have to satisfy the algebraic conditions $\varphi_j(c) = 0$.
Consistent initialization enforces this by solving these conditions while preserving the conserved moieties $M c$ of the given initial values.
The initial state used by the simulation therefore generally differs from the configured `INIT_C` or `INIT_CP`.

The rapid-equilibrium reactions of a phase must be linearly independent; redundant ones are rejected during configuration.

(dependence-on-external-function-react)=
## Dependence on external function

A reaction model may depend on an external function or profile $T\colon \left[ 0, T_{\mathrm{end}}\right] \times [0, L] \to \mathbb{R}$, where $L$ denotes the physical length of the unit operation, or $T\colon \left[0, T_{\mathrm{end}}\right] \to \mathbb{R}$ if the unit operation model has no axial length.
By using an external profile, it is possible to account for effects that are not directly modeled in CADET (e.g., temperature).
The dependence of each parameter is modeled by a polynomial of third degree.
For example, the forward rate constant $k_{\mathrm{fwd}}$ is really given by

$$
\begin{aligned}
    k_{\mathrm{fwd}}(T) &= k_{\mathrm{fwd},3} T^3 + k_{\mathrm{fwd},2} T^2 + k_{\mathrm{fwd},1} T + k_{\mathrm{fwd},0}.
\end{aligned}
$$

While $k_{\mathrm{fwd},0}$ is set by the original parameter `XXX_KFWD` of the file format (`XXX` being a placeholder for the reaction model), the parameters $k_{\mathrm{fwd},3}$, $k_{\mathrm{fwd},2}$, and $k_{\mathrm{fwd},1}$ are given by `XXX_KFWD_TTT`, `XXX_KFWD_TT`, and `XXX_KFWD_T`, respectively.
The identifier of the externally dependent reaction model is constructed from the original identifier by prepending `EXT_` (e.g., `MASS_ACTION_LAW` is changed into `EXT_MASS_ACTION_LAW`).
This pattern applies to all parameters and supporting reaction models.
Note that the parameter units have to be adapted to the unit of the external profile by dividing with an appropriate power.

Each parameter of the externally dependent reaction model can depend on a different external source.
The 0-based indices of the external source for each parameter is given in the dataset `EXTFUN`.
By assigning only one index to `EXTFUN`, all parameters use the same source.
The ordering of the parameters in `EXTFUN` is given by the ordering in the file format specification.

For the configuration of external function dependence and more information on the model parameters to be defined in the CADET file format, see section {ref}`ffreaction`.

```{toctree}
:hidden:
:glob:

*
```

