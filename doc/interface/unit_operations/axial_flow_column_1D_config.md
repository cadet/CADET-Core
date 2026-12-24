(axial-flow-column-1d-config)=
# Axial Flow Column 1D

## Group /input/model/unit_XXX - UNIT_TYPE - COLUMN

`UNIT_TYPE`

: Specifies the type of unit operation model. The three model names are shorthands for a one
  dimensional $\texttt{COLUMN}$ that additionally check that every particle type matches the
  particle model the name stands for, see {ref}`particle-model-config`.

  ```{list-table}

  * - **Type:** string
    - **Range:** $\texttt{COLUMN}$, $\texttt{GENERAL_RATE_MODEL}$, $\texttt{LUMPED_RATE_MODEL_WITH_PORES}$, $\texttt{LUMPED_RATE_MODEL_WITHOUT_PORES}$
    - **Length:** 1
  ```

`SPATIAL_RESOLUTION_BULK`

: Spatial resolution of the bulk phase. Optional, defaults to $\texttt{1D}$, and only read for
  $\texttt{UNIT_TYPE} = \texttt{COLUMN}$: the three model names are one dimensional.
  $\texttt{0D}$ selects a well mixed vessel of constant volume, see {ref}`cstr-config`, and
  $\texttt{2D}$ a column that is also resolved in the radial direction, see
  {ref}`axial-flow-column-2d-config`. $\texttt{3D}$ is not implemented.

  ```{list-table}

  * - **Type:** string
    - **Range:** $\texttt{0D}$, $\texttt{1D}$, $\texttt{2D}$
    - **Length:** 1
  ```

`GEOMETRY`

: Column geometry

  ```{list-table}

  * - **Type:** string
    - **Range:** $\texttt{CYLINDER}$
    - **Length:** 1
  ```

`NCOMP`

: Number of chemical components in the chromatographic medium

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 1$
    - **Length:** 1
  ```

`CROSS_SECTION_AREA`

: Cross section area of the column, see Section {ref}`muopgrmflow`

  **Unit:** $\mathrm{m}^{2}$

  ```{list-table}

  * - **Type:** double
    - **Range:** $>0$
    - **Length:** 1
  ```

`BED_LENGTH`

: Column length

  **Unit:** $\mathrm{m}$

  ```{list-table}

  * - **Type:** double
    - **Range:** $> 0$
    - **Length:** 1
  ```

`FLOW_DIRECTION`

: Direction the flow runs in, independently of the volumetric flow rate of the connection, which
  is a magnitude and must not be negative. $1$ is the default direction, in which the fluid enters
  at $x = 0$ and leaves at $x = \texttt{BED_LENGTH}$; $-1$ swaps the two ends.

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{-1,1\}$
    - **Length:** 1 or NSEC
  ```

`COL_POROSITY`

: Column porosity of the interstitial volume, either as a single value for the whole column or
  as one value per DG node.
  Used only if model is not a Lumped Rate Model without Pores, in which case `TOTAL_POROSITY` is used instead.

  The second form describes a packing density that varies along the flow path and is available
  for every geometry, see {ref}`muopgrmvaryingporosity`.
  The values are given in the ordering of the bulk solution, i.e. element by element from the
  column inlet at $x = 0$ to $x = \texttt{BED_LENGTH}$, with the nodes of each
  element in ascending order, exactly as `CROSS_SECTIONAL_AREA_AT_NODES`; the two entries that
  share an element interface node must be equal.
  CADET-Core multiplies the profile with the geometric cross section area of the chosen geometry
  itself, so no further field has to be adjusted.
  It requires `SPATIAL_METHOD` $= \texttt{DG}$ and `USE_COLLOCATION_DG` $= 0$,
  since the collocation operator bakes a constant coefficient into its operators.

  A column without particles (`NPARTYPE` $= 0$) has no packing for the bulk liquid to flow
  around: the field may then be left out, and the only value it may take is $1.0$, a single one.
  A shape along the flow path is a statement about the geometry there and belongs into
  `CROSS_SECTIONAL_AREA_AT_NODES` of $\texttt{GEOMETRY} = \texttt{USER_DEFINED}$, see
  {ref}`smoothly-varying-column-1d-config`.

  ```{list-table}

  * - **Type:** double
    - **Range:** $(0,1]$
    - **Length:** $1$ or $(\texttt{POLYDEG} + 1) \cdot \texttt{NELEM}$
  ```

`TOTAL_POROSITY`

: Total porosity including the porosity of the particles, either as a single value for the whole
  column or as one value per DG node.
  Only applicable for the Lumped Rate Model without pores, i.e. when `NPARTYPE = 1` **AND** `particle_type_000\HAS_FILM_DIFFUSION = 0`

  The second form describes a packing density that varies along the flow path and is available
  for every geometry under the same conditions as a nodal `COL_POROSITY` above, see
  {ref}`muopgrmvaryingporosity`.
  The solid phase source is evaluated at the discrete points, i.e. by collocation of the element
  integral that weights it with the solid cross section area, which is exact whenever the
  porosity is constant on an element.

  A column without particles (`NPARTYPE` $= 0$) holds nothing but bulk liquid: the field may
  then be left out, and the only value it may take is $1.0$, a single one.

  ```{list-table}

  * - **Type:** double
    - **Range:** $(0,1]$
    - **Length:** $1$ or $(\texttt{POLYDEG} + 1) \cdot \texttt{NELEM}$
  ```

`FLOW_AREA_QUADRATURE_POLYDEG`

: Polynomial degree the flow through area $w(x) = \varepsilon_c(x) A(x)$ is integrated
  exactly with when the element integrals are evaluated by Gauss quadrature, i.e. for
  `GEOMETRY` $= \texttt{USER_DEFINED}$ and for an axially varying porosity on any
  geometry, see {ref}`muopgrmvaryingporosity`. Optional; defaults to `POLYDEG`, which
  integrates the nodal interpolant of $w$ exactly and is all the transport operator can
  profit from.
  The bulk side operator of the film transfer term is integrated with the same rule but carries
  an additional factor $1 / \varepsilon_c(x)$, which is not a polynomial, so the rule is not
  exact there. For a smooth porosity profile the default already reaches that integral to round-off,
  so raising the degree is an escape hatch for a profile that is hard to integrate rather than a
  knob that routinely pays off.
  Ignored by the analytic geometries with a constant porosity, which integrate their weight in
  closed form.

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq \texttt{POLYDEG}$
    - **Length:** 1
  ```

`NPARTYPE`

: Number of particle types. A value of $0$ means that no particles are present.

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 0$
    - **Length:** 1
  ```

`PAR_TYPE_VOLFRAC`

: Volume fractions of the particle types. The volume fractions can be set for all axial cells together or for each individual axial cell. For each cell, the volume fractions have to sum to $1$. In case of a spatially inhomogeneous setting, the data is expected in cell-major ordering and the $\texttt{SENS_SECTION}$ field is used for indexing the axial cell when specifying parameter sensitivities. This field is optional in case of only one particle type.

  ```{list-table}

  * - **Type:** double
    - **Range:** $[0,1]$
    - **Length:** $\texttt{NPARTYPE} / \texttt{NCOL} \cdot \texttt{NPARTYPE}$
  ```

`COL_DISPERSION`

: Axial dispersion coefficient

  **Unit:** $\mathrm{m}_{\mathrm{IV}}^{2}\,\mathrm{s}^{-1}$

  ```{list-table}

  * - **Type:** double
    - **Range:** $\geq 0$
    - **Length:** see $\texttt{COL_DISPERSION_MULTIPLEX}$
  ```

`COL_DISPERSION_MULTIPLEX`

: Multiplexing mode of $\texttt{COL_DISPERSION}$. Determines whether $\texttt{COL_DISPERSION}$ is treated as component- and/or section-independent. This field is optional. When left out, multiplexing behavior is inferred from the length of $\texttt{COL_DISPERSION}$, except when $\texttt{NSEC} = \texttt{NCOMP} > 1$, where the length cannot tell mode 1 from mode 2 and this field is required. With $\texttt{NCOMP} = 1$, modes 0 and 1 hold the same value, as do modes 2 and 3, and the component-independent mode is inferred. Valid modes are:

  0. Component-independent, section-independent; length of $\texttt{COL_DISPERSION}$ is $1$
  1. Component-dependent, section-independent; length of $\texttt{COL_DISPERSION}$ is $\texttt{NCOMP}$
  2. Component-independent, section-dependent; length of $\texttt{COL_DISPERSION}$ is $\texttt{NSEC}$
  3. Component-dependent, section-dependent; length of $\texttt{COL_DISPERSION}$ is $\texttt{NCOMP} \cdot \texttt{NSEC}$; ordering is section-major

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{0, \dots, 3 \}$
    - **Length:** 1
  ```

`INIT_C`

: Initial concentrations for each component in the bulk mobile phase

  **Unit:** $\mathrm{mol}\,\mathrm{m}_{\mathrm{IV}}^{-3}$

  ```{list-table}

  * - **Type:** double
    - **Range:** $\geq 0$
    - **Length:** $\texttt{NCOMP}$
  ```

`INIT_STATE`

: Full state vector for initialization (optional, $\texttt{INIT_C}$, $\texttt{INIT_CP}$, and $\texttt{INIT_CS}$ will be ignored; if length is $2\texttt{NDOF}$, then the second half is used for time derivatives).
  The ordering of the state vector is defined in {ref}`unitoperationstateordering`.

  **Unit:** $various$

  ```{list-table}

  * - **Type:** double
    - **Range:** $\mathbb{R}$
    - **Length:** $\texttt{NDOF} / 2\texttt{NDOF}$
  ```

`NREAC_LIQUID`

: Number of liquid phase reaction models (optional, only if liquid reactions are present).

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 0$
    - **Length:** 1
  ```

## Group /input/model/unit_XXX/liquid_reaction_YYY

Each reaction is specified in another subgroup `liquid_reaction_YYY`, see {ref}`ffreaction`.

## Group /input/model/unit_XXX/particle_type_XXX

Each particle type is specified in another subgroup `particle_type_XXX`, see {ref}`particle-model-config`.

## Group /input/model/unit_XXX/discretization - UNIT_TYPE - COLUMN

`USE_ANALYTIC_JACOBIAN`

: Determines whether analytically computed Jacobian matrix (faster) is used (value is 1) instead of Jacobians generated by algorithmic differentiation (slower, value is 0)

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{0, 1\}$
    - **Length:** 1
  ```

`LINEAR_SOLVER`

: Specifies the linear solver used to factorize the semidiscretized system.
  Optional, defaults to `Band` where the Jacobian is a band matrix and a block elimination strategy is applied to the particle coupling.
  Any other value selects a global sparse solver from the Eigen library instead; for those we recommend `SparseLU` and refer to the [Eigen documentation](https://eigen.tuxfamily.org/) for more details.

  ```{list-table}

  * - **Type:** string
    - **Range:** $\{\texttt{Band}, \texttt{SparseLU}, \texttt{SparseQR}, ..., \texttt{BiCGSTAB}\}$
    - **Length:** 1
  ```

## Spatial discretization - Numerical Methods

CADET offers two spatial discretization methods: Finite Volumes (FV) and Discontinuous Galerkin (DG). Each method has its own set of input fields.
While both methods approximate the same solution to the same underlying model, they may differ in terms of computational performance.
With our currently implemented variants of FV and DG, FV perform better for solutions with steep gradients or discontinuities, while DG can be much faster for rather smooth solutions.
For the same number of discrete points, DG will generally be slower but often more accurate.

For further information on the choice of discretization methods and their parameters, see {ref}`spatial-discretization-methods`.

`SPATIAL_METHOD`

: Spatial discretization method

  ```{list-table}

  * - **Type:** string
    - **Range:** $\{\texttt{FV}, \texttt{DG}\}$
    - **Length:** 1
  ```

## Discontinuous Galerkin

`POLYDEG`

: DG polynomial degree. Optional, defaults to 4 and $N_d \in \{3, 4, 5\}$ is recommended. The total number of axial discrete points is given by (`POLYDEG` + 1 ) * `NELEM`

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 1$
    - **Length:** 1
  ```

`NELEM`

: Number of axial column discretization DG elements. The total number of axial discrete points is given by (`POLYDEG` + 1 ) * `NELEM`

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 1$
    - **Length:** 1
  ```

`NCOL`

: Number of axial discrete points. Optional and ignored if `NELEM` is defined. Otherwise, used to calculate `NELEM` = $\lfloor$ `NCOL` / (`POLYDEG` + 1 ) $\rfloor$

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 1$
    - **Length:** 1
  ```

`USE_COLLOCATION_DG`

: Specifies whether the collocation DG variant should be used. Optional, only available for axial cylinder columns, defaults to 1.

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{0, 1\}$
    - **Length:** 1
  ```

When using the DG method, we generally recommend specifying `USE_MODIFIED_NEWTON = 1` in {ref}`ffsolvertime`, i.e. to use the modified Newton method to solve the linear system within the time integrator.
For further information on discretization parameters, see also {ref}`non-consistency-solver-parameters`.

## Finite Volumes

`NCOL`

: Number of axial column discretization points, i.e. FV cells

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 1$
    - **Length:** 1
  ```

`RECONSTRUCTION`

: Type of reconstruction method for fluxes

  ```{list-table}

  * - **Type:** string
    - **Range:** $\texttt{WENO, KOREN}$
    - **Length:** 1
  ```

  For further information on discretization parameters for reconstruction methods, see also {ref}`flux-reconstruction-methods` (FV specific).

The following FV discretization parameters configure the GMRES solver of the unit operation's own
arrow-head Schur complement. They are required if particles with film diffusion are present **and**
`FV_ARROW_HEAD_OPTIMIZATION` $= 1$, which is the default for an FV bulk with FV particles.
With `FV_ARROW_HEAD_OPTIMIZATION` $= 0$ the unit is solved by a global sparse solver that
does not read them. They are independent of the identically named fields in
{ref}`ffmodelsolver`, which size the GMRES of the network.

`GS_TYPE`

: Type of Gram-Schmidt orthogonalization, see IDAS guide Section 4.5.7.3, p. 41f. A value of $0$ enables classical Gram-Schmidt, a value of 1 uses modified Gram-Schmidt.

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{0, 1\}$
    - **Length:** 1
  ```

`MAX_KRYLOV`

: Defines the size of the Krylov subspace in the iterative linear GMRES solver (0: $\texttt{MAX_KRYLOV} = \texttt{NCOL} \cdot \texttt{NCOMP} \cdot \texttt{NPARTYPE}$)

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{0, \dots, \texttt{NCOL} \cdot \texttt{NCOMP} \cdot \texttt{NPARTYPE} \}$
    - **Length:** 1
  ```

`MAX_RESTARTS`

: Maximum number of restarts in the GMRES algorithm. If lack of memory is not an issue, better use a larger Krylov space than restarts.

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 0$
    - **Length:** 1
  ```

`SCHUR_SAFETY`

: Schur safety factor; Influences the tradeoff between linear iterations and nonlinear error control; see IDAS guide Section 2.1 and 5.

  ```{list-table}

  * - **Type:** double
    - **Range:** $\geq 0$
    - **Length:** 1
  ```

`FV_ARROW_HEAD_OPTIMIZATION`

: Optional, specifies whether an optimized Jacobian block structure is exploited by a customized linear solver module for improved computational efficiency.
  Prohibits mix of particle types and mix of FV, DG discretizations for bulk and particles.

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{0,1\}$
    - **Length:** 1
  ```

`FIX_ZERO_SURFACE_DIFFUSION`

: Determines whether the surface diffusion parameters $\texttt{SURFACE_DIFFUSION}$ are fixed if the parameters are zero. If the parameters are fixed to zero ($\texttt{FIX_ZERO_SURFACE_DIFFUSION} = 1$, $\texttt{SURFACE_DIFFUSION} = 0$), the parameters must not become non-zero during this or subsequent simulation runs. The internal data structures are optimized for a more efficient simulation. This field is optional and defaults to $0$ (optimization disabled in favor of flexibility).

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{0, 1\}$
    - **Length:** 1
  ```

For further information on discretization parameters, see also {ref}`flux-reconstruction-methods` (FV specific), and {ref}`non-consistency-solver-parameters`.
