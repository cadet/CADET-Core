(axial-flow-column-2d-config)=
# Axial Flow Column 2D

## Group /input/model/unit_XXX - UNIT_TYPE - COLUMN

`UNIT_TYPE`

: Specifies the type of unit operation model

  ```{list-table}

  * - **Type:** string
    - **Range:** $\texttt{COLUMN}$
    - **Length:** 1
  ```

`SPATIAL_RESOLUTION_BULK`

: Spatial resolution of the bulk phase. Required here, since the column defaults to
  $\texttt{1D}$, see {ref}`axial-flow-column-1d-config`.

  ```{list-table}

  * - **Type:** string
    - **Range:** $\texttt{2D}$
    - **Length:** 1
  ```

`GEOMETRY`

: Column geometry. A two dimensional bulk is resolved on a cylinder alone, but the field is
  stated so that every column carries the same geometry description.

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

: Cross section area of the column, from which the column radius $R = \sqrt{A / \pi}$ and, together with the volumetric flow rate of the network connection, the interstitial velocity follow.

  **Unit:** $\mathrm{m}^{2}$

  ```{list-table}

  * - **Type:** double
    - **Range:** $>0$
    - **Length:** 1
  ```

`BED_LENGTH`

: Column length / height

  **Unit:** $\mathrm{m}$

  ```{list-table}

  * - **Type:** double
    - **Range:** $> 0$
    - **Length:** 1
  ```

`COL_POROSITY`

: Column porosity, either constant (length is 1) or for each radial zone (length is $\texttt{RADIAL_NELEM}$).
  In case of a spatially inhomogeneous setting, the $\texttt{SENS_PARTYPE}$ field is used for indexing the radial zone when specifying parameter sensitivities.

  A column without particles (`NPARTYPE` $= 0$) has no packing for the bulk liquid to flow
  around: the field may then be left out, and the only value it may take is $1.0$. A radially
  varying porosity therefore needs a particle type, which may be an inert one whose
  `FILM_DIFFUSION` is zero. The same holds for `TOTAL_POROSITY`, which the two dimensional
  column does not read but refuses where it contradicts a column without particles.

  ```{list-table}

  * - **Type:** double
    - **Range:** $(0,1]$
    - **Length:** $1 / \texttt{RADIAL_NELEM}$
  ```

`NPARTYPE`

: Number of particle types. A value of $0$ means that no particles are present.

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 0$
    - **Length:** 1
  ```

`PAR_TYPE_VOLFRAC`

: Volume fractions of the particle types. The volume fractions can be set homogeneous or individually along both axes. For each cell, the volume fractions have to sum to 1.
  In case of a spatially inhomogeneous setting, the $\texttt{SENS_SECTION}$ field is used for indexing the axial cell and the $\texttt{SENS_REACTION}$ field is used for indexing the radial cell when specifying parameter sensitivities. This field is optional in case of only one particle type.

  ```{list-table}

  * - **Type:** double
    - **Range:** $[0,1]$
    - **Length:** see $\texttt{PAR_TYPE_VOLFRAC_MULTIPLEX}$
  ```

`PAR_TYPE_VOLFRAC_MULTIPLEX`

: Multiplexing mode of $\texttt{PAR_TYPE_VOLFRAC}$. Determines whether $\texttt{PAR_TYPE_VOLFRAC}$ is treated as radial- and/or section-independent.
  This field is optional. When left out, multiplexing behavior is inferred from the length of $\texttt{PAR_TYPE_VOLFRAC}$, except when two modes share that length, for instance when $\texttt{AXIAL_NCOL} = \texttt{RADIAL_NELEM} > 1$, where this field is required. Valid modes are:

  0. Radial-independent, axial-independent; length of $\texttt{PAR_TYPE_VOLFRAC}$ is $\texttt{NPARTYPE}$
  1. Radial-dependent, axial-independent; length of $\texttt{PAR_TYPE_VOLFRAC}$ is $\texttt{RADIAL_NELEM} \cdot \texttt{NPARTYPE}$; ordering is radial-major
  2. Axial-dependent; length of $\texttt{PAR_TYPE_VOLFRAC}$ is $\texttt{AXIAL_NCOL} \cdot \texttt{NPARTYPE}$; ordering is axial-major
  3. Radial-dependent, axial-dependent; length of $\texttt{PAR_TYPE_VOLFRAC}$ is $\texttt{AXIAL_NCOL} \cdot \texttt{RADIAL_NELEM} \cdot \texttt{NPARTYPE}$; ordering is axial-radial-major

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{0, \dots, 3 \}$
    - **Length:** 1
  ```

`FLOW_DIRECTION`

: Direction the flow runs in, independently of the volumetric flow rate of the connection, which
  is a magnitude and must not be negative. $1$ is the default direction, in which the fluid enters
  at $x = 0$ and leaves at $x = \texttt{BED_LENGTH}$; $-1$ swaps the two ends. Radial zones may
  run in opposite directions, see Section {ref}`muopgrmflow2d`. In case of a spatially
  inhomogeneous setting, the $\texttt{SENS_PARTYPE}$ field is used for indexing the radial zone.

  $\texttt{SPATIAL_METHOD} = \texttt{DG}$ runs forward flow only: its inlet boundary condition sits
  at $x = 0$ whichever way the flow runs, so $-1$ is refused there and available with
  $\texttt{SPATIAL_METHOD} = \texttt{FV}$.

  Either one block of values for all sections or one block per section is taken; an array that
  covers only some of the sections is refused.

  The interstitial velocity itself is not an input: it follows from the volumetric flow rate of
  the network connection and the flow through area of the radial zone.

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{-1,1\}$
    - **Length:** 1, $\texttt{RADIAL_NELEM}$, or $\texttt{RADIAL_NELEM} \cdot \texttt{NSEC}$ (section-major)
  ```

`COL_DISPERSION_AXIAL`

: Axial dispersion coefficient

  **Unit:** $\mathrm{m}_{\mathrm{IV}}^{2}\,\mathrm{s}^{-1}$

  ```{list-table}

  * - **Type:** double
    - **Range:** $\geq 0$
    - **Length:** see $\texttt{COL_DISPERSION_AXIAL_MULTIPLEX}$
  ```

`COL_DISPERSION_AXIAL_MULTIPLEX`

: Multiplexing mode of $\texttt{COL_DISPERSION_AXIAL}$. Determines whether $\texttt{COL_DISPERSION_AXIAL}$ is treated as component-, radial-, and/or section-independent. This field is optional. When left out, multiplexing behavior is inferred from the length of $\texttt{COL_DISPERSION_AXIAL}$, except when two modes share that length, for instance when $\texttt{NSEC} = \texttt{NCOMP} > 1$, where this field is required. Valid modes are:

  0. Component-independent, radial-independent, section-independent; length of $\texttt{COL_DISPERSION_AXIAL}$ is 1
  1. Component-independent, radial-dependent, section-independent; length of $\texttt{COL_DISPERSION_AXIAL}$ is $\texttt{RADIAL_NELEM}$
  2. Component-dependent, radial-independent, section-independent; length of $\texttt{COL_DISPERSION_AXIAL}$ is $\texttt{NCOMP}$
  3. Component-dependent, radial-dependent, section-independent; length of $\texttt{COL_DISPERSION_AXIAL}$ is $\texttt{NCOMP} \cdot \texttt{RADIAL_NELEM}$; ordering is radial-major
  4. Component-independent, radial-independent, section-dependent; length of $\texttt{COL_DISPERSION_AXIAL}$ is $\texttt{NSEC}$
  5. Component-independent, radial-dependent, section-dependent; length of $\texttt{COL_DISPERSION_AXIAL}$ is $\texttt{RADIAL_NELEM} \cdot \texttt{NSEC}$; ordering is section-major
  6. Component-dependent, radial-independent, section-dependent; length of $\texttt{COL_DISPERSION_AXIAL}$ is $\texttt{NCOMP} \cdot \texttt{NSEC}$; ordering is section-major
  7. Component-dependent, radial-dependent, section-dependent; length of $\texttt{COL_DISPERSION_AXIAL}$ is $\texttt{NCOMP} \cdot \texttt{RADIAL_NELEM} \cdot \texttt{NSEC}$; ordering is section-radial-major

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{0, \dots, 7 \}$
    - **Length:** 1
  ```

`COL_DISPERSION_RADIAL`

: Radial dispersion coefficient. In case of a spatially inhomogeneous setting, the $\texttt{SENS_PARTYPE}$ field is used for indexing the radial zone when specifying parameter sensitivities.

  **Unit:** $\mathrm{m}_{\mathrm{IV}}^{2}\,\mathrm{s}^{-1}$

  ```{list-table}

  * - **Type:** double
    - **Range:** $\geq 0$
    - **Length:** see $\texttt{COL_DISPERSION_RADIAL_MULTIPLEX}$
  ```

`COL_DISPERSION_RADIAL_MULTIPLEX`

: Multiplexing mode of $\texttt{COL_DISPERSION_RADIAL}$. Determines whether $\texttt{COL_DISPERSION_RADIAL}$ is treated as component-, radial-, and/or section-independent. This field is optional. When left out, multiplexing behavior is inferred from the length of $\texttt{COL_DISPERSION_RADIAL}$, except when two modes share that length, for instance when $\texttt{NSEC} = \texttt{NCOMP} > 1$, where this field is required. Valid modes are:

  0. Component-independent, radial-independent, section-independent; length of $\texttt{COL_DISPERSION_RADIAL}$ is 1
  1. Component-independent, radial-dependent, section-independent; length of $\texttt{COL_DISPERSION_RADIAL}$ is $\texttt{RADIAL_NELEM}$
  2. Component-dependent, radial-independent, section-independent; length of $\texttt{COL_DISPERSION_RADIAL}$ is $\texttt{NCOMP}$
  3. Component-dependent, radial-dependent, section-independent; length of $\texttt{COL_DISPERSION_RADIAL}$ is $\texttt{NCOMP} \cdot \texttt{RADIAL_NELEM}$; ordering is radial-major
  4. Component-independent, radial-independent, section-dependent; length of $\texttt{COL_DISPERSION_RADIAL}$ is $\texttt{NSEC}$
  5. Component-independent, radial-dependent, section-dependent; length of $\texttt{COL_DISPERSION_RADIAL}$ is $\texttt{RADIAL_NELEM} \cdot \texttt{NSEC}$; ordering is section-major
  6. Component-dependent, radial-independent, section-dependent; length of $\texttt{COL_DISPERSION_RADIAL}$ is $\texttt{NCOMP} \cdot \texttt{NSEC}$; ordering is section-major
  7. Component-dependent, radial-dependent, section-dependent; length of $\texttt{COL_DISPERSION_RADIAL}$ is $\texttt{NCOMP} \cdot \texttt{RADIAL_NELEM} \cdot \texttt{NSEC}$; ordering is section-radial-major

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{0, \dots, 7 \}$
    - **Length:** 1
  ```

`INIT_C`

: Initial concentrations for each component in all radial zones of the bulk mobile phase (length $\texttt{NCOMP}$), or for each component in each radial zone (length $\texttt{NCOMP} \cdot \texttt{RADIAL_NELEM}$, ordering radial-major)

  **Unit:** $\mathrm{mol}\,\mathrm{m}_{\mathrm{IV}}^{-3}$

  ```{list-table}

  * - **Type:** double
    - **Range:** $\geq 0$
    - **Length:** $\texttt{NCOMP} / \texttt{NCOMP} \cdot \texttt{RADIAL_NELEM}$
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

`AXIAL_DISC_TYPE`

: Grid the bulk is discretized on axially, stated the way every discretized direction states it, see {ref}`flux-reconstruction-methods`. Optional, defaults to $\texttt{EQUIDISTANT}$.
  Axially the column is a cylinder, whose cross section area is constant, so $\texttt{EQUIVOLUME}$ asks for that same grid.
  $\texttt{USER_DEFINED}$ takes the faces from `AXIAL_GRID_FACES` and is available for the FV discretization; for DG it is reported as a missing feature.

  ```{list-table}

  * - **Type:** string
    - **Range:** $\{\texttt{EQUIDISTANT}, \texttt{EQUIVOLUME}, \texttt{USER_DEFINED} \}$
    - **Length:** 1
  ```

`AXIAL_GRID_FACES`

: Axial cell boundaries, required when $\texttt{AXIAL_DISC_TYPE} = \texttt{USER_DEFINED}$, FV only.
  They are given in the normalized interval $[0, 1]$, so that they say how the column is divided without repeating how far it reaches: $0$ is the inlet and $1$ is $\texttt{BED_LENGTH}$.
  The values are expected in ascending order, with $0$ the first and $1$ the last entry, and the WENO35 reconstruction needs at least five of them.

  ```{list-table}

  * - **Type:** double
    - **Range:** $[0, 1]$
    - **Length:** $\texttt{AXIAL_NCOL} + 1$
  ```

`RADIAL_DISC_TYPE`

: Grid the bulk is discretized on radially, stated the way every discretized direction states it, see {ref}`flux-reconstruction-methods`. Optional, defaults to $\texttt{EQUIDISTANT}$.
  $\texttt{USER_DEFINED}$ takes the faces from `RADIAL_GRID_FACES`.

  ```{list-table}

  * - **Type:** string
    - **Range:** $\{\texttt{EQUIDISTANT}, \texttt{EQUIVOLUME}, \texttt{USER_DEFINED} \}$
    - **Length:** 1
  ```

`RADIAL_GRID_FACES`

: Radial compartment boundaries, required when $\texttt{RADIAL_DISC_TYPE} = \texttt{USER_DEFINED}$.
  They are given in the normalized interval $[0, 1]$, so that they say how the radius is divided without repeating how far it reaches: $0$ is the center and $1$ the column radius $\sqrt{\texttt{CROSS_SECTION_AREA} / \pi}$.
  The values are expected in ascending order, with $0$ the first and $1$ the last entry.

  ```{list-table}

  * - **Type:** double
    - **Range:** $[0, 1]$
    - **Length:** $\texttt{RADIAL_NELEM} + 1$
  ```

## Discontinuous Galerkin

`AXIAL_POLYDEG`

: DG polynomial degree for axial discretization. Optional, defaults to 4 and $N^z_d \in \{3, 4, 5\}$ is recommended.
  The total number of axial discrete points is given by (`AXIAL_POLYDEG` + 1 ) * `AXIAL_NELEM`

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 1$
    - **Length:** 1
  ```

`AXIAL_NELEM`

: Number of axial column discretization DG elements. Optional and inferred from `AXIAL_NCOL` if left out. The total number of axial discrete points is given by (`AXIAL_POLYDEG` + 1 ) * `AXIAL_NELEM`

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 1$
    - **Length:** 1
  ```

`RADIAL_POLYDEG`

: DG polynomial degree for radial discretization. Optional, defaults to 4 and $N^r_d \in \{3, 4, 5\}$ is recommended, and should generally be the same as the axial degree.
  The total number of radial discrete points is given by (`RADIAL_POLYDEG` + 1 ) * `RADIAL_NELEM`

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 1$
    - **Length:** 1
  ```

`RADIAL_NELEM`

: Number of radial column discretization DG elements.
  Optional and inferred from `RADIAL_NCOL` if left out.
  The total number of radial discrete points is given by (`RADIAL_POLYDEG` + 1 ) * `RADIAL_NELEM`.

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 1$
    - **Length:** 1
  ```

`LINEAR_SOLVER`

: Specifies the linear solver variant used to factorize the semidiscretized system. Optional, defaults to `SparseLU`. For more information on these solvers, we refer to the [Eigen documentation](https://eigen.tuxfamily.org/)

  ```{list-table}

  * - **Type:** string
    - **Range:** $\{\texttt{SparseLU}, \texttt{SparseQR}, ..., \texttt{BiCGSTAB}\}$
    - **Length:** 1
  ```

  For further information on discretization parameters, see also {ref}`non-consistency-solver-parameters`.

## Finite Volumes

`AXIAL_NCOL`

: Number of axial column discretization cells

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 1$
    - **Length:** 1
  ```

`RADIAL_NCOL`

: Number of radial column discretization cells.
  Replaces the `RADIAL_NELEM` field in the length specification of parameters.

  ```{list-table}

  * - **Type:** int
    - **Range:** $\geq 1$
    - **Length:** 1
  ```

`LINEAR_SOLVER_BULK`

: Linear solver used for the sparse column bulk block. This field is optional, the best available method is selected (i.e., sparse direct solver if possible). Valid values are:

  - $\texttt{DENSE}$ Converts the sparse matrix into a banded matrix and uses regular LAPACK. Slow and memory intensive, but always available.
  - $\texttt{UMFPACK}$ Uses the UMFPACK sparse direct solver (LU decomposition) from SuiteSparse. Fast, but has to be enabled when compiling and requires UMFPACK library.
  - $\texttt{SUPERLU}$ Uses the SuperLU sparse direct solver (LU decomposition). Fast, but has to be enabled when compiling and requires SuperLU library.

  ```{list-table}

  * - **Type:** string
    - **Range:** $\{\texttt{DENSE},\texttt{UMFPACK},\texttt{SUPERLU}\}$
    - **Length:** 1
  ```

`RECONSTRUCTION`

: Type of reconstruction method for fluxes

  ```{list-table}

  * - **Type:** string
    - **Range:** $\texttt{WENO, KOREN}$
    - **Length:** 1
  ```

  For further information on discretization parameters for reconstruction methods (including `AXIAL_GRID_FACES` for non-equidistant axial grid spacing), see also {ref}`flux-reconstruction-methods` (FV specific).

The following FV discretization parameters configure the GMRES solver of the unit operation's own
arrow-head Schur complement and are required for the FV discretization. They are independent of the
identically named fields in {ref}`ffmodelsolver`, which size the GMRES of the network.

`GS_TYPE`

: Type of Gram-Schmidt orthogonalization, see IDAS guide Section 4.5.7.3, p. 41f. A value of 0 enables classical Gram-Schmidt, a value of 1 uses modified Gram-Schmidt.

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{0, 1\}$
    - **Length:** 1
  ```

`MAX_KRYLOV`

: Defines the size of the Krylov subspace in the iterative linear GMRES solver (0: $\texttt{MAX_KRYLOV} = \texttt{NCOL} \cdot \texttt{RADIAL_NCOL} \cdot \texttt{NCOMP} \cdot \texttt{NPARTYPE}$)

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{0, \dots, \texttt{NCOL} \cdot \texttt{RADIAL_NCOL} \cdot \texttt{NCOMP} \cdot \texttt{NPARTYPE} \}$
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

For further discretization parameters, see also {ref}`flux-reconstruction-methods`, and {ref}`non-consistency-solver-parameters`.
