(flux-reconstruction-methods)=
# Flux reconstruction methods

## Group /input/model/unit_XXX/discretization

`DISC_TYPE`

: Grid the bulk is discretized on. Optional, defaults to $\texttt{EQUIDISTANT}$.
  $\texttt{USER_DEFINED}$ takes the faces from `GRID_FACES`.
  $\texttt{EQUIVOLUME}$ asks for cells of equal volume, which for a cylinder, whose cross section
  area is constant, is the equidistant grid; for every other geometry it is reported as a missing
  feature. Any other value is rejected with an error.

  :::{note}
  Every direction that is discretized states its grid this way: a particle in its own group, see
  {ref}`particle-model-config`, and a column with a two dimensional bulk
  (`SPATIAL_RESOLUTION_BULK` $= \texttt{2D}$) with the direction as a prefix, `AXIAL_DISC_TYPE`
  and `RADIAL_DISC_TYPE`.
  :::

  ```{list-table}

  * - **Type:** string
    - **Range:** $\{\texttt{EQUIDISTANT}, \texttt{EQUIVOLUME}, \texttt{USER_DEFINED} \}$
    - **Length:** 1
  ```

`GRID_FACES`

: Faces of the cells the bulk is divided into, required when $\texttt{DISC_TYPE} = \texttt{USER_DEFINED}$.
  They are given in the normalized interval $[0, 1]$, so that they say how the column is divided
  without repeating how far it reaches: $0$ is its start and $1$ its end, and for a cylinder
  annulus $0$ is the inner and $1$ the outer radius. The values are expected in ascending order,
  with $0$ the first and $1$ the last entry.

  :::{note}
  - For a column with a two dimensional bulk (`SPATIAL_RESOLUTION_BULK` $= \texttt{2D}$), this parameter is called `AXIAL_GRID_FACES` to distinguish it from the radial direction.
  - A user defined grid is available for the finite volume discretization. The elements of a DG discretization are of equal extent.
  - Large ratios of adjacent cells sizes **may** reduce reconstruction accuracy. Recommendation $r = \max(\Delta x_{i+1}/\Delta x_i, \Delta x_i/\Delta x_{i+1}) < 3$.
  - Avoid large ratios $\Delta x_{\max} / \Delta x_{\min}$, which **might** cause stiff ODE systems and thus slow, unstable time integration.
  :::

  ```{list-table}

  * - **Type:** double
    - **Range:** $[0, 1]$
    - **Length:** $NCOL + 1$
  ```

## Group /input/model/unit_XXX/discretization/weno - RECONSTRUCTION = WENO

`BOUNDARY_MODEL`

: Boundary model type:
  0\. Lower WENO order (stable)
  1\. Zero weights (unstable for small $D_{\mathrm{ax}}$)
  2\. Zero weights for $p \neq 0$ (less stable)

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{0, 1, 2\}$
    - **Length:** 1
  ```

`WENO_EPS`

: WENO $\varepsilon$, a small regularization parameter added to the nonlinear weight denominator to prevent division by zero and improve numerical condition for small smoothness indicators.
  A default value $1e-10$ often works well.

  ```{list-table}

  * - **Type:** double
    - **Range:** $>0$
    - **Length:** 1
  ```

`WENO_ORDER`

: WENO order, also called WENO $k$:

  1. Standard upwind scheme (order 1)
  2. WENO 2 (order 3, 2nd order at boundaries)
  3. WENO 3 (order 5, 2nd order at boundaries)

  ```{list-table}

  * - **Type:** int
    - **Range:** $\{1, 2, 3\}$
    - **Length:** 1
  ```

## Group /input/model/unit_XXX/discretization/koren - RECONSTRUCTION = KOREN

The Koren scheme implemented in CADET intrinsically uses a van Leer flux limiter and has a theoretical convergence order between 1 and 2 depending on the smoothness of the solution.

`KOREN_EPS`

: Sets $\varepsilon$ in the van Leer flux limiter, a small numerical parameter added to the slope-ratio denominator to prevent division by zero and improve numerical condition when gradients are very small.
  A default value $1e-10$ often works well.

  ```{list-table}

  * - **Type:** double
    - **Range:** $> 0$
    - **Length:** 1
  ```
