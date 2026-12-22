.. include:: ../global.txt

.. _sec-hydrology-semi-implicit:

Semi-implicit time stepping in the "routing" subglacial hydrology model
=======================================================================

This note documents the mathematics and the implementation of the semi-implicit time
stepping scheme used by the "routing" subglacial hydrology model when
:config:`hydrology.routing.implicit.enabled` is set. See
:ref:`sec-hydrology-routing-implicit` for the user's point of view and
:cite:`BuelervanPelt2015` for the model and the notation.

.. contents::
   :local:

Motivation
----------

The "routing" model solves

.. math::
   :label: eq-hsi-model

   \diff{W}{t} + \diff{\Wtill}{t} + \Div \bq &= \frac{m}{\rho_w},

   \bq &= -K\, W\, \nabla \psi,

   \psi &= P_o + \rho_w g\, (b + W)

for the thickness `W` of the layer of transportable water. Here `\Wtill` is the amount of
water stored in till, `m / \rho_w` is the total water input rate, `K` is the (nonlinear)
conductivity, `P_o` is the overburden pressure and `b` is the elevation of the bottom
surface of the ice.

The explicit (forward Euler) scheme of :cite:`BuelervanPelt2015` is stable only if the
length `\dt` of a sub-step satisfies

.. math::
   :label: eq-hsi-explicit-limits

   \dt &\le \dt_{\text{CFL}} = \frac{0.95}{2} \left( \frac{\max |u|}{\dx} + \frac{\max |v|}{\dy} \right)^{-1},

   \dt &\le \dt_{D} = \frac{1}{4} \left[ \max(D) \left( \frac{1}{\dx^2} + \frac{1}{\dy^2} \right) \right]^{-1}

(equations 50 and 51 in :cite:`BuelervanPelt2015`; `u`, `v`, and `D` are defined below).
The second restriction scales with the *square* of the grid spacing. On fine grids, and
wherever water ponds (large `W` means large `D`), the model takes dozens of sub-steps per
"ice dynamics" time step and the hydrology model becomes a significant part of the total
cost of a run.

The scheme described here removes both restrictions at the cost of one linear solve per
sub-step.

Splitting the flux
------------------

Let

.. math::
   :label: eq-hsi-potential

   R = P_o + \rho_w g\, b

be the part of the hydraulic potential `\psi` that does not depend on `W`, so that `\psi =
R + \rho_w g\, W`. Then the flux in :eq:`eq-hsi-model` is the sum of an advective and a
diffusive part:

.. math::
   :label: eq-hsi-flux-split

   \bq &= \mathbf{V}\, W - D\, \nabla W,

   \mathbf{V} &= (u, v) = - K\, \nabla R,

   D &= \rho_w g\, K\, W,

   K &= k\, W^{\alpha - 1}\, |\nabla R|^{\beta - 2}.

Note that the conductivity `K` uses `|\nabla R|` and not `|\nabla \psi|`
:cite:`BuelervanPelt2015`. In the "routing" model the water pressure is equal to the
overburden pressure and the ice geometry is fixed during a hydrology update, so `\nabla
R` and `|\nabla R|^{\beta - 2}` do not change during an update. PISM computes them once
per update, and `K` depends on the solution through the factor `W^{\alpha - 1}` only.

.. note::

   With the default `\beta = 2` the conductivity is `K = k\, W^{\alpha - 1}` and does not
   depend on the potential at all.

The equation for `W` is therefore a nonlinear advection-diffusion equation

.. math::
   :label: eq-hsi-advection-diffusion

   \diff{W}{t} = - \Div \left( \mathbf{V}(W)\, W - D(W)\, \nabla W \right) + \frac{m}{\rho_w} - \diff{\Wtill}{t}

in which both the velocity and the diffusivity depend on `W`.

Time discretization
-------------------

A sub-step from `t^n` to `t^{n+1} = t^n + \dt` has two parts.

#. Update the amount of water stored in till exactly as in the explicit scheme:

   .. math::
      :label: eq-hsi-till

      \Wtill^{n+1} = \min\left(\max\left(\Wtill^n + \dt \left( \frac{m}{\rho_w} - C_d \right), 0\right), \Wtill^{\text{max}}\right),

   where `C_d` is :config:`hydrology.tillwat_decay_rate` and `\Wtill^{\text{max}}` is
   :config:`hydrology.tillwat_max`. The change `\Wtill^{n+1} - \Wtill^n` is then a known
   source term in the equation for `W`.

#. Solve

   .. math::
      :label: eq-hsi-time

      \frac{W^{n+1} - W^n}{\dt} = - \Div \left( \mathbf{V}^n\, W^{n+1} - D^n\, \nabla W^{n+1} \right) + \frac{m}{\rho_w} - \frac{\Wtill^{n+1} - \Wtill^n}{\dt}

   for `W^{n+1}`.

Equation :eq:`eq-hsi-time` uses backward Euler for the transported quantity `W` and
*lags* the nonlinear coefficients: `\mathbf{V}^n` and `D^n` (and so `K^n`) are evaluated
using `W^n`. This is why we call the scheme *semi*-implicit.

Lagging makes :eq:`eq-hsi-time` *linear* in `W^{n+1}`, so a sub-step costs one linear
solve instead of a Newton iteration with several of them. The price is accuracy: the
scheme is first order in time and the conductivity is "frozen" during a sub-step, so the
error grows with the length of a sub-step. Stability and non-negativity of `W` do not
depend on the length of a sub-step (see :ref:`sec-hsi-properties`).

Spatial discretization
----------------------

The spatial discretization is the same as in the explicit scheme. PISM uses a regular
grid with spacing `\dx` and `\dy`; `W` is located at cell centers `(i,j)`, while `K`,
`\mathbf{V}`, and `D` are located at centers of cell faces (the staggered grid).

Coefficients at cell faces
^^^^^^^^^^^^^^^^^^^^^^^^^^

Consider the face between cells `(i,j)` and `(i+1,j)`; the other faces are treated the
same way. Let

.. math::
   :label: eq-hsi-wstag

   W_{i+\frac12,j} = \frac12 \left( W^n_{i,j} + W^n_{i+1,j} \right)

be the water thickness at this face. (If one of the two cells is not a part of the
modeled area, PISM uses the value from the other one instead of the average; see
`Routing::water_thickness_staggered()`.) Then

.. math::
   :label: eq-hsi-face-coefficients

   K_{i+\frac12,j} &= k\, \left( W_{i+\frac12,j} \right)^{\alpha - 1}\, \left( |\nabla R|^{\beta - 2} \right)_{i+\frac12,j},

   u_{i+\frac12,j} &= - K_{i+\frac12,j}\, \left( \diff{R}{x} \right)_{i+\frac12,j},

   D_{i+\frac12,j} &= \rho_w g\, K_{i+\frac12,j}\, W_{i+\frac12,j}.

The velocity is set to zero if `W_{i+\frac12,j} = 0` and at faces next to cells in the
"no model" strip (in regional runs).

Fluxes through cell faces
^^^^^^^^^^^^^^^^^^^^^^^^^

Let `F` denote the normal component of the flux `\bq` through a cell face. We use
first-order upwinding for the advective part and centered differences for the diffusive
part:

.. math::
   :label: eq-hsi-face-flux

   F_{i+\frac12,j} = u^{+}\, W^{n+1}_{i,j} + u^{-}\, W^{n+1}_{i+1,j} - D\, \frac{W^{n+1}_{i+1,j} - W^{n+1}_{i,j}}{\dx},

where `u = u_{i+\frac12,j}`, `D = D_{i+\frac12,j}`, `u^{+} = \max(u, 0)` and `u^{-} =
\min(u, 0)`. Fluxes `F_{i,j+\frac12}` in the `y` direction use `v`, `\dy`, and
`W_{i,j+1}`.

The discrete form of :eq:`eq-hsi-time` is the finite-volume scheme

.. math::
   :label: eq-hsi-system

   W^{n+1}_{i,j} + \dt \left( \frac{F_{i+\frac12,j} - F_{i-\frac12,j}}{\dx} + \frac{F_{i,j+\frac12} - F_{i,j-\frac12}}{\dy} \right) = r_{i,j},

with the right hand side

.. math::
   :label: eq-hsi-rhs

   r_{i,j} = W^n_{i,j} + \dt\, \frac{m_{i,j}}{\rho_w} - \left( \Wtill^{n+1} - \Wtill^n \right)_{i,j}.

The matrix
^^^^^^^^^^

Let `c_x = \dt / \dx`, `c_y = \dt / \dy` and

.. math::

   d_e = \frac{D_{i+\frac12,j}}{\dx},\quad
   d_w = \frac{D_{i-\frac12,j}}{\dx},\quad
   d_n = \frac{D_{i,j+\frac12}}{\dy},\quad
   d_s = \frac{D_{i,j-\frac12}}{\dy},

and write `u_e`, `u_w`, `v_n`, `v_s` for the velocity components at the east, west,
north, and south faces of the cell `(i,j)`. Substituting :eq:`eq-hsi-face-flux` into
:eq:`eq-hsi-system` gives the row of the linear system `A\, W^{n+1} = r` corresponding to
this cell:

.. math::
   :label: eq-hsi-matrix

   A_{(i,j),(i,j)} &= 1 + c_x \left( u_e^{+} + d_e - u_w^{-} + d_w \right) + c_y \left( v_n^{+} + d_n - v_s^{-} + d_s \right),

   A_{(i,j),(i+1,j)} &= c_x \left( u_e^{-} - d_e \right),

   A_{(i,j),(i-1,j)} &= c_x \left( -u_w^{+} - d_w \right),

   A_{(i,j),(i,j+1)} &= c_y \left( v_n^{-} - d_n \right),

   A_{(i,j),(i,j-1)} &= c_y \left( -v_s^{+} - d_s \right).

The matrix has at most 5 non-zero entries per row (the "star" stencil) and is not
symmetric (because of upwinding).

.. _sec-hsi-properties:

Properties
----------

Conservation
^^^^^^^^^^^^

The scheme is written in the flux form: the same flux :eq:`eq-hsi-face-flux` leaves one
cell and enters its neighbor. In terms of the matrix, the sum of entries in each *column*
of `A` is equal to one. For example, the column corresponding to `(i,j)` contains the
diagonal entry and the entries in the rows of its four neighbors, and

.. math::

   A_{(i,j),(i,j)} + A_{(i+1,j),(i,j)} + A_{(i-1,j),(i,j)} + A_{(i,j+1),(i,j)} + A_{(i,j-1),(i,j)} = 1

because `A_{(i+1,j),(i,j)} = c_x(-u_e^{+} - d_e)` and `A_{(i-1,j),(i,j)} = c_x(u_w^{-} -
d_w)` (note that the west face of the cell `(i+1,j)` is the east face of `(i,j)`), and
similarly in the `y` direction. Summing all equations of the system we get

.. math::
   :label: eq-hsi-conservation

   \sum_{i,j} W^{n+1}_{i,j} = \sum_{i,j} r_{i,j},

i.e. lateral flow redistributes water without creating or destroying it. This holds for
the *exact* solution of the linear system; in practice the conservation error is
determined by the tolerance of the linear solver (see :ref:`sec-hsi-solver`).

Non-negativity and stability
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Since `u^{+} \ge 0`, `u^{-} \le 0`, and `D \ge 0`, for *all* `\dt > 0`

- diagonal entries of `A` are positive (`A_{(i,j),(i,j)} \ge 1`),
- off-diagonal entries are non-positive, and
- `A` is strictly diagonally dominant by columns: the diagonal entry of a column exceeds
  the sum of absolute values of its off-diagonal entries by exactly one.

Such a matrix is a non-singular M-matrix: its inverse has no negative entries. Therefore

- the linear system has a unique solution for every `\dt > 0`,
- `W^{n+1} \ge 0` whenever `r \ge 0`, and
- `\sum |W^{n+1}| \le \sum |r|`, i.e. the scheme is stable in the `L^1` norm

without *any* restriction on the length of a sub-step. Upwinding is essential here:
centered differences for the advective part would produce positive off-diagonal entries
unless the cell Péclet number `|u| \dx / D` is small.

Note that `r \ge W^n` if `m \ge 0`: according to :eq:`eq-hsi-till` the till takes no more
water than the amount `\dt\, m / \rho_w` added during a sub-step.

Accuracy
^^^^^^^^

The scheme is first-order accurate in time (backward Euler with lagged coefficients) and
in space (upwinding), like the explicit one. A long sub-step is stable but not
necessarily accurate: the error due to lagging grows with `\dt`, and backward Euler adds
numerical diffusion in time. This is the reason for tying the length of a sub-step to the
time scale of the flow instead of using the longest possible one (see
:ref:`sec-hsi-step`).

Boundaries
----------

Margins and other "sinks"
^^^^^^^^^^^^^^^^^^^^^^^^^

The model is active under grounded ice (and under floating ice if
:config:`hydrology.routing.include_floating_ice` is set). At the end of every sub-step
`Hydrology::enforce_bounds()` resets `W` to zero in all other cells (ice-free land, the
ocean) and in the "no model" strip of regional runs, and adds the removed amount to the
corresponding reporting field (the flux through the grounded margin, the grounding line,
or into the "no model" area). We call such cells *sinks*.

The explicit scheme computes fluxes at margins using `W = 0` in sinks, simply because
`W` was reset there at the end of the previous sub-step. The semi-implicit scheme
reproduces this:

- If the neighbor of a cell `(i,j)` is a sink, the matrix entry multiplying the water
  thickness in this neighbor is set to zero. The diagonal entry is *not* modified, so
  water leaves the cell `(i,j)` through this face.
- In the row of a sink the diagonal entry is equal to one (a sink has no outgoing flux),
  while off-diagonal entries are computed as usual.

As a result a sink collects the water flowing into it during a sub-step: the solution
`W^{n+1}` in a sink is the right hand side there plus the inflow. This water is then
removed and reported by `enforce_bounds()`, as before. Column sums of the matrix are
still equal to one, so :eq:`eq-hsi-conservation` holds with sinks included, and the
matrix is still an M-matrix.

Domain boundary
^^^^^^^^^^^^^^^

There is no flux through the boundary of the computational domain: the velocity and the
diffusivity at faces on the boundary are set to zero and the corresponding matrix entries
are omitted. In periodic directions the stencil "wraps around" (this is handled by the
PETSc ``DMDA``).

.. _sec-hsi-step:

Length of a sub-step
--------------------

The length of a sub-step is

.. math::
   :label: eq-hsi-dt

   \dt = \min\left( t_{\text{final}} - t^n,\ \dt_{\text{max}},\ \gamma\, \dt_{\text{CFL}},\ \gamma\, \dt_{D} \right),

where `t_{\text{final}}` is the end of the current hydrology update, `\dt_{\text{max}}` is
:config:`hydrology.maximum_time_step`, `\gamma` is
:config:`hydrology.routing.implicit.time_step_factor`, and `\dt_{\text{CFL}}` and
`\dt_{D}` are defined in :eq:`eq-hsi-explicit-limits` and re-computed during each
sub-step.

In other words, a sub-step is `\gamma` times longer than the one the explicit scheme
would take. This keeps the length of a sub-step proportional to the time scale of the
flow (which controls the error due to lagging) and gives the user one parameter to trade
accuracy for speed. With `\gamma = 1` the scheme takes the same sub-steps as the explicit
one.

The algorithm
-------------

A hydrology update from `t` to `t + \Delta t` (one "ice dynamics" time step) proceeds as
follows.

#. Compute `\nabla R` and `|\nabla R|^{\beta - 2}` at cell faces
   (`Routing::compute_R_gradient()`).
#. Repeat until the end of the update is reached:

   a. Compute `W_{i+\frac12,j}` and `W_{i,j+\frac12}` (`water_thickness_staggered()`),
      the conductivity `K^n` and `\max(K^n W^n)` (`compute_conductivity()`), and the
      velocity `\mathbf{V}^n` (`compute_velocity()`).
   b. Compute the length of the sub-step :eq:`eq-hsi-dt`.
   c. Update `\Wtill` using :eq:`eq-hsi-till` (`update_Wtill()`) and enforce bounds.
   d. Assemble the matrix :eq:`eq-hsi-matrix` and the right hand side :eq:`eq-hsi-rhs`
      and solve the linear system (`Routing::implicit_W_step()`).
   e. Reset `W^{n+1}` to zero in sinks and account for the removed water
      (`enforce_bounds()`).
   f. Add `\dt\, \mathbf{V}^n\, W^{n+1}` (upwinded) to the time-averaged flux used by
      diagnostics.

#. Divide the accumulated flux by `\Delta t`.

Steps (a), (b), (c), and (e) are shared with the explicit scheme. Step (f) differs in
that it uses `W^{n+1}` instead of `W^n`; note that the reported flux includes the
advective part only, as in the explicit scheme.

Implementation
--------------

The scheme is implemented in `Routing::implicit_W_step()` in `src/hydrology/Routing.cc`.
The sub-stepping loop is in `Routing::update_impl()`.

Matrix assembly
^^^^^^^^^^^^^^^

The matrix is a PETSc ``MATAIJ`` matrix created using ``DMCreateMatrix()`` for the
``DMDA`` of `W` (one degree of freedom per grid point, "star" stencil of width one). The
matrix and the ``KSP`` object are created during the first sub-step and re-used
afterwards.

The matrix is re-assembled during *every* sub-step because all its entries depend on
`W^n` and `\dt`. To keep this cheap,

- rows are set using ``MatSetValuesLocal()`` with indices into the local (ghosted)
  vector, computed directly from grid indices and the result of
  ``DMDAGetGhostCorners()``. This avoids converting grid indices to global matrix
  indices for each entry (compare ``MatSetValuesStencil()``);
- the option ``MAT_NO_OFF_PROC_ENTRIES`` tells PETSc that each process sets its own rows
  only, so ``MatAssemblyBegin()`` does not need to communicate to find entries set by
  other processes;
- the option ``MAT_NEW_NONZERO_LOCATIONS`` is set to ``PETSC_FALSE`` after the first
  assembly: the sparsity pattern is the same in all sub-steps. This is why entries
  multiplying the water thickness in sinks are set to *zero* instead of being omitted.

Each row has ones on the diagonal "before" fluxes are added, so no row of the matrix is
empty (including rows of sinks and ice-free cells far from the ice).

.. _sec-hsi-solver:

Linear solver
^^^^^^^^^^^^^

The system is solved using a PETSc ``KSP`` with the options prefix ``hydrology_``:

- The Krylov method is BiCGStab (``-hydrology_ksp_type bcgs``): the matrix is not
  symmetric, so conjugate gradients cannot be used.
- The preconditioner is PETSc's default: block Jacobi with ILU(0) on each block (one
  block per process).
- The relative tolerance is `10^{-8}` (``-hydrology_ksp_rtol``).
- `W^n` is the initial guess (``KSPSetInitialGuessNonzero()``).

The matrix is strongly diagonally dominant unless `\gamma` is very large, so the
iteration converges quickly. PISM stops with an error message if the iteration fails and
reports the total number of iterations (and the average per sub-step) at the default
verbosity level:

.. code-block:: none

   semi-implicit hydrology: 20 KSP iterations (4.0 per sub-step)

The tolerance controls the conservation error: :eq:`eq-hsi-conservation` holds for the
exact solution of the linear system only. In a test (a `501 \times 501` grid, `\gamma =
50`) the ratio of the net change due to lateral flow (which should be zero) to the total
water input was about `3 \times 10^{-4}`, `10^{-7}`, and `5 \times 10^{-8}` for relative
tolerances of `10^{-4}`, `10^{-6}`, and `10^{-8}`, respectively, while the cost of a solve
changed by about 15% between `10^{-6}` and `10^{-8}`.

Mass accounting
^^^^^^^^^^^^^^^

The change in `W` due to lateral flow during a sub-step is `W^{n+1} - r`, computed after
the solve (but before `enforce_bounds()`); it is accumulated in the same field as in the
explicit scheme and reported by `Hydrology::mass_change_due_to_lateral_flow()`. Changes
due to the water input, till storage, and the removal of water in sinks are accounted for
by the code shared with the explicit scheme.

Profiling
^^^^^^^^^

The time spent in this scheme is reported using three events (see ``-profile``):
``routing_W_implicit`` (a whole sub-step of the `W` equation) and its parts
``routing_W_implicit.assembly`` and ``routing_W_implicit.solve``.

Cost and accuracy
-----------------

One semi-implicit sub-step costs about as much as 10 explicit ones, so this scheme is
worth using only if the explicit scheme needs many more than 10 sub-steps per update.

- In a test on a 1 km grid in which the explicit scheme needed about 350 sub-steps per
  update, `\gamma` equal to 20, 50, 200, and 1000 gave speed-ups of about 2, 4, 9, and 18
  and relative differences in `W` (in the `L^1` norm, after 10 model days, compared to
  the explicit scheme) of 0.2%, 0.5%, 1.4%, and 5%.
- In a two-year run of the whole Greenland ice sheet on a 900 m grid (156 MPI processes)
  the explicit scheme took 38752 sub-steps (27 per update on average, up to 48) and 335
  seconds. With `\gamma = 40` the semi-implicit scheme took 1425 sub-steps and 151
  seconds, using 4 Krylov iterations per sub-step on average. The linear solves took 121
  seconds and the matrix assembly 13 seconds.

To choose `\gamma`, compare results to an explicit run of a shorter version of the setup.

Limitations
-----------

- The scheme is first-order accurate in time and space.
- The conductivity is lagged, so very long sub-steps (very large `\gamma`) are stable but
  inaccurate.
- The scheme is implemented for the "routing" model only: the "distributed" model, in
  which the water pressure evolves, ignores
  :config:`hydrology.routing.implicit.enabled`.

Testing
-------

The regression test ``test/regression/hydrology_implicit.py`` (``hydrology:implicit`` in
CTest) runs the model on an ice dome surrounded by ice-free land with a localized water
source and checks that for `\gamma` equal to 1, 10, and `10^6`

- `W` remains finite and non-negative,
- the net change due to lateral flow is less than `10^{-6}` of the total water input, and
- the result is close to the one obtained using the explicit scheme (relative difference
  in the `L^1` norm below 2%, 5%, and 20%, respectively).
