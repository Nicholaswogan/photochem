# Constrained radiative-convective stepper

This is an opt-in solver. The original `AdiabatClimate%RCE` remains available.
See [the Python interface](../../../docs/reference/clima.md#constrained-rce-stepper)
and [the tests](../../../tests/clima/test_rce.f90).

## Responsibilities

- `clima_rce_thermo` advances one rising parcel. It uses species data, with
  no dependence on the host radiation or climate model.
- `clima_rce_profile` reconstructs pressure, temperature, and mole fractions.
  Column index 1 is the surface. Atmospheric layers start at 2. Mole
  fractions are species-first here and layer-first on the parent model.
- `clima_rce_solver` takes a constrained step given two procedures that
  reconstruct the column and evaluate flux and heat capacity. The linear
  algebra routines have no dependence on atmospheric physics.
- `clima_adiabat_stepper` connects these components to `AdiabatClimate`.
  The accepted and trial columns are independent. The host geometry,
  particle and radiative work arrays are reused for function evaluations.
  A failed step reevaluates the accepted column before returning.

## Parcel and profile

Let $h=\ln(p_{in}/p_{out})>0$. One mole of gas enters a substep. Solve for
the log cooling $z$ and total loss of gas $s$ in moles. For each condensable
with entering mole fraction $x_i$, remove

$$
d_i=\max(0,x_i-(1-s)\,RH_i\,p_{sat,i}(T_{in}e^{-z})/p_{out}).
$$

The other species have zero loss. The equations are

$$
s=\sum_i d_i,\qquad
(c_p/R)_{mid}z + \frac{\sum_i\beta_{i,mid}d_i}{1-s/2}=h,
\qquad \beta_i=L_{i,molar}/RT.
$$

This finite-step approximation uses immediate rainout. The two-variable
Newton iteration lags midpoint coefficients and bounds the temperature
derivative of loss using the entering abundance. It does not divide by the
dry gas fraction. The differential limit for a fixed condensing set is the
zero-retention [Graham et al. pseudoadiabat](https://doi.org/10.3847/PSJ/ac214c).
Nonunit RH scales the vapor cap as in the host model.

At each surface or layer center, lift the parcel to the next center. Add
the nonnegative gap to its final temperature. In stable intervals, distribute
the gap linearly in log pressure along the curved neutral path and diagnose
rainout along that path. This choice keeps the path continuous as the gap
approaches zero. It can locate a different cold trap than the legacy linear
interpolation of temperature. Saturation transitions and the number of
parcel substeps can still introduce nonsmooth derivatives.

## Energy balance and time direction

Use physical interfaces from the surface upward. Let $F$ be net downward
radiative flux plus internal heat, in W/m². Its last entry is the top balance.
Summing the steady layer balances from the surface gives the
required upward convective flux $F_i$ at each internal interface.

Write $y=(T_s,g_1,\ldots,g_N)$ for temperature and gaps. At equilibrium
the top balance is zero. Each gap and the required upward transport below
it are nonnegative, and their product is zero. During a timestep solve the
same constraints on the new variables $z$ and linearized transport

$$
W=F+(J-M/\Delta t)(z-y).
$$

Here $J=\partial F/\partial y$ includes composition, opacity and changing
surface pressure. Start each linearization with the positive gaps free.
Solve the top equation and the flux equations for the free gaps, with all
other new gaps zero. Close every strictly negative free gap and reopen
interfaces with negative constrained transport beyond the rounding allowance
for that row. With $d=z-y$ and double precision machine epsilon $\epsilon$,
the allowance is $8\epsilon (|F|+|J||d|+|M||d|/\Delta t)$, taking absolute
values element by element before multiplication. Request missing derivative
columns as needed. When $M/\Delta t$ is large, clipping
even a tiny negative gap to zero can change the energy balance appreciably.
Solve again on the new face to keep storage and flux consistent. A cycle
or singular solve rejects the trial timestep. The face is reconsidered on
every step. At equilibrium recompute the test from the actual radiative fluxes.

For $K=\partial T/\partial y$, form the cumulative storage
$M_{kj}=\sum_{i=j}^{k} C_i K_{ij}$ with layer heat capacities in J/m²/K.
The surface gets the first layer's weight. On a moving pressure grid, a
positive base perturbation can cool layers above. Add
$M_{jj}-\min_{k\ge j}M_{kj}$ to the column from row $j$ upward to keep
all contiguous block sums at least as positive as their base weight.

For storage alone, put the total equation first. On any face with $m$
free variables (including surface temperature), move that row to the end
and difference consecutive prefix balances. The resulting matrix is lower
triangular. The original determinant is $-\Delta t^{-m}$ times the product
of the storage sums for the contiguous blocks. All are positive. For a fixed
finite Jacobian and sufficiently small steps the signs persist. Eliminating
the free surface variable gives a gap matrix whose principal minors are
ratios of two negative determinants. This P-matrix condition guarantees a
unique linearized solution for sufficiently small steps. It does not prove
termination of the pivot iteration or uniqueness of climate equilibrium.

A reversal of the selected determinant sign rejects a large step that has
crossed a singularity on that face. An even number of crossings can escape
this check. By default the maximum change is $\max(40,40T/300)$ in K at
each level, with a 5 K reconstruction error limit. Accepted steps triple
the timestep and rejected attempts reduce it by a factor of four. The
integration omits the full energy budget of moving mass and surface
reservoirs. Interpret the trajectory as numerical continuation.

## Stopping criteria

Check the flux constraints on the accepted column against the larger of
the absolute tolerance and the relative tolerance times the magnitude of
net stellar flux at the top plus internal heat. Retain a separate check
on the heating of weakly radiating layers.

For a free temperature and the neutral layers above it, let $H$ be the
flux difference across that block (upper minus lower, omitting the lower
term for the surface block). Let $S$ be the derivative of $H$ for a uniform
temperature increase of that block at fixed optical properties. Test
$|H| \le \epsilon G + |S|\,\mathrm{thermal\_atol}$, where $G$ is the
larger sum of incoming and outgoing radiation at the two ends.
Within the block, repeat the test on the portion above each neutral
interface, replacing $|H|$ by $\max(H,0)$. Upward convection can supply
energy lost by cooling in that portion. Removing a heating surplus would
require downward convection. The check uses the existing thermal response
matrix and requires no additional radiation evaluations.
