# Clima API

`AdiabatClimate` is the primary interface for one-dimensional radiative-convective climate calculations.

## Construction

```python
photochem.clima.AdiabatClimate(
    species_file,
    settings_file,
    flux_file,
    data_dir=None,
)
```

The constructor is shown explicitly because Python's runtime inspection does not expose constructor parameters for compiled extension classes. The generated class and member documentation below comes from the installed extension.

::: photochem.clima.AdiabatClimate
    options:
      docstring_options:
        warn_unknown_params: false
      members: null

## Constrained RCE stepper

Use `c.solve_rce(...)` for the constrained stepper or `c.RCE(...)` for the legacy
algorithm. Both take surface pressure budgets (dyn/cm², in `c.species_names`
order) and initial temperatures (K, bottom up). Given an `AdiabatClimate`
instance `c` with an existing temperature profile, use that profile as the
initial guess for a complete solve.

```python
from photochem.clima import RCEOptions

options = RCEOptions(max_steps=500)
result = c.solve_rce(P_i_surf, c.T_surf, c.T, options=options, save_history=True)
print(result.status, result.flux_error, result.radiation_calls)
if result.converged:
    print(c.T_surf, c.T, c.f_i)
```

To inspect the trajectory, advance one accepted step at a time. Both
`initialize_stepper` and `step` update the model and return `None`. Read
`c.rce_result` for the latest diagnostics. Each step includes any internal
retries. The loop stops on convergence, a stall, or the step limit.

```python
c.initialize_stepper(P_i_surf, T_surf_guess, T_guess, options=options)
try:
    while c.rce_result.running:
        c.step()
        print(c.T_surf)
finally:
    c.destroy_stepper()

result = c.rce_result
if not result.converged:
    print(result.status, result.flux_error)
```

Initialization keeps the surface temperature fixed and works upward. At each
layer, it lifts a parcel from the adjusted layer below. If the guessed
temperature is colder than the parcel, the model uses the parcel temperature
and sets the gap to zero. The input array is unchanged. This adjustment can
change the initial energy and the equilibrium reached in a multistable climate.
The stepper diagnoses convection directly and takes no initial convection mask.

The stepper requires finite, positive temperatures. Each gas present must
have a heat capacity fit covering the temperatures where it is evaluated,
and the mixture heat capacity must be finite and positive. An invalid
initial column raises an error. If a trial step leaves this range, the
stepper retries with a smaller timestep. Check opacity coverage separately.
Outside their temperature grids, the k tables use the nearest endpoint.

During integration keep physical settings fixed and avoid other operations
that overwrite the model or radiation state. To change boundary conditions,
save the temperatures, destroy the stepper and initialize again.
Only one stepper can be active on a model. After manual initialization,
`c.stepper_active()` stays true until `c.destroy_stepper()`, even after
convergence. A complete `c.solve_rce(...)` releases the workspace automatically.

Every accepted step updates the parent atmosphere and radiation diagnostics.
On `max_steps` or `stalled`, the last accepted profile remains available.
Invalid inputs or model evaluation failures raise `ClimaException`.
Destroying the stepper releases solver workspace and preserves the last result.
An already equilibrated initial profile takes zero steps.

### Prescribing the dry composition

Both `solve_rce` and `initialize_stepper` accept `custom_dry_mix`. For example,
to split the combined N₂ and O₂ surface pressure budget between those gases,
use a table of relative weights.

```python
dry = {"pressure": [1.e6, 1.e4], "N2": [79., 90.], "O2": [21., 10.]}
result = c.solve_rce(P_i_surf, c.T_surf, c.T, custom_dry_mix=dry)
```

The combined budget comes from the corresponding entries of `P_i_surf`.
The table controls their relative proportions at each pressure. Other gases
still dilute the group. Listed gases stay dry even if they have saturation
data, and their local mixture contributes to the parcel heat capacity.
A prescribed gradient does not introduce a buoyancy inhibition criterion
or an energy source for maintaining that composition.

Supply one or more positive, strictly decreasing pressures in dyn/cm² and
one finite nonnegative weight per gas per pressure. Each row must have a
positive sum. The stepper normalizes each row, interpolates log weights
against log pressure and renormalizes. For an interval touching zero it
interpolates that gas's weight directly against log pressure. The endpoints
are held constant outside the table. A one-row table gives constant ratios.
The stepper copies the inputs at initialization.

In Fortran, pass `sp_custom`, `P_custom` and `mix_custom` together after
`T_guess` and before `options` and `err`. The weight array has shape
`(size(P_custom), size(sp_custom))`. Calls without a table are unchanged.

### Options and diagnostics

Python reads the defaults from Fortran when the extension loads. Use
`print(RCEOptions())` to inspect the defaults in your build. Both `solve_rce`
and `initialize_stepper` copy the supplied options at initialization.
Omitting `options` or passing `None` uses the defaults for that call.
To reuse custom settings, pass the same options object again.

| Option | Default | Purpose |
| --- | ---: | --- |
| `max_steps` | 180 | Maximum accepted steps |
| `flux_atol` | 1e-10 | Absolute minimum flux tolerance (W/m²) |
| `flux_rtol` | 1e-6 | Tolerance as a fraction of absorbed stellar plus internal power |
| `dt_initial` | 100000 | Initial pseudo-timestep in seconds |
| `jacobian_eps` | 0.02 | Initial perturbation for direct profile differences (K) |
| `max_dlnp` | 0.01 | Largest parcel substep in log pressure, from 0.00001 to 0.1 |
| `dt_growth` | 3 | Multiply the timestep by this factor after acceptance (at least 1) |
| `dt_reduction` | 0.25 | Multiply the timestep by this factor after a rejected timestep (strictly between 0 and 1) |
| `max_temperature_change` | 0 | Local automatic limit at zero, or a fixed positive limit in K |
| `max_temperature_error` | 5 | Maximum absolute difference between predicted and reconstructed temperatures (K) |
| `thermal_atol` | 0.005 | Tolerance on the temperature-scaled heating residual (K), or zero for flux-only convergence |
| `full_jacobian` | `False` | Use complete radiation differences for all required Jacobian columns |

All numeric values must be finite. The flux tolerances must be nonnegative
with at least one positive. Set `flux_rtol=0` to use only `flux_atol`.

The automatic step limit at each level is the larger of 40 K and
`(40 / 300) * T`, using the temperature in K at the start of the step.
A positive `max_temperature_change` overrides this rule at every level.
The limit applies to both predicted and actual changes, including the
surface. The separate `max_temperature_error` must be positive.

The default solver perturbs the surface temperature with full radiation
because this can change pressure and composition throughout the atmosphere.
For a temperature gap, it estimates the change in atmospheric temperatures
and applies the analytic thermal emission response at fixed optical properties.
With many open gaps it propagates local parcel derivatives up the column to
avoid repeating entire lifts. Every proposed endpoint gets a complete
radiation calculation, including solar flux and updated opacity.

In weakly emitting layers, the change in net flux over a small temperature
perturbation can disappear in rounding. For a full numerical gap derivative
the solver can increase the perturbation up to 0.5% of the local temperature.
The estimate uses the gross radiation streams and the layer's fixed-opacity
cooling slope. The surface perturbation still starts at `jacobian_eps`.

If the predicted flux error is at most half the original error and the
actual error exceeds that target, the stepper retries once with full
derivatives if any approximate columns were used. The retry starts at the
same state and timestep. If the complete calculation also misses the target,
the following step starts with full derivatives. For a reference calculation
use `RCEOptions(full_jacobian=True, dt_growth=2.)`. Both modes apply the
same convergence tests.

`RCEResult` reports `status`, `running`, `converged`, `steps`, `rejected`, `linear_solves`,
`radiation_calls`, `pseudo_time`, and the last accepted `dt`. Pseudo-time
measures progress of the numerical integration. It cannot be used as a physical
climate age. Reading `c.rce_result` creates an independent snapshot, including
copies of the diagnostic arrays. With `save_history=True`, the result returned
by `solve_rce` also contains a tuple of samples in `history`, including the initial
state. Snapshots read through `c.rce_result` omit this history.

The following counts accumulate from initialization through the most recent
attempt, including retries.

- `jacobian_columns` counts derivative columns actually constructed.
  `radiation_columns` counts the subset requiring full radiation calls.
- `thermal_responses` counts fixed-opacity derivative matrices, one at
  initialization and one per accepted step. These are separate from
  `radiation_calls`, which includes the complete endpoint evaluations.
- `jacobian_retries` counts attempts repeated with full derivatives.
  They do not advance pseudo-time or count as timestep reductions.
  `full_jacobian_steps` counts accepted steps in full mode.
- `max_constraint_iterations` is the largest number of linear solves used
  in a single attempted timestep. It is zero before the first attempt.
- `rejections` is a dictionary of counts by cause. Each rejected attempt
  counts once, under the first failed check. The counts sum to `rejected`.

| Key in `result.rejections` | Reason for a shorter step |
| --- | --- |
| `cycle` | A convection pattern repeated |
| `iteration_limit` | The constraint loop exhausted its solve budget |
| `linear_solve` | The reduced system was singular or the solution or flux was nonfinite |
| `orientation` | The reduced determinant had the wrong sign |
| `predicted_change` | The linear prediction exceeded the change limit |
| `reconstruction` | The trial atmosphere could not be constructed |
| `temperature_change` | The reconstructed column exceeded the change limit |
| `temperature_error` | The reconstruction differed too much from the prediction |

### Interpreting convergence

The solver checks the following diagnostics using the accepted column.

- `temperature_gap` is the temperature excess over a parcel lifted from below,
  in K. A zero gap activates the neutral constraint. Index 0 connects the
  surface to the first layer.
- `convective_flux` is the upward transport from the linearized step in W/m².
  At convergence this is recomputed from the actual radiation balance.
  It is `None` at a nonequilibrium initial state.
- `top_imbalance` is the net downward flux at the physical model top plus
  internal heating. `flux_error` is the maximum absolute top imbalance,
  absolute imbalance at stable interfaces and downward transport required
  at neutral interfaces, all in W/m².
- `flux_tolerance` is the larger of `flux_atol` and `flux_rtol * abs(Q)`,
  in W/m². The solver recalculates `Q` from the net downward stellar flux
  at the top plus interior heat. This includes reflection and the current
  illumination geometry. With no stellar radiation, only interior heat
  sets the relative scale.
- `thermal_error` measures the remaining heating in K. A block consists of a
  free temperature and the neutral layers connected to it above. The solver
  divides the absolute flux difference across each block by its response to
  uniform warming at fixed opacity. At each neutral interface it also checks
  the portion of the block above that interface. Only positive heating counts
  there since upward convection can compensate cooling. Each comparison
  allows for roundoff in the radiation streams at the boundaries. A balanced,
  fully transparent layer provides no temperature constraint.
- `thermal_block` locates the bottom of the tested region with the largest scaled
  residual. Zero means the surface, one means the lowest atmospheric layer.

Convergence requires `flux_error <= flux_tolerance` and, unless disabled,
`thermal_error <= thermal_atol`. The second test catches weakly emitting
layers where a small flux error can still correspond to a substantial
temperature change. The scale estimates a local response and does not bound
the temperature error. An unstable equilibrium can also pass.
Near a turning point, a small imbalance can fall below tolerance even after
a nearby equilibrium has disappeared. Where multiple climates are possible,
the starting profile and timestep choices can affect which solution is reached.

For a transition study, repeat the solve from the same initial profile with
full derivatives and tighter flux and thermal tolerances. Check vertical
resolution and try starting from both warmer and cooler columns. Reaching
`max_steps` or `stalled` alone does not establish runaway.

## Radiative-transfer state

Radiation uses the same `nz` layers as the atmosphere. Each layer emits upward and downward using its own Planck radiance and those of its immediate neighbors. The weights depend on the optical properties in each spectral interval. A transparent neighbor contributes nothing. In a smooth, opaque region the difference between the two streams recovers the diffusion limit.

For a column over a solid surface, the solver limits these weights so that warming a neighbor or the surface cannot reduce a layer's radiative heating at fixed optical properties. This matters when adjacent layers have very different optical depths. The thermal Jacobian uses the same weights as the flux calculation. Gas giants retain a separate diffusive lower boundary condition.

For a model `c`, use `c.P` for layer quantities such as temperature, composition, and band optical depth. Use `c.P_edges` for fluxes. The first pressure is `c.P_surf` and the last is `c.P_top`. Fluxes and pressures run from the surface upward.

```python
# After a radiation calculation or an accepted RCE step
pressure_bar = c.P_edges / 1.e6
net_downward_W_m2 = c.rad.f_total / 1.e3
```

When updating older scripts, remove the `double_radiative_grid` argument and any slicing that selected every other flux or discarded extra top layers. The thermal discretization has changed, so temperatures and fluxes can differ from earlier versions, especially on coarse grids.

Access the radiation model through `c.rad`. Its nested views retain their parent, and array getters return copies. Assign a complete array to change a writable property.

::: photochem._clima.Radtran
    options:
      members: null

`c.rad.wrk_ir` and `c.rad.wrk_sol` contain thermal and solar results. The matching spectral bins are in `c.rad.ir` and `c.rad.sol`. Each channel has `nz+1` rows of fluxes and `nz` rows of band optical depths.

::: photochem._clima.ClimaRadtranWrk
    options:
      members: null

::: photochem._clima.RTChannel
    options:
      members: null

## Rebinning utilities

::: photochem.clima.rebin

::: photochem.clima.rebin_with_errors
