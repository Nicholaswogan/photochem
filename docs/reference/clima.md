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
The new solver diagnoses convection directly.
It takes neither a convection mask nor the legacy `custom_dry_mix` argument.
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

### Options and diagnostics

Python reads the defaults from Fortran when the extension loads. Use
`print(RCEOptions())` to inspect the defaults in your build. Both `solve_rce`
and `initialize_stepper` copy the supplied options at initialization.
Omitting `options` or passing `None` uses the defaults for that call.
To reuse custom settings, pass the same options object again.

| Option | Default | Purpose |
| --- | ---: | --- |
| `max_steps` | 180 | Maximum accepted steps |
| `flux_atol` | 0.002 | Absolute equilibrium tolerance in W/m² |
| `dt_initial` | 100000 | Initial pseudo-timestep in seconds |
| `jacobian_eps` | 0.02 | Forward difference in K |
| `max_dlnp` | 0.01 | Largest parcel substep in log pressure, from 0.00001 to 0.1 |
| `dt_growth` | 2 | Multiply the timestep by this factor after acceptance (at least 1) |
| `dt_reduction` | 0.25 | Multiply the timestep by this factor on a retry (strictly between 0 and 1) |
| `max_temperature_change` | 40 | Maximum predicted and actual temperature change at any level, including the surface (K) |
| `max_temperature_error` | 5 | Maximum absolute difference between predicted and reconstructed temperatures (K) |

All values must be finite. Temperature limits must be positive. Both limits
apply to a single step. The error limit measures how well the linearized
temperature response describes the reconstructed column.

`RCEResult` reports `status`, `running`, `converged`, `steps`, `rejected`, `linear_solves`,
`radiation_calls`, `pseudo_time`, and the last accepted `dt`. Pseudo-time
measures progress of the numerical integration. It cannot be used as a physical
climate age. Reading `c.rce_result` creates an independent snapshot, including
copies of the diagnostic arrays. With `save_history=True`, the result returned
by `solve_rce` also contains a tuple of samples in `history`, including the initial
state. Snapshots read through `c.rce_result` omit this history.

The following counts accumulate from initialization through the most recent
attempt, including retries.

- `jacobian_columns` counts finite-difference derivative columns. A retry
  can reuse columns already evaluated at the current state.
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

A result is `converged` when `flux_error <= flux_atol`. This tests the energy
balance of the discretized column. An unstable equilibrium can also pass.
Near a turning point, a small imbalance can fall below tolerance even after
a nearby equilibrium has disappeared. Where multiple climates are possible,
the starting profile and timestep choices can affect which solution is reached.

For a transition study, repeat the solve from the same initial profile with
a smaller `max_temperature_change` and a tighter `flux_atol`. Check vertical
resolution and try starting from both warmer and cooler columns. Reaching
`max_steps` or `stalled` alone does not establish runaway.

## Radiative-transfer state

Radiation uses the same `nz` layers as the atmosphere. The layer temperatures specify the thermal source at the centers. Each interior interface shares the mean Planck radiance of its neighbors. At the top the source uses the highest layer, and at the surface it uses the surface temperature. The solver combines the two halves of each layer internally.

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
