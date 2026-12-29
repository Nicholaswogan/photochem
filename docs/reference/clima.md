# Clima API

`AdiabatClimate` is the primary interface for one-dimensional radiative-convective climate calculations.

## Construction

```python
photochem.clima.AdiabatClimate(
    species_file,
    settings_file,
    flux_file,
    data_dir=None,
    double_radiative_grid=True,
)
```

The constructor is shown explicitly because Python's runtime inspection does not expose constructor parameters for compiled extension classes. The generated class and member documentation below comes from the installed extension.

::: photochem.clima.AdiabatClimate
    options:
      docstring_options:
        warn_unknown_params: false
      members: null

## Constrained RCE stepper

The opt-in `c.rce` solver and the existing `c.RCE(...)` algorithm are separate.
Use the same surface pressure budgets (dyn/cm², in `c.species_names` order) and
initial temperatures (K, bottom up). For an initialized `AdiabatClimate` instance
`c` with a temperature profile already available, a complete solve looks like this.

```python
solver = c.rce
solver.options.max_steps = 180
result = solver.solve(P_i_surf, c.T_surf, c.T, save_history=True)
print(result.status, result.flux_error, result.radiation_calls)
if result.converged:
    print(c.T_surf, c.T, c.f_i)
```

To inspect the trajectory, advance one accepted step at a time. Each step
includes any internal retries. Check `status` so a stalled solve or a step
limit also ends the loop.

```python
solver.initialize_stepper(P_i_surf, T_surf_guess, T_guess)
try:
    while solver.result.status == "running":
        pseudo_time = solver.step()
        print(pseudo_time, c.T_surf, solver.result.flux_error)
    result = solver.result
finally:
    solver.destroy_stepper()
```

Initialization raises any superadiabatic layers to their lifted parcel
temperatures, bottom up. This can change the initial energy and the equilibrium
reached in a multistable climate. The new solver diagnoses convection directly.
It takes neither a convection mask nor the legacy `custom_dry_mix` argument.
During integration keep physical settings fixed and avoid other operations
that overwrite the model or radiation state. To change boundary conditions,
save the temperatures, destroy the stepper and initialize again.
Only one stepper can be active on a model.

Every accepted step updates the parent atmosphere and radiation diagnostics.
On `max_steps` or `stalled`, the last accepted profile remains available.
Invalid inputs or model evaluation failures raise `ClimaException`.
Destroying the stepper releases solver workspace and preserves the last result.
An already equilibrated initial profile takes zero steps.

### Options and diagnostics

Options are copied at initialization. Changing settings during a solve
takes effect on the next initialization.

| Option | Default | Purpose |
| --- | ---: | --- |
| `max_steps` | 180 | Maximum accepted steps |
| `flux_atol` | 0.002 | Absolute equilibrium tolerance in W/m² |
| `dt_initial` | 100000 | Initial pseudo-timestep in seconds |
| `jacobian_eps` | 0.02 | Forward difference in K |
| `max_dlnp` | 0.01 | Largest parcel substep in log pressure, from 0.00001 to 0.1 |

`RCEResult` reports `status`, `converged`, `steps`, `rejected`, `linear_solves`,
`radiation_calls`, `pseudo_time`, and the last accepted `dt`. Pseudo-time
measures progress of the numerical integration. It cannot be used as a physical
climate age. With `save_history=True`, the returned result also contains a tuple
of samples in `history`, including the initial state.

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

## Radiative-transfer state

The radiative-transfer object is available as `clima.rad`. It is created and owned by `AdiabatClimate`; users should not construct it directly.

::: photochem._clima.Radtran
    options:
      members: null

Workspace arrays and longwave and shortwave channel metadata are available through `clima.rad.wrk`, `clima.rad.lw`, and `clima.rad.sw`.

::: photochem._clima.ClimaRadtranWrk
    options:
      members: null

::: photochem._clima.RTChannel
    options:
      members: null

## Rebinning utilities

::: photochem.clima.rebin

::: photochem.clima.rebin_with_errors
