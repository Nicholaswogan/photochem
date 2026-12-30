"""Public RCE API tests, also runnable directly without pytest."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from photochem import clima

HERE = Path(__file__).resolve().parent


def model(layers=12):
    with TemporaryDirectory() as tmp:
        settings = Path(tmp) / "settings.yaml"
        settings.write_text((HERE / "settings_rce.yaml").read_text().replace(
            "number-of-layers: 50", f"number-of-layers: {layers}"))
        c = clima.AdiabatClimate(str(HERE / "species.yaml"), str(settings),
                                 str(HERE / "sun.txt"))
    c.P_top = 100.0
    return c


def check_column(c, result):
    np.testing.assert_allclose(c.f_i.sum(axis=1), 1., atol=1e-12, rtol=0)
    assert sum(result.rejections.values()) == result.rejected
    assert result.max_constraint_iterations <= result.linear_solves
    assert result.radiation_columns <= result.jacobian_columns
    assert result.radiation_calls == (1 + result.radiation_columns + result.steps +
                                      result.jacobian_retries + (result.status == 'stalled'))
    assert result.thermal_responses == 1 + result.steps
    assert np.isfinite(result.thermal_error) and result.thermal_error >= 0
    assert 0 <= result.thermal_block <= len(c.T)
    assert result.jacobian_retries <= result.full_jacobian_steps + (result.status == 'stalled')
    assert result.full_jacobian_steps <= result.steps
    assert np.all(c.f_i >= 0) and np.all(np.diff(c.P) < 0)
    assert np.all(result.temperature_gap >= 0)
    np.testing.assert_array_equal(result.temperature_gap == 0, c.convecting_with_below)
    lw, sw = c.rad.wrk_ir, c.rad.wrk_sol
    flux = ((sw.fdn_n - sw.fup_n) + (lw.fdn_n - lw.fup_n) + c.surface_heat_flow) * 1e-3
    assert flux.shape == c.P_edges.shape == (len(c.T) + 1,)
    assert c.P_edges[0] == c.P_surf and c.P_edges[-1] == c.P_top
    assert np.all(c.P_edges[:-1] > c.P) and np.all(c.P > c.P_edges[1:])
    np.testing.assert_allclose(result.top_imbalance, flux[-1], atol=1e-10)
    expected = max(abs(flux[-1]), -min(flux),
                   np.max(abs(flux[:-1][~c.convecting_with_below]), initial=0.))
    np.testing.assert_allclose(result.flux_error, expected, atol=1e-10)
    assert result.flux_tolerance >= 0
    if result.converged:
        assert result.flux_error <= result.flux_tolerance
    if result.convective_flux is not None:
        assert np.all(result.convective_flux >= 0)
        assert np.all(result.temperature_gap * result.convective_flux == 0)


def test_hydrostatic_profile():
    # Integrate T/mu independently by Gauss quadrature, including an
    # off-grid radius anchor. Constants in cgs from the model fixtures.
    c = model()
    radius, gm, gas = 6.371e8, 6.67430e-8 * 5.972e27, 8.31446261815324e7
    p = [0., 0., 1.e6, 0., 0., 0., 0.]
    dry = dict(pressure=[1.e6, 1.e4], N2=[1., .25], H2=[0., .75])
    nodes, weights = np.polynomial.legendre.leggauss(16)
    for mix, anchor in [(None, 0.), (dry, 6.e4)]:
        c.reference_pressure = anchor
        c.initialize_stepper(p, 300., np.linspace(290., 210., 12), custom_dry_mix=mix)
        x = np.log(c.P_surf / np.r_[c.P_surf, c.P])
        t = np.r_[c.T_surf, c.T]
        f = np.vstack([c.f_i_surf, c.f_i])
        mu = 2 * (14.0067 * f[:, 2] + 1.00797 * f[:, c.species_names.index('H2')])
        edges = np.log(c.P_surf / c.P_edges[:-1])
        ref = np.log(c.P_surf / anchor) if anchor else 0.
        grid = np.unique(np.r_[x, edges, ref])
        dx = np.diff(grid)
        q = grid[:-1, None] + dx[:, None] * (nodes + 1) / 2
        integrals = (np.interp(q, x, t) / np.interp(q, x, mu)) @ weights * dx / 2
        radial = np.r_[0., np.cumsum(integrals)] * gas / gm
        radial -= radial[np.searchsorted(grid, ref)]
        r = 1 / (1 / radius - radial)
        centers = r[np.searchsorted(grid, x)]
        faces = r[np.searchsorted(grid, edges)]
        np.testing.assert_allclose(c.z, centers[1:] - r[0], rtol=1.e-11)
        np.testing.assert_allclose(c.dz, np.diff(np.r_[faces, 2*centers[-1] - faces[-1]]), rtol=1.e-11)
        np.testing.assert_allclose(np.r_[c.gravity_surf, c.gravity], gm / centers**2, rtol=1.e-13)
        c.destroy_stepper()

    dz = c.dz
    c.initialize_stepper(p, t[0]+1.e-10, t[1:]+1.e-10, custom_dry_mix=dry)
    np.testing.assert_allclose(c.dz, dz, rtol=2.e-12)
    c.destroy_stepper()


def test_stepper():
    c = model()
    p = np.array([1.e7, 0., 100., 0., 0., 0., 0.])
    initial = np.full(24, 190.)[::2]
    assert callable(c.RCE) and not hasattr(c, 'rce')
    with np.testing.assert_raises(clima.ClimaException):
        c.step()
    with np.testing.assert_raises(clima.ClimaException):
        c.initialize_stepper(p[:-1], 260., initial)
    with np.testing.assert_raises(TypeError):
        c.solve_rce(p, 260., initial, options={})
    for key, value in [('dt_growth', .9), ('dt_reduction', 1.), ('dt_reduction', 0.),
                       ('flux_atol', -1.), ('flux_rtol', -.01), ('flux_rtol', float('nan')),
                       ('max_temperature_change', -1.),
                       ('max_temperature_change', float('inf')), ('max_temperature_error', 0.),
                       ('thermal_atol', -.1), ('thermal_atol', float('nan'))]:
        with np.testing.assert_raises(clima.ClimaException):
            c.initialize_stepper(p, 260., initial, options=clima.RCEOptions(**{key: value}))
    with np.testing.assert_raises(clima.ClimaException):
        c.initialize_stepper(p, 260., initial, options=clima.RCEOptions(flux_atol=0., flux_rtol=0.))
    assert not c.stepper_active()
    returned = c.initialize_stepper(p, 260., initial)
    assert returned is None
    before = c.rce_result
    assert isinstance(before, clima.RCEResult)
    assert before.steps == 0 and before.running and not before.converged
    for history in (False, True):
        with np.testing.assert_raises(clima.ClimaException):
            c.solve_rce(p, 260., initial, save_history=history)
        assert c.stepper_active()
    assert before.convective_flux is None
    assert not np.shares_memory(before.temperature_gap, c.rce_result.temperature_gap)
    r = before
    while c.rce_result.running:
        previous = r.pseudo_time
        returned = c.step()
        assert returned is None
        r = c.rce_result
        assert isinstance(r, clima.RCEResult)
        assert r.pseudo_time == previous + r.dt and r.dt > 0
        check_column(c, r)
    assert r.converged and before.running and before.steps == 0
    assert c.stepper_active()
    with np.testing.assert_raises(clima.ClimaException):
        c.step()
    profile = c.T
    c.destroy_stepper()
    c.destroy_stepper()
    assert not c.stepper_active()
    assert c.rce_result.converged
    # Explicit defaults must reproduce manual integration with options omitted.
    full = c.solve_rce(p, 260., initial, options=clima.RCEOptions())
    assert isinstance(full, clima.RCEResult) and not c.stepper_active()
    assert full.converged and full.steps == r.steps
    assert full.pseudo_time == r.pseudo_time
    np.testing.assert_allclose(c.T, profile, rtol=1e-11)
    c.initialize_stepper(p, c.T_surf, c.T)
    ready = c.rce_result
    assert ready.converged and not ready.running and ready.steps == 0
    c.destroy_stepper()
    restart = c.solve_rce(p, c.T_surf, c.T, save_history=True)
    assert restart.converged and restart.steps == 0
    assert len(restart.history) == 1 and restart.history[0].step == 0
    assert restart.jacobian_columns == restart.max_constraint_iterations == 0
    assert sum(restart.rejections.values()) == 0

    # A tight reconstruction limit forces retries, with the same derivative
    # column reused until a step succeeds. Only accepted steps grow the dt.
    options = clima.RCEOptions(max_steps=2, max_temperature_error=.001, dt_growth=1.5)
    result = c.solve_rce(p, 300., np.full(12, 150.), options=options, save_history=True)
    assert result.rejections['temperature_error'] > 0
    assert result.jacobian_columns == result.steps == 2
    assert result.dt == options.dt_initial * options.dt_growth * options.dt_reduction**result.rejected
    check_column(c, result)


def test_initial_temperature_gaps():
    c = model()
    p = [0., 0., 1.e6, 0., 0., 0., 0.]  # Dry N2
    guess = np.full(12, 260.)
    guess[:2] = [150., 200.]
    original = guess.copy()
    c.initialize_stepper(p, 300., guess)
    result = c.rce_result
    assert result.steps == 0 and result.pseudo_time == 0.
    assert c.T_surf == 300.
    np.testing.assert_array_equal(guess, original)
    # Layer two only needs warming because the first lift warmed layer one.
    assert np.all(c.T[:2] > guess[:2])
    assert np.all(result.temperature_gap[:2] == 0.)
    np.testing.assert_allclose(c.T[2:], guess[2:])
    assert np.all(result.temperature_gap[2:] > 0.)
    c.destroy_stepper()


def test_flux_tolerance():
    c = model()
    p = [0., 1.e4, 1.e6, 0., 0., 0., 0.]
    t = np.full(12, 220.)
    # Absorbed stellar flux includes the effect of reflection. Check
    # the new tolerance after a step as well as at initialization.
    c.surface_heat_flow = 500.  # 0.5 W/m²
    opts = clima.RCEOptions(flux_rtol=2.e-6, flux_atol=0.)
    c.initialize_stepper(p, 300., t, opts)
    for i in range(2):
        if i:
            c.step()
        sw = c.rad.wrk_sol
        power = (sw.fdn_n[-1] - sw.fup_n[-1]) * 1.e-3 + .5
        np.testing.assert_allclose(c.rce_result.flux_tolerance, opts.flux_rtol * power, rtol=1.e-13)
    c.destroy_stepper()
    c.rad.photon_scale_factor = 0.
    c.initialize_stepper(p, 300., t)
    assert c.rce_result.flux_tolerance == .5e-6
    c.destroy_stepper()
    c.surface_heat_flow = 0.
    c.initialize_stepper(p, 300., t)
    assert c.rce_result.flux_tolerance == clima.RCEOptions().flux_atol
    c.destroy_stepper()
    c.rad.photon_scale_factor = 1.
    opts = clima.RCEOptions(flux_atol=1.e-7, flux_rtol=0.)
    c.initialize_stepper(p, 300., t, opts)
    assert c.rce_result.flux_tolerance == opts.flux_atol
    c.destroy_stepper()


def test_step_limit():
    c = model()
    c.surface_heat_flow = 1000.
    options = clima.RCEOptions(max_steps=1, max_temperature_change=1., dt_reduction=.5)
    p = [0., 1.e4, 1.e6, 0., 0., 0., 0.]
    result = c.solve_rce(p, 300., np.full(12, 200.), options=options, save_history=True)
    assert len(result.history) == 2 and result.history[-1].T_surf == c.T_surf
    assert c.rce_result.history == ()
    assert result.status == 'max_steps' and result.steps == 1
    assert not result.running and not result.converged
    assert result.rejections['predicted_change'] > 0
    assert result.dt == options.dt_initial * .5**result.rejected
    assert abs(c.T_surf - 300.) <= 1.
    assert not c.stepper_active()
    check_column(c, result)
    options.max_steps = 0
    with np.testing.assert_raises(clima.ClimaException):
        c.solve_rce(p, 300., c.T, options=options)

    # Hot layers can take larger steps unless a fixed cap is supplied.
    c.rad.photon_scale_factor = 30.
    for cap in (0., 40.):
        c.initialize_stepper(p, 1500., np.full(12, 1300.), clima.RCEOptions(max_temperature_change=cap))
        before = np.r_[c.T_surf, c.T]
        c.step()
        delta = abs(np.r_[c.T_surf, c.T] - before)
        if cap:
            assert delta.max() <= cap
        else:
            assert delta.max() > 40. and np.all(delta <= before * (40. / 300.))
        c.destroy_stepper()


def test_stalled_and_restart():
    c = model()
    with np.testing.assert_raises(clima.ClimaException):
        _ = c.rce_result
    p = [1.e7, 0., 100., 0., 0., 0., 0.]
    options = clima.RCEOptions(dt_initial=1.e-8)  # below the integration cutoff
    c.initialize_stepper(p, 260., np.full(12, 190.), options=options)
    options.dt_initial = clima.RCEOptions().dt_initial  # the running stepper has its own copy
    initial = c.T
    c.step()
    result = c.rce_result
    assert result.status == 'stalled' and result.steps == 0 and result.pseudo_time == 0.
    assert not result.running and not result.converged
    np.testing.assert_array_equal(c.T, initial)
    check_column(c, result)
    with np.testing.assert_raises(clima.ClimaException):
        c.step()
    c.destroy_stepper()
    options.max_steps = 0  # omitting options must use fresh defaults
    assert c.solve_rce(p, c.T_surf, c.T).converged


def test_two_vapors():
    c = model(layers=20)
    c.rad.photon_scale_factor = 0.4
    p = [270.e6, 5.e6, 1.e6, 0., 0., 0., 0.]
    guess = np.maximum(150., 245. * (100. / 6.e6)**((np.arange(20) + .5)*.16/20))
    result = c.solve_rce(p, 245., guess)
    assert result.converged and abs(c.T_surf - 268.694) < .05
    check_column(c, result)
    # Simultaneous rainout reduces both vapor abundances relative to N2.
    ratios = c.f_i[:, :2] / c.f_i[:, 2:3]
    assert np.any(np.all(np.diff(ratios, axis=0) < -1.e-9, axis=1))


def test_cold_methane():
    # Titan-like gravity and insolation, with methane condensation and no haze.
    from photochem.utils import settings_file_for_climate, species_file_for_climate

    layers = 40
    with TemporaryDirectory() as tmp:
        species = Path(tmp) / "species.yaml"
        settings = Path(tmp) / "settings.yaml"
        species_file_for_climate(species, species=["N2", "CH4"], condensates=["CH4"])
        settings_file_for_climate(
            settings, planet_mass=1.345e26, planet_radius=2.575e8, surface_albedo=.25,
            number_of_layers=layers, photon_scale_factor=.011,
            opacities={"k-distributions": True, "CIA": True, "rayleigh": True, "photolysis-xs": True},
        )
        c = clima.AdiabatClimate(str(species), str(settings), str(HERE / "sun.txt"))
    c.P_top = 100.
    fractions = {"N2": .95, "CH4": .05}
    p = 1.467e6 * np.array([fractions[name] for name in c.species_names])
    pressure = p.sum() * (c.P_top / p.sum())**((np.arange(layers) + .5) / layers)
    guess = np.maximum(93.65 * (pressure / p.sum())**.115,
                       70.43 + 12. * np.maximum(0., np.log(8.e4 / pressure)))
    result = c.solve_rce(p, 93.65, guess)
    assert result.converged and 50. < c.T.min() < 70.
    assert 90. < c.T_surf < 110.
    assert c.f_i[:, c.species_names.index("CH4")].min() < fractions["CH4"]
    assert result.thermal_error <= clima.RCEOptions().thermal_atol
    check_column(c, result)


def test_jacobian_and_thermal_check():
    c = model()
    p = [0., 400., 1.e6, 0., 0., 0., 0.]
    t = np.full(12, 210.)
    # Make the flux check pass on the initial column. The thermal check
    # should still hold the solver open until explicitly disabled.
    options = clima.RCEOptions(flux_atol=1.e6)
    c.initialize_stepper(p, 290., t, options)
    assert c.rce_result.running and c.rce_result.thermal_error > options.thermal_atol
    c.destroy_stepper()
    options.thermal_atol = 0.
    ready = c.solve_rce(p, 290., t, options)
    assert ready.converged and ready.steps == 0

    fast = c.solve_rce(p, 290., t)
    assert fast.converged and fast.radiation_columns < fast.jacobian_columns
    assert fast.thermal_error <= clima.RCEOptions().thermal_atol
    check_column(c, fast)
    temperatures = np.r_[c.T_surf, c.T]
    mask = c.convecting_with_below
    full = c.solve_rce(p, 290., t, clima.RCEOptions(full_jacobian=True, dt_growth=2.))
    assert full.converged and full.radiation_columns == full.jacobian_columns
    assert full.full_jacobian_steps == full.steps and full.jacobian_retries == 0
    check_column(c, full)
    np.testing.assert_allclose(np.r_[c.T_surf, c.T], temperatures, atol=.15, rtol=0)
    np.testing.assert_array_equal(c.convecting_with_below, mask)


def test_dry_mixture():
    c = model()
    p = [270.e6, 400., 1.e6, 0., 0., 0., 0.]
    t = np.full(12, 210.)
    options = clima.RCEOptions(max_steps=2)
    grid = np.array([1.e4, 2.e4, 1.e6])[::-2]
    dry = {'pressure': grid, 'N2': [2., 1.], 'O2': [0., 3.]}
    direct = c.solve_rce(p, 290., t, options, custom_dry_mix=dry)
    target = c.T
    history = c.solve_rce(p, 290., t, options, custom_dry_mix=dry, save_history=True)
    assert history.steps == direct.steps == 2 and len(history.history) == 3
    np.testing.assert_array_equal(c.T, target)
    c.initialize_stepper(p, 290., t, options, custom_dry_mix=dry)
    grid[:] = 0
    dry['N2'][0] = 0
    while c.rce_result.running:
        c.step()
        check_column(c, c.rce_result)
        # One endpoint is zero for oxygen. Nitrogen stays positive.
        a = np.clip(np.log(c.P / 1.e6) / np.log(.01), 0., 1.)
        np.testing.assert_allclose(c.f_i[:, 6] / c.f_i[:, 2], .75*a / .25**a, atol=1.e-12)
        assert c.f_i_surf[6] == 0.
        np.testing.assert_allclose(c.f_i_surf[2]*c.P_surf, 1.e6)
    np.testing.assert_array_equal(c.T, target)
    c.destroy_stepper()

    # A single pressure prescribes a constant ratio. Even a gas with a
    # saturation table stays dry if the user includes it in the group.
    dry = {'pressure': [1.e5], 'CO2': [4.], 'N2': [1.]}
    c.initialize_stepper([0., 4.e6, 1.e6, 0., 0., 0., 0.], 160., t, custom_dry_mix=dry)
    np.testing.assert_allclose(c.f_i[:, 1], .8)
    assert c.P_surf == 5.e6 and c.N_surface[1] == 0
    c.destroy_stepper()

    for bad in [{}, {'pressure': [1.]}, {'pressure': [1.], 'unknown': [1.]},
                {'pressure': [1., 2.], 'N2': [1., 2.]}, {'pressure': [1., 1.], 'N2': [1., 2.]},
                {'pressure': [0.], 'N2': [1.]}, {'pressure': [np.inf], 'N2': [1.]},
                {'pressure': [1.], 'N2': [-1.]}, {'pressure': [1.], 'N2': [np.nan]},
                {'pressure': [1.], 'N2': [0.]}, {'pressure': [2., 1.], 'N2': [1.]}]:
        with np.testing.assert_raises(clima.ClimaException):
            c.initialize_stepper(p, 290., t, custom_dry_mix=bad)
        assert not c.stepper_active()


def test_repelling_branch():
    # Both starts lie near the same unstable root. An unrestricted Newton
    # step would return to that root from either side.
    c = model(layers=20)
    c.rad.photon_scale_factor = 1.02
    options = clima.RCEOptions(dt_initial=1.e15)
    p = [1.e7, 0., 100., 0., 0., 0., 0.]
    for start, target in [(321.95, 263.701), (322.20, 439.237)]:
        r = c.solve_rce(p, start, np.full(20, 150.), options=options)
        assert r.converged and r.rejections['orientation'] > 0
        assert r.max_constraint_iterations >= 1
        assert r.jacobian_columns >= r.steps
        assert abs(c.T_surf - target) < .05
        check_column(c, r)


if __name__ == '__main__':
    test_hydrostatic_profile()
    test_stepper()
    test_initial_temperature_gaps()
    test_flux_tolerance()
    test_step_limit()
    test_stalled_and_restart()
    test_two_vapors()
    test_cold_methane()
    test_jacobian_and_thermal_check()
    test_dry_mixture()
    test_repelling_branch()
