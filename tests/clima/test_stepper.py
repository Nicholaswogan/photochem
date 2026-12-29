"""Public RCE API tests, also runnable directly without pytest."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from photochem import clima

HERE = Path(__file__).resolve().parent


def model(double=None, layers=12, backend="legacy", grid=None):
    with TemporaryDirectory() as tmp:
        settings = Path(tmp) / "settings.yaml"
        settings.write_text((HERE / "settings_rce.yaml").read_text().replace(
            "number-of-layers: 50", f"number-of-layers: {layers}"))
        c = clima.AdiabatClimate(str(HERE / "species.yaml"), str(settings),
                                 str(HERE / "sun.txt"), double_radiative_grid=double,
                                 radiation_backend=backend, radiation_grid=grid)
    c.P_top = 100.0
    return c


def check_column(c, result, stride):
    np.testing.assert_allclose(c.f_i.sum(axis=1), 1., atol=1e-12, rtol=0)
    assert sum(result.rejections.values()) == result.rejected
    assert result.max_constraint_iterations <= result.linear_solves
    assert result.radiation_calls == 1 + result.jacobian_columns + result.steps + (result.status == 'stalled')
    assert np.all(c.f_i >= 0) and np.all(np.diff(c.P) < 0)
    assert np.all(result.temperature_gap >= 0)
    np.testing.assert_array_equal(result.temperature_gap == 0, c.convecting_with_below)
    lw, sw = c.rad.wrk_ir, c.rad.wrk_sol
    flux = (sw.fdn_n - sw.fup_n + lw.fdn_n - lw.fup_n + c.surface_heat_flow) * 1e-3
    flux = flux[:stride * len(c.T) + 1:stride]
    np.testing.assert_allclose(result.top_imbalance, flux[-1], atol=1e-10)
    expected = max(abs(flux[-1]), -min(flux),
                   np.max(abs(flux[:-1][~c.convecting_with_below]), initial=0.))
    np.testing.assert_allclose(result.flux_error, expected, atol=1e-10)
    if result.convective_flux is not None:
        assert np.all(result.convective_flux >= 0)
        assert np.all(result.temperature_gap * result.convective_flux == 0)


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
                       ('max_temperature_change', float('inf')), ('max_temperature_error', 0.)]:
        with np.testing.assert_raises(clima.ClimaException):
            c.initialize_stepper(p, 260., initial, options=clima.RCEOptions(**{key: value}))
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
        check_column(c, r, 2)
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
    check_column(c, result, 2)


def test_radiation_backend():
    with np.testing.assert_raises(clima.ClimaException):
        model(backend="invalid")
    p = [270.e6, 1.e4, 1.e6, 0., 0., 0., 0.]
    options = clima.RCEOptions(max_steps=2, max_temperature_error=.001)
    legacy = model()
    adding = model(backend="adding")
    for c in (legacy, adding):
        c.tidally_locked_dayside = True
        r = c.solve_rce(p, 300., np.full(12, 160.), options=options)
        assert r.steps == 2 and r.rejected > 0
        check_column(c, r, 2)
    np.testing.assert_allclose(adding.T, legacy.T, atol=1.e-5)
    np.testing.assert_allclose(adding.f_i, legacy.f_i, atol=1.e-8)
    np.testing.assert_allclose(adding.rad.wrk_sol.fdn_n, legacy.rad.wrk_sol.fdn_n, rtol=1.e-7)

    # A stalled attempt must leave accepted diagnostics intact.
    options = clima.RCEOptions(dt_initial=1.e-8)
    adding.initialize_stepper(p, 300., np.full(12, 160.), options=options)
    before = adding.rad.wrk_ir.fup_n
    adding.step()
    assert adding.rce_result.status == 'stalled'
    np.testing.assert_array_equal(before, adding.rad.wrk_ir.fup_n)
    check_column(adding, adding.rce_result, 2)
    adding.destroy_stepper()


def test_centered_grid():
    with np.testing.assert_raises(clima.ClimaException):
        model(grid="centered")
    with np.testing.assert_raises(clima.ClimaException):
        model(double=True, backend="adding", grid="single")
    with np.testing.assert_raises(clima.ClimaException):
        model(backend="adding", grid="unknown")

    p = [0., 1.e4, 1.e6, 0., 0., 0., 0.]
    centered = model(backend="adding", grid="centered")
    single = model(backend="adding", grid="single")
    for c in (centered, single):
        c.initialize_stepper(p, 300., np.full(12, 220.))
        assert c.rad.wrk_ir.fup_n.shape == (13,)
        assert c.rad.wrk_sol.tau_band.shape[0] == 12
        check_column(c, c.rce_result, 1)
        c.destroy_stepper()
    # Both use the same physical optics and solar geometry. Only the
    # thermal source changes on switching from single to centered.
    np.testing.assert_array_equal(centered.rad.wrk_ir.tau_band, single.rad.wrk_ir.tau_band)
    np.testing.assert_array_equal(centered.rad.wrk_sol.fdn_n, single.rad.wrk_sol.fdn_n)
    assert np.max(abs(centered.rad.wrk_ir.fup_n-single.rad.wrk_ir.fup_n)) > 1.
    result = centered.solve_rce(p, 300., np.full(12, 220.))
    assert result.converged
    check_column(centered, result, 1)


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


def test_limit_and_single_grid():
    c = model(False)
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
    check_column(c, result, 1)
    options.max_steps = 0
    with np.testing.assert_raises(clima.ClimaException):
        c.solve_rce(p, 300., c.T, options=options)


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
    check_column(c, result, 2)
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
    assert result.converged and abs(c.T_surf - 251.023) < .05
    check_column(c, result, 2)
    # Simultaneous rainout reduces both vapor abundances relative to N2.
    ratios = c.f_i[:, :2] / c.f_i[:, 2:3]
    assert np.any(np.all(np.diff(ratios, axis=0) < -1.e-9, axis=1))


def test_repelling_branch():
    # Both starts lie near the same unstable root. An unrestricted Newton
    # step would return to that root from either side.
    c = model(layers=20)
    c.rad.photon_scale_factor = 1.02
    options = clima.RCEOptions(dt_initial=1.e15)
    p = [1.e7, 0., 100., 0., 0., 0., 0.]
    for start, target in [(327.4, 263.924), (327.7, 419.138)]:
        r = c.solve_rce(p, start, np.full(20, 150.), options=options)
        assert r.converged and r.rejections['orientation'] > 0
        assert r.max_constraint_iterations >= 1
        assert r.jacobian_columns >= r.steps
        assert abs(c.T_surf - target) < .05
        check_column(c, r, 2)


if __name__ == '__main__':
    test_stepper()
    test_radiation_backend()
    test_centered_grid()
    test_initial_temperature_gaps()
    test_limit_and_single_grid()
    test_stalled_and_restart()
    test_two_vapors()
    test_repelling_branch()
