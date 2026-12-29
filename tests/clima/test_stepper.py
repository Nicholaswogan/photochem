"""Public RCE API tests, also runnable directly without pytest."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from photochem import clima

HERE = Path(__file__).resolve().parent


def model(double=True, layers=12):
    with TemporaryDirectory() as tmp:
        settings = Path(tmp) / "settings.yaml"
        settings.write_text((HERE / "settings_rce.yaml").read_text().replace(
            "number-of-layers: 50", f"number-of-layers: {layers}"))
        c = clima.AdiabatClimate(str(HERE / "species.yaml"), str(settings),
                                 str(HERE / "sun.txt"), double_radiative_grid=double)
    c.P_top = 100.0
    return c


def check_column(c, result, stride):
    np.testing.assert_allclose(c.f_i.sum(axis=1), 1., atol=1e-12, rtol=0)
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
    solver = c.rce
    p = np.array([1.e7, 0., 100., 0., 0., 0., 0.])
    initial = np.full(24, 190.)[::2]
    with np.testing.assert_raises(clima.ClimaException):
        solver.step()
    with np.testing.assert_raises(clima.ClimaException):
        solver.initialize_stepper(p[:-1], 260., initial)
    assert not solver.active
    solver.initialize_stepper(p, 260., initial)
    with np.testing.assert_raises(clima.ClimaException):
        solver.solve(p, 260., initial)
    before = solver.result
    assert before.steps == 0 and before.status == 'running'
    previous = 0.
    while solver.result.status == 'running':
        time = solver.step()
        r = solver.result
        assert time == previous + r.dt and r.dt > 0
        previous = time
        check_column(c, r, 2)
    assert solver.converged and before.steps == 0
    profile = c.T
    solver.destroy_stepper()
    solver.destroy_stepper()
    assert not solver.active
    assert solver.result.converged
    full = c.rce.solve(p, 260., initial)
    assert full.converged and full.steps == r.steps
    assert full.pseudo_time == previous
    np.testing.assert_allclose(c.T, profile, rtol=1e-11)
    restart = solver.solve(p, c.T_surf, c.T)
    assert restart.converged and restart.steps == 0


def test_limit_and_single_grid():
    c = model(False)
    c.surface_heat_flow = 1000.
    c.rce.options.max_steps = 1
    p = [0., 1.e4, 1.e6, 0., 0., 0., 0.]
    result = c.rce.solve(p, 300., np.full(12, 200.), save_history=True)
    assert len(result.history) == 2 and result.history[-1].T_surf == c.T_surf
    assert result.status == 'max_steps' and result.steps == 1
    assert not c.rce.active
    check_column(c, result, 1)
    c.rce.options.max_steps = 0
    with np.testing.assert_raises(clima.ClimaException):
        c.rce.solve(p, 300., c.T)


def test_stalled_and_restart():
    c = model()
    s = c.rce
    with np.testing.assert_raises(clima.ClimaException):
        _ = s.result
    p = [1.e7, 0., 100., 0., 0., 0., 0.]
    s.options.dt_initial = 1.e-8  # below the integration cutoff
    s.initialize_stepper(p, 260., np.full(12, 190.))
    s.options.dt_initial = 1.e5  # applies to the next integration
    initial = c.T
    assert s.step() == 0.
    assert s.result.status == 'stalled' and s.result.steps == 0
    np.testing.assert_array_equal(c.T, initial)
    check_column(c, s.result, 2)
    with np.testing.assert_raises(clima.ClimaException):
        s.step()
    s.destroy_stepper()
    assert s.solve(p, c.T_surf, c.T).converged


def test_two_vapors():
    c = model(layers=20)
    c.rad.photon_scale_factor = 0.4
    p = [270.e6, 5.e6, 1.e6, 0., 0., 0., 0.]
    guess = np.maximum(150., 245. * (100. / 6.e6)**((np.arange(20) + .5)*.16/20))
    result = c.rce.solve(p, 245., guess)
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
    c.rce.options.dt_initial = 1.e15
    p = [1.e7, 0., 100., 0., 0., 0., 0.]
    for start, target in [(327.4, 263.924), (327.7, 419.138)]:
        r = c.rce.solve(p, start, np.full(20, 150.))
        assert r.converged and r.rejected > 0
        assert abs(c.T_surf - target) < .05
        check_column(c, r, 2)


if __name__ == '__main__':
    test_stepper()
    test_limit_and_single_grid()
    test_stalled_and_restart()
    test_two_vapors()
    test_repelling_branch()
