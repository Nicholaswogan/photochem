"""Smoke test for the installed Clima Python wrapper. See README.md."""

import gc
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np

from photochem import clima


TEST_DIR = Path(__file__).resolve().parent


def test_clima_python_surface():
    """Clima's public arrays, nested views, and rebin utilities are usable."""
    c = clima.AdiabatClimate(
        str(TEST_DIR / "species.yaml"),
        str(TEST_DIR / "settings_adiabat.yaml"),
        str(TEST_DIR / "sun.txt"),
    )

    partial_pressures = 1.0e6 * np.array(
        [270.0, 400.0e-6, 1.0, 1.0e-10, 1.0e-10, 1.0e-10, 1.0e-10]
    )
    isr, olr = c.TOA_fluxes(280.0, partial_pressures)
    assert np.isfinite(isr) and isr > 0.0
    assert np.isfinite(olr) and olr > 0.0

    ng = len(c.species_names)
    npart = len(c.particle_names)
    nz = c.P.size
    assert c.f_i_surf.shape == (ng,)
    assert c.P.shape == c.T.shape == c.z.shape == c.dz.shape == (nz,)
    assert c.f_i.shape == c.densities.shape == (nz, ng)
    assert c.pdensities.shape == c.pradii.shape == (nz, npart)
    assert c.N_atmos.shape == c.N_surface.shape == (ng,)
    assert c.N_ocean.shape == (ng, ng)

    pressure_copy = c.P
    pressure_copy[0] = -1.0
    assert c.P[0] > 0.0

    relative_humidity = c.RH
    relative_humidity[0] = 0.75
    assert c.RH[0] != 0.75
    c.RH = relative_humidity
    assert c.RH[0] == 0.75

    c.convective_hysteresis_frac_on = 0.03
    c.convective_hysteresis_frac_off = 0.04
    c.convective_hysteresis_min = 0.002
    c.compute_solar_in_jac = True
    assert c.convective_hysteresis_frac_on == 0.03
    assert c.convective_hysteresis_frac_off == 0.04
    assert c.convective_hysteresis_min == 0.002
    assert c.compute_solar_in_jac
    c.rce_solve_strategy = clima.RCE_SOLVE_HYBRJ_ONLY
    assert c.rce_solve_strategy == clima.RCE_SOLVE_HYBRJ_ONLY
    assert clima.RCE_SOLVE_PTC_THEN_HYBRJ == 2
    assert clima.RCE_SOLVE_HYBRJ_THEN_PTC_THEN_HYBRJ == 3

    rad = c.rad
    assert rad.ir.wavl.shape == rad.ir.freq.shape
    assert rad.sol.wavl.shape == rad.sol.freq.shape
    assert rad.wrk_ir.fup_n.shape == (nz + 1,)
    assert rad.wrk_sol.fdn_n.shape == (nz + 1,)
    assert rad.wrk_ir.fup_a.shape[0] == nz + 1
    assert rad.wrk_ir.tau_band.shape[0] == nz

    np.testing.assert_allclose(c.P_edges[1:-1], np.sqrt(c.P[:-1] * c.P[1:]))
    assert c.P_edges[0] == c.P_surf and c.P_edges[-1] == c.P_top
    assert rad.f_total.shape == c.P_edges.shape
    np.testing.assert_allclose(rad.f_total, rad.wrk_sol.fdn_n - rad.wrk_sol.fup_n
                               + rad.wrk_ir.fdn_n - rad.wrk_ir.fup_n, atol=1.e-9)
    np.testing.assert_allclose(rad.f_total[-1], isr - olr)

    # Neither a negative stride nor a gap between elements is a C buffer.
    for view, name in [(c, "RH"), (c, "make_column_P_guess"), (rad, "zenith_u"),
                       (rad, "surface_albedo"), (rad, "surface_emissivity")]:
        size = getattr(view, name).size
        values = np.linspace(0.1, 0.9, 2 * size)[::-2]
        setattr(view, name, values)
        np.testing.assert_array_equal(getattr(view, name), values)
        with np.testing.assert_raises(clima.ClimaException):
            setattr(view, name, values[:-1])
    del view

    original_flux = rad.bolometric_flux()
    rad.set_bolometric_flux(0.9 * original_flux)
    np.testing.assert_allclose(rad.bolometric_flux(), 0.9 * original_flux)
    rad.set_bolometric_flux(original_flux)

    # A nested view owns the whole chain even if the caller drops c and rad.
    channel, work = rad.sol, rad.wrk_ir
    expected_edges, expected_flux = channel.wavl, work.fup_a
    del rad, c
    gc.collect()
    np.testing.assert_array_equal(channel.wavl, expected_edges)
    del channel
    gc.collect()
    np.testing.assert_array_equal(work.fup_a, expected_flux)

    values, errors = clima.rebin_with_errors(
        np.array([0.0, 1.0, 2.0]),
        np.array([2.0, 4.0]),
        np.array([1.0, 2.0]),
        np.array([0.0, 2.0]),
    )
    np.testing.assert_allclose(values, [3.0])
    np.testing.assert_allclose(errors, [np.sqrt(1.25)])


def test_custom_optical_properties():
    """The integer opacity mode reaches Fortran through the Python interface."""
    c = clima.AdiabatClimate(
        str(TEST_DIR / "species.yaml"),
        str(TEST_DIR / "settings_adiabat.yaml"),
        str(TEST_DIR / "sun.txt"),
    )
    partial_pressures = 1.0e6 * np.array(
        [270.0, 400.0e-6, 1.0, 1.0e-10, 1.0e-10, 1.0e-10, 1.0e-10]
    )
    baseline = c.TOA_fluxes(280.0, partial_pressures)
    wavelength = np.array([1.0, 1.0e9])
    pressure = np.array([1.0e9, 1.0e-9])
    dtau = np.zeros((2, 2))
    w0 = np.full((2, 2), 0.5)
    g0 = np.full((2, 2), 0.3)
    for mode in (1, 2):
        c.rad.set_custom_optical_properties(wavelength, pressure, dtau, w0, g0, tau_mode=mode)
        np.testing.assert_allclose(c.TOA_fluxes(280.0, partial_pressures), baseline)

    dtau[:] = 1.0e-6
    c.rad.set_custom_optical_properties(wavelength, pressure, dtau, w0, g0, tau_mode=1)
    c.TOA_fluxes(280.0, partial_pressures)
    per_cm_tau = c.rad.wrk_sol.tau_band
    c.rad.set_custom_optical_properties(wavelength, pressure, dtau, w0, g0, tau_mode=2)
    c.TOA_fluxes(280.0, partial_pressures)
    assert np.max(per_cm_tau - c.rad.wrk_sol.tau_band) > 1.0e-3

    # Sliced coordinate arrays must reach Fortran in the same order as copies.
    dtau[:] = [[1.0e-6, 2.0e-6], [3.0e-6, 4.0e-6]]
    c.rad.set_custom_optical_properties(wavelength, pressure, dtau, w0, g0, tau_mode=2)
    contiguous_flux = c.TOA_fluxes(280.0, partial_pressures)
    sliced_wavelength = np.array([1.0, 99.0, 1.0e9])[::2]
    sliced_pressure = np.array([1.0e-9, 99.0, 1.0e9])[::-2]
    c.rad.set_custom_optical_properties(sliced_wavelength, sliced_pressure, dtau, w0, g0, tau_mode=2)
    np.testing.assert_allclose(c.TOA_fluxes(280.0, partial_pressures), contiguous_flux)

    # Invalid replacements must preserve the installed prescription.
    for changes in (
            {'tau_mode': -1}, {'wv': wavelength[:1]},
            {'wv': wavelength[::-1]}, {'P': pressure[::-1]},
            {'P': np.array([np.nan, 1.0])},
            {'dtau': -dtau}, {'dtau': np.full((2, 2), np.nan)},
            {'w0': w0 + 1.0}, {'g0': g0 + 1.0},
            {'dtau': np.zeros((1, 2))}):
        args = dict(wv=wavelength, P=pressure, dtau=dtau, w0=w0, g0=g0, tau_mode=2)
        args.update(changes)
        try:
            c.rad.set_custom_optical_properties(**args)
        except clima.ClimaException:
            pass
        else:
            raise AssertionError('Invalid custom optical properties were accepted')
        np.testing.assert_allclose(c.TOA_fluxes(280.0, partial_pressures), contiguous_flux)
    c.rad.unset_custom_optical_properties()
    np.testing.assert_allclose(c.TOA_fluxes(280.0, partial_pressures), baseline)


def test_independent_opacity_grids():
    """A one-point quadrature gives an exact sum of clipped affine log-k tables."""
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        tables = root / "kdistributions"
        tables.mkdir()
        settings = root / "settings.yaml"
        base = (TEST_DIR / "settings_rce.yaml").read_text().split("  opacities:")[0]
        settings.write_text(base + "  opacities: {k-distributions: [H2O, CO2, N2]}\n")
        edges = np.array([0.2, 1., 50.])  # microns
        with h5py.File(tables / "bins.h5", "w") as h:
            h["sol_wavl"] = edges[:2]
            h["ir_wavl"] = edges[1:]

        # CO2 shares only the low-temperature prefix. N2 has different axes.
        axes = [([-6., 0.], [180., 220., 320.]), ([-6., 0.], [180., 220.]),
                ([-3., -1., 0.], [210., 310.])]
        for name, (lp, temp) in zip(("H2O", "CO2", "N2"), axes):
            with h5py.File(tables / (name + ".h5"), "w") as h:
                h["wavelengths"], h["weights"] = edges, [1.]
                h["log10P"], h["T"] = lp, temp
                logk = -25 + 0.1 * np.array(lp) + 0.002 * np.array(temp)[:, None]
                h["log10k"] = np.stack([logk, logk + 1])[..., None]

        def build():
            return clima.AdiabatClimate(str(TEST_DIR / "species.yaml"), str(settings),
                                        str(TEST_DIR / "sun.txt"), data_dir=tmp)

        c = build()
        c.TOA_fluxes(290., np.array([270.e6, 1.e5, 1.e6, 0., 0., 0., 0.]))
        tau = np.zeros_like(c.T)
        for i, (lp, temp) in enumerate(axes):
            p = np.clip(np.log10(c.P / 1.e6), lp[0], lp[-1])
            t = np.clip(c.T, temp[0], temp[-1])
            tau += 10**(-25 + 0.1 * p + 0.002 * t) * c.densities[:, i] * c.dz
        np.testing.assert_allclose(c.rad.wrk_sol.tau_band[:, 0], tau, rtol=1.e-12)
        np.testing.assert_allclose(c.rad.wrk_ir.tau_band[:, 0], 10 * tau, rtol=1.e-12)

        # Reject inconsistent tables at construction, before any array indexing.
        with h5py.File(tables / "N2.h5", "r+") as h:
            h["log10P"][1] = 1.
        with np.testing.assert_raises_regex(clima.ClimaException, "log10P"):
            build()
        settings.write_text(base + "  opacities: {CIA: false}\n")
        with np.testing.assert_raises_regex(clima.ClimaException, "k-distributions"):
            build()


def main():
    test_clima_python_surface()
    test_custom_optical_properties()
    test_independent_opacity_grids()


if __name__ == "__main__":
    main()
