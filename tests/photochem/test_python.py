"""Smoke test for the installed Python wrappers. See README.md."""

import tempfile
import copy
import ctypes
from dataclasses import replace
import gc
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import photochem
from photochem import clima, equilibrate
from photochem import EvoAtmosphere, EvoAtmosphereState, PhotoException, zahnle_earth
from photochem.utils import stars

TEST_DIR = Path(__file__).resolve().parent
DATA_DIR = TEST_DIR.parent.parent / "data"


def fixture_file(filename):
    return str(TEST_DIR / filename)


def test_package_version_ownership():
    assert isinstance(photochem.__version__, str)
    assert not hasattr(clima, "__version__")
    assert not hasattr(equilibrate, "__version__")


def test_runtime_data_defaults():
    """Photochem and Clima resolve their default installed data package."""
    assert Path(photochem.DATA_DIR).is_dir()
    assert Path(zahnle_earth).is_file()

    pc = EvoAtmosphere(
        zahnle_earth,
        fixture_file("settings.yaml"),
        fixture_file("sun.txt"),
        fixture_file("atmosphere.txt"),
    )
    assert pc.atmosphere_initialized

    clima_test_dir = TEST_DIR.parent / "clima"
    c = clima.AdiabatClimate(
        str(clima_test_dir / "species.yaml"),
        str(clima_test_dir / "settings_adiabat.yaml"),
        str(clima_test_dir / "sun.txt"),
        double_radiative_grid=False,
    )
    assert c.P.size > 0


def test_rhs_and_solver_jacobian():
    pc = EvoAtmosphere(
        zahnle_earth,
        fixture_file("settings.yaml"),
        fixture_file("sun.txt"),
        fixture_file("atmosphere.txt"),
    )
    pc.clear_press_temp_edd_profile()
    usol = pc.wrk.usol
    nq, nz = usol.shape
    nominal_flux = pc.var.photon_flux
    callback_type = ctypes.CFUNCTYPE(
        None, ctypes.c_double, ctypes.c_int32, ctypes.POINTER(ctypes.c_double)
    )
    times = []

    @callback_type
    def photon_flux(t, nw, flux):
        times.append(t)
        np.ctypeslib.as_array(flux, shape=(nw,))[:] = t * nominal_flux

    pc.var.photon_flux_fcn = SimpleNamespace(
        ctypes=photon_flux, address=ctypes.cast(photon_flux, ctypes.c_void_p).value
    )
    original = usol.copy()
    band = pc.jacobian(usol, t=2.0)
    assert pc.wrk.tn == 2.0
    rhs = pc.right_hand_side(usol, t=1.0)
    assert pc.wrk.tn == 1.0
    assert times == [2.0, 1.0]
    np.testing.assert_array_equal(usol, original)
    assert band.shape == (3*nq + 1, nq*nz)
    assert rhs.shape == (nq, nz)
    assert np.isfinite(band).all() and np.isfinite(rhs).all()
    pc.var.photon_flux_fcn = None

    fixed = np.flatnonzero(pc.var.lowerboundcond == photochem.PressureBC)
    assert fixed.size > 0
    np.testing.assert_array_equal(rhs[fixed, 0], 0.0)
    for evaluate, expected in ((pc.right_hand_side, rhs), (pc.jacobian, band)):
        assert expected.flags.f_contiguous
        np.testing.assert_array_equal(
            evaluate(np.ascontiguousarray(usol), t=2.0), evaluate(usol, t=2.0)
        )
        with np.testing.assert_raises_regex(PhotoException, "shape"):
            evaluate(usol.T, t=1.0)
        with np.testing.assert_raises_regex(PhotoException, "finite"):
            evaluate(usol, t=np.nan)
        invalid = usol.copy()
        invalid[0, 0] = np.nan
        with np.testing.assert_raises_regex(PhotoException, "NaNs"):
            evaluate(invalid, t=1.0)

    pc.initialize_stepper(usol)
    try:
        for evaluate in (pc.right_hand_side, pc.jacobian):
            with np.testing.assert_raises_regex(PhotoException, "destroy_stepper"):
                evaluate(usol, t=1.0)
    finally:
        pc.destroy_stepper()


def test_typed_reaction_rates():
    from photochem import ElementaryRate, FalloffRate, FalloffType, ThreeBodyRate

    inputs = tuple(fixture_file(name) for name in ("settings.yaml", "sun.txt", "atmosphere.txt"))
    pc = EvoAtmosphere(zahnle_earth, *inputs)
    state = pc.wrk.usol
    equations = pc.dat.reaction_equations
    ids = [
        equations.index("CH4 + OH => CH3 + H2O"),
        equations.index("C2H2OH + M => CH2CHO + M"),
        equations.index("H + H + M => H2 + M"),
    ]
    nominal = [pc.get_reaction_rate(i) for i in ids]
    assert tuple(type(rate) for rate in nominal) == (ElementaryRate, ThreeBodyRate, FalloffRate)
    baseline = pc.right_hand_side(state, 0.0)
    baseline_rates = pc.wrk.rx_rates
    elementary, three_body, falloff = nominal
    replacements = [
        replace(elementary, Ea=elementary.Ea + 100.0),
        replace(three_body, default_efficiency=0.5),
        replace(falloff, A0=2 * falloff.A0),
    ]
    for index, rate in zip(ids, replacements):
        pc.update_reaction_rate(index, rate)
        assert pc.get_reaction_rate(index) == rate

    # A manually constructed replacement can omit collider settings.
    updated_three_body = replacements[1]
    pc.update_reaction_rate(
        ids[1], ThreeBodyRate(updated_three_body.A, updated_three_body.b, updated_three_body.Ea)
    )
    assert pc.get_reaction_rate(ids[1]) == updated_three_body

    mechanism = Path(zahnle_earth).read_text()
    edits = (
        ("A: 2.578403e-17, b: 1.83, Ea: 1396.0", "A: 2.578403e-17, b: 1.83, Ea: 1496.0"),
        ("type: three-body\n  rate-constant: {A: 1.0e-10, b: 0.0, Ea: 1500.0}",
         "type: three-body\n  default-efficiency: 0.5\n  rate-constant: {A: 1.0e-10, b: 0.0, Ea: 1500.0}"),
        ("A: 2.696221e-31, b: -0.6, Ea: 0.0", "A: 5.392442e-31, b: -0.6, Ea: 0.0"),
    )
    for old, new in edits:
        assert mechanism.count(old) == 1
        mechanism = mechanism.replace(old, new)
    with tempfile.TemporaryDirectory() as temp:
        edited_file = Path(temp) / "mechanism.yaml"
        edited_file.write_text(mechanism)
        edited = EvoAtmosphere(str(edited_file), *inputs)

    np.testing.assert_array_equal(pc.right_hand_side(state, 0.0), edited.right_hand_side(state, 0.0))
    np.testing.assert_array_equal(pc.wrk.rx_rates, edited.wrk.rx_rates)
    np.testing.assert_array_equal(pc.jacobian(state, 0.0), edited.jacobian(state, 0.0))
    ratio = pc.wrk.rx_rates[:, ids[2]] / baseline_rates[:, ids[2]]
    assert np.ptp(ratio) > 0.0  # Changing just A0 changes the shape of the curve.

    for index, invalid, message in (
        (ids[0], three_body, "rate type"),
        (ids[0], replace(elementary, Ea=np.nan), "finite"),
        (ids[1], replace(three_body, efficiencies={"N2": 0.5}), "collider species"),
        (ids[2], replace(falloff, falloff_type=FalloffType.JPLFalloff), "falloff type"),
    ):
        before = pc.get_reaction_rate(index)
        with np.testing.assert_raises_regex(PhotoException, message):
            pc.update_reaction_rate(index, invalid)
        assert pc.get_reaction_rate(index) == before
    for index in (pc.dat.photonums[0] - 1, equations.index("CH3 + H2O => CH4 + OH")):
        with np.testing.assert_raises_regex(PhotoException, "does not support"):
            pc.get_reaction_rate(index)

    pc.initialize_stepper(state)
    try:
        with np.testing.assert_raises_regex(PhotoException, "destroy_stepper"):
            pc.update_reaction_rate(ids[0], elementary)
    finally:
        pc.destroy_stepper()

    for index, rate in zip(ids, nominal):
        pc.update_reaction_rate(index, rate)
    np.testing.assert_array_equal(pc.right_hand_side(state, 0.0), baseline)


def test_reaction_rate_multipliers():
    inputs = tuple(fixture_file(name) for name in ("settings.yaml", "sun.txt", "atmosphere.txt"))
    pc = EvoAtmosphere(zahnle_earth, *inputs)
    nominal = EvoAtmosphere(zahnle_earth, *inputs)
    state = pc.wrk.usol
    equations = pc.dat.reaction_equations
    thermal = equations.index("CH4 + OH => CH3 + H2O")
    reverse = equations.index("CH3 + H2O => CH4 + OH")
    falloff = equations.index("H + H + M => H2 + M")
    falloff_reverse = equations.index("H2 + M => H + H + M")
    photolysis = pc.dat.photonums[0] - 1
    baseline = pc.right_hand_side(state, 0.0)
    baseline_rates = pc.wrk.rx_rates
    baseline_jacobian = pc.jacobian(state, 0.0)

    # Double the Arrhenius coefficient and both limits of the falloff curve
    # in an independent mechanism, using the same state and forcing.
    mechanism = Path(zahnle_earth).read_text()
    thermal_entry = (
        "- equation: CH4 + OH <=> CH3 + H2O\n"
        "  rate-constant: {A: 2.578403e-17, b: 1.83, Ea: 1396.0}"
    )
    falloff_entry = (
        "- equation: H + H (+ M) <=> H2 (+ M)\n"
        "  type: falloff\n"
        "  low-P-rate-constant: {A: 2.696221e-31, b: -0.6, Ea: 0.0}\n"
        "  high-P-rate-constant: {A: 1.0e-12, b: 0.0, Ea: 0.0}"
    )
    assert mechanism.count(thermal_entry) == mechanism.count(falloff_entry) == 1
    mechanism = mechanism.replace(thermal_entry, thermal_entry.replace("2.578403e-17", "5.156806e-17"))
    mechanism = mechanism.replace(
        falloff_entry, falloff_entry.replace("2.696221e-31", "5.392442e-31").replace("1.0e-12", "2.0e-12")
    )
    with tempfile.TemporaryDirectory() as tmp:
        edited_path = Path(tmp) / "mechanism.yaml"
        edited_path.write_text(mechanism)
        edited = EvoAtmosphere(str(edited_path), *inputs)

    pc.set_reaction_rate_multiplier(thermal, 0.5)
    pc.set_reaction_rate_multiplier(thermal, 2.0)
    pc.set_reaction_rate_multiplier(falloff, 2.0)
    perturbed = pc.right_hand_side(state, 0.0)
    assert np.any(perturbed != baseline)
    expected_rates = baseline_rates.copy()
    expected_rates[:, [thermal, reverse, falloff, falloff_reverse]] *= 2.0
    np.testing.assert_allclose(pc.wrk.rx_rates, expected_rates, rtol=1e-14, atol=0.0)
    np.testing.assert_allclose(perturbed, edited.right_hand_side(state, 0.0), rtol=1e-13, atol=0.0)
    np.testing.assert_allclose(
        pc.jacobian(state, 0.0), edited.jacobian(state, 0.0), rtol=1e-13, atol=0.0
    )
    np.testing.assert_array_equal(nominal.right_hand_side(state, 0.0), baseline)

    for invalid_index in (-1, len(equations)):
        with np.testing.assert_raises_regex(PhotoException, "out of range"):
            pc.set_reaction_rate_multiplier(invalid_index, 2.0)
    for unsupported_index in (photolysis, reverse):
        with np.testing.assert_raises_regex(PhotoException, "forward non-photolysis"):
            pc.set_reaction_rate_multiplier(unsupported_index, 2.0)
    for invalid_factor in (0.0, -1.0, np.nan, np.inf):
        with np.testing.assert_raises_regex(PhotoException, "positive and finite"):
            pc.set_reaction_rate_multiplier(thermal, invalid_factor)

    pc.initialize_stepper(state)
    try:
        with np.testing.assert_raises_regex(PhotoException, "destroy_stepper"):
            pc.set_reaction_rate_multiplier(thermal, 1.0)
        assert pc.step() > 0.0
    finally:
        pc.destroy_stepper()

    pc.set_reaction_rate_multiplier(thermal, 1.0)
    pc.set_reaction_rate_multiplier(falloff, 1.0)
    np.testing.assert_array_equal(pc.right_hand_side(state, 0.0), baseline)
    np.testing.assert_array_equal(pc.jacobian(state, 0.0), baseline_jacobian)


def test_packaged_solar_spectrum():
    """The modern-Sun spectrum is reproducible without network access."""
    requests_get = stars.requests.get

    def reject_network_request(*args, **kwargs):
        raise AssertionError("solar_spectrum attempted a network request")

    stars.requests.get = reject_network_request
    try:
        wavelength, flux = stars.solar_spectrum()
    finally:
        stars.requests.get = requests_get

    assert wavelength.dtype == np.float64
    assert flux.dtype == np.float64
    assert wavelength.shape == flux.shape
    assert np.all(np.isfinite(wavelength))
    assert np.all(np.isfinite(flux))
    assert np.all(np.diff(wavelength) > 0.0)
    assert np.all(flux >= 0.0)
    np.testing.assert_allclose(wavelength[[0, -1]], [1.0, 1.0e5])
    np.testing.assert_allclose(
        np.trapezoid(flux, wavelength),
        1.3874613276e6,
        rtol=1.0e-8,
    )


def test_component_error_contracts():
    """Compiled-model failures use their component-specific exceptions."""
    try:
        clima.rebin(
            np.array([1.0, 2.0]),
            np.array([1.0, 2.0]),
            np.array([1.0, 2.0]),
        )
    except clima.ClimaException as exc:
        assert "old_bins" in str(exc)
    else:
        raise AssertionError("invalid rebin input did not raise ClimaException")


def test_exposed_photochem_state():
    """Useful prepared-state diagnostics are available through Python."""
    pc = _make_file_atmosphere()

    formation = pc.dat.particle_formation_method
    gas_phase = pc.dat.particle_gas_phase
    assert formation.shape == (pc.dat.np,)
    assert np.issubdtype(formation.dtype, np.integer)
    assert len(gas_phase) == pc.dat.np
    assert np.all(np.isin(formation, [photochem.CondensingParticle,
                                    photochem.ReactionParticle]))
    for method, gas in zip(formation, gas_phase):
        if method == photochem.CondensingParticle:
            assert gas in pc.dat.species_names[pc.dat.np:pc.dat.nsp]
        else:
            assert gas == ""
    water = pc.dat.species_names.index("H2Oaer")
    assert formation[water] == photochem.CondensingParticle
    assert gas_phase[water] == "H2O"
    optics = pc.dat.particle_optical_prop
    assert len(optics) == pc.dat.np
    haze = pc.dat.species_names.index("HCaer1")
    assert optics[haze] == "khare1984"
    optics[haze] = "none"
    assert pc.dat.particle_optical_prop[haze] == "khare1984"
    try:
        pc.dat.particle_optical_prop = optics
    except AttributeError:
        pass
    else:
        raise AssertionError('Particle optical metadata must be read-only')

    for name, value in [("surface_albedo", 0.3), ("photon_scale_factor", 0.8)]:
        original = getattr(pc.var, name)
        assert np.isfinite(original)
        setattr(pc.var, name, value)
        assert getattr(pc.var, name) == value
        setattr(pc.var, name, original)

    assert pc.dat.gas_rainout
    assert pc.var.rainfall_rate == 1.0
    assert pc.var.dz.shape == (pc.var.nz,)
    assert np.all(np.isfinite(pc.var.dz))
    assert np.all(pc.var.dz > 0.0)

    diagnostics = (
        (pc.wrk.scale_height, (pc.var.nz,)),
        (pc.wrk.wfall, (pc.dat.np, pc.var.nz)),
        (pc.wrk.gas_sat_den, (pc.dat.np, pc.var.nz)),
        (pc.wrk.molecules_per_particle, (pc.dat.np, pc.var.nz)),
        (pc.wrk.rainout_rates, (pc.dat.nq, pc.var.nz)),
    )
    for values, shape in diagnostics:
        assert values.shape == shape
        assert np.all(np.isfinite(values))

    assert np.all(pc.wrk.scale_height > 0.0)
    assert np.all(pc.wrk.wfall >= 0.0)
    assert np.all(pc.wrk.gas_sat_den >= 0.0)
    assert np.all(pc.wrk.molecules_per_particle >= 0.0)
    assert np.all(pc.wrk.rainout_rates >= 0.0)
    assert np.all(pc.wrk.rainout_rates[:, pc.var.trop_ind:] == 0.0)

    no_particles = EvoAtmosphere(
        fixture_file("no_particle_test.yaml"),
        fixture_file("test_settings_minimal.yaml"),
        fixture_file("sun.txt"),
        data_dir=str(DATA_DIR),
    )
    assert no_particles.dat.particle_formation_method.shape == (0,)
    assert np.issubdtype(no_particles.dat.particle_formation_method.dtype, np.integer)
    assert no_particles.dat.particle_gas_phase == []
    assert no_particles.dat.particle_optical_prop == []
    z = np.array([0.0, 5.0e6, 1.0e7])
    no_particles.initialize_atmosphere_z(
        z,
        np.array([300.0, 240.0, 180.0]),
        np.array([1.0e5, 1.0e6, 1.0e7]),
        1.0e6,
        {"H2": np.ones(z.size)},
    )
    assert not no_particles.dat.gas_rainout
    assert no_particles.wrk.wfall.shape == (0, no_particles.var.nz)
    assert no_particles.wrk.gas_sat_den.shape == (0, no_particles.var.nz)
    assert no_particles.wrk.molecules_per_particle.shape == (
        0, no_particles.var.nz
    )
    assert np.all(no_particles.wrk.rainout_rates == 0.0)


def test_solver_controls_api():
    """All active CVODE and robust-restart controls round-trip through Python."""
    pc = _make_file_atmosphere()

    assert pc.var.initial_dt == 1.0e-6
    assert pc.var.max_err_test_failures == 15
    assert pc.var.max_order == 5
    assert pc.var.reinit_min_density == 1.0e-40

    controls = {
        "initial_dt": 2.0e-6,
        "max_err_test_failures": 12,
        "max_order": 4,
        "reinit_min_density": 2.0e-40,
    }
    for name, value in controls.items():
        setattr(pc.var, name, value)
        assert getattr(pc.var, name) == value


def _make_file_atmosphere():
    pc = EvoAtmosphere(
        zahnle_earth,
        fixture_file("settings.yaml"),
        fixture_file("sun.txt"),
        fixture_file("atmosphere.txt"),
        data_dir=str(DATA_DIR),
    )
    pc.var.verbose = 0
    return pc


def _assert_state_dict_equal(left, right):
    assert left.keys() == right.keys()
    for key in left:
        assert isinstance(right[key], np.ndarray), key
        assert left[key].shape == right[key].shape, key
        np.testing.assert_array_equal(left[key], right[key], err_msg=key)


def _expect_state_error(function, *args, **kwargs):
    try:
        function(*args, **kwargs)
    except PhotoException as exc:
        return str(exc)
    raise AssertionError('Invalid atmospheric state operation was accepted')


def test_model_state_round_trips():
    """Snapshots survive model destruction and NumPy/HDF5 round trips."""
    with tempfile.TemporaryDirectory() as tmp:
        for particles in (False, True):
            mechanism = str(DATA_DIR / 'reaction_mechanisms/zahnle_earth.yaml') if particles else fixture_file('no_particle_test.yaml')
            for mode in (-1, 0, 1):
                pc = EvoAtmosphere(
                    mechanism, fixture_file('test_settings_minimal.yaml'),
                    fixture_file('sun.txt'), fixture_file('atmosphere.txt'), data_dir=str(DATA_DIR),
                )
                if mode >= 0:
                    pressure = np.array([2 * pc.wrk.surface_pressure * 1e6, 0.5 * pc.wrk.pressure_hydro[-1]])
                    pc.set_press_temp_edd_profile(
                        pressure, np.array([300., 180.]), np.array([3e7, 4e5]),
                        mode=mode, maintain_toa_pressure=mode == 0, target_pressure=0.2,
                    )
                state = pc.model_state()
                original = state.to_dict()
                assert all(isinstance(value, np.ndarray) for value in original.values())
                assert original['species_names'].dtype == np.dtype('S20')
                np.testing.assert_array_equal(original['species_names'], np.array(pc.dat.species_names, dtype='S20'))
                assert original['usol'].shape == (pc.dat.nq, pc.var.nz)
                assert original['particle_radius'].shape == (pc.dat.np, pc.var.nz)
                assert original['ng'] == pc.dat.ng
                assert original['nsl'] == pc.dat.nsl
                np.testing.assert_array_equal(original['usol'], pc.wrk.usol)
                inputs = {key: value.copy() for key, value in original.items()}
                inputs['temperature'] *= 1.001
                inputs['edd'] *= 1.002
                inputs['particle_radius'] *= 1.1
                inputs['usol'][-1, 1] = -1e-40
                inputs['profile_temperature_tol'] = np.array(0.004)
                inputs['profile_edd_tol'] = np.array(0.03)
                inputs['profile_extreme_factor'] = np.array(9.)
                if mode >= 0:
                    inputs['profile_hydro_pressure'] = np.array(0, dtype=np.int32)
                    inputs['toa_target_pressure'] = np.array(0.25)
                    inputs['toa_pressure_factor'] = np.array(2.)
                    inputs['toa_extreme_pressure_factor'] = np.array(8.)
                if mode < 0:
                    # Preserve allocated-empty separately from unallocated arrays.
                    inputs['profile_pressure_allocated'] = np.array(1, dtype=np.int32)
                constructed = EvoAtmosphereState.from_dict(inputs)
                expected = {key: value.copy() for key, value in inputs.items()}
                inputs['temperature'] += 10.
                inputs['species_names'][0] = b'changed'
                inputs['profile_temperature'] += 10.
                _assert_state_dict_equal(constructed.to_dict(), expected)
                _assert_state_dict_equal(state.to_dict(), original)
                pc.initialize_from_state(constructed)
                np.testing.assert_array_equal(pc.var.temperature, expected['temperature'])
                _assert_state_dict_equal(state.to_dict(), original)
                del pc
                gc.collect()
                _assert_state_dict_equal(constructed.to_dict(), expected)

                filename = Path(tmp) / 'atmosphere.h5'
                constructed.save_to_h5(filename)
                loaded = EvoAtmosphereState(filename)
                _assert_state_dict_equal(loaded.to_dict(), expected)
                loaded.initialize_from_h5(filename)
                _assert_state_dict_equal(loaded.to_dict(), expected)
                _expect_state_error(loaded.initialize_from_h5, Path(tmp) / 'missing.h5')
                _assert_state_dict_equal(loaded.to_dict(), expected)
                np.savez(Path(tmp) / 'arrays.npz', **expected)
                with np.load(Path(tmp) / 'arrays.npz', allow_pickle=False) as archive:
                    imported = EvoAtmosphereState.from_dict(dict(archive))
                _assert_state_dict_equal(imported.to_dict(), expected)
                # C-order arrays must be converted before crossing the Fortran ABI.
                c_order = {key: np.array(value, order='C', copy=True) for key, value in expected.items()}
                imported = EvoAtmosphereState.from_dict(c_order)
                _assert_state_dict_equal(imported.to_dict(), expected)

                destination = EvoAtmosphere(
                    mechanism, fixture_file('test_settings_minimal.yaml'),
                    fixture_file('sun.txt'), data_dir=str(DATA_DIR),
                )
                _expect_state_error(destination.model_state)
                destination.var.max_resync_failures = 7
                destination.initialize_from_state(imported)
                assert destination.atmosphere_initialized
                assert destination.var.max_resync_failures == 7
                _assert_state_dict_equal(destination.model_state().to_dict(), expected)
                profile = destination.var.press_temp_edd_profile
                assert profile.temperature_tol == 0.004
                assert profile.edd_tol == 0.03
                assert profile.extreme_factor == 9.
                if mode >= 0:
                    assert profile.mode == mode
                    assert profile.hydro_pressure is False
                    assert destination.var.toa_pressure_maintenance.target_pressure == 0.25
                    assert destination.var.toa_pressure_maintenance.pressure_factor == 2.
                    assert destination.var.toa_pressure_maintenance.extreme_pressure_factor == 8.
                # Deliberately changing the destination cannot change the state.
                replacement = {key: value.copy() for key, value in expected.items()}
                replacement['temperature'] += 1.
                destination.initialize_from_state(EvoAtmosphereState.from_dict(replacement))
                _assert_state_dict_equal(imported.to_dict(), expected)
                if mode < 0:
                    destination.initialize_stepper(destination.wrk.usol)
                    captured = destination.model_state()
                    destination.step()
                    destination.initialize_from_state(captured)
                    _expect_state_error(destination.step)
                    destination.initialize_stepper(destination.wrk.usol)
                    assert destination.step() > 0.


def test_model_state_errors():
    """Malformed dictionaries fail before unsafe array access or model mutation."""
    pc = _make_file_atmosphere()
    state = pc.model_state()
    original = state.to_dict()
    cases = []
    missing = copy.deepcopy(original)
    del missing['temperature']
    cases.append(missing)
    unknown = copy.deepcopy(original)
    unknown['unknown'] = np.array(1)
    cases.append(unknown)
    for key, value in (
        ('schema_version', np.array(99)),
        ('schema_version', np.array(1, dtype=np.int32)),
        ('schema_version', np.array(1.0)),
        ('nq', np.array(-1)),
        ('nq', np.array(2**63 - 1, dtype=np.int64)),
        ('planet_mass', np.array(np.nan)),
        ('profile_enabled', np.array(2)),
        ('optics_enabled', np.array(2)),
        ('optics_tau_mode', np.array(0)),
        ('temperature', original['temperature'][:-1]),
        ('temperature', np.array([1.])),
        ('temperature', np.full_like(original['temperature'], -1.)),
        ('usol', original['usol'].T.copy()),
        ('temperature', original['temperature'].tolist()),
        ('planet_mass', np.array([1.])),
        ('profile_pressure_allocated', np.array(2)),
    ):
        invalid = copy.deepcopy(original)
        invalid[key] = value
        cases.append(invalid)
    for first_name in ('x' * 21, 'invalid\x00name'):
        invalid = copy.deepcopy(original)
        invalid['species_names'] = original['species_names'].astype('U30')
        invalid['species_names'][0] = first_name
        cases.append(invalid)
    invalid = copy.deepcopy(original)
    invalid['species_names'][1] = invalid['species_names'][0]
    cases.append(invalid)
    for invalid in cases:
        _expect_state_error(EvoAtmosphereState.from_dict, invalid)
    _expect_state_error(EvoAtmosphereState.from_dict, None)
    empty = EvoAtmosphereState.__new__(EvoAtmosphereState)
    _expect_state_error(empty.to_dict)
    _expect_state_error(pc.initialize_from_state, empty)
    _expect_state_error(state.save_to_h5, 'invalid\x00filename')
    _assert_state_dict_equal(state.to_dict(), original)
    incompatible = copy.deepcopy(original)
    incompatible['planet_mass'] *= 1.01
    other = EvoAtmosphereState.from_dict(incompatible)
    _expect_state_error(pc.initialize_from_state, other)
    _assert_state_dict_equal(pc.model_state().to_dict(), original)


def test_model_state_short_lived_species():
    """Dictionary import preserves the evolved/short-lived species partition."""
    pc = EvoAtmosphere(
        str(DATA_DIR / 'reaction_mechanisms/zahnle_earth.yaml'),
        fixture_file('test_settings_short_lived.yaml'), fixture_file('sun.txt'),
        fixture_file('atmosphere.txt'), data_dir=str(DATA_DIR),
    )
    arrays = pc.model_state().to_dict()
    assert arrays['nsl'] == 2
    state = EvoAtmosphereState.from_dict(arrays)
    pc.initialize_from_state(state)
    _assert_state_dict_equal(pc.model_state().to_dict(), arrays)


def test_evolve_uses_fixed_grid():
    """Evolution does not move the grid and rejects mismatched restarts."""
    with tempfile.TemporaryDirectory() as tmp_dir:
        filename = Path(tmp_dir) / "evolution.dat"
        pc = _make_file_atmosphere()
        initial_usol = pc.wrk.usol.copy()

        assert pc.evolve(
            str(filename),
            0.0,
            initial_usol,
            np.array([1.0, 2.0]),
            overwrite=True,
        )
        assert pc.var.top_atmos == 1.0e7

        mismatched = _make_file_atmosphere()
        mismatched.update_vertical_grid(TOA_alt=0.9 * mismatched.var.top_atmos)
        try:
            mismatched.evolve(
                str(filename),
                0.0,
                mismatched.wrk.usol.copy(),
                np.array([3.0]),
                restart_from_file=True,
            )
        except PhotoException as exc:
            assert "fixed grid" in str(exc)
        else:
            raise AssertionError("restart accepted a mismatched fixed grid")


def test_static_construction():
    pc = EvoAtmosphere(
        fixture_file("no_particle_test.yaml"),
        fixture_file("test_settings_minimal.yaml"),
        fixture_file("sun.txt"),
        data_dir=str(DATA_DIR),
    )

    assert not pc.atmosphere_initialized
    assert pc.dat.nq > 0
    assert pc.var.nz > 0

    try:
        pc.gas_fluxes()
    except PhotoException as exc:
        assert "atmosphere is not initialized" in str(exc)
    else:
        raise AssertionError("gas_fluxes accepted an uninitialized atmosphere")

    z = np.array([0.0, 5.0e6, 1.0e7])
    temperature = np.array([300.0, 240.0, 180.0])
    edd = np.array([1.0e5, 1.0e6, 1.0e7])
    mix = {"H2": np.ones(z.size)}
    pc.initialize_atmosphere_z(z, temperature, edd, 1.0e6, mix)

    assert pc.atmosphere_initialized


def test_toa_pressure_maintenance_api():
    """TOA-maintenance settings and robust-session counters are Python-visible."""
    pc = EvoAtmosphere(
        fixture_file("no_particle_test.yaml"),
        fixture_file("test_settings_minimal.yaml"),
        fixture_file("sun.txt"),
        data_dir=str(DATA_DIR),
    )

    maintenance = pc.var.toa_pressure_maintenance
    assert maintenance.enabled is False
    assert maintenance.pressure_factor == 3.0
    assert maintenance.extreme_pressure_factor == 10.0

    maintenance.enabled = True
    maintenance.target_pressure = 2.5e-4
    maintenance.pressure_factor = 4.0
    maintenance.extreme_pressure_factor = 12.0
    pc.var.max_resync_failures = 2
    pc.var.nconverged_but_restarted_limit = 5

    assert maintenance.enabled is True
    assert maintenance.target_pressure == 2.5e-4
    assert maintenance.pressure_factor == 4.0
    assert maintenance.extreme_pressure_factor == 12.0
    assert pc.var.max_resync_failures == 2
    assert pc.var.nconverged_but_restarted_limit == 5

    # Configuration exposes maintenance and convergence restart counters
    # without changing the current stepper state.
    assert pc.wrk.n_resync_failures == 0
    assert pc.wrk.nconverged_but_restarted == 0


def test_persistent_profile_controls_toa_maintenance():
    """Persistent-profile options reach the shared Fortran maintenance state."""
    pc = EvoAtmosphere(
        fixture_file("no_particle_test.yaml"),
        fixture_file("test_settings_minimal.yaml"),
        fixture_file("sun.txt"),
        data_dir=str(DATA_DIR),
    )
    z = np.array([0.0, 5.0e6, 1.0e7])
    pc.initialize_atmosphere_z(
        z,
        np.array([300.0, 240.0, 180.0]),
        np.array([1.0e5, 1.0e6, 1.0e7]),
        1.0e6,
        {"H2": np.ones(z.size)},
    )

    pressure = np.array([
        2.0 * pc.wrk.surface_pressure * 1.0e6,
        0.5 * pc.wrk.pressure_hydro[-1],
    ])
    temperature = np.array([300.0, 180.0])
    edd = np.array([3.0e7, 4.0e5])

    pc.set_press_temp_edd_profile(pressure, temperature, edd)
    assert pc.var.press_temp_edd_profile.mode == 1
    assert pc.var.toa_pressure_maintenance.enabled is True
    assert pc.var.toa_pressure_maintenance.target_pressure == 0.1

    explicit_target = 2.5e-4
    pc.set_press_temp_edd_profile(
        pressure, temperature, edd, target_pressure=explicit_target
    )
    assert pc.var.toa_pressure_maintenance.enabled is True
    assert pc.var.toa_pressure_maintenance.target_pressure == explicit_target

    pc.set_press_temp_edd_profile(
        pressure, temperature, edd, maintain_toa_pressure=False
    )
    assert pc.var.toa_pressure_maintenance.enabled is False
    pc.clear_press_temp_edd_profile()

    # Positional mode follows trop_p, matching the Fortran API.
    pc.set_press_temp_edd_profile(pressure, temperature, edd, -1.0, 0, True, False)
    profile = pc.var.press_temp_edd_profile
    assert profile.enabled
    assert profile.mode == 0
    assert pc.var.toa_pressure_maintenance.enabled is False
    assert profile.temperature_tol == 0.005
    assert profile.edd_tol == 0.01
    assert profile.extreme_factor == 10.0
    profile.temperature_tol = 0.006
    profile.edd_tol = 0.02
    profile.extreme_factor = 8.0
    assert pc.var.press_temp_edd_profile.temperature_tol == 0.006
    assert pc.var.press_temp_edd_profile.edd_tol == 0.02
    assert pc.var.press_temp_edd_profile.extreme_factor == 8.0

    before = pc.var.temperature.copy()
    for mode, pressure_input in [(99, pressure), (0, -pressure)]:
        try:
            pc.set_press_temp_edd_profile(
                pressure_input, temperature, edd, mode=mode
            )
        except PhotoException:
            pass
        else:
            raise AssertionError('Invalid periodic profile configuration was accepted')
        assert profile.mode == 0
        assert np.array_equal(pc.var.temperature, before)

    profile.temperature_tol = -1.0
    try:
        pc.initialize_robust_stepper(pc.wrk.usol)
    except PhotoException as exc:
        assert 'temperature tolerance' in str(exc)
    else:
        raise AssertionError('Invalid periodic temperature tolerance was accepted')
    profile.temperature_tol = 0.006
    for operation in [
        lambda: pc.initialize_stepper(pc.wrk.usol),
        lambda: pc.evolve('unused_periodic_evolution.dat', 0.0, pc.wrk.usol, np.array([1.0])),
    ]:
        try:
            operation()
        except PhotoException as exc:
            assert 'robust stepper' in str(exc)
        else:
            raise AssertionError('Periodic profile accepted a basic integration pathway')

    pc.var.nsteps_before_conv_check = 1
    pc.var.nsteps_before_reinit = 2
    pc.var.equilibrium_time = 1.0e100
    pc.initialize_robust_stepper(pc.wrk.usol)
    before = pc.var.temperature.copy()
    give_up, converged = pc.robust_step()
    assert not give_up and not converged
    assert np.array_equal(pc.var.temperature, before)
    give_up, converged = pc.robust_step()
    assert not give_up and not converged
    assert pc.wrk.nsteps_total == 2
    assert pc.wrk.nsteps == 0
    pc.destroy_stepper()
    pc.clear_press_temp_edd_profile()
    assert not profile.enabled
    assert profile.mode == 1


def test_robust_initial_toa_pressure_preflight():
    """Robust initialization corrects an out-of-band TOA before CVODE starts."""
    pc = EvoAtmosphere(
        fixture_file("no_particle_test.yaml"),
        fixture_file("test_settings_minimal.yaml"),
        fixture_file("sun.txt"),
        data_dir=str(DATA_DIR),
    )
    z = np.array([0.0, 5.0e6, 1.0e7])
    pc.initialize_atmosphere_z(
        z,
        np.array([300.0, 240.0, 180.0]),
        np.array([1.0e5, 1.0e6, 1.0e7]),
        1.0e6,
        {"H2": np.ones(z.size)},
    )
    pressure = np.array([
        2.0 * pc.wrk.surface_pressure * 1.0e6,
        0.5 * pc.wrk.pressure_hydro[-1],
    ])
    pc.set_press_temp_edd_profile(
        pressure,
        np.array([300.0, 180.0]),
        np.array([3.0e7, 4.0e5]),
    )

    maintenance = pc.var.toa_pressure_maintenance
    maintenance.target_pressure = 0.95 * pc.wrk.pressure[-1]
    maintenance.pressure_factor = 1.01
    pc.initialize_robust_stepper(pc.wrk.usol)
    assert pc.wrk.nsteps_total == 0
    assert pc.wrk.nconverged_but_restarted == 0
    assert np.isclose(
        pc.wrk.pressure[-1] / maintenance.target_pressure, 1.0, rtol=0.0, atol=2.0e-5
    )
    pc.destroy_stepper()


def test_gas_giant_static_construction():
    from photochem.extensions.gasgiants import EvoAtmosphereGasGiant

    pc = EvoAtmosphereGasGiant(
        fixture_file("no_particle_test.yaml"),
        fixture_file("sun.txt"),
        5.972e27,
        6.371e8,
        thermo_file=fixture_file("no_particle_test.yaml"),
        data_dir=str(DATA_DIR),
    )

    assert not pc.atmosphere_initialized

    try:
        pc.return_atmosphere()
    except RuntimeError as exc:
        assert "initialized gas-giant atmosphere" in str(exc)
    else:
        raise AssertionError("uninitialized gas-giant output did not fail")

    try:
        pc.initialize_to_climate_equilibrium_PT(
            np.ones(2), np.ones(3), np.ones(2), 1.0, 1.0
        )
    except ValueError as exc:
        assert "P_in and T_in" in str(exc)
    else:
        raise AssertionError("mismatched gas-giant profiles did not fail")

    pressure = np.array([1.0e6, 1.0e5, 1.0e4, 1.0e2])
    temperature = np.array([300.0, 260.0, 220.0, 180.0])
    edd = np.array([1.0e5, 3.0e5, 1.0e6, 1.0e7])
    mix = {"H2": np.ones(pressure.size)}
    pc.initialize_atmosphere_p(
        pressure, temperature, edd, mix, persistent=True
    )

    assert pc.atmosphere_initialized


def _make_initialized_gas_giant(mechanism_file=None, **initialize_kwargs):
    from photochem.extensions.gasgiants import EvoAtmosphereGasGiant

    if mechanism_file is None:
        mechanism_file = fixture_file("no_particle_test.yaml")
    pc = EvoAtmosphereGasGiant(
        mechanism_file, fixture_file("sun.txt"), 5.972e27, 6.371e8,
        nz=20, thermo_file=mechanism_file, data_dir=str(DATA_DIR),
    )
    pc.gdat.verbose = False

    # The climate grid extends above the 0.1 dyn/cm^2 photochemical target.
    pressure = np.array([
        1.0e7, 1.0e6, 1.0e4, 1.0e2, 1.0, 1.0e-2, 1.0e-3
    ])
    temperature = np.array([
        320.0, 300.0, 260.0, 220.0, 180.0, 150.0, 140.0
    ])
    edd = np.array([
        5.0e4, 1.0e5, 3.0e5, 1.0e6, 1.0e7, 3.0e7, 5.0e7
    ])
    mix = {"H2": np.ones(pressure.size)}

    pc.gdat.P_clima_grid = pressure.copy()
    pc.gdat.T_clima_grid = temperature.copy()
    pc.gdat.Kzz_clima_grid = edd.copy()
    pc.gdat.P_desired = pressure.copy()
    pc.gdat.T_desired = temperature.copy()
    pc.gdat.Kzz_desired = edd.copy()
    pc.gdat.metallicity = 1.0
    pc.gdat.CtoO = 1.0
    pc.gdat.ind_b = 0
    pc._initialize_atmosphere(
        pressure, temperature, edd, np.zeros(pressure.size), mix,
        **initialize_kwargs
    )
    return pc


def test_gas_giant_returns_climate_levels_above_photochemical_grid():
    pc = _make_initialized_gas_giant()
    sol = pc.return_atmosphere_climate_grid()
    above = pc.gdat.P_clima_grid < pc.wrk.pressure_hydro[-1]

    assert np.count_nonzero(above) >= 2
    assert np.array_equal(sol['temperature'], pc.gdat.T_clima_grid)
    assert np.array_equal(sol['Kzz'], pc.gdat.Kzz_clima_grid)

    species_names = pc.dat.species_names[:(-2-pc.dat.nsl)]
    h2_index = species_names.index('H2')
    h2_at_photochemical_top = (
        pc.wrk.usol[h2_index, -1] / pc.wrk.density[-1]
    )
    assert np.allclose(sol['H2'][above], h2_at_photochemical_top)


def test_gas_giant_reinitializes_from_public_climate_grid():
    pc = _make_initialized_gas_giant()
    pressure = pc.gdat.P_clima_grid.copy()
    initial = pc.return_atmosphere_climate_grid()
    gas_names = pc.dat.species_names[pc.dat.np:(-2-pc.dat.nsl)]
    mix = {sp: initial[sp].copy() for sp in gas_names}
    temperature = pc.gdat.T_clima_grid + np.linspace(
        15.0, 5.0, pressure.size
    )
    edd = 2.0 * pc.gdat.Kzz_clima_grid

    pc.reinitialize_to_new_climate_PT(
        pressure, temperature, edd, mix
    )
    sol = pc.return_atmosphere_climate_grid()
    above = pressure < pc.wrk.pressure_hydro[-1]

    assert np.count_nonzero(above) >= 2
    assert np.array_equal(pc.gdat.T_clima_grid, temperature)
    assert np.array_equal(pc.gdat.Kzz_clima_grid, edd)
    assert np.array_equal(sol['temperature'], temperature)
    assert np.array_equal(sol['Kzz'], edd)
    for sp in gas_names:
        assert np.all(np.isfinite(sol[sp]))
        assert np.all(sol[sp] >= 0.0)
        assert np.allclose(sol[sp][above], sol[sp][above][0])


def test_gas_giant_uses_shared_robust_stepper():
    from photochem.extensions.gasgiants import EvoAtmosphereGasGiant

    # Initialization and the steady-state loop are inherited directly. The
    # remaining robust_step override only adds progress presentation.
    assert "initialize_robust_stepper" not in EvoAtmosphereGasGiant.__dict__
    assert "find_steady_state" not in EvoAtmosphereGasGiant.__dict__

    pc = _make_initialized_gas_giant()
    maintenance = pc.var.toa_pressure_maintenance
    assert pc.var.press_temp_edd_profile.mode == 0
    assert pc.var.nerrors_before_giveup == 10
    assert pc.var.nsteps_before_conv_check == 300
    assert pc.var.nsteps_before_reinit == 1000
    assert pc.var.nsteps_before_giveup == 100_000
    assert maintenance.enabled
    assert np.isclose(maintenance.target_pressure, 0.1)
    assert maintenance.pressure_factor == 3.0
    assert maintenance.extreme_pressure_factor == 10.0
    assert pc.var.max_resync_failures == 2
    assert pc.var.nconverged_but_restarted_limit == 7

    pc.initialize_robust_stepper(pc.wrk.usol)
    assert pc.wrk.robust_stepper_initialized
    assert pc.wrk.nsteps_total == 0
    assert pc.wrk.nerrors_total == 0

    # Exercise the progress wrapper over a shared step with an immediate,
    # deterministic convergence condition.
    pc.var.equilibrium_time = 0.0
    give_up, converged = pc.robust_step()
    assert not give_up
    assert converged
    assert pc.wrk.nsteps_total == 1

    pc.destroy_stepper()
    assert not pc.wrk.robust_stepper_initialized

    # The inherited steady-state loop dispatches through the shared robust
    # initializer and the presentation-only step wrapper.
    assert pc.find_steady_state()
    assert pc.wrk.robust_stepper_initialized
    pc.destroy_stepper()

    continuous = _make_initialized_gas_giant(mode=1)
    assert continuous.var.press_temp_edd_profile.mode == 1


def test_gas_giant_shared_limits_and_state_restore():
    pc = _make_initialized_gas_giant()
    custom_target = 0.2
    pc.destroy_stepper()
    pc.set_press_temp_edd_profile(
        pc.gdat.P_desired, pc.gdat.T_desired, pc.gdat.Kzz_desired,
        mode=0, hydro_pressure=False, target_pressure=custom_target
    )
    pc.var.press_temp_edd_profile.temperature_tol = 0.008
    pc.var.press_temp_edd_profile.edd_tol = 0.025
    pc.var.press_temp_edd_profile.extreme_factor = 12.0

    # The exact shared accepted-step ceiling replaces the legacy Python
    # counter, which allowed one extra step.
    pc.var.equilibrium_time = 1.0e100
    pc.var.nsteps_before_conv_check = 0
    pc.var.nsteps_before_reinit = 2
    pc.var.nsteps_before_giveup = 1
    pc.var.conv_longdy = -1.0
    pc.var.conv_longdydt = -1.0
    pc.initialize_robust_stepper(pc.wrk.usol)
    give_up, converged = pc.robust_step()
    assert give_up
    assert not converged
    assert pc.wrk.nsteps_total == 1

    from photochem.extensions import EvoAtmosphereGasGiant, GasGiantState

    state = pc.model_state()
    assert isinstance(state, GasGiantState)
    saved = state.to_dict()
    pc.var.max_resync_failures = 4
    pc.initialize_from_state(GasGiantState.from_dict(saved))
    assert pc.var.max_resync_failures == 4  # General settings belong to the destination.
    assert not pc.wrk.robust_stepper_initialized
    assert pc.var.press_temp_edd_profile.mode == 0
    assert pc.var.press_temp_edd_profile.hydro_pressure is False
    assert pc.var.press_temp_edd_profile.temperature_tol == 0.008
    assert pc.var.press_temp_edd_profile.edd_tol == 0.025
    assert pc.var.press_temp_edd_profile.extreme_factor == 12.0
    _assert_state_dict_equal(pc.model_state().photochem.to_dict(), saved['photochem'])
    # The deprecated wrapper retains its original keyword argument.
    pc.initialize_from_dict(out=pc.model_state_to_dict())
    _assert_state_dict_equal(pc.model_state().photochem.to_dict(), saved['photochem'])

    # State, dictionary exports, and restored model own their metadata.
    for key in ('P_clima_grid', 'T_clima_grid', 'Kzz_clima_grid',
                'P_desired', 'T_desired', 'Kzz_desired'):
        assert not np.shares_memory(getattr(pc.gdat, key), state.gas_giant[key])
        assert not np.shares_memory(state.gas_giant[key], saved['gas_giant'][key])
        assert np.array_equal(getattr(pc.gdat, key), saved['gas_giant'][key])

    # Fresh-object restoration preserves the actual boundary prescription,
    # including Moses gases, and disabled TOA maintenance.
    pc.var.toa_pressure_maintenance.enabled = False
    state = pc.model_state()
    fresh = EvoAtmosphereGasGiant(
        fixture_file("no_particle_test.yaml"), fixture_file("sun.txt"),
        5.972e27, 6.371e8, nz=20, data_dir=str(DATA_DIR),
    )
    fresh.gdat.verbose = False
    fresh.initialize_from_state(state)
    assert not fresh.var.toa_pressure_maintenance.enabled
    assert fresh.var.toa_pressure_maintenance.target_pressure == custom_target
    assert np.array_equal(fresh.var.lowerboundcond, pc.var.lowerboundcond)
    mask = state.gas_giant['fixed_pressure']
    assert np.array_equal(fresh.var.lower_fix_press[mask], pc.var.lower_fix_press[mask])
    _assert_state_dict_equal(fresh.model_state().photochem.to_dict(), state.photochem.to_dict())
    for key, values in pc.return_atmosphere_climate_grid().items():
        np.testing.assert_allclose(fresh.return_atmosphere_climate_grid()[key], values)

    # Invalid snapshots must not modify the atmosphere, metadata, or stepper.
    fresh.initialize_robust_stepper(fresh.wrk.usol)
    before = fresh.model_state().to_dict()
    invalid_states = []
    for key, value in (
            ('P_desired', state.gas_giant['P_desired'][::-1]),
            ('ind_b', 1000), ('P_ref', 2.0e6),
            ('surface_partial_pressures', np.full(mask.size, np.nan))):
        invalid = copy.deepcopy(state.to_dict())
        invalid['gas_giant'][key] = value
        invalid_states.append(invalid)
    invalid = state.to_dict()
    invalid['photochem']['planet_mass'] *= 2
    invalid_states.append(invalid)
    for invalid in invalid_states:
        try:
            fresh.initialize_from_state(GasGiantState.from_dict(invalid))
        except (ValueError, PhotoException):
            pass
        else:
            raise AssertionError('Invalid gas-giant state was accepted')
        assert fresh.wrk.robust_stepper_initialized
        _assert_state_dict_equal(fresh.model_state().photochem.to_dict(), before['photochem'])
        assert np.array_equal(fresh.gdat.P_desired, before['gas_giant']['P_desired'])
    for invalid in ({'temperature': np.ones(20)}, dict(state.to_dict(), schema_version=0)):
        try:
            GasGiantState.from_dict(invalid)
        except ValueError:
            pass
        else:
            raise AssertionError('Old or invalid schema was accepted')
    for invalid in (state.to_dict(), state.photochem):
        try:
            fresh.initialize_from_state(invalid)
        except TypeError:
            pass
        else:
            raise AssertionError('Wrong state type was accepted')
    fresh.robust_step()
    assert fresh.wrk.nsteps_total == 1
    fresh.destroy_stepper()

    # A candidate rejected by native preparation must preserve an ordinary
    # stepper as well as the destination boundary prescription.
    ordinary = _make_initialized_gas_giant(mode=1)
    ordinary.var.toa_pressure_maintenance.enabled = False
    ordinary.initialize_stepper(ordinary.wrk.usol)
    before = ordinary.model_state().to_dict()
    invalid = copy.deepcopy(before)
    invalid['photochem']['planet_radius'][...] = 1.0e200
    invalid['gas_giant']['surface_partial_pressures'] *= 0.8
    try:
        ordinary.initialize_from_state(GasGiantState.from_dict(invalid))
    except PhotoException:
        pass
    else:
        raise AssertionError('Invalid derived gravity was accepted')
    _assert_state_dict_equal(ordinary.model_state().photochem.to_dict(), before['photochem'])
    assert np.array_equal(ordinary.model_state().gas_giant['surface_partial_pressures'],
                          before['gas_giant']['surface_partial_pressures'])
    assert ordinary.step() > 0.0
    ordinary.destroy_stepper()

    # Subsequent climate exchange still works after a fresh-object restore.
    sol = fresh.return_atmosphere_climate_grid()
    gases = fresh.dat.species_names[fresh.dat.np:fresh.dat.nq]
    fresh.reinitialize_to_new_climate_PT(
        sol['pressure'], sol['temperature'], sol['Kzz'],
        {name: sol[name] for name in gases})
    assert np.array_equal(fresh.gdat.P_clima_grid, sol['pressure'])

    # Both synchronization modes retain saved mismatch and base-API profile
    # replacements, rather than reinstalling the original climate prescription.
    for mode in (0, 1):
        source = _make_initialized_gas_giant(mode=mode)
        source.update_vertical_grid(TOA_pressure=0.04)
        profile = source.var.press_temp_edd_profile
        source.set_press_temp_edd_profile(
            np.array([2.0 * profile.pressure[0], 0.5 * profile.pressure[-1]]),
            np.array([330., 200.]), np.array([2.0e5, 8.0e6]),
            trop_p=-2.0, mode=mode, maintain_toa_pressure=False)
        snapshot = source.model_state()
        if mode == 0:
            raw = snapshot.photochem.to_dict()
            raw['temperature'][1:] += 1.0
            snapshot.photochem = EvoAtmosphereState.from_dict(raw)
        destination = _make_initialized_gas_giant(mode=mode)
        destination.initialize_from_state(snapshot)
        _assert_state_dict_equal(destination.model_state().photochem.to_dict(),
                                 snapshot.photochem.to_dict())
        assert np.array_equal(destination.gdat.P_desired, source.gdat.P_desired)

    # Prescribed pressures are captured directly, even when the current
    # bottom cell has not yet been prepared with a newly assigned boundary.
    fixed_index = np.flatnonzero(pc.var.lowerboundcond == photochem.PressureBC)[0]
    fixed_name = pc.dat.species_names[fixed_index]
    prescribed = 0.8 * pc.var.lower_fix_press[fixed_index]
    pc.set_lower_bc(fixed_name, bc_type='press', press=prescribed)
    fresh.initialize_from_state(pc.model_state())
    assert fresh.var.lower_fix_press[fixed_index] == prescribed
    assert fresh.wrk.usol[fixed_index, 0] != pc.wrk.usol[fixed_index, 0]
    pc.set_lower_bc(fixed_name, bc_type='flux', flux=0.0)
    try:
        pc.model_state()
    except ValueError:
        pass
    else:
        raise AssertionError('An unsupported gas boundary was silently omitted')

    # Particle radii and pressure-aware custom optics use the base snapshot.
    particles = _make_initialized_gas_giant(mechanism_file=zahnle_earth)
    radius = particles.var.particle_radius
    radius[:] = np.linspace(1.0e-4, 3.0e-4, particles.var.nz)
    particles.var.particle_radius = radius
    pressure = np.array([1.0e8, 1.0e-3])
    dtau = np.full((2, 2), 0.01)
    particles.set_custom_optical_properties(
        np.array([100., 1000.]), pressure, dtau, 0.5 * np.ones_like(dtau),
        np.zeros_like(dtau), 2)
    particles.prep_atmosphere(particles.wrk.usol)
    particle_state = particles.model_state()
    particle_fresh = EvoAtmosphereGasGiant(
        zahnle_earth, fixture_file("sun.txt"), 5.972e27, 6.371e8,
        nz=20, data_dir=str(DATA_DIR))
    particle_fresh.initialize_from_state(particle_state)
    assert np.array_equal(particle_fresh.var.particle_radius, radius)
    _assert_state_dict_equal(particle_fresh.model_state().photochem.to_dict(),
                             particle_state.photochem.to_dict())


def test_initialize_atmosphere_z_no_particles():
    pc = EvoAtmosphere(
        fixture_file("no_particle_test.yaml"),
        fixture_file("test_settings_minimal.yaml"),
        fixture_file("sun.txt"),
        fixture_file("atmosphere.txt"),
        data_dir=str(DATA_DIR),
    )
    z = np.array([0.0, 5.0e6, 1.0e7])
    temperature = np.array([300.0, 240.0, 180.0])
    edd = np.array([1.0e5, 1.0e6, 1.0e7])
    names = pc.dat.species_names[:pc.dat.nq]
    usol = pc.wrk.usol
    dominant_gas = np.argmax(usol[:, 0])
    mix = {names[dominant_gas]: np.ones(z.size)}
    pc.initialize_atmosphere_z(z, temperature, edd, 1.0e6, mix)
    assert pc.dat.np == 0
    assert pc.var.top_atmos == z[-1]
    assert np.all(pc.wrk.pressure_hydro > 0.0)


def test_initialize_atmosphere_z_particles():
    pc = EvoAtmosphere(
        zahnle_earth,
        fixture_file("settings.yaml"),
        fixture_file("sun.txt"),
        fixture_file("atmosphere.txt"),
        data_dir=str(DATA_DIR),
    )
    z = np.array([0.0, 5.0e6, 1.0e7])
    temperature = np.array([300.0, 240.0, 180.0])
    edd = np.array([1.0e5, 1.0e6, 1.0e7])
    species_names = pc.dat.species_names[:pc.dat.nq]
    particle_names = species_names[:pc.dat.np]
    dominant_gas = pc.dat.np + np.argmax(
        pc.wrk.usol[pc.dat.np:pc.dat.nq, 0]
    )
    mix = {species_names[dominant_gas]: np.ones(z.size)}
    radii = {particle_names[0]: np.full(z.size, 2.0e-5)}

    pc.initialize_atmosphere_z(
        z, temperature, edd, 1.0e6, mix, particle_radius=radii
    )

    assert pc.var.top_atmos == z[-1]
    assert np.all(np.isfinite(pc.wrk.usol))
    assert np.all(pc.wrk.pressure_hydro > 0.0)
    assert np.all(np.isfinite(pc.wrk.density))
    assert np.all(pc.wrk.density > 0.0)
    assert set(mix).isdisjoint(particle_names)
    assert np.allclose(pc.var.particle_radius[0], 2.0e-5)
    assert np.allclose(pc.var.particle_radius[1:], 1.0e-4)


def test_initialize_atmosphere_p_no_particles():
    pc = EvoAtmosphere(
        fixture_file("no_particle_test.yaml"),
        fixture_file("test_settings_minimal.yaml"),
        fixture_file("sun.txt"),
        fixture_file("atmosphere.txt"),
        data_dir=str(DATA_DIR),
    )
    pressure = np.array([1.0e6, 1.0e5, 1.0e4, 1.0e2])
    temperature = np.array([300.0, 260.0, 220.0, 180.0])
    edd = np.array([1.0e5, 3.0e5, 1.0e6, 1.0e7])
    names = pc.dat.species_names[:pc.dat.nq]
    dominant_gas = np.argmax(pc.wrk.usol[:, 0])
    mix = {names[dominant_gas]: np.ones(pressure.size)}

    pc.initialize_atmosphere_p(
        pressure, temperature, edd, mix, persistent=True
    )

    assert pc.var.bottom_atmos == 0.0
    assert pc.var.top_atmos > 0.0
    assert np.all(np.diff(pc.wrk.pressure_hydro) < 0.0)
    assert pc.var.toa_pressure_maintenance.enabled is True
    assert pc.var.toa_pressure_maintenance.target_pressure == 0.1
    assert pc.var.press_temp_edd_profile.mode == 1

    pc.initialize_atmosphere_p(
        pressure, temperature, edd, mix,
        persistent=True, mode=0, hydro_pressure=False, maintain_toa_pressure=False
    )
    assert pc.var.toa_pressure_maintenance.enabled is False
    assert pc.var.press_temp_edd_profile.mode == 0

    target_pressure = 0.25
    pc.initialize_atmosphere_p(
        pressure, temperature, edd, mix,
        persistent=True, maintain_toa_pressure=True, target_pressure=target_pressure
    )
    assert pc.var.toa_pressure_maintenance.enabled is True
    assert pc.var.toa_pressure_maintenance.target_pressure == target_pressure

    pc.initialize_atmosphere_p(
        pressure, temperature, edd, mix, target_pressure=target_pressure
    )
    assert not pc.var.toa_pressure_maintenance.enabled

    pc.clear_press_temp_edd_profile()

    pc.initialize_atmosphere_p(
        pressure, temperature, edd, mix, maintain_toa_pressure=False
    )
    assert not pc.var.press_temp_edd_profile.enabled
    assert not pc.var.toa_pressure_maintenance.enabled
    try:
        pc.initialize_atmosphere_p(
            pressure, temperature, edd, mix, maintain_toa_pressure=True
        )
    except PhotoException as exc:
        assert "persistent" in str(exc)
    else:
        raise AssertionError("TOA maintenance accepted without persistence")


def test_initialize_atmosphere_p_particles():
    pc = EvoAtmosphere(
        zahnle_earth,
        fixture_file("settings.yaml"),
        fixture_file("sun.txt"),
        fixture_file("atmosphere.txt"),
        data_dir=str(DATA_DIR),
    )
    pressure = np.array([1.0e6, 1.0e5, 1.0e4, 1.0e2])
    temperature = np.array([300.0, 260.0, 220.0, 180.0])
    edd = np.array([1.0e5, 3.0e5, 1.0e6, 1.0e7])
    species_names = pc.dat.species_names[:pc.dat.nq]
    particle_names = species_names[:pc.dat.np]
    dominant_gas = pc.dat.np + np.argmax(
        pc.wrk.usol[pc.dat.np:pc.dat.nq, 0]
    )
    mix = {species_names[dominant_gas]: np.ones(pressure.size)}
    radii = {particle_names[0]: np.full(pressure.size, 2.0e-5)}

    pc.initialize_atmosphere_p(
        pressure, temperature, edd, mix, particle_radius=radii,
        persistent=True, tropopause_pressure=1.0e5
    )

    assert pc.var.top_atmos > 0.0
    assert np.all(np.isfinite(pc.wrk.usol))
    assert np.allclose(pc.var.particle_radius[0], 2.0e-5)
    assert np.allclose(pc.var.particle_radius[1:], 1.0e-4)
    pc.clear_press_temp_edd_profile()


def _check_inferred_water_cold_trap(pc):
    species_names = pc.dat.species_names[:pc.dat.nq]
    water_index = species_names.index("H2O")
    gas_density = pc.wrk.usol[pc.dat.np:pc.dat.nq].sum(axis=0)
    water_mix = pc.wrk.usol[water_index] / gas_density
    # The lower boundary condition replaces the bottom model cell after
    # initialization, so check the cold trap above that overridden cell.
    assert np.all(water_mix[2:] <= water_mix[1:-1] * (1.0 + 1.0e-10))


def test_inferred_initialization():
    pc = EvoAtmosphere(
        zahnle_earth,
        fixture_file("settings.yaml"),
        fixture_file("sun.txt"),
        data_dir=str(DATA_DIR),
    )
    z = np.array([0.0, 5.0e6, 1.0e7])
    temperature_z = np.array([300.0, 200.0, 240.0])
    edd_z = np.array([1.0e5, 1.0e6, 1.0e7])
    particle_name = pc.dat.species_names[0]
    particle_radius = {particle_name: np.full(z.size, 2.0e-5)}

    pc.initialize_atmosphere_z(
        z,
        temperature_z,
        edd_z,
        1.0e6,
        particle_radius=particle_radius,
    )
    assert pc.atmosphere_initialized
    assert np.all(np.isfinite(pc.wrk.usol))
    assert np.all(pc.wrk.pressure_hydro > 0.0)
    assert np.allclose(pc.var.particle_radius[0], 2.0e-5)
    _check_inferred_water_cold_trap(pc)
    pc.initialize_stepper(pc.wrk.usol)
    assert pc.step() > 0.0
    pc.destroy_stepper()

    pressure = np.array([1.0e6, 1.0e5, 1.0e4, 1.0e2])
    temperature_p = np.array([300.0, 250.0, 200.0, 240.0])
    edd_p = np.array([1.0e5, 3.0e5, 1.0e6, 1.0e7])
    pc.initialize_atmosphere_p(
        pressure,
        temperature_p,
        edd_p,
        persistent=True,
        tropopause_pressure=1.0e5,
        maintain_toa_pressure=False,
    )
    assert np.all(np.diff(pc.wrk.pressure_hydro) < 0.0)
    _check_inferred_water_cold_trap(pc)
    pc.initialize_stepper(pc.wrk.usol)
    assert pc.step() > 0.0
    pc.destroy_stepper()
    pc.clear_press_temp_edd_profile()

    no_background = EvoAtmosphere(
        fixture_file("no_particle_test.yaml"),
        fixture_file("test_settings_minimal.yaml"),
        fixture_file("sun.txt"),
        data_dir=str(DATA_DIR),
    )
    try:
        no_background.initialize_atmosphere_p(
            pressure, temperature_p, edd_p
        )
    except PhotoException as exc:
        assert "fixed-partial-pressure" in str(exc)
    else:
        raise AssertionError(
            "inferred initialization without a background gas was accepted"
        )
    assert not no_background.atmosphere_initialized

    condensable_background = EvoAtmosphere(
        zahnle_earth,
        fixture_file("settings.yaml"),
        fixture_file("sun.txt"),
        data_dir=str(DATA_DIR),
    )
    for species in ("N2", "O2", "H2", "CO2", "CO", "N2O"):
        condensable_background.set_lower_bc(
            species, bc_type="vdep", vdep=0.0
        )
    condensable_background.set_lower_bc(
        "H2O", bc_type="press", press=1.0e6
    )
    warm_temperature = np.full(pressure.size, 400.0)
    condensable_background.initialize_atmosphere_p(
        pressure, warm_temperature, edd_p
    )
    species_names = condensable_background.dat.species_names
    water_index = species_names.index("H2O")
    gas_density = condensable_background.wrk.usol[
        condensable_background.dat.np:condensable_background.dat.nq
    ].sum(axis=0)
    water_mix = condensable_background.wrk.usol[water_index] / gas_density
    assert water_mix[-1] > 1.0 - 1.0e-10


def test_wrapper():

    pc = EvoAtmosphere(
        zahnle_earth,
        fixture_file("settings.yaml"),
        fixture_file("sun.txt"),
        fixture_file("atmosphere.txt"),
        data_dir=str(DATA_DIR)
    )
    
    print(pc.dat.nq)
    print(pc.dat.np)
    print(pc.dat.ng)
    print(pc.dat.nsl)
    print(pc.dat.nll)
    print(pc.dat.nsp)
    print(pc.dat.nw)
    print(pc.dat.planet_mass)
    print(pc.dat.planet_radius)
    print(pc.dat.species_names[0])
    print(pc.dat.atoms_names[0])
    print(pc.dat.photonums[0])
    print(pc.dat.wavl[0])
    print(pc.dat.species_mass[0])
    print(pc.dat.species_redox[0])
    print()
    print(pc.var.nz)
    print(pc.var.top_atmos)
    print(pc.var.bottom_atmos)
    print(pc.var.trop_alt)
    print(pc.var.trop_ind)
    print(pc.var.z[0])
    # print(pc.var.photon_flux_fcn)
    pc.var.photon_flux_fcn = None
    print(pc.var.cond_params[0].k_cond)
    print(pc.var.temperature[0])
    print(pc.var.edd[0])
    pc.var.custom_binary_diffusion_fcn = None
    print(pc.var.photon_flux[0])
    print(pc.var.grav[0])
    print(pc.wrk.surface_pressure)
    print(pc.var.max_error_reinit_attempts)
    print(pc.var.rtol)
    print(pc.var.atol)
    print(pc.var.mxsteps)
    print(pc.var.equilibrium_time)
    print(pc.var.conv_hist_factor)
    print(pc.var.conv_min_mix)
    print(pc.var.conv_longdy)
    print(pc.var.conv_longdydt)
    assert pc.var.jacobian_method == 3
    pc.var.jacobian_method = 2
    assert pc.var.jacobian_method == 2
    pc.var.jacobian_method = 1
    assert pc.var.jacobian_method == 1
    pc.var.jacobian_method = 3
    print(pc.var.jacobian_method)
    print(pc.var.epsj)
    print(pc.var.verbose)
    print()
    print(pc.wrk.nsteps)
    print(pc.wrk.longdy)
    print(pc.wrk.longdydt)
    print(pc.wrk.tn)
    print(pc.wrk.usol[0,0])
    print(pc.wrk.pressure[0])
    print(pc.wrk.density[0])
    print(pc.wrk.densities[0,0])
    print(pc.wrk.rx_rates[0,0])
    print(pc.wrk.mubar[0])
    print(pc.wrk.prates[0,0])
    print(pc.wrk.amean_grd[0,0])
    print(pc.wrk.optical_depth[0,0])
    print(pc.wrk.surf_radiance[0])

    pc.prep_atmosphere(pc.wrk.usol)
    with tempfile.TemporaryDirectory() as tmp_dir:
        atmosphere_path = Path(tmp_dir) / "atmosphere.txt"
        pc.out2atmosphere_txt(str(atmosphere_path), overwrite=True)
    pc.gas_fluxes()
    pc.set_lower_bc('O',bc_type='vdep',vdep=0)
    pc.set_upper_bc('O',bc_type='veff',veff=0)
    pc.set_rate_fcn('CH4',None)
    pc.set_temperature(pc.var.temperature)
    pc.set_press_temp_edd(pc.wrk.pressure,pc.var.temperature,pc.var.edd,1e-1*1e6)
    P = np.array([2.0*pc.wrk.surface_pressure*1.0e6,
                  0.5*pc.wrk.pressure_hydro[-1]])
    T = np.array([300.0, 180.0])
    edd = np.array([3.0e7, 4.0e5])
    pc.set_press_temp_edd_profile(
        P, T, edd, pc.wrk.pressure_hydro[pc.var.nz//2],
        hydro_pressure=True
    )
    pc.update_vertical_grid(TOA_pressure=1e-7*1e6)
    pc.clear_press_temp_edd_profile()
    pc.initialize_stepper(pc.wrk.usol)
    print(pc.wrk.t_history[0])
    print(pc.wrk.mix_history[0,0,0])
    pc.step()
    converged = pc.check_for_convergence()
    pc.destroy_stepper()
    pl = pc.production_and_loss('CH4',pc.wrk.usol)
    print(pl.production_rx[0])
    print(pl.loss_rx[0])
    print(pl.production[0,0])
    print(pl.loss[0,0])
    print(pl.integrated_production[0])
    print(pl.integrated_loss[0])
    np.testing.assert_allclose(pl.total_production, pl.production.sum(axis=1))
    np.testing.assert_allclose(pl.total_loss, pl.loss.sum(axis=1))
    np.testing.assert_allclose(pl.net, pl.total_production-pl.total_loss)
    np.testing.assert_allclose(
        pl.integrated_total_production, pl.integrated_production.sum()
    )
    np.testing.assert_allclose(
        pl.integrated_total_loss, pl.integrated_loss.sum()
    )
    np.testing.assert_allclose(
        pl.integrated_net,
        pl.integrated_total_production-pl.integrated_total_loss
    )

def test_custom_optical_properties():
    """External optics remap with hydrostatic pressure and survive restarts."""
    pc = EvoAtmosphere(zahnle_earth, fixture_file("settings.yaml"),
                       fixture_file("sun.txt"), fixture_file("atmosphere.txt"))
    wv = np.array([1.0, 1.0e9])
    pressure = np.array([1.0e9, 1.0e-12])
    dtau = np.full((2, 2), 1.0e-7)
    w0 = np.full((2, 2), 0.5)
    g0 = np.full((2, 2), 0.3)
    pc.prep_atmosphere(pc.wrk.usol)
    baseline = pc.wrk.optical_depth
    pc.set_custom_optical_properties(wv, pressure, np.zeros_like(dtau), w0, g0, 2)
    pc.prep_atmosphere(pc.wrk.usol)
    np.testing.assert_allclose(pc.wrk.optical_depth, baseline)
    for mode in (1, 2):
        pc.set_custom_optical_properties(wv, pressure, dtau, w0, g0, mode)
        pc.prep_atmosphere(pc.wrk.usol)
        expected = 1.0e-7*pc.var.dz
        if mode == 2:
            expected /= pc.wrk.scale_height*np.log(10.0)
        np.testing.assert_allclose(pc.wrk.tauc, np.broadcast_to(expected[:, None], pc.wrk.tauc.shape))
        np.testing.assert_allclose(pc.wrk.w0c, 0.5)
        np.testing.assert_allclose(pc.wrk.g0c, 0.3)
        assert np.any(pc.wrk.optical_depth > baseline)

    # Pressure dependence must use the hydrostatic coordinate and remap on prep.
    pressure = np.array([pc.wrk.pressure_hydro[0], pc.wrk.pressure_hydro[-1]])
    dtau[:] = [[1.0e-6, 1.0e-6], [1.0e-8, 1.0e-8]]
    pc.set_custom_optical_properties(wv, pressure, dtau, w0, g0, 2)
    pc.prep_atmosphere(pc.wrk.usol)
    def check_mapping():
        fraction = np.clip((np.log10(pc.wrk.pressure_hydro)-np.log10(pressure[1])) /
                           np.log10(pressure[0]/pressure[1]), 0.0, 1.0)
        expected = (1.0e-8 + fraction*(1.0e-6-1.0e-8))*pc.var.dz/(pc.wrk.scale_height*np.log(10.0))
        np.testing.assert_allclose(pc.wrk.tauc, np.broadcast_to(expected[:, None], pc.wrk.tauc.shape))
    check_mapping()
    state = pc.model_state()
    saved = state.to_dict()
    assert int(saved['schema_version']) == 2
    assert int(saved['optics_enabled']) == 1
    np.testing.assert_array_equal(saved['optics_dtau'], dtau)
    dtau[0, 0] = 999.0
    np.testing.assert_array_equal(state.to_dict()['optics_dtau'], saved['optics_dtau'])
    dtau[:] = saved['optics_dtau']

    pc.update_vertical_grid(TOA_alt=1.02*pc.var.top_atmos)
    check_mapping()
    trial = pc.wrk.usol
    trial *= 1.01
    pc.prep_atmosphere(trial)
    check_mapping()
    for restored in (EvoAtmosphereState.from_dict(saved), state):
        pc.unset_custom_optical_properties()
        pc.initialize_from_state(restored)
        check_mapping()
    with tempfile.TemporaryDirectory() as tmp:
        filename = Path(tmp) / 'optics.h5'
        state.save_to_h5(filename)
        loaded = EvoAtmosphereState(filename)
        _assert_state_dict_equal(loaded.to_dict(), saved)
        pc.initialize_from_state(loaded)
        check_mapping()

    # Nonsquare arrays exercise the common metadata/array layout and constructor.
    nonsquare = copy.deepcopy(saved)
    nonsquare['optics_wavelength'] = np.array([1.0, 100.0, 1000.0, 1.0e9])
    nonsquare['optics_pressure'] = np.array([1.0e9, 1.0e3, 1.0e-8])
    sequence = np.arange(12, dtype=float).reshape(3, 4)
    nonsquare['optics_dtau'] = (sequence + 1)*1.0e-8
    nonsquare['optics_w0'] = 0.1 + 0.05*sequence
    nonsquare['optics_g0'] = -0.8 + 0.1*sequence
    imported = EvoAtmosphereState.from_dict(nonsquare)
    _assert_state_dict_equal(imported.to_dict(), nonsquare)
    with tempfile.TemporaryDirectory() as tmp:
        filename = Path(tmp) / 'nonsquare-optics.h5'
        imported.save_to_h5(filename)
        _assert_state_dict_equal(EvoAtmosphereState(filename).to_dict(), nonsquare)
    for key, value in (
        ('optics_enabled', np.array(2)),
        ('optics_tau_mode', np.array(0)),
        ('optics_dtau', -nonsquare['optics_dtau']),
        ('optics_dtau', np.zeros((4, 3))),
        ('optics_w0', np.full((3, 4), 1.1)),
        ('optics_g0', np.full((3, 4), np.nan)),
        ('optics_pressure', nonsquare['optics_pressure'][::-1]),
    ):
        invalid = copy.deepcopy(nonsquare)
        invalid[key] = value
        _expect_state_error(EvoAtmosphereState.from_dict, invalid)
    # Disabled snapshots cannot carry nonempty optical arrays.
    disabled = pc.model_state().to_dict()
    disabled['optics_enabled'] = np.array(0, dtype=np.int32)
    _expect_state_error(EvoAtmosphereState.from_dict, disabled)

    # Invalid prescriptions leave the installed input and derived arrays intact.
    for kwargs in (dict(tau_mode=0), dict(P=pressure[::-1]),
                   dict(dtau=-dtau), dict(w0=2*w0+1), dict(g0=4*g0),
                   dict(wv=wv[:1]), dict(dtau=np.zeros((1, 2)))):
        args = dict(wv=wv, P=pressure, dtau=dtau, w0=w0, g0=g0, tau_mode=2)
        args.update(kwargs)
        _expect_state_error(pc.set_custom_optical_properties, **args)
        np.testing.assert_array_equal(pc.model_state().to_dict()['optics_dtau'], saved['optics_dtau'])
        check_mapping()
    for field in ('tauc', 'w0c', 'g0c'):
        assert not hasattr(pc.var, field)
        try:
            setattr(pc.wrk, field, np.zeros_like(pc.wrk.tauc))
        except AttributeError:
            pass
        else:
            raise AssertionError('Derived optics must not be writable')
    pc.initialize_stepper(pc.wrk.usol)
    _expect_state_error(pc.set_custom_optical_properties, wv, pressure, dtau, w0, g0, 2)
    _expect_state_error(pc.unset_custom_optical_properties)
    pc.destroy_stepper()
    pc.unset_custom_optical_properties()
    pc.prep_atmosphere(pc.wrk.usol)
    assert np.all(pc.wrk.tauc == 0.0)
    # Schema-1 states are explicitly unsupported.
    old = {key: value for key, value in saved.items() if not key.startswith('optics_')}
    old['schema_version'] = np.array(1, dtype=np.int32)
    _expect_state_error(EvoAtmosphereState.from_dict, old)
    no_particles = EvoAtmosphere(fixture_file("no_particle_test.yaml"),
                                fixture_file("test_settings_minimal.yaml"),
                                fixture_file("sun.txt"), data_dir=str(DATA_DIR))
    no_particles.set_custom_optical_properties(wv, pressure, dtau, w0, g0, 1)
    z = np.array([0.0, 5.0e6, 1.0e7])
    no_particles.initialize_atmosphere_z(z, np.array([300., 240., 180.]),
                                        np.full(3, 1.0e6), 1.0e6, {"H2": np.ones(3)})
    assert no_particles.model_state().to_dict()['optics_enabled']
    assert np.all(no_particles.wrk.tauc > 0.0)


def main():

    test_custom_optical_properties()
    test_package_version_ownership()
    test_runtime_data_defaults()
    test_rhs_and_solver_jacobian()
    test_reaction_rate_multipliers()
    test_typed_reaction_rates()
    test_packaged_solar_spectrum()
    test_component_error_contracts()
    test_exposed_photochem_state()
    test_solver_controls_api()
    test_static_construction()
    test_model_state_round_trips()
    test_model_state_errors()
    test_model_state_short_lived_species()
    test_toa_pressure_maintenance_api()
    test_persistent_profile_controls_toa_maintenance()
    test_robust_initial_toa_pressure_preflight()
    test_evolve_uses_fixed_grid()
    test_gas_giant_static_construction()
    test_gas_giant_returns_climate_levels_above_photochemical_grid()
    test_gas_giant_reinitializes_from_public_climate_grid()
    test_gas_giant_uses_shared_robust_stepper()
    test_gas_giant_shared_limits_and_state_restore()
    test_wrapper()
    test_initialize_atmosphere_z_particles()
    test_initialize_atmosphere_z_no_particles()
    test_initialize_atmosphere_p_particles()
    test_initialize_atmosphere_p_no_particles()
    test_inferred_initialization()

if __name__ == "__main__":
    main()
