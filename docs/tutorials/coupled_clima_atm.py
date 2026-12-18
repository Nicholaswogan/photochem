# -*- coding: utf-8 -*-
# ---
# jupyter:
#   jupytext:
#     custom_cell_magics: kql
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.8
#   kernelspec:
#     display_name: photochem_env
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Coupled photochemistry and climate

# %% [markdown]
# This tutorial constructs a one-dimensional coupled atmosphere-climate model for modern Earth, evolves its chemistry to steady state, and analyzes the results. It builds off of the [rocky planet photochemistry](rocky_planet_photochemistry.py) and [rocky planet climate](rocky_planet_climate.py) tutorials.
#
# The radiative calculations for the climate are multithreaded, so the following cell limits them to four threads.

# %%
import time

import numpy as np
from matplotlib import pyplot as plt
from threadpoolctl import threadpool_limits

from photochem.extensions.coupled import CoupledPhotochemistryClimate
from photochem.utils import stars, zahnle_rx_and_thermo_files
_ = threadpool_limits(limits=4)

# %% [markdown]
# ## Initialization

# %% [markdown]
# Initializing the model requires three files: a chemical mechanism, a settings file, and a stellar-flux file. Below, we generate each file on the fly. This set of files builds both models. 
#
# **Chemical mechanism:** Photochem includes the Zahnle reaction network. Here, we use `zahnle_rx_and_thermo_files` to create a subset of that network that contains H, N, O, and C chemistry.

# %%
zahnle_rx_and_thermo_files(
    atoms_names=['H','N','O','C'],
    rxns_filename='coupled_clima_atm/mechanism_coupled.yaml',
    thermo_filename=None,
)

# %% [markdown]
# **Settings file:** We use the settings file `coupled_clima_atm/mechanism_coupled.yaml`, which is based on the modern-Earth calculation of [Wogan et al. (2025)](https://doi.org/10.3847/PSJ/ae0e1c). It specifies the planet's mass and radius, boundary conditions, and other parameters.
#
# **Stellar flux file:** To generate a stellar-flux file, we use the `solar_spectrum` routine. It starts from the packaged Thuillier et al. (2004) ATLAS-1 solar reference spectrum, extends it to long wavelengths with a solar blackbody, and rebins it to a resolution appropriate for Photochem.

# %%
_ = stars.solar_spectrum(
        outputfile='coupled_clima_atm/flux_coupled.txt',
        stellar_flux=1361.0
    )

# %% [markdown]
# Now we can initialize `CoupledPhotochemistryClimate`:

# %%
cpl = CoupledPhotochemistryClimate(
    mechanism_file='coupled_clima_atm/mechanism_coupled.yaml',
    settings_file='coupled_clima_atm/settings_coupled.yaml',
    flux_file='coupled_clima_atm/flux_coupled.txt'
)

# %% [markdown]
# The following cell adjusts settings for the photochemical (`cpl.pc`) and climate (`cpl.c`) underlying models. `cpl.pc.var.verbose = 0` and `cpl.c.verbose = False` turn off printing for each model. The coupling solver prints progress instead. 
#
# `cpl.pc.var.atol = 1.0e-18` relaxes the model's default tolerance from $10^{-23}$ to $10^{-18}$ to prevent the solver from spending effort resolving species at abundances too low to affect the climate. This speeds up chemical integration, which is re-solved in every coupling iteration.

# %%
cpl.pc.var.verbose = 0
cpl.pc.var.atol = 1.0e-18
cpl.c.verbose = False

# %% [markdown]
# ## Constructing the initial guess

# %% [markdown]
# `initial_guess` builds the model's starting atmosphere in two steps:
#
# 1. **Climate.** It uses the surface partial pressures of $H_2O$, $N_2$, $O_2$, and $CO_2$ from the settings file to solve for radiative-convective equilibrium with the climate model. Excess water beyond saturation is used to form a surface ocean, as in the [rocky planet climate](rocky_planet_climate.py) tutorial.
# 2. **Photochemistry.** It initializes the photochemical model using the climate-generated pressure-temperature (PT) profile and composition, automatically extending the upper atmosphere pressure boundary to 0.1 dyn $\text{cm}^{-2}$ ($10^{-7}$ bar). This replaces the `initialize_atmosphere_p` call and atmosphere text file used in the [rocky planet photochemistry](rocky_planet_photochemistry.py) tutorial.
#
# The `edd` argument sets the eddy-diffusion coefficient, which is constant in this tutorial. `edd` and `edd_pressure` arrays can be used to specify a pressure-dependent profile. 
#
# `guess` is a dictionary describing the resulting starting state, which is in equilibrium with the initial composition. `initial` stores the initial atmosphere for the solver, which we will plot later for comparison.
#
# Trace gases start near zero and are built up by the chemistry.

# %%
guess = cpl.initial_guess(edd=1e5)
initial = cpl.solution()
print(f"Atmosphere initialized: {cpl.pc.atmosphere_initialized}")

# %% [markdown]
# ## Solving for the coupled steady state

# %% [markdown]
# `initialize_solver` creates the coupled solver, `cpl.solver`. Each call to `iterate` progresses in three stages:
#
# 1. Chemistry is evolved towards steady state based on the current PT profile.
# 2. The resulting chemistry is input into the climate model, which solves for radiative-convective equilibrium.
# 3. The new PT profile and surface pressure are compared to the previous iteration to test for convergence.
#
# The convergence criteria are met when temperature changes by less than 0.1% and the surface pressure by less than 0.001 dex between iterations. 
#
# `relaxation` blends each new profile with the previous one, which damps oscillations between the two models (default 0.5). `verbose=True` prints a progress table after each iteration. You can also set `max_iterations` (default 30), `temperature_tol` and `log10pressure_tol` (the convergence tolerances), and `anderson_memory` (default 3).

# %%
cpl.initialize_solver(initial_guess=guess, solver_options={"relaxation": 0.5, "verbose": True})

# %% [markdown]
# Each call to `cpl.iterate` advances the coupled solver, returning two flags, `converged` and `give_up`. Once the changes in PT profile and surface pressure fall below tolerance, `converged` returns `True`. If `max_iterations` is reached, `give_up` returns `True`. If `verbose` is set to `True`, a progress table is printed after each iteration. 
#
# `history` stores the PT profile after each iteration for plotting purposes. `elapsed` is the total time of the solve, compared later against a restart from the converged state.

# %%
history = []
start = time.perf_counter()
while True:
    give_up, converged = cpl.iterate()
    sol_i = cpl.solution()
    history.append((sol_i["pressure"].copy(), sol_i["temp"].copy()))
    if give_up or converged:
        break
elapsed = time.perf_counter() - start

# %% [markdown]
# ## Check convergence and print results

# %% [markdown]
# The following cell checks model convergence. If **Coupled converged** returns true, the two models agree. Both the PT profile and surface pressure changed by less than the tolerance between the last two iterations. If **Chemistry converged** returns true, the photochemical model reached steady state during the final iteration. Both flags should return true for a trustworthy model. We also print the climate surface temperature and photochemical surface pressure, and the elapsed time.

# %%
print(f"Coupled converged: {converged}")
print(f"Chemistry converged: {cpl.solver.chemistry_converged}")
print(f"Climate surface temperature: {cpl.c.T_surf:.1f} K")
print(f"Photochemical surface pressure: {cpl.pc.wrk.surface_pressure:.4f} bar")
print(f"Solve time: {elapsed:.1f} s over {cpl.solver.niterations} iterations")

# %% [markdown]
# ## Plotting the converged atmosphere

# %% [markdown]
# The figure below plots the converged PT profile and the mixing ratios of $H_2O$, $O_3$, $CH_4$, $N_2O$, and $CO$. `cpl.solution()` returns the converged atmosphere as a dictionary, following the same conventions as `mole_fraction_dict` in the [rocky planet photochemistry](rocky_planet_photochemistry.py) tutorial: pressure (dyn cm⁻²), temperature (K), and the mixing ratio of every species.

# %%
sol = cpl.solution()
P = sol["pressure"] / 1e6   # dyn/cm² → bar

fig, axs = plt.subplots(1, 2, figsize=(9, 4), sharey=True)
axs[0].plot(sol["temp"], P)
axs[0].set_xlabel("Temperature (K)")
axs[0].set_ylabel("Pressure (bar)")
for sp in ["H2O", "O3", "CH4", "N2O", "CO"]:
    axs[1].plot(sol[sp], P, label=sp)
axs[1].set_xscale("log")
axs[1].set_xlabel("Mixing ratio")
axs[1].legend()
axs[0].set_yscale("log")
axs[0].invert_yaxis()
plt.show()

# %% [markdown]
# ## How the temperature profile converged

# %% [markdown]
# The figure below shows the PT profile at the initial guess and after each iteration. Each profile is stored in `history`, where `history[0]` is the initial guess, and `history[i]` is the updated profile after iteration `i`. The final line is the converged solution. 
#
# In this example, as ozone builds up, the stratosphere warms, creating the familiar thermal inversion in Earth's atmosphere. 

# %%
fig, ax = plt.subplots(figsize=(5.5, 5.0))

# Initial guess, before any chemistry
ax.plot(initial["temp"], initial["pressure"] / 1e6,
        color="0.5", linestyle="--", linewidth=2, label="Initial guess")

# Updated profile after each coupling iteration, colored from early to late.
# history[0] is the initial guess itself, so start from history[1].
updates = history[1:]
colors = plt.cm.viridis(np.linspace(0, 1, len(updates)))
for i, (pressure, temperature) in enumerate(updates, start=1):
    ax.plot(temperature, pressure / 1e6, color=colors[i - 1], label=f"After iteration {i}")

ax.set_yscale("log")
ax.invert_yaxis()
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("Pressure (bar)")
ax.grid(alpha=0.25)
ax.legend(fontsize=8)
plt.show()

# %% [markdown]
# ## Saving and restarting from a converged state

# %% [markdown]
# `cpl.model_state()` returns a dictionary that includes everything required to restart the calculation. It has the same structure as the dictionary returned by `initial_guess`, so either can be passed to `initialize_solver`.

# %%
state = cpl.model_state()



# %% [markdown]
# To restart, we construct a new model from the same input files and apply the same settings.

# %%
cpl2 = CoupledPhotochemistryClimate(
    mechanism_file="coupled_clima_atm/mechanism_coupled.yaml",
    settings_file="coupled_clima_atm/settings_coupled.yaml",
    flux_file="coupled_clima_atm/flux_coupled.txt",
)
cpl2.pc.var.verbose = 0
cpl2.pc.var.atol = 1.0e-18
cpl2.c.verbose = False

# %% [markdown]
# Here we use `find_steady_state`, which initializes the solver and runs the iteration loop in a single call. Because the restart begins from an atmosphere that is already converged, it should need far fewer iterations than the solve from the initial guess.

# %%
start = time.perf_counter()
restart_converged = cpl2.find_steady_state(initial_guess=state, solver_options={"verbose": True})
restart_elapsed = time.perf_counter() - start

print(f"Restart converged: {restart_converged}")
print(f"Initial solve: {cpl.solver.niterations} iterations, {elapsed:.1f} s")
print(f"Restart:       {cpl2.solver.niterations} iterations, {restart_elapsed:.1f} s")

# %% [markdown]
# This tutorial generated the coupled model's input files, built an initial guess from a single climate solve, interated climate and chemistry to steady state, and restarted from that steady state.
