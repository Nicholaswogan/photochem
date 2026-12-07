cimport ProductionLoss_pxd as pl_pxd
cimport PhotochemData_pxd as dat_pxd
cimport PhotochemVars_pxd as var_pxd
cimport PhotochemWrk_pxd as wrk_pxd
cimport EvoAtmosphereState_pxd as state_pxd
from libcpp cimport bool
cdef extern from "<stdbool.h>":
  pass

cdef extern from *:
  struct EvoAtmosphere:
    pass

# callback signatures
ctypedef void (*time_dependent_rate_fcn)(double tn, int nz, double *rate)

# allocate and destroy
cdef extern EvoAtmosphere *allocate_evoatmosphere();
cdef extern void deallocate_evoatmosphere(EvoAtmosphere *ptr);

# subroutines
cdef extern void evoatmosphere_model_state_wrapper(EvoAtmosphere *ptr, state_pxd.EvoAtmosphereState *state, char *err)
cdef extern void evoatmosphere_initialize_from_state_wrapper(EvoAtmosphere *ptr, state_pxd.EvoAtmosphereState *state, char *err)
cdef extern void evoatmosphere_create_wrapper(EvoAtmosphere *ptr, char *mechanism_file,
                                            char *settings_file, char *flux_file,
                                            char *atmosphere_txt, bool *atmosphere_txt_present,
                                            char *data_dir, char *err);
cdef extern void evoatmosphere_atmosphere_initialized_get(EvoAtmosphere *ptr, bool *val)
cdef extern void evoatmosphere_initialize_atmosphere_z_wrapper(EvoAtmosphere *ptr, int *nprofile,
                                            double *z, double *temperature, double *edd,
                                            double *surface_pressure, int *nq, double *mix,
                                            bool *mix_present,
                                            int *np, double *particle_radius,
                                            char *err)
cdef extern void evoatmosphere_initialize_atmosphere_p_wrapper(EvoAtmosphere *ptr, int *nprofile,
                                            double *pressure, double *temperature, double *edd,
                                            int *nq, double *mix, bool *mix_present, int *np,
                                            double *particle_radius, bool *persistent,
                                            double *trop_p, int *mode, bool *hydro_pressure,
                                            bool *maintain_toa_pressure,
                                            double *target_pressure,
                                            char *err)

cdef extern void evoatmosphere_dat_get(EvoAtmosphere *ptr, dat_pxd.PhotochemData **ptr1)
cdef extern void evoatmosphere_var_get(EvoAtmosphere *ptr, var_pxd.PhotochemVars **ptr1)
cdef extern void evoatmosphere_wrk_get(EvoAtmosphere *ptr, wrk_pxd.PhotochemWrk **ptr1)

cdef extern void evoatmosphere_prep_atmosphere_wrapper(EvoAtmosphere *ptr, int *nq, int *nz, double *usol, char *err)
cdef extern void evoatmosphere_right_hand_side_wrapper(EvoAtmosphere *ptr, int *neqs, double *tn,
                                                       const double *usol, double *rhs, char *err)
cdef extern void evoatmosphere_jacobian_wrapper(EvoAtmosphere *ptr, int *lda_neqs, int *neqs, double *tn,
                                                const double *usol, double *jac, char *err)
cdef extern void evoatmosphere_get_reaction_rate_wrapper(EvoAtmosphere *ptr, int *reaction, int *capacity,
    int *kind, int *falloff, double *params, int *n, int *ids, double *efficiencies, char *err)
cdef extern void evoatmosphere_update_reaction_rate_wrapper(EvoAtmosphere *ptr, int *reaction, int *capacity,
    int *kind, int *falloff, double *params, bool *supplied, int *n, int *ids, double *efficiencies, char *err)
cdef extern void evoatmosphere_set_reaction_rate_multiplier_wrapper(EvoAtmosphere *ptr, int *reaction,
                                                                    double *multiplier, char *err)

cdef extern void evoatmosphere_out2atmosphere_txt_wrapper(EvoAtmosphere *ptr, char *filename, int *number_of_decimals, bool *overwrite, bool *clip, char *err)   
cdef extern void evoatmosphere_gas_fluxes_wrapper(EvoAtmosphere *ptr, int *nq, double *surf_fluxes, double *top_fluxes, char *err)
cdef extern void evoatmosphere_set_lower_bc_wrapper(EvoAtmosphere *ptr, char *species, char *bc_type, 
                                                    double *vdep, double *den, double *press, double *flux, double *height, bool *missing, char *err)
cdef extern void evoatmosphere_set_upper_bc_wrapper(EvoAtmosphere *ptr, char *species, 
                                                    char *bc_type, double *veff, double *flux, bool *missing, char *err)
cdef extern void evoatmosphere_set_rate_fcn_wrapper(EvoAtmosphere *ptr, char *species_c, time_dependent_rate_fcn fcn, char *err)
cdef extern void evoatmosphere_set_temperature_wrapper(EvoAtmosphere *ptr, int *nz, double *temperature, 
                                                    double *trop_alt, bool *trop_alt_present, char *err)
cdef extern void evoatmosphere_set_press_temp_edd_wrapper(EvoAtmosphere *ptr, int *P_dim1, double *P, int *T_dim1, double *T, int *edd_dim1, double *edd,
                                                      double *trop_p,
                                                      bool *hydro_pressure, char *err)
cdef extern void evoatmosphere_set_press_temp_edd_profile_wrapper(EvoAtmosphere *ptr, int *P_dim1, double *P, int *T_dim1, double *T, int *edd_dim1, double *edd,
                                                              double *trop_p, int *mode,
                                                              bool *hydro_pressure,
                                                              bool *maintain_toa_pressure,
                                                              double *target_pressure, char *err)
cdef extern void evoatmosphere_clear_press_temp_edd_profile_wrapper(EvoAtmosphere *ptr, char *err)
cdef extern void evoatmosphere_update_vertical_grid_wrapper(EvoAtmosphere *ptr, double *toa_alt, bool *toa_alt_present,
                                                         double *toa_pressure, bool *toa_pressure_present, char *err)

cdef extern void evoatmosphere_evolve_wrapper(EvoAtmosphere *ptr, char *filename, 
                double *tstart, int *nq, int *nz, double *usol, 
                int *nt, double *t_eval, bool *overwrite, bool *restart_from_file, bool *success, char *err)

cdef extern void evoatmosphere_check_for_convergence_wrapper(EvoAtmosphere *ptr, bool *converged, char* err)

cdef extern void evoatmosphere_initialize_stepper_wrapper(EvoAtmosphere *ptr, int *nq, int *nz, double *usol_start, char *err)

cdef extern double evoatmosphere_step_wrapper(EvoAtmosphere *ptr, char *err)

cdef extern void evoatmosphere_destroy_stepper_wrapper(EvoAtmosphere *ptr, char *err)

cdef extern void evoatmosphere_initialize_robust_stepper_wrapper(EvoAtmosphere *ptr, int *nq, int *nz, double *usol_start, char *err)

cdef extern void evoatmosphere_robust_step_wrapper(EvoAtmosphere *ptr, bool *give_up, bool *converged, char *err)

cdef extern void evoatmosphere_production_and_loss_wrapper(EvoAtmosphere *ptr, char *species, int *nq, 
                                                        int *nz, double *usol, pl_pxd.ProductionLoss **pl_ptr, char *err)

cdef extern void evoatmosphere_set_custom_optical_properties_wrapper(EvoAtmosphere *ptr,
    int *nw, double *wv, int *np, double *P, int *n1, int *n2, double *dtau,
    int *w1, int *w2, double *w0, int *g1, int *g2, double *g0, int *tau_mode, char *err)
cdef extern void evoatmosphere_unset_custom_optical_properties_wrapper(EvoAtmosphere *ptr, char *err)
