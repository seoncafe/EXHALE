      program Hydro_ioniz

      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use global_parameters
      use species_table, only: n_mion, mion_fsp, isp_HI, isp_HII, isp_HeI,  &
                               isp_HeTR, n_melem, bsp_mass
      use Read_input
      use stationary_boundary_chemistry, only: stationary_ghost_state, &
           boundary_chemistry_result, boundary_thermodynamic_invalid,     &
           boundary_closure_work, boundary_closure_work_reset,            &
           boundary_closure_work_count
      use Initialization
      ! What the restart file said it was produced under (parsed by load_IC).
      ! The molecular state implied by a solved atomic one: an
      ! initialization product,
      ! written and then nothing else.
      use molecular_seed, only: molecular_seed_configure,                 &
                                molecular_seed_on,                        &
                                molecular_seed_from_atomic_state
      use IC_load, only: ic_coupling_present, ic_sec_ion_active,          &
                        ic_rec_method, ic_run_mode, ic_run_mode_present,  &
                        ic_t_phys, ic_t_phys_present, ic_certified,       &
                        ic_cert_reason, ic_cert_wind_r,                   &
                        carrier_rows_entered_newton,                      &
                        ic_ghost_h_partition_found, ic_ghost_n_hi,        &
                        ic_ghost_n_h2, ic_ghost_h_partition_note
      use setup_report
      use eval_time_step
      use energy_semi_implicit
      use molecular_reaction_heat, only: formation_energy_density
      use utils
      use composition_mixing, only: anderson_coefficients,                &
                kappa_bound_of_weight_sum, kappa_bound_of_positivity,      &
                mixed_composition_formed, mixed_formed, mixed_equals_g
      use composition, only: get_species_densities, comp_T_from_p,         &
                             comp_p_from_T, element_ratio_HeH,             &
                             n_cells_he_singlet_clamped,                   &
                             base_h2_composition_imposed,                  &
                             mass_per_H_nucleus_without_He
      ! The caloric equation of state, read directly where a state's pressure
      ! has to be the pressure of a REFRESHED composition at an unchanged
      ! conserved energy (the work state of the stationary evaluation), and
      ! where a state's energy has to be the energy of a refreshed
      ! composition at an unchanged pressure ("Composition update holds:
      ! pressure").
      use caloric_eos, only: pressure_from_energy_density,                 &
                             energy_density_from_pressure,                 &
                             adiabatic_index_from_state,                   &
                             caloric_mixture_active, molecular_cell,       &
                             caloric_mixture_record,                       &
                             hold_caloric_mixture, restore_caloric_mixture
      ! The shell volume of one cell, for the domain sum of the energy the
      ! held-pressure composition update adds.
      use grid_construction, only: spherical_cell_volume
      use binary_element_diffusion, only: element_step_accepted,         &
                                          element_step_entry_invalid,    &
                                          element_step_outcome_text,     &
                                          relax_element_composition,      &
                                          element_transport_residual_norm,&
                                          residual_norm_is_admissible,    &
                                          every_species_is_finite,        &
                                          element_relaxation_converged,   &
                                          element_relaxation_step_budget, &
                                          element_relaxation_failed,      &
                                          species_advection_active,       &
                                          species_advection_begin_step,   &
                                          species_advection_stage,        &
                                          element_operation_of_the_attempt,&
                                          interdiffusion_enthalpy_active, &
                                          interdiffusion_enthalpy_face_flux, &
                                          interdiffusion_enthalpy_divergence,&
                                          element_mass_fractions
      use diffusive_photochemistry, only: carrier_accept_tol
      use diffusive_photochemistry, only: photochemical_transport_step,   &
                                          carrier_work_count,           &
                                          carrier_work_reset,           &
                                          carrier_work_of_pass,         &
                                          carrier_enthalpy_active,      &
                                          carrier_enthalpy_divergence_of_state,&
                                          carrier_interval_covered,     &
                                          carrier_interval_exhausted,   &
                                          carrier_exhausted_record,     &
                                          carrier_history_certifiable,  &
                                          carrier_transport_stop_on_failure,&
                                          carrier_roundoff_limited_record,&
                                          relax_photochemical_composition,&
                                          carrier_relax_outcome_text,    &
                                          carrier_relax_chemistry_refused,&
                                          carrier_relax_movement_bound,  &
                                          carrier_relax_interval_refused,&
                                          bound_last_j, bound_last_ic,   &
                                          bound_last_dabs,               &
                                          bound_last_entry,              &
                                          bound_last_fraction,           &
                                          carrier_name,                  &
                                          chem_closure_reason_text,      &
                                          n_chem_last_reason,            &
                                          chem_last_nonfinite,           &
                                          chem_last_offsimplex,          &
                                          chem_last_mol_clamped,         &
                                          chem_last_viol_worst,          &
                                          chem_last_increment,           &
                                          carrier_transport_diagnostics, &
                                          carrier_steady_residual,      &
                                          carrier_module_state,         &
                                          save_carrier_module_state,    &
                                          restore_carrier_module_state, &
                                          carrier_drift_location,       &
                                          carrier_co_domain_record,     &
                                          carrier_co_domain_f_dom,      &
                                          n_carrier_max,                &
                                          carrier_relax_fixed_point,    &
                                          carrier_relax_nothing_to_advance,&
                                          chem_cycles_max, chem_cycle_tol, &
                                          carrier_relax_step_budget,     &
                                          n_carrier, carrier_solved,     &
                                          carrier_species_index,         &
                                          thermochemical_state,          &
                                          save_thermochemical_state,     &
                                          restore_thermochemical_state,  &
                                          equilibrate_chemistry_at_fixed_conserved_state,&
                                          carrier_diffusivities_of_state
      use element_census, only: element_census_state, element_census_take, &
                               element_census_verify,                     &
                               element_census_reservoir
      use lower_column, only: lower_column_solve
      use base_boundary, only: report_base_face_state,                    &
                               report_base_boundary_model,                &
                               hold_base_contact_direction_from_entry,    &
                               hold_base_contact_direction,               &
                               release_base_contact_direction,            &
                               base_contact_reverses_in_state
      use molecular_infrared_cooling, only: molecular_infrared_init
      use mol_rates, only: h2_thermochemistry_init
      use Cooling_Coefficients, only: capture_coefficient_tables_init
      use conservation_budget, only: conservation_budget_request_next
      use steady_residual_mod, only: assemble_residual, residual_norms,  &
                                     write_residual_breakdown,          &
                                     flux_spread_of_state, steady_gates_met, &
                                     flux_spread_above_radius,          &
                                     reconstruction_continuation_rhs,   &
                                     residual_row_scale,                &
                                     face_mass_flux_of_state,           &
                                     mass_row_rounding_floor,           &
                                     n_cells_without_chemical_root,    &
                                     first_cell_without_chemical_root
      ! MEASUREMENT ONLY, default off (EXHALE_BOUNDARY_TRACE).
      use boundary_state_trace_mod, only: boundary_trace_armed,          &
                                     base_mass_row_trace,               &
                                     report_base_face_state_consistency,&
                                     ghost_record_armed, write_ghost_record
      ! THE STATE THE WIND-COMPOSITION ALTERNATION STOPS AT, and the
      ! transition that lets the coupled carrier block be entered from it
      ! ("Coupled carrier solve: On stall").
      use coupled_block_handover, only: coupled_entry_snapshot,          &
                               alternation_stall_evidence,               &
                               record_coupled_entry_state,               &
                               coupled_entry_stall_transition,           &
                               accept_coupled_block_entry,               &
                               restore_coupled_entry_state,              &
                               coupled_entry_state_fits,                 &
                               coupled_entry_refusal_text,               &
                               n_coupled_block_entries,                  &
                               alternation_running,                      &
                               entry_refused_option_off,                 &
                               alternation_stalled_at_bound,             &
                               coupled_block_entry,                      &
                               coupled_entry_residual_rel_tol
      ! The stationary certification of the state the marching route would
      ! declare solved.
      ! THE ATTEMPTED-STEP CONTROLLER: the checkpoint of the whole
      ! step, the acceptance predicate at the adoption boundary, the
      ! step-size policy of a rejection and the integration-error estimate.
      use attempted_step, only: element_operation_disposition,           &
                               element_disposition_accepted,             &
                               element_disposition_refuse_attempt,       &
                               attempted_step_checkpoint,               &
                               attempted_step_verdict,                   &
                               attempted_step_checkpoint_take,           &
                               attempted_step_checkpoint_restore,        &
                               attempted_step_checkpoint_matches,        &
                               attempted_step_evaluate,                  &
                               attempted_step_thermal_energy_before_sources,&
                               attempted_step_thermal_energy_after_sources, &
                               attempted_step_note_step,                 &
                               attempted_step_reduced_dt,                &
                               attempted_step_bound_next_dt,             &
                               attempted_step_predicted_start_fraction,  &
                               attempted_step_reset_start_fraction,      &
                               sample_start_fraction,                    &
                               n_samples_started_below_nominal,          &
                               attempted_step_error_estimate,            &
                               attempted_step_report,                    &
                               attempted_step_read_environment,          &
                               attempted_step_reason_text,               &
                               attempted_step_operation_text,            &
                               n_step_retry_max, n_outer_attempts,       &
                               n_step_rejections, n_step_exhaustions,    &
                               n_steps_with_rejection,                   &
                               n_err_every, error_estimate_seconds,      &
                               last_error_estimate,                      &
                               as_op_checkpoint, as_op_hydro,            &
                               as_op_primitives, as_op_diffusion,        &
                               as_op_carriers, as_op_excited_H,          &
                               as_op_ioniz_eq, as_op_composition,         &
                               as_op_energy, as_op_bc, as_op_conduction, &
                               as_op_shapiro, as_op_boundary,           &
                               as_fixed_dt_seconds,                     &
                               attempted_step_checkpoint_checksum,      &
                               as_reject_carrier, as_reject_element,     &
                               as_reject_hydro_stage, as_reject_int_error, &
                               as_reject_energy, as_reject_conduction,   &
                               as_reject_source_fixed_point,             &
                               as_reject_mass_projection,                &
                               as_reject_imposed_input,                  &
                               as_reject_bisected_sampled_pass,          &
                               integration_error, err_class_name,        &
                               n_err_class, err_inner_fraction,          &
                               err_order_p,                              &
                               attempted_step_inner_error_reset,         &
                               attempted_step_note_inner_error,          &
                               n_error_estimates_unresolved
      use certification, only: cert_report, cert_context_stationary,     &
                               returned_state_disposition,               &
                               nonfinite_state_restore,                  &
                               nonfinite_restore_none,                   &
                               nonfinite_restore_update_entry,           &
                               nonfinite_restore_earlier_wind,           &
                               nonfinite_restore_call_entry,             &
                               returned_state_solved_again,              &
                               returned_state_wind_restored,             &
                               returned_state_refused_wind_restored,     &
                               returned_state_refused_entry_restored,    &
                               cert_evaluated, cert_unavailable,         &
                               certification_evaluate,                   &
                               certification_report_write,               &
                               certification_entry_index,                &
                               certification_admit_wind_verdict,         &
                               certification_check_wind_start_radius,    &
                               row_unavailable_in_selected_region,       &
                               cert_region_in_wind,                      &
                               certification_worst_below_wind,           &
                               certification_note_stationarity_claim,    &
                               certification_note_stationary_solve_failed, &
                               certification_stop_uncertified,           &
                               certification_reports_side_by_side, &
                               carrier_certificate_of_state,       &
                               carrier_certificate_worst,          &
                               measure_against_target_text
      use stationary_operator, only: select_stationary_reconstruction,   &
                               reconstruction_selection,                &
                               restore_reconstruction_selection,        &
                               stationary_face_mass_flux,                &
                               face_mass_flux_budget
      use viscous_conduction, only: transport_active, viscous_conduction_step,&
                                    n_conduction_floor_hits,                &
                                    n_conduction_floor_cells,               &
                                    conduction_floor_first_step,            &
                                    conduction_floor_last_step,             &
                                    CONDUCTION_OK, conduction_reason_text,  &
                                    conduction_last_reason,                 &
                                    conduction_last_cell
      use steady_newton, only: neq_newton, pack_U, unpack_U, newton_residual, &
                               eval_residual, frozen_residual,              &
                               build_banded_jac, band_matvec,               &
                               kl_jac, ku_jac, solve_steady_ptc,           &
                               solve_steady_jfnk, set_base_fix,          &
                               set_transported_species_rows,             &
                               pack_species_rows, cell_state_scales,      &
                               cell_row_scales, nvar_jac, n_species_rows, &
                               read_species_unknown_space_controls,       &
                               freeze_species_unknown_box, jv_product,    &
                               replay_distance,                           &
                               gate_rnorm_accepted, gate_fspread_accepted, &
                               coupled_block_jacobian_action_requested, &
                               jacobian_action_against_closure_count_and_probe_arc
      use Conversion
      use ionization_equilibrium
      use utils_ion_eq, only: ec_prof_on, ec_t, ec_name
      use utils_ion_eq, only: write_cool_breakdown_eq, write_heat_breakdown_eq, &
                              n_cells_he_rec_photoionization_dominant,      &
                              he_rec_photoionization_ratio_max,             &
                              he_rec_dominant_ratio
      use lya_rt, only: lya_rt_allocate_arrays
      use excited_hydrogen, only: excited_H_update, write_excited_H,      &
                                  excited_H_allocate_arrays
      use Reconstruction_step
      use RK_integration
      use BC_Apply
      use adiabatic_entropy_transport, only: adiabat_advection_stage,     &
                                  internal_energy_from_adiabat,           &
                                  n_cells_internal_energy_from_adiabat
      use output_write
      use post_processing
      use ionization_equilibrium
      use newton_solver, only: nt_calls, nt_fallback   ! Task 2 usage counters
      use low_mach_dissipation, only: low_mach_damping_active,          &
                                      contact_mode_dissipation_magnitude
      
      use regional_convergence
      use field_spectral_basis_reuse, only: spectral_basis_reuse_on,       &
          spectral_basis_reuse_begin_pass, spectral_basis_reuse_end_pass,  &
          spectral_basis_reuse_report
      implicit none
      real*8, allocatable :: regional_flux(:,:)
      logical :: regional_initializing=.false.
      integer, allocatable :: regional_region(:)
      integer :: regional_last_profile_step=-1


      ! A1 elemental census taken around the restart equilibration
      ! (element_census; inert unless EXHALE_ELEMENT_ASSERT is set).
      type(element_census_state) :: cen_main

      ! How the advection post-process ended as a whole (adv_derived_state,
      ! output_write), returned by post_process_adv to both of its callers.
      type(adv_derived_state) :: adv_state

      ! Logical variables
      logical :: physical_trajectory = .false.
      logical :: print_energy_rows
      logical :: l_isnan = .false.
      logical :: in_plm_stage = .false.   ! true while in the stage-1 (PLM) phase of a two-stage PLM->WENO3 run
      ! PLM -> WENO3 continuation ("Reconstruction continuation:", off by
      ! default) and the fixed-state operator-difference probe that measures
      ! what the hand-off does to the equations (EXHALE_OPDIFF).
      logical :: in_lambda_ramp = .false. ! true while lambda is being walked from 0 to 1
      integer :: lam_step_count = 0       ! marching steps taken since the ramp started
      integer :: lam_good       = 0       ! consecutive steps accepted by the dtu test
      integer :: n_lambda_backoff = 0     ! steps at which the dtu test held lambda back
      real*8  :: dtu_ref        = -1.0d0  ! dtu at the start of the ramp, the reference the test uses
      real*8, dimension(:,:), allocatable :: R_plm, R_weno, u_probe
      integer :: opdiff_mode = 0

      ! Mass-flux level-stability tracking (ring buffer over N_stall steps)
      real*8, allocatable :: lev_hist(:)
      real*8  :: lev_now, lev_rel
      integer :: lev_count
      logical :: is_level_stable

      ! Step at which the staged secondary-ionization coupling was switched on
      ! (-1 = not yet); stops are held for N_stall steps after the flip so the
      ! coupling has time to feed back into the hydro before a stop is accepted.
      integer :: sec_flip_step = -1

      ! Arm the Newton handoff after a monitor window sees the face
      ! mass-flux spread fspread_gate at or above newton_flux_switch.
      ! A later window below that switch, or a settled window below five
      ! times it, may enter Newton after the reconstruction and retry gates.
      ! Loaded ICs start armed; a newly generated IC must first visit the
      ! upper side of the face-flux threshold. du remains a cell-centered
      ! diagnostic (Update_EXHALE stage 3 section 127).
      logical :: newton_finished = .false.
      ! The JFNK finish converged and its RETURNED state does not meet the
      ! gate its last iterate met (info = 2, B5pre). The state is written as
      ! the final state with certified=F and the run exits 2: a stationarity
      ! claim that failed certification.
      logical :: newton_returned_uncertified = .false.
      logical :: du_newton_armed = .false.   ! face-flux Newton handoff armed
      ! Step at which the JFNK hand-off last returned info /= 0 (-1 = never),
      ! and how many times it has been offered a state. The hand-off is held
      ! for N_stall steps after a failure so the marching has moved the wind
      ! before the solver sees it again.
      integer :: newton_fail_step = -1
      integer :: newton_attempts  = 0
      integer, parameter :: n_newton_attempt_max = 3

      ! Residual-based convergence monitor (Resid tol option). resid_max and
      ! fspread_gate are the two gate quantities as last measured, held
      ! between monitor evaluations so the stop report quotes the numbers the
      ! decision was taken on rather than re-measuring them afterwards.
      real*8, dimension(:,:), allocatable :: Rres
      real*8  :: resid_c(3), resid_max, flux_spread
      real*8  :: fspread_gate
      ! Reporting-only companions of the gate window: the same spread taken
      ! from further in. The gate itself is unchanged -- see
      ! flux_spread_above_radius in steady_residual.f90 for why they are
      ! printed.
      real*8  :: fspread_103, fspread_110
      logical :: gates_met_now = .false.
      ! The last accepted ioniz_eq sweep records the composition and its
      ! chemical-root ledger for certification. Initial, restart, marching,
      ! and post-solve refresh sweeps update it; candidate Jacobian and line-
      ! search evaluations keep separate ledgers.
      type(ioniz_eq_ledger) :: last_sweep
      type(cert_report)     :: cert_now
      ! Whether the last stationary outer iteration ended on its pass cap
      ! (steady_wind_with_element_diffusion), for the restore of a loaded
      ! wind solution the iteration did not improve on.
      logical               :: outer_ended_at_pass_cap = .false.
      integer               :: n_no_root_now = 0
      logical               :: cert_first = .true.
      logical               :: cert_was_certified = .false.
      character(len=48)     :: cert_label
      ! The run's certified pair, kept aside while a marching snapshot is
      ! written with a pair of its own (the periodic write of the loop).
      logical               :: cert_pair_kept
      character(len=32)     :: cert_reason_kept, snapshot_reason

      ! Face mass-flux time series (env EXHALE_FACE_MASS_FLUX_SERIES = step interval,
      ! 0 = off).  One line per sampled step: the Riemann FACE mass flux
      ! F r^2 at four fixed radii, the cell-centred rho v r^2 at the same
      ! cells, and the spreads of the cell-centred rho v r^2 over
      ! r >= 1.03 and r >= 1.10.  Diagnostic only -- it changes no state
      ! and is written after the step.
      integer :: face_flux_series_every = 0
      integer :: face_flux_series_unit  = -1
      logical :: face_flux_series_open  = .false.
      integer, dimension(4) :: face_flux_series_face = -1
      real*8,  dimension(4), parameter :: face_flux_series_r = (/1.005d0, 1.03d0, &
                                                       1.10d0,  1.20d0/)

      ! Composition equilibration of a state read from file (see
      ! equilibrate_loaded_composition below). On by default; set
      ! EXHALE_RELOAD_EQ=0 to reproduce a run of the previous code.
      logical :: reload_equilibrate = .true.
      integer :: reload_eq_sweeps   = 0
      real*8  :: reload_eq_dnpart   = 0.0d0

      ! One 3000-iteration default cap for each stationary solve route.
      ! It exceeds measured convergent solves (13 iterations on
      ! wasp_full_newton) and is a last-resort stop.
      integer, parameter :: jfnk_outer_iterations_default = 3000
      ! EXHALE_JFNK_MAXIT caps each stationary solve. When named, the run
      ! enters the stationary route only once; otherwise repeated marching
      ! handoffs could spend the cap several times. The partitioned entry
      ! may still contain several capped solves, one in each outer pass
      ! (LHS 1140 b measurement, 2026-09-23).
      logical :: jfnk_run_cap_named       = .false.
      integer :: n_stationary_solves_run  = 0
      character(len=32) :: jfnk_cap_env

      ! Complete update-map diagnostic (env EXHALE_UPDATE_MAP, off by
      ! default). See run_update_map_report below.
      integer :: update_map_n = 0
      real*8  :: update_map_f(8) = 0.0d0
      real*8  :: update_map_scale = 1.0d0
      real*8, dimension(:,:), allocatable :: u_um0, u_umA, u_umB, u_umC,   &
                                             u_umD, u_umSave, R_um
      real*8, dimension(:,:), allocatable :: f_sp_umSave
      real*8  :: update_map_dfsp = 0.0d0
      integer :: update_map_unit = -1
      logical :: update_map_file_open = .false.
      integer :: update_map_done = 0
      real*8  :: update_map_bc_interior = 0.0d0
      ! The same comparison for the CARRIER row -- the one row the
      ! conserved-variable map above does not carry.
      real*8, dimension(:), allocatable :: nH2_um0, R_carr_um, T_carr_um
      real*8, dimension(:,:), allocatable :: res_um_all, terms_um_all
      logical :: update_map_carrier = .false.
      real*8, dimension(:), allocatable :: y_um0, nrho_um0
      real*8  :: update_map_crmax = 0.0d0
      integer :: update_map_cj = 0, update_map_cic = 1

      ! Newton-residual self-test scratch (EXHALE_NEWTON_TEST hook)
      real*8, allocatable :: Yvec(:), Fvec(:)
      real*8, dimension(:,:), allocatable :: f_sp_test
      ! Residual-determinism self-test scratch (EXHALE_RESID_DETERMINISM hook):
      ! F(Y) must not depend on which states were evaluated before it.
      real*8, allocatable :: Fa(:), Fb(:), Fc(:), Ytry1(:), Ytry2(:)
      real*8, allocatable :: Ytry3(:), Jvd(:), vdir(:), Ddet(:), Drdet(:)
      real*8, dimension(:,:), allocatable :: f_sp_w
      integer :: nbitdiff_b, nbitdiff_c, nvj_det, nbitdiff_ctrl
      real*8  :: det_rs
      ! The replay's distance in each row class, and the cell and the slot
      ! that carry it: three numbers say where a residual moved, one does
      ! not.
      real*8  :: det_cl_ctrl(2), det_cl_b(2), det_cl_c(2)
      integer :: det_jc_ctrl(2), det_jc_b(2), det_jc_c(2)
      integer :: det_kc_ctrl(2), det_kc_b(2), det_kc_c(2)
      integer :: icl
      logical :: jv_ok_det
      character(len=16) :: det_clname
      ! Banded-Jacobian self-test scratch (EXHALE_JAC_TEST hook)
      real*8, allocatable :: abjac(:,:), rdir(:), Jr(:), dFD(:), F0f(:)
      real*8, allocatable :: Dscale(:)
      real*8, dimension(:), allocatable :: heat0, cool0, npart0
      real*8 :: jac_eps, jac_err
      ! --- lightweight phase profiler (gated by env EXHALE_PROFILE=1) ---
      logical :: do_profile = .false.
      logical :: tp_step_pending = .false.
      integer :: jj_ec
      real*8  :: tp_step0, tp_a, tp_ion = 0.0d0, tp_tot = 0.0d0
      ! finer phases of the marching step (EXHALE_PROFILE=1): the three RK
      ! stages together, the carrier transport operator, the semi-implicit
      ! energy update, and everything else by difference.
      real*8 :: tp_hydro = 0.0d0, tp_trans = 0.0d0, tp_energy = 0.0d0, tp_b = 0.0d0
      character(len=8) :: prof_env
      ! Deterministic step cap (env EXHALE_MAXSTEPS=N): stop after N steps and write
      ! output. Used to compare serial vs parallel runs at an identical step.
      integer :: max_steps = 0
      
      ! Integers variables
      integer :: j,k,im
      
      ! Timing variables
      integer :: n_hrs 
      integer :: n_min 
      real*8  :: start, finish 
      real*8  :: exec_time
      real*8  :: n_sec
      real*8  :: dum
      
      ! Momentum variables
      real*8, dimension(:), allocatable :: mom

      ! Row index of the conserved state in the state-change infinity norm
      ! (dtu), which is taken row by row so that a row whose entry state is
      ! exactly zero can be handled where the ratio is formed.
      integer :: krow

      ! Convergence stall detection (ported from ATES_extended)
      real*8  :: du_prev
      integer :: stall_count
      ! Marching stop: compare the numerical face mass-flux spread over
      ! r >= r_flux with march_flux_th (initialized from march_flux_spread_th and
      ! optionally overridden by EXHALE_MARCH_FLUX_TH) and the state change over one
      ! N_resid monitor window. The latter is the maximum over physical
      ! cells of |rho/rho_win-1|, |E/E_win-1|, and
      ! |rho*v-(rho*v)_win|/sqrt(rho*E)_win.
      ! Cell-centered du remains diagnostic and still selects reconstruction
      ! and the Newton handoff. It does not measure the stationary face
      ! balance: a certified wasp_full state has face spread 5.3e-13 but
      ! du 3.6e-3 at 500 cells (1.7e-3 at 1000); see
      ! md/weno3_local_floor_marching_stall_diagnosis_20261009.md and
      ! Update_EXHALE stage 3 section 127. n_settled_windows counts
      ! consecutive low-change windows where spread no longer falls
      ! sufficiently and the direct convergence gate is unmet.
      real*8, allocatable :: u_win(:,:)
      real*8  :: chg_win, march_flux_th
      logical :: monitor_now, win_ready
      integer :: n_settled_windows, jj_win, j_chg_win
      real*8  :: chg_cell
      ! Count a low-change window as stalled only if face-flux spread
      ! fell by no more than flux_fall_min since the previous window.
      ! Without this guard, wasp_full stopped while spread was still falling
      ! 4-5% per 500 steps (Update_EXHALE stage 3 section 127).
      real*8  :: fspread_win_prev
      real*8, parameter :: flux_fall_min = 1.0d-2
      logical :: flux_still_falling

      ! Optional base-cell startup trace (env EXHALE_BASE_CELL_STARTUP=1): dumps the
      ! first few cells (r, n, v, T, heat, cool, dC/dT sign) for the first steps,
      ! to trace IC-startup transients (e.g. warm-Parker base breakdown). Off by
      ! default => zero effect on normal runs.
      logical            :: base_cell_startup_on = .false.
      character(len=64)  :: diag_env

      ! Decoupled outer iteration over the excited-H (H n=2) feedback
      real*8  :: exc_rel

      ! Damped stationary wind-composition alternation. The carrier and
      ! element residuals measure separate balances at the returned state;
      ! comp_residual is their maximum over available halves. The element
      ! map distance measures distance to the relaxation endpoint, which
      ! may exhaust its step budget. The displacement variables measure
      ! accepted changes after damping or movement bounds. comp_omega is
      ! the element under-relaxation factor.
      real*8  :: comp_residual, comp_omega, element_map_distance
      real*8  :: element_residual_returned, element_displacement_pass
      real*8  :: carrier_residual_returned, composition_displacement_pass
      ! The two absolute terms behind each ratio at the cell that carries
      ! it, logged beside the ratio so a movement of the SCALE is visible
      ! and not read as a movement of the balance.
      real*8  :: element_res_abs, element_scale_abs
      real*8  :: carrier_res_abs, carrier_scale_abs
      integer :: element_res_j, element_res_ielem
      ! Whether each half of the measure could be measured at all on this
      ! state.  A missing frozen background, or a value that is not a finite
      ! nonnegative norm, is UNAVAILABLE: the joint progress rule is not
      ! applied to that half and no other quantity is read in its place.
      logical :: carrier_measure_available, element_measure_available
      logical :: comp_measure_available
      ! The wind the element composition relaxes in: the face mass flux of
      ! the accepted state, read from the mass row that state assembled and
      ! handed to the element operator, which has no way of its own to reach
      ! the steady residual.
      real*8, dimension(:), allocatable :: Frho_elem
      ! The element fluxes the marching element step carried, helium and
      ! each trace metal [g cm^-2 s^-1, faces 0:N], the interdiffusion
      ! enthalpy flux they carry [erg cm^-2 s^-1, faces 0:N] and its
      ! divergence in the units of the energy row.
      real*8, dimension(:),   allocatable :: J_he_face, q_id_face, div_q_id
      ! The divergence of the enthalpy flux of the carriers the carrier
      ! step moved (code audit 2026-09-29, F1), energy-row units.
      real*8, dimension(:),   allocatable :: div_q_car
      real*8, dimension(:,:), allocatable :: J_metal_face
      ! The displacement the carrier relaxation kept, the third participant
      ! of the same damped Picard iteration.
      real*8  :: carrier_displacement_pass
      real*8  :: crc_max, crc_vol, crc_leg
      ! The carrier rows and their own physical terms of the last measured
      ! state, so the ratio the progress control reads can be logged with
      ! the two absolute numbers it came from.
      real*8, dimension(:,:), allocatable :: crc_res, crc_terms
      ! Initial fixed-wind carrier movement bound: maximum relative
      ! change of n_tot+n_e in one cell per pass. The initial 1e-2 bound is
      ! 20 times below the measured hot-Uranus handoff limit of 0.2 on the
      ! retired H2-mixing-ratio measure. Successful limited updates may
      ! enlarge it; failed wind solves shrink it. EXHALE_CARRIER_TRUST
      ! overrides this diagnostic bound (Update_EXHALE stage 3 section 163).
      ! The cap of the outer passes is the input key "JFNK max iterations"
      ! (jfnk_max_iter, parameters.f90).
      real*8  :: carrier_trust = 1.0d-2

      integer :: crc_j, crc_ic, cdl_j, cdl_ic
      ! R3: the movement-bound diagnostics reported beside the two cells
      ! already named (the worst displacement and the worst balance).
      real*8  :: ctd_res, ctd_worst
      integer :: ctd_n, ctd_nlim
      type(carrier_module_state) :: cms_hold
      integer :: it_diff, kd, kc
      ! Transport steps the carrier relaxation of the PREVIOUS pass kept:
      ! the progress control distinguishes a carrier that moved and did not
      ! help from a carrier that could not move at all.
      integer :: carrier_steps_last
      ! The uncovered-interval record of the run, read when a relaxation
      ! pass ends on one (carrier_exhausted_record).
      integer :: exh_n, exh_first, exh_last, exh_j, exh_ic
      real*8  :: exh_ratio, exh_phys, exh_full

      ! Admissibility record of the low-Mach contact-mode dissipation: how big
      ! the artificial stress got against the physical momentum flux it was
      ! added to, and how far out its Mach gate stayed open. Only written when
      ! "Low-Mach damping" is on.
      real*8  :: lowmach_ratio, lowmach_r_peak, lowmach_r_gate

      ! Temporal step (global) and cell-by-cell pseudo-time steps
      real*8 :: dt
      real*8, dimension(:), allocatable :: dt_loc

      ! The inner RK-stage positivity retry allows 20 dt halvings, about
      ! a 1e-6 reduction. The outer attempted-step cap is 8; its whole-step
      ! retries are distinct from stage retries and counted separately.
      ! The attempted-step checkpoint retains attempt statistics.
      integer :: n_dt_halve, n_dt_halvings, n_steps_dt_halved
      ! Cells whose internal energy one accepted step took from the adiabat.
      integer :: n_adiabat_cells
      integer, parameter :: n_dt_halve_max = 20

      ! Did the local first-order flux correction restore the admissible set
      ! for the stage it was applied to? False hands the stage to the dt
      ! bisection above.
      logical :: flux_corr_ok
      ! Did this attempt of the step survive every stage? Read at the exit of
      ! retry_step, which reaches the same statement from an accepted step
      ! and from a step abandoned after n_dt_halve_max bisections.
      logical :: step_accepted

      ! ---- THE ATTEMPTED-STEP CONTROLLER ----
      ! as_chk is the checkpoint one outer attempt is taken from and
      ! restored to; as_entry and as_full are the two the step-doubling
      ! estimate needs (the state the step began at, and the result of the
      ! full step held aside while the two halves are taken).
      type(attempted_step_checkpoint) :: as_chk, as_entry, as_full
      type(attempted_step_verdict)    :: as_verd, as_verd_full
      real*8, dimension(:,:), allocatable :: L_hyd, u_err_full, u_hyd
      ! THE FULL-PASS STATE THE COMPARISON IS TAKEN AGAINST, on every row
      ! class of the estimate: the conservative rows, the species
      ! fractions, and the temperature and electron density operation 3
      ! derives from the two. The derived pair is held here rather than
      ! rebuilt from the checkpoint because it is the state the full pass
      ! actually left, which is what the estimate is a statement about.
      real*8, dimension(:,:), allocatable :: f_sp_err_full
      real*8, dimension(:),   allocatable :: T_err_full, ne_err_full
      type(integration_error) :: as_est
      ! THE MACRO-INTERVAL H OF THE ERROR-CONTROL TRANSACTION. Every pass
      ! of the step-doubling comparison covers the SAME interval: the full
      ! pass runs one step of dt_macro and the two half passes one step of
      ! 0.5*dt_macro each, so all three end at t + H. Outside a sampled
      ! macrostep it is the single step's own interval, unchanged by a
      ! retry, and only the adoption boundary reads it.
      real*8, dimension(:), allocatable   :: dtloc_macro
      real*8  :: dt_macro, dt_cfl_now, dt_reduced, dt_last_accepted
      ! The nominal interval of the step (before the starting fraction of
      ! a sampled macrostep and the bound after a refusal), and the
      ! starting fraction an accepted sample predicts, committed only
      ! when that step is adopted.
      real*8  :: dt_nominal_of_step, start_fraction_after_adoption
      logical :: start_fraction_pending
      real*8  :: t_err0, e_err
      ! The carrier substep's own diagnostics, read for the inner
      ! nonlinear error the estimate is judged against.
      integer :: ct_steps, ct_nlim
      real*8  :: ct_resid, ct_worst
      ! The coupled pair's remaining error at each cell, in the two norms
      ! its tolerances are written in.
      real*8, dimension(:), allocatable :: csm_inner_c, csm_inner_T
      real*8  :: csm_inner_fac
      integer :: n_step_retry, i_err, n_err_passes, i_ecl
      ! The nested positivity retry of the Runge-Kutta stages (row 2) spent
      ! its n_dt_halve_max bisections of the hydro dt in the current trial,
      ! which leaves the trial before the adoption boundary.
      logical :: hydro_bisections_exhausted
      ! Retries of the WHOLE macrostep. A rejection inside a sampled
      ! macrostep cannot be repaired by shortening one pass, because the
      ! three passes would then no longer share an endpoint, so it restarts
      ! the transaction from as_entry at a shorter H and this counter, not
      ! n_step_retry, carries the retry budget there.
      integer :: n_macro_retry, n_retry_now
      character(len=20) :: err_pass_name
      ! A refusal raised INSIDE the trial by an operation that knows its own
      ! reason (the coupled source step of rows 7 to 9). Zero means the
      ! trial ran to the adoption boundary.
      integer :: as_trial_reason, as_trial_op
      ! THE RETRY HISTORY OF ONE STEP, printed when the budget is exhausted:
      ! the dt of each attempt and the operation and reason that refused it,
      ! so the exhaustion says how the step was narrowed and whether the same
      ! thing refused it every time.
      real*8  :: as_hist_dt(0:n_step_retry_max)
      integer :: as_hist_reason(0:n_step_retry_max)
      integer :: as_hist_op(0:n_step_retry_max)
      integer :: je_err, ke_err, k_as
      integer :: nro_last, nro_total, nro_sub
      integer :: nex_n, nex_first, nex_last, nex_j, nex_ic
      real*8  :: nex_ratio, nex_phys, nex_full
      character(len=48) :: as_bad_item
      logical :: as_carrier_ok, as_element_ok, dt_bounded_by_rejection
      ! Element steps refused inside the initialization march (the
      ! composition is a numerical iterate there and the march goes on
      ! from the entry composition the step restored): counted for the
      ! final report, so a refusal never passes silently in either mode.
      integer :: n_element_refused_init = 0
      integer :: as_carrier_status
      ! The outcome of the element operation of the attempt
      ! (element_step_* codes of binary_element_diffusion).
      integer :: as_element_status
      ! The ledger family in force around a stationary solve, which is
      ! continuation and writes to the initialization family.
      integer :: ledger_family_held
      ! EXHALE_STEP_CLOCK=1: one line per step naming the accepted global dt
      ! and the clock after it, so that the elapsed time a run reports can be
      ! checked against the sum of the steps it took.
      logical :: trace_step_clock = .false.

      ! Value of n_faces_flux_positivity_limited when the current attempt at
      ! the step began. The repairs of an attempt that the dt bisection
      ! discards are not part of the trajectory, so only the difference taken
      ! at the acceptance point of the step is added to
      ! n_faces_flux_positivity_limited_accepted.
      integer :: n_faces_positivity_at_attempt

      ! Mdot value, and the dimensional mass flux 4 pi rho v r^2 [g/s] it is
      ! the logarithm of; the logical records whether that flux is an outflow
      ! at the cell it is read from.
      real*8 :: Mdot, Mdot_cgs
      logical :: outflow_at_mdot_cell
      
      ! Vectors of thermodynamical variables
      real*8, dimension(:), allocatable :: rho,v,E,p,T,cs
      real*8, dimension(:), allocatable :: heat,cool
      real*8, dimension(:), allocatable :: eta
      real*8, dimension(:), allocatable :: nhi,nhii
      real*8, dimension(:), allocatable :: nhei,nheii,nheiii
      real*8, dimension(:), allocatable :: nheiTR
      ! Metal ion densities, 2D: column i = ion i of the species_table
      real*8, dimension(:,:), allocatable :: nm
      real*8, dimension(:), allocatable :: ne,n_tot
      real*8, dimension(:,:), allocatable :: f_sp  ! 1-6: H/He(+HeITR), 7-9: CI/II/III, 10-12: OI/II/III, 13-15: NI/II/III, 16-18: MgI/II/III
       
      ! Conservative and primitive vectors
      real*8, dimension(:,:), allocatable :: u,u1,u2,u_old
      real*8, dimension(:,:), allocatable :: W,WL,WR
          
      ! Flux and source vectors
      real*8, dimension(:,:), allocatable :: dF,S

      ! csm_T_tol and csm_comp_tol bound the accepted pair's distance to
      ! its fixed point; the energy and composition solves have separate
      ! residual tests. With a valid geometric ratio theta, compare
      ! csm_err_safety*|theta/(1-theta)| times the last increment in each
      ! tolerance's norm. Otherwise compare the increment itself.
      ! The composition tolerance is 1e-8 so the returned pair can meet
      ! the stricter certification rows; csm_err_probe measures accepted
      ! states against a tighter fixed-point continuation.
      ! See ../EXHALE_v1.00/md/coupled_source_loop_cost.md sections 7-8.
      real*8,  parameter :: csm_T_tol      = 1.0d-8
      real*8,  parameter :: csm_comp_tol   = 1.0d-8
      ! csm_max limits coupled composition-temperature passes; exhaustion is
      ! reported, never clamped into an accepted state. Each pass builds the
      ! attenuated field from its entry composition. The slowest coupled
      ! mode sets the count; changing a subordinate mode does not remove it.
      ! The fixed point is unchanged because entry and returned composition
      ! coincide there. Three passes estimate both the remaining error and
      ! the guarded extrapolated iterate (csm_extrap_on, default off).
      ! See ../EXHALE_v1.00/md/coupled_source_loop_cost.md sections 2-8.
      integer, parameter :: csm_max_pass   = 20
      real*8, dimension(:), allocatable :: u_th_old_csm, u_form_csm,       &
                                           u_form_old_csm, du_form_csm,    &
                                           T_csm_prev, rho_rec_csm
      real*8, dimension(:,:), allocatable :: f_sp_csm
      ! The last pass's movement of each cell separately: the relative move
      ! of its temperature and the largest absolute move of any of its
      ! species fractions. The exit test compares an estimated remaining
      ! error when the geometric guards accept it, and otherwise compares
      ! these increments with the two tolerances. The cell values also
      ! identify where the pair is still moving.
      real*8, dimension(:), allocatable :: csm_dT_cell, csm_dc_cell
      ! Which cells were at rest after the PREVIOUS pass. A cell-local skip
      ! of the next pass would be exactly the statement that these stay at
      ! rest, so the number of them that move again -- the wake-ups below --
      ! is what says whether such a skip returns the same fixed point.
      logical, dimension(:), allocatable :: csm_at_rest
      integer :: i_csm, csm_passes, csm_energy_status
      ! Verdict of the Crank-Nicolson transport stage of the attempt
      ! (viscous_conduction, CONDUCTION_*).
      integer :: cond_stage_status
      character(len=72) :: cond_reason_text
      integer :: csm_n_moving, csm_n_woke
      logical :: csm_ok
      real*8  :: csm_dT, csm_dcomp, csm_mass_resid, csm_uform_frac
      real*8  :: csm_uform_frac_run = 0.0d0
      logical :: csm_debug = .false.
      character(len=32) :: csm_dbg_env
      ! Run-level records of the coupled step. All three are attempt
      ! statistics (class 2): they count what the solver did, not
      ! what the adopted state is, and a rejected trial keeps its entry.
      integer :: n_csm_passes_total = 0, n_csm_passes_worst = 0
      integer :: n_csm_worst_step = 0, n_csm_iter_cap = 0
      ! How many times the coupled loop was ENTERED. It is not the number of
      ! adopted steps: a step that is probed by the step-doubling estimate
      ! enters it for the full step and for each half, and a refused attempt
      ! keeps its entry. The mean below is per entry, so it is a statistic
      ! of the same population as the worst, and cannot exceed it.
      integer :: n_csm_calls = 0
      real*8  :: csm_mass_resid_run = 0.0d0
      integer :: csm_mass_resid_step = 0

      ! For a geometric pass sequence, the remaining pair error is
      !   x_inf - x_k = [theta/(1-theta)] d_k,
      ! theta = <d_k,d_(k-1)>/<d_(k-1),d_(k-1)> for the whole increment
      ! vector (one scalar for temperature, one for composition).
      ! coupled_pair_geometric_error_estimate supplies this model to the
      ! stopping test and to guarded limit extrapolation (default off).
      ! Its L2 ratio predicts a max-norm error only approximately; the
      ! measured safety factor csm_err_safety accounts for that mismatch.
      ! Pass 1 contains the split excursion, so the first estimate uses
      ! passes 2 and 3 (csm_geom_first_pass). Without an estimate the
      ! stopping test uses the last increment.
      ! See ../EXHALE_v1.00/md/coupled_source_loop_cost.md sections 5-8.
      integer :: csm_geom_first_pass = 3
      ! An estimate is taken only where the two increments are a decaying
      ! single mode, and these say what that means.  |theta| must be
      ! nonzero and below the bound, which caps the amplification at
      ! |theta/(1-theta)| <= 4 (and, for the negative theta this loop
      ! actually has, at 0.44); the increment must have shrunk; and the
      ! geometric model must account for the increment to within
      ! csm_geom_model_tol in relative terms,
      !     || d_k - theta d_{k-1} || <= csm_geom_model_tol || d_k || ,
      ! which for a Rayleigh-quotient theta is exactly |sin| of the angle
      ! between the two increments, so the tolerance IS an alignment
      ! tolerance: 0.5 admits an alignment of |cos| >= 0.87.  A scalar
      ! ratio taken component by component cannot be asked this question at
      ! all, which is why the earlier attempt had no way to see that its
      ! ratio was not the sequence's.
      real*8 :: csm_geom_theta_max = 0.8d0
      real*8 :: csm_geom_model_tol = 0.5d0
      ! The ratio theta uses the L2 dominant mode, while the pair tests
      ! use maxima over cells and species. csm_err_safety = 3 accounts for
      ! the measured mismatch: the unfactored estimate admitted states
      ! beyond csm_comp_tol. See ../EXHALE_v1.00/md/coupled_source_loop_cost.md
      ! section 7 (COST7).
      real*8 :: csm_err_safety = 3.0d0
      ! DIAGNOSTIC HOOK, default off: one line for each pass sequence the
      ! estimate is measured from and one for each candidate taken.
      logical :: csm_geom_debug = .false.
      ! The pair's increments in the stopping test's own norms, this pass
      ! and the previous one, over the cells the test is taken over (1:N);
      ! the ghost cells are iterates too, but they gate nothing and are
      ! left on the plain sequence.  csm_geom_seq_broken says that the
      ! present increment does not continue the sequence the previous one
      ! belongs to, which happens only where the extrapolation has moved
      ! the pair or undone such a move.
      real*8, dimension(:),   allocatable :: csm_geom_eT, csm_geom_eT_prev
      real*8, dimension(:,:), allocatable :: csm_geom_ec, csm_geom_ec_prev
      logical :: csm_geom_have_prev, csm_geom_seq_broken
      real*8  :: csm_geom_theta_T, csm_geom_theta_c
      ! WHAT THE STOPPING TEST IS TAKEN ON: the error the pair still
      ! carries in each of the two norms -- the estimate above where the
      ! sequence gives one, and the last increment where it does not.
      ! csm_err_ok says which of the two, and the run reports how many
      ! exits were taken on each.
      logical :: csm_err_ok
      real*8  :: csm_err_T, csm_err_c
      integer :: n_csm_exit_est = 0, n_csm_exit_incr = 0
      logical :: csm_stop
      ! The pass budget of the loop as it runs.  It is csm_max_pass except
      ! under the probe below, whose passes are diagnostic and must not
      ! spend the budget the trajectory's own passes are counted against.
      integer :: csm_pass_cap
      !
      ! WHAT THE ACCEPTED STATE IS ACTUALLY WORTH, MEASURED AND NOT
      ! MODELED.  With the probe on, the pass that met the stopping test
      ! is not the last: the state it accepted is held aside, the same
      ! sequence is run on until its increment is below csm_probe_tol --
      ! four decades below the tolerance, so the state it reaches carries
      ! an error of order 1e-13 and IS the fixed point at this precision --
      ! and the max-norm distance between the two is recorded in each of
      ! the two norms of the test.  The loop then restores the state the
      ! accepted pass STARTED from and takes that pass again, which
      ! rebuilds everything the accepted pass wrote (the pair (T, f_sp) is
      ! the whole iterate of this loop), so a probe run walks the same
      ! trajectory as a run without it and the identity is asserted by the
      ! suite.  The probe is a diagnostic and default off: it costs the
      ! probe passes and one replay pass on every step.
      logical :: csm_err_probe = .false.
      real*8,  parameter :: csm_probe_tol      = 1.0d-12
      integer, parameter :: csm_probe_pass_cap = 60
      logical :: csm_probe_active, csm_probe_replay
      integer :: csm_probe_pass_accepted
      real*8, dimension(:),   allocatable :: csm_probe_T_acc,             &
                                             csm_probe_T_entry
      real*8, dimension(:,:), allocatable :: csm_probe_f_acc,             &
                                             csm_probe_f_entry
      integer :: n_csm_probe = 0, n_csm_probe_stall = 0
      integer :: n_csm_probe_over_T = 0, n_csm_probe_over_c = 0
      real*8  :: csm_probe_worst_T = 0.0d0, csm_probe_worst_c = 0.0d0

      ! Guarded geometric extrapolation proposes the sequence limit as
      ! the next iterate; it never replaces the pair acceptance test.
      ! It is off by default because the error-based stopping test already
      ! removes nearly all passes it would save.
      ! See ../EXHALE_v1.00/md/coupled_source_loop_cost.md section 8.
      logical :: csm_extrap_on    = .false.
      ! How many candidates one step may take. One, because a second is
      ! unreachable in practice and the measurement says so: an accepted
      ! candidate is met by the stopping test on the very next pass in 283
      ! of 300 steps, and a candidate that falls short of the pass it
      ! replaced blocks the step, so raising the budget to three leaves
      ! mol_base_handoff at 300 steps on exactly the same ledger and the
      ! same 6.09 passes. The budget is kept as a number rather than
      ! removed because it is what makes that statement checkable.
      integer :: csm_extrap_max   = 1
      ! MEASUREMENT HOOK, default off: undo a candidate whenever its own
      ! next pass did not beat the pass it replaced, instead of undoing it
      ! only where that pass made no progress at all.  The two rules are
      ! measured against each other at csm_x_reach.
      logical :: csm_extrap_strict = .false.
      ! Extrapolate only when the modeled error is within
      ! csm_x_reach times the stopping tolerance; early passes still
      ! contain modes the single Rayleigh ratio does not describe.
      ! At pass 3 on mol_base_handoff the candidate left 0.12 of that
      ! pass's composition increment, versus 0.055 for a plain pass.
      ! See ../EXHALE_v1.00/md/coupled_source_loop_cost.md section 6.
      real*8 :: csm_x_reach = 2.0d0
      ! The candidate is made ADMISSIBLE by construction and not by test:
      ! every constraint on it (each species fraction in [0,1], the He 2^3S
      ! sub-population no larger than the He I population that contains it,
      ! the temperature inside the bracket the energy solve uses) is linear
      ! in the step, so the largest admissible multiple of the step is a
      ! ratio test, as a limited advection step takes one.  csm_x_backoff
      ! keeps the candidate strictly inside; a candidate that has to be
      ! damped below csm_x_damp_min is not the mode's step and is dropped.
      real*8, parameter :: csm_x_backoff  = 0.95d0
      real*8, parameter :: csm_x_damp_min = 0.1d0
      ! The unextrapolated iterate, held so that a candidate whose pass
      ! turns out worse than the pass it replaced can be undone exactly.
      ! The pair (T, f_sp) IS the whole iterate of this loop: the energy
      ! solve rewrites u(3,:) and W(3,:) in full from its own temperature
      ! and from the loop-entry anchor u_th_old_csm, so nothing else is
      ! carried from one pass to the next.
      real*8, dimension(:),   allocatable :: csm_x_T_save
      real*8, dimension(:,:), allocatable :: csm_x_f_save
      logical :: csm_x_pending, csm_x_blocked
      integer :: csm_x_used
      real*8  :: csm_x_pred_dT, csm_x_pred_dc
      real*8  :: csm_x_at_dT, csm_x_at_dc
      real*8  :: csm_x_damp
      ! Run-level ledger of the extrapolation.  Attempt statistics of the
      ! same class as the pass counters above: they count what the solver
      ! did, and a refused attempt keeps its entry.  An attempt is a pass
      ! that had an estimate and an unspent budget; the guard count is what
      ! the reach guard and the ratio test then refused.  The two "worst"
      ! entries are the admissibility assertion -- both are identically
      ! zero if the ratio test is correct, and a nonzero value is the
      ! statement that an inadmissible state was handed to the next pass.
      integer :: n_csm_x_attempt = 0, n_csm_x_guard   = 0
      integer :: n_csm_x_applied = 0, n_csm_x_refused = 0
      integer :: n_csm_x_kept    = 0, n_csm_x_exit    = 0
      integer :: n_csm_x_slack   = 0
      real*8  :: csm_x_worst_fneg = 0.0d0, csm_x_worst_T_out = 0.0d0
      real*8  :: csm_x_damp_min_seen = 1.0d0
      character(len=32) :: csm_x_env
      
      
      ! A retired environment variable stops the run before anything is
      ! created or probed (refuse_retired_outer_pass_variable).
      call refuse_retired_outer_pass_variable
      ! Read planetary parameters from file
      call configure_run_paths
      call input_read
      physical_trajectory = run_mode .eq. run_mode_phys .and. &
                            restart_intent .eq. restart_intent_trajectory
      if (physical_trajectory .and. use_newton_solver) &
         error stop 'physical trajectory requires Solver off; use a steady route for Newton'
      call regional_read(trim(inp_file))
      if(regional_enabled) then
         if(run_mode.ne.run_mode_phys.or.use_local_dt.or.thereis_mol.or. &
            use_newton_solver.or.do_only_pp.or.restart_intent.eq.restart_intent_stationary) &
            error stop 'regional convergence requires atomic global physical marching, without a stationary restart'
      endif

      ! Optional parse-dump mode (env EXHALE_PARSE_DUMP=1): write every variable
      ! input_read derived from input.inp (and any base.inp override) to
      ! parse_dump.txt and stop cleanly, BEFORE any grid/IC/init or output work,
      ! and before EXHALE_setup.out is opened: the corpus runs the binary in
      ! the directories of live cases, and an open here would truncate the
      ! setup report stored beside the case's results. write_parse_dump reads
      ! only what input_read set.
      ! Feeds the parser-refactor regression corpus
      ! (backup/regression/run_parse_corpus.sh). Env unset => run unchanged.
      call get_environment_variable('EXHALE_PARSE_DUMP', diag_env)
      if (trim(diag_env) .eq. '1') then
         call write_parse_dump
         write(*,*) '(EXHALE_main) EXHALE_PARSE_DUMP=1: parse dump written, stopping.'
         stop
      endif

      ! Open the setup report only once the input has been accepted:
      ! input_read refuses a configuration with error stop, and an open
      ! placed before it truncated whatever EXHALE_setup.out a previous run
      ! in the same directory had left, so a refused run erased the last
      ! accepted run's report. input_read writes nothing
      ! to this unit, so nothing is lost by opening it here.
      open(unit = outfile, file = trim(output_dir)//'EXHALE_setup.out')

      ! The number of computational cells N is now final ("Grid cells:" in
      ! input.inp, 500 without the key). input_read has already allocated the
      ! grid-sized arrays of global_parameters; allocate the ones owned by the
      ! radiation modules and the state vectors of this program, all with the
      ! ghost-padded bounds 1-Ng:N+Ng. They start at zero, as they did when
      ! they were sized at compile time and lived in static storage.
      call lya_rt_allocate_arrays
      call excited_H_allocate_arrays
      call ioniz_eq_allocate_arrays
      ! Read before the state vectors are sized: the diagnostic allocates
      ! its own snapshots inside allocate_state_vectors.
      ! EXHALE_UPDATE_MAP: Requests a sequence of measured production steps from one state, restoring
      ! that state between them. Unset skips the diagnostic.
      call get_environment_variable('EXHALE_UPDATE_MAP', diag_env)
      if (len_trim(diag_env) .gt. 0) call parse_update_map_request(diag_env)

      call allocate_state_vectors

      ! Build the H2, H2O and CO infrared emission/absorption tables for this
      ! run's radiating temperature. Once, here: the cell sweep that reads them
      ! runs under OpenMP, so they must be finished before it starts.
      if (mol_ir_bands) call molecular_infrared_init(T0)

      ! Build the H + H <-> H2 equilibrium-constant table that R12 (thermal
      ! dissociation of H2, obtained by detailed balance of the R15
      ! recombination) reads. Here, and unconditionally: it depends on
      ! nothing this run supplies, and the cell sweep that reads it runs
      ! under OpenMP, so it must be finished before the first parallel
      ! region opens.
      call h2_thermochemistry_init

      ! Tabulate the capture coefficients built from quadratures (the Milne
      ! ground captures of H I, He I, He II and the direct capture into
      ! n = 2 of He II), which the rate and cooling functions read in every
      ! cell sweep; after input_read, because the He I cross section
      ! follows "ATES photoionization rate", and before the first parallel
      ! region.
      call capture_coefficient_tables_init

      ! analytic lower column (opt-in "Lower column: <R_1bar in R_J>"):
      ! integrate the isothermal-Teq hypsometric column (Koskinen+2022) from
      ! the 1-bar radius to the 1-ubar base and report the derived base radius
      ! (chem-equilibrium mu + fully-atomic bracket), the base H2/H/He mix and
      ! mu, next to the input "Planet radius".  Report only; no override.
      if (lower_col_r1bar .gt. 0.0d0) then
         block
            real*8 :: lc_rb, lc_q2, lc_qh, lc_qhe, lc_mu, lc_rba
            call lower_column_solve(Mp, lower_col_r1bar*RJ, T0, HeH,      &
                                    1.0d0, 1.0d-6,                        &
                                    lc_rb, lc_q2, lc_qh, lc_qhe, lc_mu,   &
                                    lc_rba)
            write(*,'(a)') ' (lower_column) analytic lower colum'//&
                           'n (Koskinen+2022, isothermal Teq):'
            write(*,'(a,f8.4,a,f8.4,a)') '   r(1 ubar) = ', lc_rb/RJ,     &
               ' R_J (chem. eq.)  /  ', lc_rba/RJ, ' R_J (atomic bracket)'
            write(*,'(a,f8.4,a)') '   input "Planet radius"     = ',      &
               R0/RJ, ' R_J  (should lie in the bracket above)'
            write(*,'(a,f6.3,a,f6.3,a,f6.3,a,f6.3)')                      &
               '   base q_H2 =', lc_q2, '   q_H =', lc_qh,                &
               '   q_He =', lc_qhe, '   mu =', lc_mu
            if (lc_q2 .gt. 0.3d0) write(*,'(a)') '   NOTE: chem.-equil'// &
               'ibrium base is strongly molecular; if the planet is '//   &
               'genuinely cool, molecular physics is required '//  &
               '(for Teq~1000-2000 K hot Jupiters photochemistry '//      &
               'dissociates H2 -- see docs/lower_atmosphere_coupling).'
         end block
      endif


      ! Is this run a molecular-seed conversion (EXHALE_MOLECULAR_SEED)?
      ! Asked before the state is read, because the answer says which pair
      ! of files the loader opens.
      call molecular_seed_configure()

      ! Initialize simulations
      call init(W,u,f_sp)
      ! "Wind start radius [R_p]" against the grid init has just built.
      call certification_check_wind_start_radius()
      ! The identity of this run, which names the generations of its pass
      ! state (publish_pass_state_generation, write_output.f90).
      call establish_run_identity()

      ! The molecular seed: convert the atomic state the loader just read,
      ! write it under the names a restart reads, and stop. No time step is
      ! taken and no chemistry is solved, so the product is an
      ! initialization file and its header says so.
      if (molecular_seed_on()) then
         call set_state_certified(.false., 'molecular_seed')
         call molecular_seed_from_atomic_state(W, f_sp, T)
         rho = W(1,:)
         v   = W(2,:)
         p   = W(3,:)
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,      &
                                    nheiii,nheiTR,nm,ne,n_tot)
         ! The molecular output columns come from the arrays the
         ! equilibrium sweep fills, and no sweep has run: without this the
         ! seed would report its own molecular state as atomic.
         call molecular_carrier_densities_from_state(rho,f_sp)
         heat = 0.0d0; cool = 0.0d0; eta = 0.0d0
         call write_output(rho,v,p,T,heat,cool,eta,                    &
                           nhi,nhii,nhei,nheii,nheiii,nheiTR,nm,'eq')
         write(*,*) '(EXHALE_main) molecular seed written to'//         &
                    ' '//trim(output_dir)//'Hydro_ioniz_IC.txt and'//                  &
                    ' '//trim(output_dir)//'Ion_species_IC.txt; stopping.'
         stop
      endif

      ! Optional IC-dump hook (env EXHALE_DUMP_IC=1): write the state exactly
      ! as initialized/loaded and stop. Lets the restart round-trip test
      ! inspect what load_IC restored BEFORE the first ionization-
      ! equilibrium solve re-equilibrates the species fractions.
      call get_environment_variable('EXHALE_DUMP_IC', diag_env)
      if (trim(diag_env) .eq. '1') then
         ! The coupling state the file carries is part of what the restart
         ! restored, and the rule that adopts it (the sec_ion_active
         ! assignment further down) has not run at this point -- so without
         ! these two lines the dump writes sec_ion=F sec_ion_step=-1 over a
         ! file that stated T, and a round-trip test reads that as the
         ! restart having lost the coupling. Same rule, stated once each.
         if (do_load_IC .and. ic_coupling_present) then
            sec_ion_active = (use_sec_ion .and. (sec_ion_immediate         &
                              .or. do_only_pp .or. ic_sec_ion_active))
            if (sec_ion_active) sec_ion_armed_step = ic_sec_ion_armed_step
         endif
         ! THE STATIONARY CLAIM TRAVELS WITH THE STATE IT IS ABOUT. This run
         ! writes the loaded state back without measuring it, so the pair it
         ! writes is the pair the files stated (ic_certified, ic_cert_reason)
         ! and not a verdict of this executable, which made none. A run that
         ! DOES measure the state overwrites both fields with what it found
         ! (certification_evaluate -> set_state_certified), so no success
         ! token outlives the state or the model it was made under.
         if (do_load_IC) call set_state_certified(ic_certified,           &
                                  ic_cert_reason, ic_cert_wind_r)
         ! The ghost rows of W are still load_IC's placeholders (cell 1's
         ! state): Apply_BC writes the ghosts of the conserved array only.
         ! The boundary state it derived is the primitive array it held.
         if (allocated(bc_W_hold)) then
            W(:,1-Ng:0)   = bc_W_hold(:,1-Ng:0)
            W(:,N+1:N+Ng) = bc_W_hold(:,N+1:N+Ng)
         endif
         rho = W(1,:)
         v   = W(2,:)
         p   = W(3,:)
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,      &
                                    nheiii,nheiTR,nm,ne,n_tot)
         call comp_T_from_p(p,n_tot,ne,T)
         ! The molecular and carrier output columns come from the arrays the
         ! equilibrium sweep fills, and no sweep has run yet: without this
         ! the dump reports a molecular restart as atomic.
         call molecular_carrier_densities_from_state(rho,f_sp)
         heat = 0.0d0; cool = 0.0d0; eta = 0.0d0
         call write_output(rho,v,p,T,heat,cool,eta,                    &
                           nhi,nhii,nhei,nheii,nheiii,nheiTR,nm,'eq',  &
                           conserved_u=u, conserved_f=f_sp)
         write(*,*) '(EXHALE_main) EXHALE_DUMP_IC=1: IC state written, stopping.'
         stop
      endif

      ! Optional steady-residual diagnostic (env EXHALE_RESIDUAL=1): evaluate
      ! the finite-volume steady residual R = -d(u)/dt of the loaded state and
      ! stop. The hydrodynamic and heating-cooling terms are supplemented
      ! by enabled viscous, conductive, and relative-transport enthalpy
      ! terms; at a true steady state R = 0, INDEPENDENT of how the run was
      ! stopped (du/dtu/stall). Reported as the max relative residual rate
      ! max_j [ |R(j,k)| / max(scale(k,j),1e-300) ] over physical cells,
      ! wind and below-escape layer normed separately and combined by the
      ! larger of the two (residual_norms). Used to rank candidate
      ! "converged" states (premature-dip vs true steady).
      ! Evaluated in WENO3 (the production scheme the states converged under).
      ! EXHALE_RELOAD_EQ: Set to 0 to skip equilibration on reload. Unset equilibrates; this changes the
      ! evaluated restart state.
      call get_environment_variable('EXHALE_RELOAD_EQ', diag_env)
      if (trim(diag_env) .eq. '0') reload_equilibrate = .false.
      call get_environment_variable('EXHALE_RESIDUAL', diag_env)
      if (trim(diag_env) .eq. '1') then
         call select_stationary_reconstruction
         sec_ion_active = use_sec_ion   ! bypass mode skips the time loop
         if (sec_ion_active) sec_ion_armed_step = 0
         ! Same treatment the marching path gets: a state read from a file is
         ! put on its own equilibrium composition before it is measured, so
         ! that the residual reported for a reloaded state is the residual of
         ! that state and not of the composition the file happened to carry.
         if ((do_load_IC .or. ic_mode .eq. 4) .and. reload_equilibrate)     &
            call equilibrate_loaded_composition
         ! Apply_BC first so the residual depends only on the interior state
         ! (ghosts set by BC), matching the Newton residual F(Y) definition.
         ! THE COMPOSITION THE BOUNDARY AND THE PRESSURE MAP READ IS THIS
         ! STATE'S: f_sp has not moved since the last get_species_densities
         ! on either path that reaches here. init ends with that call, and
         ! equilibrate_loaded_composition, the only thing between it and
         ! this block that touches f_sp, ends with it too. Where a state is
         ! INSTALLED without such a call, the composition has to be
         ! refreshed before U_to_W, whose energy-to-pressure map reads the
         ! caloric arrays.
         call Apply_BC(u)
         call U_to_W(u,W)
         rho = W(1,:);  v = W(2,:);  p = W(3,:)
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,      &
                                    nheiii,nheiTR,nm,ne,n_tot)
         call comp_T_from_p(p,n_tot,ne,T)
         if (use_excited_H) call excited_H_update(T,rho,f_sp,v,exc_rel)
         call ioniz_eq(T,rho,f_sp,heat,cool,eta,last_sweep)
         ! A REFUSED MASS PROJECTION LEAVES NO STATE TO MEASURE: the
         ! composition does not weigh the density, so no row assembled on
         ! it is the residual of a state.  The diagnostic is refused.
         if (last_sweep%n_projection_refused .gt. 0) then
            call report_refused_mass_projection('the EXHALE_RESIDUAL'//    &
                 ' diagnostic', last_sweep)
            write(*,'(A)') ' (EXHALE_main) EXHALE_RESIDUAL=1: the'//       &
                 ' evaluation is REFUSED; no residual is reported.'
            error stop 1
         endif
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,      &
                                    nheiii,nheiTR,nm,ne,n_tot)
         ! ONE COMPOSITION, ONE BOUNDARY, ONE RESIDUAL: the boundary derived
         ! again from the composition this residual is assembled with. The
         ! statement is at the evaluate route's assembly
         ! (stationary_state_of_the_loaded_restart).
         call Apply_BC(u)
         ! The boundary rewrote the ghost density: the particle counts and
         ! the caloric mixture the residual reads are formed at it.
         rho = u(1,:)
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,      &
                                    nheiii,nheiTR,nm,ne,n_tot)
         call report_base_face_state_consistency(                       &
              'EXHALE_RESIDUAL_at_assemble_residual', u)
         call assemble_residual(u, n_tot + ne, f_sp, heat, cool, Rres)
         call residual_norms(Rres, u, resid_c)
         ! cell-by-cell residual profile (localize the momentum imbalance)
         block
           integer :: jj, uu
           ! THE FACE MASS FLUX THE SCHEME ACTUALLY TRANSPORTS, beside the
           ! cell-centred product it is so often confused with.  At a base
           ! carrying a collocated odd-even velocity mode the two differ by
           ! two orders of magnitude AND IN SIGN (it had to be
           ! reconstructed by integrating the mass row downward; it is
           ! stored, so it is written here instead).
           ! Columns 8 and 9 are the lower and upper faces of cell jj,
           ! F_rho r^2 in code units, the quantity a stationary wind holds
           ! constant.
           real*8, dimension(1-Ng:N+Ng) :: Frho_diag
           call face_mass_flux_of_state(W(1,:), Frho_diag)
           open(newunit=uu, file=trim(output_dir)//'residual_profile.txt',           &
                status='replace', action='write')
           write(uu,'(A)') '# r[Rp]  n[cm-3]  v[cm/s]  T[K]  '//           &
                'R_mass  R_mom  R_energy  Phi_lo  Phi_hi'
           do jj = 1, N
              write(uu,'(1X,9(ES16.8,1X))') r(jj), W(1,jj)*n0, W(2,jj)*v0, &
                   T(jj)*T0, Rres(1,jj), Rres(2,jj), Rres(3,jj),           &
                   Frho_diag(jj-1)*r_edg(jj-1)*r_edg(jj-1),                &
                   Frho_diag(jj)*r_edg(jj)*r_edg(jj)
           end do
           close(uu)
           write(*,'(A)') ' (EXHALE_main) wrote '//trim(output_dir)//'residual_profile.txt'
         end block
         call report_base_face_state('as the EXHALE_RESIDUAL diagnostic'//&
              ' left it')
         write(*,'(A)') ' (EXHALE_main) EXHALE_RESIDUAL=1 steady residual ||R||:'
         write(*,'(A)') '   component   max over cells of |R|/scale  [1/t_s]'
         do k = 1,3
            write(*,'(A,I2,4X,ES16.6)') '   k=', k, resid_c(k)
         enddo
         write(*,'(A,ES12.4)') '   ||R|| = max_k : ', maxval(resid_c)
         call write_residual_breakdown(Rres, u, heat, cool,                &
                                       'EXHALE_RESIDUAL diagnostic')
         ! This diagnostic stops before the setup report and the resolved-
         ! configuration record further down, so it writes them here, as
         ! the direct steady route does before its own stop: without them a
         ! residual measured this way cannot be tied to the configuration it
         ! was measured under (EXHALE_setup.out was left empty and
         ! EXHALE_resolved.out absent).
         call write_setup_report
         call write_resolved_config
         write(*,*) '(EXHALE_main) EXHALE_RESIDUAL=1: residual reported, stopping.'
         stop
      endif

      ! EXHALE_NEWTON_TEST=1 compares the solver F(Y) with the diagnostic
      ! residual and tests pack/unpack.
      ! EXHALE_RESID_DETERMINISM=1 reevaluates the same complete state and
      ! seed around discarded hydrodynamic, species, trust-region, and
      ! Jacobian-vector trials, using one output workspace. Matching bits
      ! require a residual independent of prior evaluations. Separate seed
      ! and output arguments prevent accidental reuse of the previous
      ! composition (Update_EXHALE_stage1.pdf section 146.3).
      ! Species rows are registered before replay so the test covers the
      ! configured stationary system. This pre-marching diagnostic does not
      ! exercise a rejected macrostep, which requires an in-loop hook.
      call get_environment_variable('EXHALE_RESID_DETERMINISM', diag_env)
      if (trim(diag_env) .eq. '1') then
         call select_stationary_reconstruction
         sec_ion_active = use_sec_ion
         if (sec_ion_active) sec_ion_armed_step = 0
         call set_transported_species_rows(carrier_in_newton)
         call read_species_unknown_space_controls
         allocate(Yvec(neq_newton()), Fa(neq_newton()), Fb(neq_newton()),   &
                  Fc(neq_newton()), Ytry1(neq_newton()), Ytry2(neq_newton()))
         allocate(Ytry3(neq_newton()), Jvd(neq_newton()),                   &
                  vdir(neq_newton()), Ddet(neq_newton()),                   &
                  Drdet(neq_newton()))
         allocate(f_sp_w(1-Ng:N+Ng,n_species))
         call pack_U(u, Yvec)
         call pack_species_rows(u, f_sp, Yvec)
         call freeze_species_unknown_box(Yvec)
         call cell_state_scales(Yvec, Ddet)
         call cell_row_scales(Yvec, Ddet, Drdet, u)
         nvj_det = nvar_jac
         ! Trial states of the size a line search takes: two hydrodynamic,
         ! and one on every species slot, which the hydrodynamic pair does
         ! not reach.
         Ytry1 = Yvec;  Ytry2 = Yvec;  Ytry3 = Yvec
         do j = 1, N
            Ytry1(nvj_det*(j-1)+3) = Ytry1(nvj_det*(j-1)+3)*(1.0d0+1.0d-6)
            Ytry2(nvj_det*(j-1)+2) = Ytry2(nvj_det*(j-1)+2)*(1.0d0+1.0d-4)
            do k = 1, n_species_rows()
               Ytry3(nvj_det*(j-1)+3+k) =                                  &
                    Ytry3(nvj_det*(j-1)+3+k)*(1.0d0+1.0d-5)
            enddo
         enddo
         ! A relative momentum probe can consume all internal energy in
         ! a fast, cold outer cell. Shorten each diagnostic direction to
         ! the gas domain before asking for an iterate residual.
         block
            real*8 :: probe_amplitude
            vdir=Ytry1-Yvec; probe_amplitude=1.0d0
            call gas_admissible_perturbation(Yvec,vdir,probe_amplitude, &
                                             Ytry1,'energy replay trial')
            vdir=Ytry2-Yvec; probe_amplitude=1.0d0
            call gas_admissible_perturbation(Yvec,vdir,probe_amplitude, &
                                             Ytry2,'momentum replay trial')
            if (any(Ytry3 .ne. Yvec)) then
               vdir=Ytry3-Yvec; probe_amplitude=1.0d0
               call gas_admissible_perturbation(Yvec,vdir,probe_amplitude, &
                                                Ytry3,'species replay trial')
            endif
         end block
         ! CONTROL: the same state twice in a row, nothing in between. Any
         ! difference here is state the evaluation leaves behind for itself,
         ! not something a trial injected.
         call newton_residual(Yvec, f_sp, f_sp_w, Fa)
         call newton_residual(Yvec, f_sp, f_sp_w, Fb)
         call replay_distance(Fa, Fb, Drdet, nbitdiff_ctrl, det_cl_ctrl,    &
                              det_jc_ctrl, det_kc_ctrl)
         write(*,'(A,I0,A,I0,A,I0,A,I0)')                                   &
              ' (resid_determinism) system replayed: ', nvj_det,            &
              ' unknowns per cell over ', N, ' cells = ', neq_newton(),     &
              ' entries, of which species rows ', n_species_rows()
         write(*,'(A,I0,A,I0,A,2(ES11.3,I5,I3))')                           &
              ' (resid_determinism) control, F(Y0) twice with nothing'//    &
              ' between: ', nbitdiff_ctrl, ' of ', neq_newton(),            &
              ' entries differ; row-scale max (hydrodynamic, species)'//    &
              ' with cell and slot ',                                       &
              det_cl_ctrl(1), det_jc_ctrl(1), det_kc_ctrl(1),               &
              det_cl_ctrl(2), det_jc_ctrl(2), det_kc_ctrl(2)
         ! One workspace, reused; one seed, named every time.
         call newton_residual(Yvec,  f_sp, f_sp_w, Fa)
         call newton_residual(Ytry1, f_sp, f_sp_w, Fc)
         call newton_residual(Ytry2, f_sp, f_sp_w, Fc)
         call newton_residual(Ytry3, f_sp, f_sp_w, Fc)
         call newton_residual(Yvec,  f_sp, f_sp_w, Fb)
         ! A TRUST-REGION TRIAL: an evaluation whose state the caller throws
         ! away, which is what a point on a dogleg ray is. It puts back the
         ! products it overwrote; the replay below is what says the residual
         ! does not depend on it having happened.
         call eval_residual(Ytry3, f_sp, f_sp_w, Fc, heat0, cool0,          &
                            state_is_discarded=.true.)
         ! A JACOBIAN-VECTOR PROBE with the active bounds held: the direction
         ! is deterministic and scaled by the unknowns' own magnitudes, as
         ! the solve's own probe direction is, so the step is a step in the
         ! state and not in the units of the unknowns.
         do j = 1, neq_newton()
            vdir(j) = sin(0.1d0*dble(j))
         enddo
         vdir = vdir/maxval(abs(vdir))*Ddet
         f_sp_test = f_sp
         call jv_product(Yvec, Fb, f_sp_test, vdir, Jvd, jv_ok_det)
         call newton_residual(Yvec,  f_sp, f_sp_w, Fc)
         call replay_distance(Fa, Fb, Drdet, nbitdiff_b, det_cl_b,          &
                              det_jc_b, det_kc_b)
         call replay_distance(Fa, Fc, Drdet, nbitdiff_c, det_cl_c,          &
                              det_jc_c, det_kc_c)
         write(*,'(A)') ' (resid_determinism) F(Y0) re-evaluated, one'//    &
              ' workspace reused throughout:'
         write(*,'(A,I0,A,I0,A)') '   after three trials: ', nbitdiff_b,    &
              ' of ', neq_newton(), ' entries differ'
         write(*,'(A,I0,A,I0,A,L1)')                                        &
              '   after a discarded trust-region trial and a'//             &
              ' Jacobian-vector probe: ', nbitdiff_c, ' of ',               &
              neq_newton(), ' entries differ; the probe sampled: ',         &
              jv_ok_det
         do icl = 1, 2
            det_clname = 'hydrodynamic'
            if (icl .eq. 2) det_clname = 'species'
            write(*,'(A,A,A,3(ES11.3,I5,I3))') '   ', trim(det_clname),     &
                 ' rows, row-scale distance (control, after trials,'//      &
                 ' after probes) with cell and slot ',                      &
                 det_cl_ctrl(icl), det_jc_ctrl(icl), det_kc_ctrl(icl),      &
                 det_cl_b(icl), det_jc_b(icl), det_kc_b(icl),               &
                 det_cl_c(icl), det_jc_c(icl), det_kc_c(icl)
         enddo
         if (nbitdiff_b .gt. 0 .or. nbitdiff_c .gt. 0) then
            write(*,'(A)') '   cells and rows that moved (first 12):'
            im = 0
            do j = 1, N
               do k = 1, nvj_det
                  if (Fa(nvj_det*(j-1)+k) .ne. Fc(nvj_det*(j-1)+k)) then
                     im = im + 1
                     if (im .le. 12) write(*,'(A,I5,A,F9.5,A,I2,A,ES11.3)') &
                          '     j=', j, ' r=', r(j), ' slot=', k,           &
                          '  |dF|/s = ',                                    &
                          abs(Fa(nvj_det*(j-1)+k)-Fc(nvj_det*(j-1)+k))      &
                          /max(Drdet(nvj_det*(j-1)+k), 1.0d-300)
                  endif
               enddo
            enddo
         endif
         ! THE INVARIANT IS AGAINST THE CONTROL, NOT AGAINST ZERO.  A repeat
         ! evaluation of one state is not bit-exact in every run: the first
         ! evaluation through a run builds tables, and the control above
         ! measures exactly what that costs (cells 1-2, row-scale 1e-12).
         ! What this test exists to catch is a residual that moves because
         ! ANOTHER STATE was evaluated in between, so the trials are judged
         ! against the control and against the acceptance tolerance the
         ! solver actually uses -- not against a bitwise ideal the machine
         ! does not offer.  A floor keeps the comparison meaningful when the
         ! control happens to come out clean.
         det_rs = max(det_cl_ctrl(1), det_cl_ctrl(2), 1.0d-9)
         if (max(det_cl_b(1), det_cl_b(2)) .le. det_rs .and.                &
             max(det_cl_c(1), det_cl_c(2)) .le. det_rs) then
            if (nbitdiff_b .eq. 0 .and. nbitdiff_c .eq. 0) then
               write(*,'(A)') '   VERDICT: the residual is a state'//        &
                    ' function (bitwise identical).'
            else
               write(*,'(A,ES11.3,A)') '   VERDICT: the residual is a'//     &
                    ' state function (within the control, ', det_rs,         &
                    ' in row-scale units).'
            endif
         else
            write(*,'(A)') '   VERDICT: the residual DEPENDS ON HISTORY.'
         endif
         call set_transported_species_rows(.false.)
         write(*,*) '(EXHALE_main) EXHALE_RESID_DETERMINISM=1: stopping.'
         stop
      endif

      ! ---- Does the directional derivative depend on the closure count? ----
      ! (env EXHALE_CLOSURE_PROBE=1, default off and diagnostic only.)
      !
      ! The residual eliminates the composition by sweeps, and the number of
      ! sweeps is not a constant of the operator: eval_residual runs to a
      ! convergence test or, when the caller names n_eq_sweeps_fixed, for
      ! exactly that many passes, and the Newton loop differences its model
      ! about a base point taken at n_eq_sweeps_model, which the solve sets
      ! from the state's own elimination and raises along the run.  Each
      ! count is a different smooth map, so a finite difference resolves the
      ! derivative of the map it samples and not of the map the merit is
      ! read on.  This hook measures the action over a grid of that count
      ! against a grid of the probe arc, on ONE frozen state, with the same
      ! count at both endpoints of every difference, and stops.
      !
      ! It cannot alter a production route: it runs before the marching loop
      ! and ends the run, as the residual hooks above it do, and the count it
      ! imposes is the argument of eval_residual, not a new control.
      !
      ! The stationary reconstruction is installed first, for the reason
      ! EXHALE_RESID_DETERMINISM installs it: the kind-generic assembly
      ! refuses a reconstruction continuation, and the stored states this is
      ! run on carry WENO3.
      !
      ! IT COVERS THE COUPLED CONFIGURATION TOO. The rows are registered
      ! from carrier_in_newton, so with "Coupled carrier solve: True" the
      ! grid is taken on the system that solve carries, the carrier and
      ! the diffused element unknowns included, and two further directions
      ! then exist: one on the species unknowns of the cell whose species
      ! row stands furthest outside its certification, and one named by
      ! EXHALE_CLOSURE_PROBE_DIRECTION as "<kind>,<first cell>,<last
      ! cell>", with kind one of mass, momentum, energy, carrier or
      ! element, which is the direction the coupled-block measurement of
      ! steady_newton builds. That second key is read only from inside this
      ! diagnostic and does nothing without it.
      call get_environment_variable('EXHALE_CLOSURE_PROBE', diag_env)
      if (trim(diag_env) .eq. '1') then
         call select_stationary_reconstruction
         sec_ion_active = use_sec_ion
         if (sec_ion_active) sec_ion_armed_step = 0
         call set_transported_species_rows(carrier_in_newton)
         call read_species_unknown_space_controls
         call jacobian_action_against_closure_count_and_probe_arc(u,   &
                                                                  f_sp)
         call set_transported_species_rows(.false.)
         write(*,*) '(EXHALE_main) EXHALE_CLOSURE_PROBE=1: stopping.'
         stop
      endif

      ! EXHALE_NEWTON_TEST: Set to 1 to enter the stationary Newton test route. Unset skips it; this
      ! route evaluates a different run.
      call get_environment_variable('EXHALE_NEWTON_TEST', diag_env)
      if (trim(diag_env) .eq. '1') then
         call select_stationary_reconstruction
         sec_ion_active = use_sec_ion   ! bypass mode skips the time loop
         if (sec_ion_active) sec_ion_armed_step = 0
         allocate(Yvec(neq_newton()), Fvec(neq_newton()))
         call pack_U(u, Yvec)
         W = 0.0d0                                  ! reuse W as unpack target
         call unpack_U(Yvec, W)
         write(*,'(A,ES12.3)') ' (newton_test) max|unpack(pack(u))-u| (cells 1..N) = ', &
              maxval(abs(W(:,1:N) - u(:,1:N)))
         ! The seed is named and the result goes somewhere else, so no copy
         ! is needed to protect the run's own composition.
         call newton_residual(Yvec, f_sp, f_sp_test, Fvec)
         write(*,'(A)') ' (newton_test) |F|/scale per row, whole column'//  &
              ' (cf. EXHALE_RESIDUAL L-inf):'
         Rres = 0.0d0
         do j = 1,N
            do k = 1,3
               Rres(k,j) = Fvec(3*(j-1)+k)
            enddo
         enddo
         call residual_norms(Rres, u, resid_c)
         do k = 1,3
            write(*,'(A,I2,4X,ES16.6)') '   k=', k, resid_c(k)
         enddo
         block
           ! THE SAME PROFILE THE EXHALE_RESIDUAL ROUTE WRITES, from the
           ! solver's vector F(Y), so that the two routes can be compared
           ! cell by cell and not only in their row maxima
           ! (output/newton_residual_profile.txt carries the columns of
           ! output/residual_profile.txt).
           integer :: jj, uu
           real*8, dimension(1-Ng:N+Ng) :: Frho_diag
           call face_mass_flux_of_state(u(1,:), Frho_diag)
           open(newunit=uu, file=trim(output_dir)//'newton_residual_profile.txt',    &
                status='replace', action='write')
           write(uu,'(A)') '# the T column is 0: this route forms no'//   &
                ' temperature array (F(Y) forms its own internally)'
           write(uu,'(A)') '# r[Rp]  n[cm-3]  v[cm/s]  T[K]  '//           &
                'R_mass  R_mom  R_energy  Phi_lo  Phi_hi'
           do jj = 1, N
              write(uu,'(1X,9(ES16.8,1X))') r(jj), u(1,jj)*n0,             &
                   u(2,jj)/u(1,jj)*v0, T(jj)*T0,                          &
                   Rres(1,jj), Rres(2,jj), Rres(3,jj),                    &
                   Frho_diag(jj-1)*r_edg(jj-1)*r_edg(jj-1),                &
                   Frho_diag(jj)*r_edg(jj)*r_edg(jj)
           end do
           close(uu)
           write(*,'(A)') ' (newton_test) wrote'//                       &
                ' '//trim(output_dir)//'newton_residual_profile.txt'
         end block
         write(*,*) '(EXHALE_main) EXHALE_NEWTON_TEST=1: done, stopping.'
         stop
      endif

      ! EXHALE_LIVE_DERIVATIVE_STEPS: Set to 1 to run live derivative steps during stationary testing.
      ! Unset skips them; diagnostic run only.
      call get_environment_variable('EXHALE_LIVE_DERIVATIVE_STEPS',diag_env)
      if (trim(diag_env).eq.'1') then
         call select_stationary_reconstruction
         sec_ion_active=use_sec_ion
         if (sec_ion_active) sec_ion_armed_step=0
         call set_transported_species_rows(carrier_in_newton)
         call read_species_unknown_space_controls
         call hold_base_contact_direction_from_entry()
         call live_residual_derivatives
         write(*,'(A)') ' EXHALE_LIVE_DERIVATIVE_STEPS=1: done, stopping.'
         stop
      endif

      ! Optional banded-Jacobian self-test (env EXHALE_JAC_TEST=1): verify the
      ! colored-FD banded Jacobian of the frozen residual reproduces a
      ! directional finite difference, J*r ~= (F(Y+eps r)-F(Y))/eps. A wrong
      ! band layout can give an O(1) mismatch. A step-size sweep separates
      ! differencing error from a persistent inconsistency.
      call get_environment_variable('EXHALE_JAC_TEST', diag_env)
      if (trim(diag_env) .eq. '1') then
         call select_stationary_reconstruction
         sec_ion_active = use_sec_ion   ! bypass mode skips the time loop
         if (sec_ion_active) sec_ion_armed_step = 0
         ! THE SYSTEM THIS TEST MEASURES IS THE ONE A SOLVE WOULD CARRY.
         ! The registry is empty until a solve registers it, so without
         ! these two lines the self-test measures the three-unknown system
         ! in every configuration and says nothing about the band the
         ! species rows widen it to.
         call set_transported_species_rows(carrier_in_newton)
         k = neq_newton()
         allocate(Yvec(k), Fvec(k), F0f(k), rdir(k), Jr(k), dFD(k))
         allocate(abjac(2*kl_jac+ku_jac+1, k), Dscale(k))
         ! pack_U fills the three hydrodynamic slots of each cell; the
         ! species slots are the registry's and are filled from the state's
         ! own composition, exactly as the solve fills them.  Without this
         ! line they would be read uninitialized.
         call pack_U(u, Yvec)
         call pack_species_rows(u, f_sp, Yvec)
         f_sp_test = f_sp
         ! F0 + frozen heat/cool at Y, then the banded Jacobian
         call eval_residual(Yvec, f_sp, f_sp_test, Fvec, heat0, cool0, npart0)
         call frozen_residual(Yvec, npart0, f_sp_test, heat0, cool0, F0f)
         call build_banded_jac(Yvec, npart0, f_sp_test, heat0, cool0,     &
                               abjac)
         ! Deterministic probe direction, SCALED BY THE UNKNOWNS' OWN
         ! MAGNITUDES.  Unscaled, max|r| = 1 in code units is a
         ! perturbation many times the state itself wherever the density is
         ! small -- MEASURED on the hot Uranus, rho = 9.5e-09 at cell 449
         ! against a step of 1e-07 -- so the difference quotient there is
         ! not a derivative and the number this prints is set by the
         ! scaling of the unknowns rather than by the band layout. The
         ! solve's own check (EXHALE_SPECIES_JAC_TEST) scales its direction
         ! the same way and for the same reason.
         do j = 1, k
            rdir(j) = sin(0.1d0*dble(j))
         enddo
         rdir = rdir/maxval(abs(rdir))
         call cell_state_scales(Yvec, Dscale)
         rdir = rdir*Dscale
         call band_matvec(abjac, rdir, Jr)
         jac_eps = 1.0d-7
         allocate(Ytry1(k))
         call gas_admissible_perturbation(Yvec,rdir,jac_eps,Ytry1,     &
                                          'frozen Jacobian direction')
         call frozen_residual(Ytry1, npart0, f_sp_test, heat0, cool0, dFD)
         dFD = (dFD - F0f)/jac_eps
         jac_err = maxval(abs(dFD - Jr))/max(maxval(abs(Jr)), 1.0d-30)
         write(*,'(A,ES12.4)') ' (jac_test) max|F_frozen(Y)| = ', maxval(abs(F0f))
         write(*,'(A,ES12.4)') ' (jac_test) ||J*r - dFD||_inf / ||J*r||_inf = ', jac_err
         call write_frozen_derivative_steps(Yvec,rdir,Jr,F0f,npart0, &
                                             f_sp_test,heat0,cool0)
         write(*,*) '(EXHALE_main) EXHALE_JAC_TEST=1: done, stopping.'
         call set_transported_species_rows(.false.)
         stop
      endif

      ! Optional steady-state PTC-Newton solve (env EXHALE_PTC=1): solve
      ! F(Y)=0 directly from the current IC, write the converged profiles,
      ! and stop. Validation of increment (ii)-4 against the marching
      ! reference (WASP-121b ~13.71).
      call get_environment_variable('EXHALE_PTC', diag_env)
      if (physical_trajectory.and.trim(diag_env).eq.'1') &
         error stop 'EXHALE_PTC cannot replace a physical trajectory with a steady solve'
      if (trim(diag_env) .eq. '1' .and. ionization_transport) then
         ! THE SECOND ENTRANCE TO THE STEADY SOLVE, and the one route with
         ! the ionization state carried that is refused: it solves
         ! F(Y) = 0 with the composition on its own local root, so its last
         ! iteration would put back exactly the local equilibrium that
         ! transporting H+ exists to leave. The partitioned route
         ! ("Solver: Newton" without a coupled carrier solve) is not
         ! refused, because every sweep it makes is handed the transported
         ! fraction and the carrier relaxation between the hydrodynamic
         ! solves transports it. Refusing here is the honest outcome;
         ! silently solving it would return a state labelled "ionization
         ! transport" that is the local answer.
         write(*,*) '(EXHALE_main) ERROR: EXHALE_PTC=1 with "Ionization'
         write(*,*) '  transport: True". The steady PTC route holds'
         write(*,*) '  the composition at its own local root and would'
         write(*,*) '  undo the transported ionization state. Use the'
         write(*,*) '  marching route for this option. Aborting.'
         error stop 1
      endif
      if (trim(diag_env) .eq. '1') then
         call select_stationary_reconstruction
         sec_ion_active = use_sec_ion   ! bypass mode skips the time loop
         if (sec_ion_active) sec_ion_armed_step = 0
         ! THE RESOLVED CONFIGURATION OF THIS RUN, written where the
         ! marching route writes it: before the run solves anything, so a
         ! run that ends inside the solve still states what it was asked to
         ! solve. The direct steady route stops at the end of this block and
         ! never reaches the marching route's call. It is written after the
         ! three lines above, which are this route's configuration and not
         ! the input file's: the report states the scheme the solve runs
         ! under and the coupling it starts from.
         call write_setup_report
         call U_to_W(u,W)
         call eval_dt(W, dt, dt_loc)            ! CFL dt = default PTC dtau0
         resid_max = resid_th
         ! Default residual target when no "Resid tol:" was given: 1e-5 on
         ! the section-133 scale (it was 1e-3 while the rows were divided by
         ! |u|; the renormalization is measured, not a formula).
         if (resid_max .le. 0.0d0) resid_max = 1.0d-5
         ! Optional dtau0 override for experimentation (EXHALE_PTC_DTAU0=<val>):
         ! a larger start probes the Newton regime directly.
         call get_environment_variable('EXHALE_PTC_DTAU0', diag_env)
         if (len_trim(diag_env) .gt. 0) read(diag_env,*) dt
         write(*,'(A,ES10.2)') ' (EXHALE_main) PTC dtau0 = ', dt
         ! Optional frozen-base experiment (EXHALE_PTC_NFIX=<n>): anchor the
         ! first n physical cells (non-smooth base-BC region) and solve for
         ! the wind on top of them.
         call get_environment_variable('EXHALE_PTC_NFIX', diag_env)
         if (len_trim(diag_env) .gt. 0) then
            read(diag_env,*) k
            allocate(Yvec(neq_newton()))
            call pack_U(u, Yvec)
            call set_base_fix(Yvec, k)
            deallocate(Yvec)
            write(*,'(A,I0,A)') ' (EXHALE_main) frozen-base: first ', k, ' cells anchored'
         endif
         ! EXHALE_PTC_JFNK: Selects the PTC/JFNK route for the stationary call. Unset uses its default
         ! route; can change returned state.
         call get_environment_variable('EXHALE_PTC_JFNK', diag_env)
         ! Same solve-and-diffuse routine as the marching hand-off below, so
         ! a diffused wind can be brought to a steady state on this route too
         ! (dt_loc for the relaxation step was built by the eval_dt above).
         call steady_wind_with_element_diffusion(                       &
                                    jfnk_outer_iterations_default, dt,    &
                                    trim(diag_env) .eq. '1', j)
         ! Same run-counter ledger the marching route prints, on the route
         ! that ends here. It is called BEFORE the stop below, which is what
         ! it was missing: this route used to leave without reporting a
         ! single counter.
         call write_run_counter_report
         call element_census_reservoir('output (direct steady route)',  &
                                       rho, f_sp)
         ! The molecular columns are read from the sweep arrays: refresh
         ! them from THIS state first, so one row is one state (the lower
         ! ghosts' rho moves after the sweep; see the routine).
         call molecular_carrier_densities_from_state(rho,f_sp)
         call certification_note_stationary_solve_failed(j .ne. 0)
         call certify_the_state_to_be_written(j .eq. 0,                  &
              'direct_steady_route_final_certification')
         call boundary_gas_state_from_conserved
         call write_output(rho,v,p,T,heat,cool,eta,                    &
                           nhi,nhii,nhei,nheii,nheiii,nheiTR,nm,'eq',  &
                           conserved_u=u, conserved_f=f_sp)
         call assert_written_state_is_the_accepted_one
         ! The direct steady route stops here, so the resolved-configuration
         ! record is written on this route too -- element_budget.py and the
         ! Phase-E flux closure both read it, and the elemental fluxes it
         ! carries exist once the certification has measured a state
         ! (write_element_flux_profile, called by certification_evaluate).
         call write_resolved_config
         write(*,*) '(EXHALE_main) EXHALE_PTC=1: solver done, output written, stopping.'
         ! THE SAME EXIT CONTRACT AS EVERY OTHER STEADY ROUTE: a stationary
         ! claim the final certificate refuses exits with status 2, after the
         ! state and the resolved configuration are written; an unfinished
         ! snapshot (no claim) exits 0 (certification_stop_uncertified).
         ! A status 0 for a refused claim would report a failed solve as
         ! finished (follow-up review md/CODE_AUDIT_20260929_review1.md, R1).
         call certification_stop_uncertified
         stop
      endif


      ! Generate report of the current setup
      call write_setup_report
      call write_resolved_config
      ! WHICH LOWER BOUNDARY THIS RUN SOLVES, beside the rest of the
      ! resolved configuration: the model's identity and the prescribed
      ! reservoir with its version, which is what a state file carries and
      ! what a restart is read against.
      call report_base_boundary_model('resolved configuration')


	! Close outfile
	close(unit = outfile)


      !---- Start computation ----!
      
      ! Get starting time
      write(*,*) '(EXHALE_main.f90) Starting time integration..'
      start = omp_get_wtime()
      ! EXHALE_PROFILE: Set to 1 to collect profiling data. Unset omits profiling; diagnostic only.
      call get_environment_variable('EXHALE_PROFILE', prof_env)
      if (trim(prof_env) .eq. '1') do_profile = .true.
      ec_prof_on = do_profile
      ! EXHALE_MAXSTEPS: Overrides the maximum number of marching steps when set. Unset uses the input
      ! limit; can change returned state.
      call get_environment_variable('EXHALE_MAXSTEPS', prof_env)
      if (len_trim(prof_env) .gt. 0) read(prof_env,*) max_steps

      ! excited-H H(n=2) feedback is a decoupled (lagged-explicit) source:
      ! at the top of every timestep the H(n=2) Balmer proton source + photo-
      ! electric heating are recomputed from the current state and frozen into
      ! the global arrays that ioniz_eq reads (never inside its Newton solve).
      ! The single hydro+ionization relaxation then converges hydro, ionization
      ! and the Balmer feedback together. Off => arrays stay zero, so the run is
      ! byte-identical to the result with excited-H off.
      exc_rel = 1.0d0

      mass_flux_converged   = .false.
      relaxation_stalled    = .false.
      du_prev      = huge(1.0d0)
      stall_count  = 0
      chg_win      = huge(1.0d0)
      j_chg_win    = 0
      fspread_win_prev   = huge(1.0d0)
      flux_still_falling = .false.
      monitor_now  = .false.
      win_ready    = .false.
      n_settled_windows = 0
      if (allocated(u_win)) deallocate(u_win)
      allocate(u_win(3,1-Ng:N+Ng))
      u_win = 0.0d0
      ! MEASUREMENT AND TEST OVERRIDES, default unset: the settling
      ! threshold, the face-flux threshold of the marching stop (by default
      ! march_flux_spread_th) and the monitor interval N_resid.
      ! EXHALE_MARCH_CHANGE_TH: Overrides the marching change threshold when set. Unset retains the
      ! initialized threshold; can change stopping.
      call get_environment_variable('EXHALE_MARCH_CHANGE_TH', diag_env)
      if (len_trim(diag_env) .gt. 0) read(diag_env,*) march_change_th
      march_flux_th = march_flux_spread_th
      ! EXHALE_MARCH_FLUX_TH: Overrides the marching flux threshold when set. Unset retains the
      ! initialized threshold; can change stopping.
      call get_environment_variable('EXHALE_MARCH_FLUX_TH', diag_env)
      if (len_trim(diag_env) .gt. 0) read(diag_env,*) march_flux_th
      ! EXHALE_MONITOR_STEPS: Overrides the monitoring interval when positive. Unset retains the
      ! initialized interval; can change the marching stop.
      call get_environment_variable('EXHALE_MONITOR_STEPS', diag_env)
      if (len_trim(diag_env) .gt. 0) read(diag_env,*) N_resid
      if (N_resid .le. 0) then
         error stop 'EXHALE_MONITOR_STEPS must be a positive integer'
      endif
      n_dt_halvings     = 0
      n_steps_dt_halved = 0
      ! The controller's step-size memory: a dt reduced
      ! by a rejection bounds the next step. Nothing bounds the first one,
      ! and a run that rejects nothing never enters the branch.
      dt_last_accepted        = -1.0d0
      dt_bounded_by_rejection = .false.
      dt_nominal_of_step      = -1.0d0
      start_fraction_after_adoption = 1.0d0
      start_fraction_pending  = .false.
      call attempted_step_reset_start_fraction
      call attempted_step_read_environment()
      ! THE CONTROLLER OWNS THE DECISION on an uncovered carrier interval
      ! (see the call site in the step), so the operator's own stop is off
      ! for the whole run.
      carrier_transport_stop_on_failure = .false.

      ! The SvS85 coupling starts applied by default. With
      ! "Secondary_ionization: Staged", it is enabled once the marching has
      ! settled outside the PLM and lambda-ramp stages (the stage flip below).
      !
      ! The staging is a startup device, not a statement about the physics:
      ! from a cold IC the base feedback of the coupling amplifies the startup
      ! transient into a runaway, so the wind is first relaxed without it. A
      ! "Do only PP" run loads a wind that was itself converged WITH the
      ! coupling and runs the time loop once: one integration step is
      ! attempted and adopted (in physical mode it also advances t_phys),
      ! the loop exits, and the adopted state is post-processed;
      ! post_process_adv runs every PH_heat_HHe call with the coupling
      ! applied (it is enabled in the assignment below). Left staged, the
      ! ionization sweeps of that step would use a
      ! different photoionization rate than the post-process beside it, and its
      ! Hydro_ioniz/Ion_species files would not be the equilibrium state the
      ! _adv files correct. So arm it here, exactly as the env-driven bypass
      ! modes above do for the same reason (they also skip the time loop).
      ! THE FILE SAYS WHAT PHYSICS ITS STATE WAS PRODUCED UNDER, AND THE
      ! RESTART FOLLOWS IT.
      !
      ! The SvS85 staging is a startup device for a COLD IC, where the base
      ! feedback of the coupling amplifies the startup transient into a
      ! runaway. A state read from a previous run has no startup transient to
      ! amplify, and re-staging it re-solves its ionization at a
      ! photoionization rate it was not converged under: measured on the
      ! WASP-121b steady solution, whose writing run
      ! armed the coupling at step 2242, re-staging moved the first
      ! ionization sweep's particle count by 8.1e-3 instead of 2.6e-4 and
      ! took the layer 250 times further from the root over 3000 steps.
      !
      ! So the coupling state travels WITH the state, in the restart file's
      ! '# coupling:' header (write_coupling_state_header, utilities.f90). A
      ! file that carries the line is restarted under the coupling it was
      ! written under; a file that does not -- anything written before the
      ! line existed -- starts staged exactly as it did before, because
      ! nothing else can be inferred about it. That is the whole rule: no
      ! environment variable and no guess.
      sec_ion_active = (use_sec_ion .and. (sec_ion_immediate .or. do_only_pp   &
                        .or. (do_load_IC .and. ic_coupling_present            &
                              .and. ic_sec_ion_active)))
      if (sec_ion_active) sec_ion_armed_step = 0
      ! THE STEP THE COUPLING WAS ARMED AT IS A PROPERTY OF THE STATE, not of
      ! the run that reads it. A run that arms the coupling itself arms it
      ! now, which is step 0 of its own marching; a stationary EVALUATION
      ! takes no step at all and writes the loaded state back unchanged, so
      ! the state it writes was armed where the file says it was, and
      ! stamping 0 on it would give the state a provenance no run produced.
      if (sec_ion_active .and. do_load_IC .and. ic_coupling_present .and.     &
          restart_intent .eq. restart_intent_stationary .and.                 &
          stationary_evaluate_only) sec_ion_armed_step = ic_sec_ion_armed_step
      if (do_load_IC .and. use_sec_ion .and.                                  &
          .not. (sec_ion_immediate .or. do_only_pp)) then
         if (ic_coupling_present) then
            write(*,'(A,L1,A)') ' (EXHALE_main) restart: the file states'//   &
                 ' secondary ionization = ', ic_sec_ion_active,               &
                 '; the run starts there'
         else
            write(*,'(A)') ' (EXHALE_main) restart: the file carries no'//    &
                 ' coupling header (written before it existed); secondary'//  &
                 ' ionization starts STAGED'
         endif
         ! The other switches the header carries are properties of the RUN,
         ! not of the state's composition, and input.inp states them, so they
         ! are reported when they disagree and never overridden.
         if (len_trim(ic_rec_method) .gt. 0 .and.                             &
             trim(ic_rec_method) .ne. trim(rec_method))                       &
            write(*,'(A)') '     note: the file was written in '//            &
                 trim(ic_rec_method)//', this run starts in '//               &
                 trim(rec_method)
      endif
      sec_flip_step  = -1

      ! WHAT THE RESTART FILE SAYS ITS STATE IS, AND WHAT THIS RUN ASKS OF IT
      !
      ! There are two different things a physical run can do with a loaded
      ! file, and they are told apart by what the file says about itself.
      !
      ! A file written by an initialization or continuation run -- one stating
      ! mode=init, and equally one written before the field existed, which
      ! states nothing -- passed through no trajectory: its steps were
      ! relaxation iterates and no elapsed time was recorded, because none
      ! exists. That is exactly the state the HANDOFF of section 3 is defined
      ! for: the run tests it (admissible, source-consistent, caches rebuilt
      ! from it) and declares the time origin t = 0. Nothing is invented; a
      ! new trajectory starts at zero from a state the equations describe.
      !
      ! A file written by a physical integration carries the time it reached,
      ! and this run continues from it. What cannot be done is to CONTINUE a
      ! clock that is not there: a header claiming mode=phys whose t_phys is
      ! missing, unreadable, negative or not finite is a trajectory with no
      ! time on it, and no number can be supplied for it. That is refused.
      if (do_load_IC) then
         if (run_mode .eq. run_mode_phys) then
            if (ic_run_mode .eq. run_mode_phys) then
               if (.not. ic_t_phys_present) then
                  write(*,*) '(EXHALE_main) ERROR: '//trim(output_dir)//'Hydro_ioniz_IC.txt'
                  write(*,*) '  states mode=phys, so it claims to stand on a'
                  write(*,*) '  trajectory, but its t_phys field is missing'
                  write(*,*) '  or is not a finite non-negative number. The'
                  write(*,*) '  elapsed time of that trajectory cannot be'
                  write(*,*) '  recovered and cannot be invented. Repair the'
                  write(*,*) '  header, or restart the state as a new'
                  write(*,*) '  trajectory by setting its mode field to init.'
                  write(*,*) '  Aborting.'
                  error stop 1
               endif
               t_phys = ic_t_phys
               write(*,'(A,ES14.7,A)') ' (EXHALE_main) restart: physical'//  &
                    ' integration continues from t_phys =', t_phys, ' s'
            else
               t_phys = 0.0d0
               if (ic_run_mode_present) then
                  write(*,'(A)') ' (EXHALE_main) restart: the file holds an'//&
                       ' initialization snapshot, which carries no elapsed'
               else
                  write(*,'(A)') ' (EXHALE_main) restart: the file carries'//&
                       ' no run-mode field (written before it existed), so'
                  write(*,'(A)') '   it holds an initialization snapshot,'// &
                       ' which carries no elapsed'
               endif
               write(*,'(A)') '   time. This run takes it as the handoff'//  &
                    ' into physical integration: the state is tested below'
               write(*,'(A)') '   and the physical time origin is t = 0.'
            endif
         else if (.not. ic_run_mode_present) then
            write(*,'(A)') ' (EXHALE_main) restart: the file carries no'//   &
                 ' run-mode field (written before it existed), so its'
            write(*,'(A)') '   state is read as an initialization snapshot'//&
                 ' with no elapsed time.'
         endif
      endif

      ! Loaded ICs start with the Newton face-flux handoff armed. A fresh
      ! IC must first produce fspread_gate >= newton_flux_switch.
      du_newton_armed = do_load_IC

      ! Two-stage reconstruction setup. input_read sets du_th_plm > 0 only when
      ! "Reconstruction scheme: PLM+WENO3" was given with two du_th values (it
      ! sets du_th_plm = -1 for single-stage PLM/WENO3). So du_th_plm > du_th
      ! means run PLM until du < du_th_plm, then switch reconstruction to WENO3
      ! and march to the marching stop (face mass-flux spread and state
      ! change, march_flux_spread_th / march_change_th; du_th does not stop
      ! the run); otherwise the run is single-stage with the
      ! reconstruction set by "Reconstruction scheme:".
      in_plm_stage = (du_th_plm .gt. du_th)
      if (in_plm_stage) then
         rec_method = 'PLM'
         ! Keep the discretization flags consistent with rec_method: Source,
         ! Num_Fluxes, RK_rhs and Apply_BC branch on use_plm/use_weno3, not on
         ! the rec_method string.
         use_plm    = .true.
         use_weno3  = .false.
         write(*,'(A,ES9.2,A)') ' (EXHALE_main) Two-stage reconstruction: PLM until du <', &
                                      du_th_plm, ', then WENO3 to the marching stop (face mass-flux spread and state change)'
      endif

      ! Fixed-state operator difference at the hand-off (diagnostic, env-gated
      ! like the other EXHALE_* probes). 1 = write output/opdiff_profile.txt
      ! and carry on, 2 = write it and stop. See write_operator_difference.
      ! EXHALE_OPDIFF: Selects the operator-difference mode when set. Unset retains the initialized mode;
      ! diagnostic measurement.
      call get_environment_variable('EXHALE_OPDIFF', diag_env)
      if (len_trim(diag_env) .gt. 0) read(diag_env,*) opdiff_mode

      ! Mass-flux level-stability gate setup (see lev_th in parameters):
      ! converged/stalled additionally requires the mean |rho v r^2| over the
      ! wind to be unchanged (rel. < lev_th) across the last N_stall steps.
      allocate(lev_hist(0:N_stall-1))
      lev_hist        = 0.0d0
      lev_count       = 0
      lev_rel         = -1.0d0                  ! sentinel: not yet measured
      is_level_stable = (lev_th .le. 0.0d0)     ! gate disabled => always pass

      ! Residual monitor init (large until first evaluation so it cannot
      ! trip a convergence stop before the residual has been measured)
      resid_c      = huge(1.0d0)
      resid_max    = huge(1.0d0)
      fspread_gate = huge(1.0d0)
      steady_gates_converged = .false.

      ! WHAT THIS RESTART CONTINUES (Restart intent, input_read). Two of the
      ! three intents continue below: a trajectory carries the clock read
      ! from the file's header, set above, and a relaxation is the marching
      ! path this loop is. The third takes no step at all and does not return.
      if (do_load_IC .and. restart_intent .eq. restart_intent_stationary)  &
         call stationary_state_of_the_loaded_restart

      ! A state read from a file starts with the composition the file could
      ! hold, not the composition that state has. Put it on the equilibrium
      ! the first hydro step would otherwise jump to (see the routine).
      if ((do_load_IC .or. ic_mode .eq. 4) .and. reload_equilibrate)       &
         call equilibrate_loaded_composition

      ! THE HANDOFF INTO PHYSICAL INTEGRATION. A
      ! trajectory can only start from a state the equations describe, so the
      ! state the first step is taken from is tested before any step is taken.
      if (run_mode .eq. run_mode_phys) call physical_handoff_check

      ! One production step per requested time step, and nothing else.
      if (update_map_n .gt. 0) then
         ! The number of steps is enforced by update_map_end_step, which
         ! caps the loop once it has written its last block; count does not
         ! start from the same value for a cold and a loaded start.
         du_th     = -1.0d0;  resid_th = -1.0d0
         use_newton_solver = .false.
         ! ONE DISCRETIZATION for the whole diagnostic. A PLM+WENO3 run takes
         ! its first step in PLM and switches at the end of it, so without
         ! this the three time steps would be compared across two different
         ! spatial operators and the map would look dt-independent for that
         ! reason alone (measured: |G_dt| 1.08 -> 11.05 from the switch, not
         ! from dt). WENO3 is the production scheme every steady state in the
         ! code is converged under.
         call select_stationary_reconstruction
         in_plm_stage = .false.
         du_th_plm    = -1.0d0
         write(*,'(A,I0,A)') ' (EXHALE_main) EXHALE_UPDATE_MAP: ',         &
              update_map_n, ' production step(s), state restored between them'
      endif

      ! The step clock (see its declaration).
      ! EXHALE_STEP_CLOCK: Set to 1 to print step timing. Unset omits timing; diagnostic only.
      call get_environment_variable('EXHALE_STEP_CLOCK', diag_env)
      if (trim(diag_env) .eq. '1') trace_step_clock = .true.

      ! The face mass-flux series and the base-cell startup trace
      ! EXHALE_FACE_MASS_FLUX_SERIES: Overrides the interval for the face-mass-flux series. Unset retains
      ! the initialized interval; diagnostic only.
      call get_environment_variable('EXHALE_FACE_MASS_FLUX_SERIES', diag_env)
      if (len_trim(diag_env) .gt. 0) read(diag_env,*) face_flux_series_every
      ! EXHALE_BASE_CELL_STARTUP: Set to 1 to write the base-cell startup record. Unset omits that
      ! record; diagnostic only.
      call get_environment_variable('EXHALE_BASE_CELL_STARTUP', diag_env)
      if (trim(diag_env) .eq. '1') then
         base_cell_startup_on = .true.
         open(unit=778, file=trim(output_dir)//'base_cell_startup.txt', status='replace')
         write(778,'(A)') '# count  j  r[Rp]  n[cm-3]  v[cm/s]  T[K]  heat  cool'
      endif

      if (regional_enabled) then
         ! These windows require physical time and a fixed operator.
         if (run_mode.ne.run_mode_phys.or.use_local_dt.or.thereis_mol.or. &
             use_newton_solver.or.in_plm_stage.or.in_lambda_ramp.or. &
             update_map_n.gt.0.or.do_only_pp)                              &
            error stop 'regional convergence requires atomic global physical marching with fixed reconstruction'
         if (use_sec_ion.and..not.sec_ion_active) &
            error stop 'regional convergence requires secondary ionization active from the start'
         allocate(regional_flux(0:N,3));regional_flux=0d0
         allocate(regional_region(N))
         do j=1,N
            regional_region(j)=2
            if(r(j).lt.regional_lower) regional_region(j)=1
            if(r(j).ge.regional_upper) regional_region(j)=3
         enddo
         regional_initializing=.true.
         call regional_state_sample(0d0)
         regional_initializing=.false.
      endif

      !------ Main temporal loop ------!
      ! Stop on any of: the marching stop (the state settled, chg_win <
      ! march_change_th, with the face mass-flux spread below march_flux_th;
      ! du_th does not stop the run, update log stage 3 section 127), the
      ! stall net, BOTH
      ! steady gates met on the marched state ("Resid tol:"), a JFNK finish
      ! that returned info = 0, or the hard iteration cap. EXHALE_MAXSTEPS
      ! and the NaN scan leave from inside the body. Each condition has its
      ! own flag and its own line in the stop report below, so the reason
      ! printed is the reason that fired.
      ! A physical trajectory keeps these gate flags for their diagnostic
      ! and staged-physics consumers. They cannot terminate its integration.
      do while( ( (physical_trajectory.or..not.mass_flux_converged) .and.                          &
                  (physical_trajectory.or..not.relaxation_stalled) .and.                          &
                  (physical_trajectory.or..not.steady_gates_converged) .and.                          &
                  .not.newton_finished        .and.                          &
                  marching_step < marching_step_max ) .or. force_start )

            !---- Time step evaluation ----!
            ! dt_loc = cell-by-cell pseudo-dt ("Time stepping: Local"), or
            ! uniformly the global dt (default; bit-identical updates).
            call eval_dt(W,dt,dt_loc)
            ! Numerical-accuracy control, default off (EXHALE_AS_FIXED_DT,
            ! seconds): the step is prescribed instead of taken from the CFL
            ! condition, so that one interval can be covered by one step, by two, by
            ! four and by eight and the order of the complete split update
            ! read off the successive differences. The code's time unit is
            ! R0/v0, and a prescribed step is uniform over the grid: local
            ! time stepping is refused in physical mode, the only mode in
            ! which an order this measures means anything.
            if (as_fixed_dt_seconds .gt. 0.0d0) then
               dt     = as_fixed_dt_seconds*v0/R0
               dt_loc = dt
            endif
            if (update_map_n .gt. 0) then
               ! WHICH BLOCK THIS STEP IS is counted by the diagnostic
               ! itself, not read off the loop counter: count starts at 0 on
               ! a cold start and at 1 on a loaded one, so the loop counter
               ! indexed update_map_f(0) -- out of bounds -- on every cold start,
               ! and the step then ran at dt = 0.
               update_map_scale = update_map_f(min(update_map_done + 1, update_map_n))
               dt     = dt*update_map_scale
               dt_loc = dt_loc*update_map_scale
            endif
            ! Rows 1-12 form one attempted step; adoption precedes
            ! update_map_end_step. A refusal restores the checkpoint and
            ! retries with shorter dt without physical accumulation.
            !
            ! Every n_err_every accepted physical steps, compare one full
            ! interval H with two H/2 steps from the same state. A scaled
            ! difference above one rejects the whole macrostep and recomputes
            ! both trajectories at shorter H. Initialization mode omits this
            ! trajectory error estimate.
            ! The nested n_err_every guard is required because Fortran does
            ! not short-circuit .and.; mod(step,0) would fault when the
            ! diagnostic is off.
            n_err_passes = 1
            if (n_err_every .gt. 0 .and. run_mode .eq. run_mode_phys .and.&
                marching_step .gt. 0) then
               if (mod(marching_step, n_err_every) .eq. 0) n_err_passes = 3
            endif
            ! THE NOMINAL INTERVAL of this step: the CFL interval (or the
            ! prescribed one) as every step has it, before the two bounds
            ! below. A sampled macrostep starts its first trial at the
            ! predicted fraction of it (attempted_step.f90,
            ! sample_start_fraction); the trial is judged by the unchanged
            ! estimate and refused and retaken by the unchanged rule. An
            ! unsampled step keeps the nominal interval.
            dt_nominal_of_step = dt
            if (n_err_passes .eq. 3 .and.                                 &
                sample_start_fraction .lt. 1.0d0) then
               dt     = dt*sample_start_fraction
               dt_loc = dt_loc*sample_start_fraction
               n_samples_started_below_nominal =                          &
                  n_samples_started_below_nominal + 1
            endif
            ! ADVISOR DECISION 3: a dt REDUCED BY A REJECTION bounds the
            ! next step, dt_next = min(dt_CFL, 2 dt_accepted). The bound is
            ! applied only after a step that was actually refused: the CFL
            ! step of a marching run can rise by more than a factor two
            ! between two neighboring states in a startup transient, and
            ! bounding that would change a run that rejected nothing, which
            ! this controller must not do.
            if (dt_bounded_by_rejection) then
               dt_cfl_now = dt
               dt = attempted_step_bound_next_dt(dt_cfl_now,              &
                                                 dt_last_accepted)
               if (dt .ne. dt_cfl_now .and. dt_cfl_now .gt. 0.0d0)        &
                  dt_loc = dt_loc*(dt/dt_cfl_now)
               dt_bounded_by_rejection = .false.
            endif
            if (do_profile) then
               tp_step0 = omp_get_wtime()
               tp_step_pending = .true.
            endif


            dt_macro    = dt
            dtloc_macro = dt_loc
            if (n_err_passes .eq. 3) then
               t_err0 = omp_get_wtime()
               call attempted_step_checkpoint_take(as_entry, u, f_sp,     &
                                                   heat, cool, eta,       &
                                                   n_dt_halve,            &
                                                   n_dt_halvings,         &
                                                   n_steps_dt_halved)
            endif
            n_macro_retry = 0
            start_fraction_pending = .false.

            macrostep: do

            ! THE INNER NONLINEAR ERROR OF THIS TRANSACTION'S PASSES, from
            ! zero: the estimate below is trusted only where the errors the
            ! passes left behind are well below the difference it measures,
            ! and those are the errors of THESE passes.
            call attempted_step_inner_error_reset

            err_pass: do i_err = 1, n_err_passes

            if (i_err .eq. 1) then
               dt = dt_macro;  dt_loc = dtloc_macro
               err_pass_name = 'the full step'
            else if (i_err .eq. 2) then
               ! Hold the full-step result aside and retake the step from
               ! the state it began at, as two of half the length.
               call attempted_step_checkpoint_take(as_full, u, f_sp,      &
                                                   heat, cool, eta,       &
                                                   n_dt_halve,            &
                                                   n_dt_halvings,         &
                                                   n_steps_dt_halved)
               ! The final energy rows must describe the full pass whose
               ! state is retained, not the second half used to estimate
               ! its temporal error. Keep its passive verdict beside as_full.
               as_verd_full  = as_verd
               u_err_full    = u
               f_sp_err_full = f_sp
               ! The pair operation 3 derives from the two arrays above.
               ! They are rows of the estimate in their own right: the
               ! caloric equation of state and the electron density are
               ! nonlinear in the composition, so a composition difference
               ! too small to show in any species row can still move them.
               T_err_full    = T
               ne_err_full   = ne
               call attempted_step_checkpoint_restore(as_entry, u, f_sp,  &
                                                      heat, cool, eta)
               call rebuild_state_from_checkpoint
               dt = 0.5d0*dt_macro;  dt_loc = 0.5d0*dtloc_macro
               err_pass_name = 'the first half'
            else
               ! THE SECOND HALF OF THE SAME H, set from dt_macro and not
               ! inherited from whatever the previous pass left in dt: two
               ! halves of dt_macro end at t + H by construction.
               dt = 0.5d0*dt_macro;  dt_loc = 0.5d0*dtloc_macro
               err_pass_name = 'the second half'
            endif
            ! THE INTERVAL EACH PASS COVERS, against the macro-interval it
            ! must add up to: the full pass carries H and the two halves
            ! 0.5*H of the SAME H, so the three end at one time and their
            ! difference is a temporal error there.
            if (n_err_passes .eq. 3 .and. trace_step_clock)               &
               write(*,'(A,I0,A,A,A,ES23.16,A,ES23.16)')                 &
                    '   err-pass: step=', marching_step, ' pass=',               &
                    trim(err_pass_name), ' dt=', dt*R0/v0,               &
                    ' H=', dt_macro*R0/v0

            n_step_retry = 0
            outer_attempt: do

            n_outer_attempts = n_outer_attempts + 1
            call attempted_step_checkpoint_take(as_chk, u, f_sp, heat,    &
                                                cool, eta, n_dt_halve,    &
                                                n_dt_halvings,            &
                                                n_steps_dt_halved)
            hydro_bisections_exhausted = .false.
            as_trial_reason = 0
            as_trial_op     = 0
            as_carrier_ok = .true.
            as_element_ok = .true.
            as_element_status = element_step_accepted

            !--- Thermodynamic evolution ---!

            trial: do

            ! Save previous step solution
            ! BEFORE u_old is taken: the retry loop restarts every attempt
            ! from u_old, so a restore made after this line would be undone
            ! by the first `u = u_old` inside retry_step.
            if (update_map_n .gt. 0) call update_map_begin_step

            u_old = u

            ! Positivity of the RK3 + HLLC step.
            !
            ! The Euler equations live on the set rho > 0, rho e > 0, and the
            ! HLLC flux leaves it through sqrt(gamma p/rho). A conservative
            ! update stays on that set only under a CFL bound -- dt(|v|+c)/dr
            ! <= 1/2 for the first-order HLL family (Einfeldt et al. 1991;
            ! Batten et al. 1997), and less than that for a high-order
            ! reconstruction -- which the run's CFL number (default 0.6) does
            ! not enforce. Where the bound is violated the update can hand the
            ! next RK stage a cell whose internal energy E - rho v^2/2 has gone
            ! negative, and the run dies on the square root, not on anything
            ! physical: measured at He/H = 1 over the molecular hot-Uranus base,
            ! where a Mach 38-224 layer forms and cell 233 goes from p = +5.6 to
            ! p = -3.6e-2 in a single step at CFL 0.6 while the same configuration runs
            ! 12000 steps at CFL 0.2.
            !
            ! So each stage is tested, and the violation is answered in two
            ! steps. First locally: at the offending cells only, the
            ! high-order interface fluxes are replaced by the first-order
            ! Lax-Friedrichs flux of the neighboring cell averages and those
            ! cells' update is rebuilt (positivity_limited_fluxes). That flux
            ! preserves rho > 0, rho e > 0 for dt(|v|+c)/dr <= 1 (Perthame &
            ! Shu 1996, Numer. Math. 73, 119; Zhang & Shu 2010, J. Comput.
            ! Phys. 229, 3091), which the run's CFL number does respect, and
            ! substituting it at single interfaces instead of everywhere is
            ! the flux correction of Hu, Adams & Shu (2013, J. Comput. Phys.
            ! 242, 169), used the same way in Stone et al. (2020, ApJS 249,
            ! 4). One or two cells then cost one or two first-order
            ! interfaces instead of costing the whole grid a smaller dt.
            !
            ! Second, as the backstop: a stage still outside the set -- the
            ! source terms, gravity and geometry, are not bounded by any flux
            ! choice -- is discarded and the step retaken from u_old at half
            ! dt, the standard remedy and the only one that does not put
            ! energy into the gas that the equations did not. A run that never
            ! violates the bound enters neither branch and is the run an
            ! unguarded build gives.
            n_dt_halve    = 0
            step_accepted = .false.
            retry_step: do

            ! ONE ATTEMPT, counted whether or not it is kept (contract
            ! section 5): a step re-taken at half dt after a positivity
            ! violation is one more attempt and not one more accepted step.
            n_steps_attempted = n_steps_attempted + 1

            u = u_old
            ! The composition this attempt begins from, read out of the
            ! species vector so that an attempt retaken at half dt starts
            ! from the state the checkpoint holds and not from the
            ! composition a discarded attempt advected.
            call species_advection_begin_step(f_sp)
            n_faces_positivity_at_attempt = n_faces_flux_positivity_limited

            ! ONE COMPOSITION, ONE BOUNDARY, ONE FLUX. The boundary this
            ! attempt's first reconstruction reads was last derived inside
            ! the PREVIOUS step, before that step's own closing composition
            ! refresh moved the density and the composition the ghost
            ! continuation and the caloric map are evaluated at; Rec_BC puts
            ! the cached base face state straight into the left slot of the
            ! base face. The boundary is therefore derived here, from the
            ! state this attempt begins from, which is also the state the
            ! checkpoint holds. It writes the ghosts and returns the
            ! interior bit for bit, so it changes no attempt's starting
            ! point. On an atomic mixture the ghost continuation carries no
            ! composition and this call reproduces the standing boundary
            ! exactly.
            call Apply_BC(u)

            ! FIRST RK STEP

            ! Reconstruct u+_{j+1/2}, u-_{j+1/2}
            if (do_profile) tp_b = omp_get_wtime()
            call reconstruction_continuation_rhs(u,WL,WR,dF,S)

            do k = 1,3
               u1(k,:) = u(k,:) - dt_loc*(dF(k,:) - S(k,:))
            enddo

            ! THE INTERIOR IS TESTED BEFORE THE BOUNDARY IS BUILT ON IT:
            ! Apply_BC reads the physical cells and writes only the ghosts,
            ! and neither the test nor the repair reads the ghosts of the
            ! trial, so the decisions equal those of a test made after Apply_BC,
            ! and an inadmissible interior never reaches the
            ! boundary and EOS routines (follow-up review
            ! md/CODE_AUDIT_20260929_review1.md, R3). Local repair first (see
            ! the note above); the test below then decides whether it was
            ! enough.
            if (.not. positive_density_and_internal_energy(u1))            &
               call positivity_limited_fluxes(1,u,u,S,dt_loc,u1,flux_corr_ok)


            if (.not. positive_density_and_internal_energy(u1)) then
               if (n_dt_halve .eq. 0) n_steps_dt_halved = n_steps_dt_halved + 1
               n_dt_halve   = n_dt_halve + 1
               n_dt_halvings = n_dt_halvings + 1
               dt     = 0.5d0*dt
               dt_loc = 0.5d0*dt_loc
               ! After n_dt_halve_max bisections, leave the nested retry.
               ! The attempted-step controller rejects the hydrodynamic stage
               ! and retries the full step or reports budget exhaustion.
               if (n_dt_halve .le. n_dt_halve_max) cycle retry_step
               exit retry_step
            endif

            ! Apply boundary conditions, on the admissible interior
            call Apply_BC(u1)

            ! THE SPECIES ROWS OF THIS STAGE, on the face mass fluxes the
            ! mass row of this same stage was built from.  Placed after the
            ! admissibility test, for two reasons: the face fluxes of an
            ! inadmissible stage are not a flow anything rides on, and a
            ! face whose flux the positivity repair replaced carries the
            ! replacement in face_flux, so the species fluxes here sum to
            ! the mass flux the density actually used.
            if (regional_enabled.and.i_err.eq.1) &
               regional_flux(:,1)=face_flux(1,0:N)*r_edg(0:N)**2
            call species_advection_stage(1,u(1,:),u(1,:),u1(1,:),          &
                                         face_flux(1,:),dt_loc)
            call adiabat_advection_stage(1,u(1,:),u,u1(1,:),               &
                                         face_flux(1,:),dt_loc)


            ! SECOND RK STEP

            ! Reconstruct u+_{j+1/2}, u-_{j+1/2}
            call reconstruction_continuation_rhs(u1,WL,WR,dF,S)

            ! Advance in time
            do k = 1,3
               u2(k,:) = (3.0*u(k,:) + u1(k,:) - dt_loc*(dF(k,:) - S(k,:)))/4.0
            enddo

            ! The interior first, as in the first stage.
            if (.not. positive_density_and_internal_energy(u2))            &
               call positivity_limited_fluxes(2,u,u1,S,dt_loc,u2,flux_corr_ok)

            if (.not. positive_density_and_internal_energy(u2)) then
               if (n_dt_halve .eq. 0) n_steps_dt_halved = n_steps_dt_halved + 1
               n_dt_halve   = n_dt_halve + 1
               n_dt_halvings = n_dt_halvings + 1
               dt     = 0.5d0*dt
               dt_loc = 0.5d0*dt_loc
               ! After n_dt_halve_max bisections, leave the nested retry.
               ! The attempted-step controller rejects the hydrodynamic stage
               ! and retries the full step or reports budget exhaustion.
               if (n_dt_halve .le. n_dt_halve_max) cycle retry_step
               exit retry_step
            endif

            ! Apply boundary conditions, on the admissible interior
            call Apply_BC(u2)

            if (regional_enabled.and.i_err.eq.1) &
               regional_flux(:,2)=face_flux(1,0:N)*r_edg(0:N)**2
            call species_advection_stage(2,u(1,:),u1(1,:),u2(1,:),         &
                                         face_flux(1,:),dt_loc)
            call adiabat_advection_stage(2,u(1,:),u1,u2(1,:),              &
                                         face_flux(1,:),dt_loc)


            ! THIRD RK STEP

            ! Reconstruct u+_{j+1/2}, u-_{j+1/2}
            call reconstruction_continuation_rhs(u2,WL,WR,dF,S)

            ! Advance in time
            do k = 1,3
               u(k,:) = (u(k,:) + 2.0*(u2(k,:) - dt_loc*(dF(k,:) - S(k,:))))/3.0
            enddo

            ! The interior first, as in the first stage. u_old, not u: this
            ! stage overwrites u in place, so the state at the beginning of
            ! the step is only left in u_old.
            if (.not. positive_density_and_internal_energy(u))             &
               call positivity_limited_fluxes(3,u_old,u2,S,dt_loc,u,flux_corr_ok)

            if (.not. positive_density_and_internal_energy(u)) then
               if (n_dt_halve .eq. 0) n_steps_dt_halved = n_steps_dt_halved + 1
               n_dt_halve   = n_dt_halve + 1
               n_dt_halvings = n_dt_halvings + 1
               dt     = 0.5d0*dt
               dt_loc = 0.5d0*dt_loc
               ! After n_dt_halve_max bisections, leave the nested retry.
               ! The attempted-step controller rejects the hydrodynamic stage
               ! and retries the full step or reports budget exhaustion.
               if (n_dt_halve .le. n_dt_halve_max) cycle retry_step
               exit retry_step
            endif

            ! Apply boundary conditions, on the admissible interior
            call Apply_BC(u)

            if (regional_enabled.and.i_err.eq.1) &
               regional_flux(:,3)=face_flux(1,0:N)*r_edg(0:N)**2
            call species_advection_stage(3,u_old(1,:),u2(1,:),u(1,:),      &
                                         face_flux(1,:),dt_loc)
            call adiabat_advection_stage(3,u_old(1,:),u2,u(1,:),           &
                                         face_flux(1,:),dt_loc)

            ! The step is accepted here: all three stages held rho > 0,
            ! rho e > 0, so the repairs made since this attempt began belong
            ! to the trajectory the run keeps.
            n_faces_flux_positivity_limited_accepted =                     &
               n_faces_flux_positivity_limited_accepted                    &
               + (n_faces_flux_positivity_limited                          &
                  - n_faces_positivity_at_attempt)

            step_accepted = .true.
            exit retry_step
            enddo retry_step

            ! THE INTERNAL ENERGY OF COLD, HIGHLY SUPERSONIC EXPANDING CELLS
            ! from the adiabat the stages carried (adiabatic_entropy_transport
            ! states the method and its range); the boundary states follow
            ! the cells they continue.
            if (step_accepted) then
               call internal_energy_from_adiabat(u, n_adiabat_cells)
               if (n_adiabat_cells .gt. 0) call Apply_BC(u)
            endif

            ! ROW 2 IS DONE. Its outcome is DEMOTED: step_accepted no
            ! longer means the step is accepted, it means the three
            ! Runge-Kutta stages produced an admissible state. The outer
            ! controller decides at the adoption boundary below.
            !
            ! THE OPERATOR THE STAGES INTEGRATED, read back rather than
            ! recomputed. The first stage formed u1 = u_old - dt_loc*(dF-S)
            ! with dF and S evaluated at u_old, so dt_loc*L(u_old) is
            ! u_old - u1 and no statement has to be placed inside the
            ! Runge-Kutta block to obtain it. That matters: a statement
            ! there changes how the compiler contracts the update into an
            ! FMA, which was measured at one ulp per step growing to 1e-11
            ! over a converging run (code site records, 2026-09-03).
            do k_as = 1, 3
               do j = 1, N
                  if (dt_loc(j) .gt. 0.0d0) then
                     L_hyd(k_as,j) = (u_old(k_as,j) - u1(k_as,j))/dt_loc(j)
                  else
                     L_hyd(k_as,j) = 0.0d0
                  endif
               enddo
            enddo
            ! THE STATE ROW 2 RETURNED, kept for the time-discrete
            ! hydrodynamic row of the acceptance predicate. That row is a
            ! verdict on the Runge-Kutta update, so it is measured on the
            ! state that update produced. Measuring it on the state at the
            ! adoption boundary instead would compare the whole operator
            ! split against the hydrodynamic operator alone, which is O(1)
            ! wherever the sources dominate and is a statement about the
            ! split, not about row 2.
            u_hyd = u

            if (.not. step_accepted) then
               ! The nested positivity retry gave up after n_dt_halve_max
               ! bisections. That is an outer rejection with the operation
               ! named, not a state the step controller may adopt.
               hydro_bisections_exhausted = .true.
               exit trial
            endif

            ! A SAMPLED MACROSTEP COMPARES TWO ENDPOINTS AT t + H: one step of
            ! H (the full pass) and two successive steps of H/2 (the half
            ! passes, ending at t + H/2 and at t + H). A positivity bisection
            ! inside any pass shortens the interval that pass integrates, so
            ! the pass no longer covers its prescribed interval: the estimate
            ! would compare states at different times, and the full pass,
            ! which is the state the run keeps, would cover less than the H
            ! the clock advances by. Such a pass refuses the macrostep, which
            ! the controller below retakes from its entry state at a shorter
            ! common H. Outside a sampled macrostep the bisected dt is the
            ! step's dt, and the clock advances by it.
            if (n_err_passes .eq. 3 .and. n_dt_halve .gt. 0) then
               as_trial_reason = as_reject_bisected_sampled_pass
               as_trial_op     = as_op_hydro
               exit trial
            endif

            ! Update-map snapshots sit BETWEEN operator-split stages, never
            ! between the statements of one. A statement placed inside the RK3
            ! block changes how gfortran contracts u - dt*(dF - S) into an FMA
            ! (-ffp-contract=fast is the default), which is one ulp per step and
            ! grows to 1e-11 over a converging run: measured 2026-09-03, it broke
            ! the bitwise regression on wasp_full while the diagnostic was off.
            ! Anything measured inside a stage must be measured out of line.
            if (update_map_n .gt. 0) u_umA = u

 		
 		!---- Ionization Equilibrium ----!
 		
            ! Extract primitive variables
            if (do_profile) tp_hydro = tp_hydro + (omp_get_wtime() - tp_b)
            call U_to_W(u,W)
            rho = W(1,:)
            v   = W(2,:)
            p   = W(3,:)
            
            ! Evaluate species densities, ne and n_tot (single policy point)
            call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,  &
                                       nheiii,nheiTR,nm,ne,n_tot)

            ! Temperature profile
            call comp_T_from_p(p,n_tot,ne,T)


            ! He/H diffusive separation, in two halves.  The ADVECTIVE half
            ! rode on the face mass fluxes inside the Runge-Kutta stages
            ! above and is written into f_sp here, at the operator-split
            ! point the element transport occupies; the DIFFUSIVE half is the
            ! implicit step that follows, taken at the advected composition.
            ! The ionization equilibrium below then re-solves the stages,
            ! conserving the new element amounts.  No-op unless he_diffusion
            ! is set (byte-identical when off).
            ! A REFUSED PROJECTION ENDS THE ELEMENT OPERATION: it wrote
            ! nothing (species_advection_project), and the element step is
            ! not called on the composition it refused.
            call element_operation_of_the_attempt(rho, T, f_sp,      &
                                                  dt_loc, J_he_face,  &
                                                  J_metal_face,       &
                                                  as_element_status)

            ! A REFUSED ELEMENT OPERATION. THE STEP CONTROLLER OWNS THE
            ! DECISION (element_operation_disposition, attempted_step.f90,
            ! states it): a failed candidate refuses the attempt in phys
            ! mode and is counted in init mode, the valid composition the
            ! operation received standing; an INVALID ENTRY refuses the
            ! attempt in both modes, so that the complete checkpoint state
            ! is restored instead of marching on from it.
            select case (element_operation_disposition(                   &
                         as_element_status .ne. element_step_accepted,    &
                         as_element_status .eq. element_step_entry_invalid,&
                         run_mode .eq. run_mode_phys))
            case (element_disposition_accepted)
               continue
            case (element_disposition_refuse_attempt)
               as_element_ok = .false.
               exit trial
            case default
               n_element_refused_init = n_element_refused_init + 1
            end select

            ! THE ENTHALPY THE ELEMENT STEP MOVED, in the same step as the
            ! composition it moved.  Helium and hydrogen crossed every face
            ! with different velocities, and the particles carried their
            ! sensible enthalpy with them: the energy equation of the
            ! diffusing mixture has the flux q_d = sum_s h_s J_s
            ! (Cook 2009, eqs. 11-13; interdiffusion_enthalpy_face_flux
            ! states the physics), so every cell the step moved elements
            ! into or out of gains or loses
            !   -dt div(q_d) = -dt [A_+ q_d(+) - A_- q_d(-)]/V
            ! of thermal energy, formed from the very element fluxes the step
            ! carried and on the faces and volumes of the element rows.
            ! The column sum is the difference of the boundary face fluxes,
            ! wherever dt_loc is uniform, as for the element update itself.
            ! Applied before the coupled source step takes the thermal
            ! energy it starts from (u_th_old_csm below), so that step heats
            ! and cools the energy the transport left.  Only for a step whose
            ! composition was accepted: a refused step moved nothing.  The
            ! formation energy of the moved nuclei is not added here: it
            ! rides with them through the formation-energy reference the
            ! coupled source step takes from this composition.
            if (interdiffusion_enthalpy_active() .and.                    &
                as_element_status .eq. element_step_accepted) then
               call interdiffusion_enthalpy_face_flux(T, f_sp, J_he_face, &
                                                      q_id_face,          &
                                                      J_metal_face)
               call interdiffusion_enthalpy_divergence(q_id_face, div_q_id)
               u(3,1:N) = u(3,1:N) - dt_loc(1:N)*div_q_id(1:N)
            endif


            ! Vertical transport of the molecular carriers (H2, OH, H2O,
            ! CO) with their chemistry, in the same operator-split slot the
            ! element diffusion occupies and for the same reason: after the
            ! hydro update, before the ionization solve, which then solves
            ! the remaining stages against the transported partition rather
            ! than recomputing it. No-op unless the oxygen chemistry is on
            ! with its transport (byte-identical when off).
            !
            ! THE INTERVAL IS CALLED DIRECTLY, not through the wrapper.
            ! carrier_transport_interval reports an uncovered interval
            ! instead of stopping, and the step controller turns that into
            ! a rejection of the whole attempted step with the operation
            ! named. The operator's own substep retries are
            ! unchanged and stay inside the operator, which is the right
            ! granularity for them: forcing them up to the outer boundary
            ! would discard rows 1 to 4 for a failure the operator fixes at
            ! a tenth of the cost.
            if (do_profile) tp_b = omp_get_wtime()
            as_carrier_ok = .true.
            call photochemical_transport_step(rho,v,f_sp,dt_loc,          &
                                              as_carrier_status)
            if (do_profile) tp_trans = tp_trans + (omp_get_wtime() - tp_b)

            ! AN EXHAUSTED CARRIER INTERVAL, and what each mode does with
            ! it. The operator's own stop is suppressed for the whole run
            ! (carrier_transport_stop_on_failure = .false., set at startup)
            ! because THE STEP CONTROLLER OWNS THE DECISION: in phys mode an
            ! uncovered interval refuses the whole attempted step, which is
            ! restored and retaken at half dt, and the module stopping first
            ! would take that decision away. In init mode the state is a
            ! numerical iterate, so A3b's own handling stands: the interval
            ! is recorded in the attempts ledger, the march goes on from the
            ! entry carriers, and the carrier history is marked as not
            ! certifiable. The controller does not reject there.
            if (as_carrier_status .eq. carrier_interval_exhausted) then
               as_carrier_ok = .false.
               if (run_mode .eq. run_mode_phys) exit trial
               as_carrier_ok = .true.
            endif

            ! THE ENTHALPY THE CARRIER STEP MOVED, as the element step's
            ! above: the molecular carriers crossed the faces relative to
            ! the rest of their elements, and the carried ionization stages
            ! relative to their own element, and took their sensible
            ! enthalpy with them (diffusive_photochemistry,
            ! molecular_carrier_enthalpy_face_flux and
            ! ionization_stage_enthalpy_face_flux), so the thermal energy of
            ! every cell changes by -dt div(q_car), formed from the carrier
            ! fluxes of the composition the step returned.
            ! The step itself is backward Euler over substeps, so the fluxes
            ! of its end state times dt are the step's own to first order in
            ! dt, and exactly the flux of the stationary energy row at a
            ! fixed point, which is what makes the marching and the
            ! stationary routes solve one energy equation.  The column sum
            ! is sum_j V_j div_q_car(j) = -A_0 q(0) (in the units of the
            ! energy row): q(N) = 0 at the outer face, and q(0) is the
            ! enthalpy the base face exchanges with the lower atmosphere,
            ! nonzero where a handoff states the base partition of a
            ! carrier (H2 in the lower-profile runs) and zero otherwise
            ! (carrier_enthalpy_divergence_of_state and
            ! molecular_carrier_enthalpy_face_flux, diffusive_photochemistry).
            ! Only for an interval the step covered: an exhausted one moved
            ! nothing.
            if (carrier_enthalpy_active() .and.                          &
                as_carrier_status .ne. carrier_interval_exhausted) then
               call carrier_enthalpy_divergence_of_state(rho, T, f_sp,    &
                                                         div_q_car)
               u(3,1:N) = u(3,1:N) - dt_loc(1:N)*div_q_car(1:N)
            endif

            ! Refresh the lagged H(n=2) Balmer source + heating from
            ! the current state before the ionization/energy solve.
            if (use_excited_H) call excited_H_update(T,rho,f_sp,v,exc_rel)


            ! The fixed-volume coupled source step solves composition at T
            ! and u_th(T,c) - u_th_old = dt [heat(c,T) - cool(c,T)].
            ! Transported carriers enter as imposed values. The rates are net
            ! thermal sources and already include collisional transfers of
            ! the formation reservoir; its change is measured separately.
            ! A bounded fixed-point iteration joins the column radiation
            ! sweep to the energy solve. With the semi-implicit solver it
            ! ends only when estimated pair error (or the increment without
            ! an estimate) meets both tolerances; the explicit solver takes
            ! one pass. Exhaustion is a reported status.
            ! See ../EXHALE_v1.00/md/Update_EXHALE_stage2.md section 7 (B3c).
            u_th_old_csm = u(3,:) - 0.5d0*rho*v**2.0d0
            ! The thermal energy the coupled source step starts from, for
            ! the T1.5 closure of that step alone: everything the attempted
            ! step does outside this loop moves the thermal energy too, and
            ! taking the pair here and after the loop separates the two.
            call attempted_step_thermal_energy_before_sources(u)
            call formation_energy_density(rho, f_sp, u_form_csm)
            u_form_old_csm = u_form_csm
            csm_passes  = 0
            csm_dT      = 0.0d0
            csm_dcomp   = 0.0d0
            csm_ok      = .false.
            csm_energy_status = 0
            if (csm_debug) csm_at_rest = .false.
            ! The increment history belongs to one step's pass sequence
            ! and to no other, and so does the extrapolation's own state.
            csm_geom_have_prev  = .false.
            csm_geom_seq_broken = .false.
            csm_err_ok = .false.
            csm_err_T  = 0.0d0
            csm_err_c  = 0.0d0
            csm_x_pending   = .false.
            csm_x_blocked   = .false.
            csm_x_used      = 0
            csm_probe_active = .false.
            csm_probe_replay = .false.

            coupled_source: do i_csm = 1, csm_pass_cap
               csm_passes = i_csm
               f_sp_csm = f_sp

               ! (a) the composition at the current temperature.
               ! The ledger of THIS sweep, so that the marching stop can say
               ! whether the state it is about to call steady rests on a cell
               ! whose composition is not a root of the chemical network
               ! (acceptance classes 4 and 6). Without it the stop makes no
               ! statement
               ! about the chemistry and steady_gates_met rests on its other
               ! three conditions.
               ! A new coupled-loop entry at pass 1; no reuse in an entry with
               ! the fixed-point probe or the geometric extrapolation, and none
               ! in a probe pass (field_spectral_basis_reuse).
               if (spectral_basis_reuse_on)                                 &
                  call spectral_basis_reuse_begin_pass(i_csm,                &
                          csm_probe_active .or. csm_probe_replay,             &
                          .not. (csm_err_probe .or. csm_extrap_on))
               if (do_profile) tp_a = omp_get_wtime()
               call ioniz_eq(T,rho,f_sp,heat,cool,eta,last_sweep,          &
                             rho_recon=rho_rec_csm,                      &
                             transported_state_is_trial=.true.)
               if (do_profile) tp_ion = tp_ion + (omp_get_wtime() - tp_a)
               if (spectral_basis_reuse_on) call spectral_basis_reuse_end_pass()

               if (last_sweep%n_invalid_imposed .gt. 0) then
                  call report_invalid_transported_partition(            &
                       'the attempted source step',last_sweep)
                  as_trial_reason = as_reject_imposed_input
                  as_trial_op = as_op_ioniz_eq
                  exit trial
               endif

               ! A REFUSED MASS PROJECTION REFUSES THE ATTEMPT IN BOTH MODES.
               ! The sweep handed back a composition that does not weigh the
               ! density of the step (above the projection limit, or a
               ! mixture mass that is not a usable number), so there is no
               ! admitted composition for the energy update or any later
               ! operator to read; the initialization leniency is about an
               ! iterate that exists. The controller restores the checkpoint
               ! (which holds f_sp and the sweep's module state) and retakes
               ! the step at half dt.
               if (last_sweep%n_projection_refused .gt. 0) then
                  as_trial_reason = as_reject_mass_projection
                  as_trial_op     = as_op_ioniz_eq
                  exit trial
               endif

               ! Evaluate partial densities, ne and n_tot (single policy point)
               call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,  &
                                          nheiii,nheiTR,nm,ne,n_tot)

               ! T2.2: the species mass sum against the density the step was
               ! given.  Under the declared convention (the electron mass is
               ! carried with its ion) an ionization moves no mass between
               ! species, so this is a statement about the element budget of
               ! the sweep and not about the ionization state.  It is
               ! measured, reported and never applied.
               csm_mass_resid = maxval(abs(rho_rec_csm(1:N) - rho(1:N))    &
                                       /max(rho(1:N), 1.0d-99))
               if (csm_mass_resid .gt. csm_mass_resid_run) then
                  csm_mass_resid_run  = csm_mass_resid
                  csm_mass_resid_step = marching_step
               endif

               ! The formation/excitation reservoir of the composition just
               ! returned, and its change over the step.  p0 = n0 kB T0 is
               ! the code's energy-density unit.
               call formation_energy_density(rho, f_sp, u_form_csm)
               du_form_csm = (u_form_csm - u_form_old_csm)/p0
               csm_uform_frac = maxval(abs(du_form_csm(1:N)))              &
                  /max(maxval(abs(dt_loc(1:N)*(heat(1:N)-cool(1:N)))),     &
                       1.0d-99)
               ! Step 0 is excluded: there the composition jumps from the
               ! initial condition to its equilibrium, which is not a step of
               ! the trajectory and would set this record for the whole run.
               if (marching_step .gt. 0 .and. csm_uform_frac .gt. csm_uform_frac_run)&
                  csm_uform_frac_run = csm_uform_frac

               ! Close u_th(T,c) - u_th_old = dt [heat(c,T)-cool(c,T)] at
               ! this composition. heat and cool are net thermal sources:
               ! photoheating deposits h nu - E_th, collisional ionization
               ! removes E_th, and reaction terms carry their formation
               ! energy transfers. Adding sum_s eps_s dn_s here would count
               ! those transfers twice and charge photons' ionization energy
               ! to the thermal pool. The cold wasp_full comparison drove
               ! base T to 23.6 K instead of 2358 K. A total-energy
               ! reservoir row requires redefining heat/cool.
               ! See ../EXHALE_v1.00/md/Update_EXHALE_stage2.md section 7 (B3c).
               if (use_semi_implicit_energy) then
                  if (do_profile) tp_b = omp_get_wtime()
                  call solve_energy_semi_implicit(u,W,dt_loc,heat,cool,    &
                          f_sp,marching_step,status=csm_energy_status,             &
                          T_start=T, u_th_old=u_th_old_csm)
                  if (do_profile)                                          &
                     tp_energy = tp_energy + (omp_get_wtime() - tp_b)
                  T_csm_prev = T
                  call comp_T_from_p(W(3,:),n_tot,ne,T)
                  csm_dT_cell(1:N) = abs(T(1:N) - T_csm_prev(1:N))         &
                                     /max(abs(T(1:N)), 1.0d-99)
                  csm_dT = maxval(csm_dT_cell(1:N))
               else
                  ! The explicit forward-Euler update
                  ! ("Energy solver: Explicit"), on the same energy row and
                  ! with the same anchor u_th_old, so the projection is gone
                  ! from this path too. ONE PASS, and that is what the option
                  ! means: an explicit update evaluates its source at the
                  ! state the step starts from, and iterating it to a fixed
                  ! point would make it implicit and no longer the update the
                  ! key asks for. The pair it returns is therefore not a
                  ! fixed point, which is the accuracy the option chooses.
                  u(3,:) = u_th_old_csm + 0.5d0*rho*v**2.0d0               &
                         + dt_loc*(heat - cool)
                  T_csm_prev = T
                  call U_to_W(u,W)
                  call comp_T_from_p(W(3,:),n_tot,ne,T)
                  csm_dT_cell(1:N) = abs(T(1:N) - T_csm_prev(1:N))         &
                                     /max(abs(T(1:N)), 1.0d-99)
                  csm_dT = maxval(csm_dT_cell(1:N))
                  csm_ok = .true.
                  exit coupled_source
               endif

               do j = 1, N
                  csm_dc_cell(j) = maxval(abs(f_sp(j,:) - f_sp_csm(j,:)))
               enddo
               csm_dcomp = maxval(csm_dc_cell(1:N))

               ! (c) THE ERROR THE PAIR STILL CARRIES, from the geometric
               ! decay of this step's own pass sequence.  It is measured
               ! before the stopping test because the test is a statement
               ! about that error and not about the last step towards it.
               call coupled_pair_geometric_error_estimate

               if (csm_debug) then
                  ! How many cells are still moving, and where the worst
                  ! one is: the pass count of the whole grid is set by that
                  ! cell alone, so a global maximum on its own does not say
                  ! what the iteration is waiting for.
                  csm_n_moving = sum(merge(1, 0,                           &
                                     csm_dT_cell(1:N) .gt. csm_T_tol       &
                                .or. csm_dc_cell(1:N) .gt. csm_comp_tol))
                  ! Wake-ups: cells that were at rest after the previous
                  ! pass and moved again on this one. They are the cells a
                  ! cell-local skip would have frozen at a state that is not
                  ! the fixed point.
                  csm_n_woke = sum(merge(1, 0, csm_at_rest(1:N) .and.      &
                                    (csm_dT_cell(1:N) .gt. csm_T_tol       &
                                .or. csm_dc_cell(1:N) .gt. csm_comp_tol)))
                  csm_at_rest(1:N) = .not.                                 &
                                    (csm_dT_cell(1:N) .gt. csm_T_tol       &
                                .or. csm_dc_cell(1:N) .gt. csm_comp_tol)
                  ! errT and errC are what the stopping test is taken
                  ! on: the estimated remaining error where the sequence
                  ! gives one (est=T) and the increment itself where it
                  ! does not.  The moving count is still counted against
                  ! the increment, because it says which cells are still
                  ! moving and not which are still in error.
                  write(*,'(a,i0,a,i0,a,es10.3,a,es10.3,a,es10.3,a,'//    &
                        'es10.3,a,l1,a,i0,a,i0,a,i0,a,i0)')                &
                     ' CSMDBG step ', marching_step, ' pass ', i_csm, ' dT= ',     &
                     csm_dT, ' dC= ', csm_dcomp, ' errT= ', csm_err_T,     &
                     ' errC= ', csm_err_c, ' est= ', csm_err_ok,           &
                     ' moving= ', csm_n_moving, ' worstT= ',               &
                     maxloc(csm_dT_cell(1:N), 1), ' worstC= ',             &
                     maxloc(csm_dc_cell(1:N), 1), ' woke= ', csm_n_woke
               endif
               ! (d) THE STOPPING TEST, on the error the pair carries in
               ! each of the two norms: the estimate where the sequence
               ! gives one, the last increment where it does not.  The two
               ! detours are the probe's: a probe pass runs the same
               ! sequence on to csm_probe_tol so that the accepted state's
               ! distance to the fixed point can be MEASURED, and the
               ! replay pass after it retakes the accepted pass from the
               ! state that pass started from, so the trajectory is the
               ! trajectory of a run without the probe.
               if (csm_probe_replay) then
                  csm_stop = .true.
               elseif (csm_probe_active) then
                  csm_stop = (csm_dT .le. csm_probe_tol .and.             &
                              csm_dcomp .le. csm_probe_tol)               &
                             .or. i_csm .ge. csm_pass_cap - 1
               else
                  csm_stop = csm_err_T .le. csm_T_tol .and.               &
                             csm_err_c .le. csm_comp_tol
               endif

               if (csm_stop) then
                  if (csm_probe_replay) then
                     ! The accepted pass again, from the pair it was taken
                     ! from, so that everything it wrote is what leaves the
                     ! loop.  The pass count reported is the accepted one:
                     ! the probe's passes are diagnostic and belong to no
                     ! trajectory.
                     csm_probe_replay = .false.
                     csm_passes       = csm_probe_pass_accepted
                     csm_ok           = .true.
                     exit coupled_source
                  elseif (csm_probe_active) then
                     if (csm_dT .gt. csm_probe_tol .or.                   &
                         csm_dcomp .gt. csm_probe_tol)                    &
                        n_csm_probe_stall = n_csm_probe_stall + 1
                     call coupled_pair_fixed_point_distance
                     csm_probe_active = .false.
                     csm_probe_replay = .true.
                     T    = csm_probe_T_entry
                     f_sp = csm_probe_f_entry
                     cycle coupled_source
                  endif
                  ! From here the pass that met the test is a pass of the
                  ! trajectory, so its exit goes in the run's ledger:
                  ! which of the two bounds it was taken on.  An exit on
                  ! the estimate is a statement about the error; an exit
                  ! on the increment is the stricter statement the loop
                  ! falls back to.  It is counted here and not at the
                  ! probe's replay exit, which retakes this same pass.
                  if (csm_err_ok) then
                     n_csm_exit_est = n_csm_exit_est + 1
                  else
                     n_csm_exit_incr = n_csm_exit_incr + 1
                  endif
                  if (csm_err_probe .and.                                 &
                      i_csm .le. csm_pass_cap - 3) then
                     csm_probe_T_acc   = T
                     csm_probe_f_acc   = f_sp
                     csm_probe_T_entry = T_csm_prev
                     csm_probe_f_entry = f_sp_csm
                     csm_probe_pass_accepted = i_csm
                     csm_probe_active  = .true.
                     cycle coupled_source
                  endif
                  csm_ok = .true.
                  ! An extrapolated state that the stopping test met on the
                  ! very next pass: the passes the plain iteration would
                  ! have spent walking down to the tolerance are the ones
                  ! this saved, and counting these is the only honest
                  ! measure of what the extrapolation bought.
                  if (csm_x_pending) n_csm_x_exit = n_csm_x_exit + 1
                  exit coupled_source
               endif

               ! THE PASS BUDGET OF THE TRAJECTORY IS csm_max_pass
               ! WHETHER OR NOT THE PROBE IS ON.  The probe's own passes
               ! run past that budget on purpose, and letting them spend it
               ! would change which state a capped step accepts, so the
               ! exhaustion is taken here and not from the DO bound.
               if (.not. csm_probe_active .and. .not. csm_probe_replay     &
                   .and. i_csm .ge. csm_max_pass) exit coupled_source

               ! (e) THE GEOMETRIC LIMIT OF THE SEQUENCE AS THE NEXT
               ! ITERATE, taken only on a pass that did NOT satisfy the
               ! test above, so that the state which leaves the loop is
               ! always the state of a pass that met the test.  A candidate
               ! taken on the previous pass has its verdict read first,
               ! from the increment the pass just measured.  A probe pass
               ! never takes one: its sequence is being walked to the end
               ! on purpose.
               if (csm_extrap_on .and. .not. csm_probe_active .and.       &
                   .not. csm_probe_replay) then
                  if (csm_x_pending) then
                     call coupled_pair_extrapolation_verdict
                     csm_x_pending = .false.
                  endif
                  if (.not. csm_x_blocked) call coupled_pair_geometric_limit
               endif

               ! (f) This pass's increment becomes the history the next
               ! pass's estimate is taken from, unless the sequence has
               ! been broken deliberately -- the extrapolation moved the
               ! pair, or undid such a move -- in which case a fresh pair
               ! has to be collected before another estimate can be taken.
               if (csm_geom_seq_broken) then
                  csm_geom_have_prev  = .false.
                  csm_geom_seq_broken = .false.
               else
                  csm_geom_eT_prev(1:N)   = csm_geom_eT(1:N)
                  csm_geom_ec_prev(1:N,:) = csm_geom_ec(1:N,:)
                  csm_geom_have_prev = .true.
               endif

            enddo coupled_source
            ! The other end of that pair, with the source the loop settled
            ! on.  dt_loc and not dt: a local-dt run advances each cell by
            ! its own interval.
            call attempted_step_thermal_energy_after_sources(u, dt_loc,    &
                                                             heat, cool)

            ! WHAT THIS PASS'S NONLINEAR SOLVES LEFT BEHIND, for the
            ! integration-error estimate to judge itself against: the
            ! coupled pair's remaining composition and temperature errors
            ! in their own norms, and the relative row imbalance the
            ! carrier system stopped at. Recorded on every step; read only
            ! inside a sampled macrostep.
            call carrier_transport_diagnostics(ct_steps, ct_resid,        &
                                               ct_nlim, ct_worst)
            ! CELL BY CELL. csm_err_c and csm_err_T are the pair's error in
            ! the max norm of the whole grid; the estimate compares a
            ! difference at ONE cell, so the error handed over is the same
            ! estimate formed at each cell: the safety-factored geometric
            ! factor the loop measured, on that cell's own increment. The
            ! factor is read back from the two numbers the loop already
            ! carries rather than recomputed, so the two cannot disagree.
            if (csm_dcomp .gt. 0.0d0) then
               csm_inner_fac = csm_err_c/csm_dcomp
            else
               csm_inner_fac = 1.0d0
            endif
            csm_inner_c = csm_inner_fac*csm_dc_cell
            if (csm_dT .gt. 0.0d0) then
               csm_inner_fac = csm_err_T/csm_dT
            else
               csm_inner_fac = 1.0d0
            endif
            csm_inner_T = csm_inner_fac*csm_dT_cell
            call attempted_step_note_inner_error(csm_inner_c, csm_inner_T,&
                                                 ct_resid)

            n_csm_passes_total = n_csm_passes_total + csm_passes
            n_csm_calls = n_csm_calls + 1
            if (csm_passes .gt. n_csm_passes_worst) then
               n_csm_passes_worst = csm_passes
               n_csm_worst_step   = marching_step
            endif
            if (.not. csm_ok) then
               n_csm_iter_cap = n_csm_iter_cap + 1
               if (n_csm_iter_cap .le. 5)                                  &
                  write(*,'(a,i0,a,i0,a,es10.3,a,es10.3)')                 &
                    ' (coupled source step) pass cap reached at step ',    &
                    marching_step, ' after ', csm_passes,                          &
                    ' passes: dT/T= ', csm_dT, '  dcomp= ', csm_dcomp
            endif

            ! THE ENERGY UPDATE REFUSES THE ATTEMPT IN BOTH MODES. A
            ! status other than ENERGY_UPDATE_OK means the solve found no
            ! temperature at all for at least one cell: nothing was
            ! assembled from it, so there is no state to march on. The
            ! leniency the initialization mode grants elsewhere is about an
            ! iterate that exists, and a temperature that does not exist is
            ! not one. The controller restores the checkpoint and retakes
            ! the step at half dt.
            if (csm_energy_status .ne. ENERGY_UPDATE_OK) then
               as_trial_reason = as_reject_energy
               as_trial_op     = as_op_energy
               exit trial
            endif

            ! A coupled step that did not reach its fixed point is a state
            ! whose composition and temperature do not belong to each other.
            ! In phys mode that refuses the attempt, and the controller
            ! retakes it at half dt; in init mode the state is a numerical
            ! iterate, the exhaustion is recorded above
            ! and the march goes on. Unlike the energy failure above, the
            ! pair the loop returns IS a state: both halves were solved, and
            ! what the cap says is that they have not stopped moving.
            if (.not. csm_ok .and. run_mode .eq. run_mode_phys) then
               as_trial_reason = as_reject_source_fixed_point
               as_trial_op     = as_op_ioniz_eq
               exit trial
            endif

            if (update_map_n .gt. 0) then
               u_umB = u
               update_map_dfsp = maxval(abs(f_sp(1:N,:) - f_sp_umSave(1:N,:)))
            endif

		call Apply_BC(u)


            if (update_map_n .gt. 0) u_umC = u

            ! Molecular transport (viscous momentum diffusion + its
            ! dissipation + heat conduction), Crank-Nicolson, as an
            ! operator-split stage. The spatial operators are the same ones
            ! assemble_residual subtracts, so the fixed point of the marching
            ! loop is the zero of the steady residual the Newton solver drives
            ! down. No-op unless "Viscosity:"/"Conduction:" were given, so a
            ! run without those keys is byte-identical to the inviscid code.
            ! Serial: the tridiagonal solves recur along r.
            ! A FAILED STAGE REFUSES THE ATTEMPT IN BOTH MODES, as a failed
            ! energy update does: the stage returned no state (a solved
            ! temperature below the floor, a non-finite value, a broken
            ! elimination), so there is nothing to march on. The
            ! controller restores the checkpoint and retakes the step at
            ! half dt; the Crank-Nicolson overshoot that drives a cell below
            ! the floor shrinks with the step (viscous_conduction.f90,
            ! header section 5).
            if (transport_active()) then
               call U_to_W(u,W)
               rho = W(1,:);  v = W(2,:);  p = W(3,:)
               call comp_T_from_p(p,n_tot,ne,T)
               call viscous_conduction_step(u,W,T,n_tot+ne,f_sp,dt_loc,       &
                                            marching_step,                    &
                                            status=cond_stage_status)
               if (cond_stage_status .ne. CONDUCTION_OK) then
                  as_trial_reason = as_reject_conduction
                  as_trial_op     = as_op_conduction
                  exit trial
               endif
               call Apply_BC(u)
            endif


            if (update_map_n .gt. 0) u_umD = u

            ! Periodic Shapiro low-pass filter to damp the gravity-unbalanced
            ! sound waves (base breathing), as in CETIMB (Koskinen et al. 2013a).
            if (shapiro_eps .gt. 0.0d0 .and.                             &
                mod(marching_step, shapiro_every) .eq. 0) then
               call shapiro_filter(u)
               call Apply_BC(u)
               ! THE FILTER IS RECORDED AS A VALIDITY STATE. The filter
               ! alters the adopted state with no source term behind it, so
               ! an active filter is a validity state of every step it runs
               ! on. It is carried inside the trial until the energy it
               ! removes is budgeted.
               n_shapiro_applied = n_shapiro_applied + 1
            endif


            exit trial
            enddo trial

            ! ============ THE ADOPTION BOUNDARY ============
            ! The first point at which the physical state of the step is
            ! complete: row 12 is the last operation that writes u, and
            ! everything below only reads it. The acceptance predicate is
            ! evaluated here, on the trial state.
            ! ONE evaluation of the primitive state, not two. The
            ! post-adoption block below reads exactly these arrays: calling
            ! U_to_W, get_species_densities and comp_T_from_p a second time
            ! there would put the caloric composition through
            ! caloric_state_from_composition twice in one step, and the two
            ! passes are not the same arithmetic when the mixture is
            ! molecular.
            ! The composition comes first: a trial that left early (a
            ! refused element or carrier step) changed f_sp after its last
            ! get_species_densities, and that call refreshes the caloric
            ! mixture U_to_W reads. On a trial that ran to its end f_sp is
            ! the composition of the chemistry stage.
            rho = u(1,:)
            call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,      &
                                       nheiii,nheiTR,nm,ne,n_tot)
            call U_to_W(u,W)
            rho = W(1,:)
            v   = W(2,:)
            p   = W(3,:)
            call comp_T_from_p(p,n_tot,ne,T)

            if (as_trial_reason .ne. 0) then
               ! The trial left early at an operation that knows its own
               ! reason: the coupled source step of rows 7 to 9.
               as_verd%accepted  = .false.
               as_verd%reason    = as_trial_reason
               as_verd%operation = as_trial_op
               if (as_trial_reason .eq. as_reject_energy) then
                  as_verd%what   = 'the energy update found no'//          &
                                   ' temperature for at least one cell'
               else if (as_trial_reason .eq. as_reject_mass_projection) then
                  as_verd%jworst  = last_sweep%projection_refusal_cell
                  as_verd%measure = last_sweep%projection_refusal_measure
                  as_verd%tol     = ieq_mass_projection_refuse
                  if (last_sweep%projection_cause .eq.                     &
                      ieq_projection_cause_unusable) then
                     as_verd%what = 'the mixture mass of a cell is not a'//&
                                    ' usable number'
                  else
                     as_verd%what = 'the composition differs from the'//   &
                                    ' density by more than the limit'
                  endif
               else if (as_trial_reason .eq. as_reject_imposed_input) then
                  as_verd%what = 'invalid imposed transported fraction: '// &
                       trim(last_sweep%invalid_imposed_species)
                  as_verd%jworst = last_sweep%invalid_imposed_cell
                  as_verd%kworst = 0
                  as_verd%measure = last_sweep%invalid_imposed_excess
                  ! The measure is already the excess ABOVE the allowed
                  ! closure rounding, in element-nucleus fraction units.
                  as_verd%tol = 0.0d0
               else if (as_trial_reason .eq. as_reject_conduction) then
                  call conduction_reason_text(conduction_last_reason,      &
                                              cond_reason_text)
                  write(as_verd%what,'(A,A,I0)') 'transport stage: ',      &
                       trim(cond_reason_text)//', cell ',                 &
                       conduction_last_cell
               else if (as_trial_reason .eq.                               &
                        as_reject_bisected_sampled_pass) then
                  write(as_verd%what,'(A,I0,A)') 'the pass took ',         &
                       n_dt_halve, ' positivity bisection(s), so it does'//&
                       ' not cover its prescribed interval (H or H/2)'
               else
                  as_verd%what   = 'the temperature and the composition'// &
                                   ' were still moving at the pass cap'
               endif
            else if (hydro_bisections_exhausted) then
               ! The trial left early: the nested positivity retry exhausted
               ! its own budget of bisections.
               as_verd%accepted  = .false.
               as_verd%reason    = as_reject_hydro_stage
               as_verd%operation = as_op_hydro
               as_verd%what      = 'the nested positivity retry'//         &
                                   ' exhausted its bisections'
            else if (.not. as_element_ok) then
               as_verd%accepted  = .false.
               as_verd%reason    = as_reject_element
               as_verd%operation = as_op_diffusion
               as_verd%what      = 'the element step refused its'//      &
                                   ' candidate: '//                       &
                                   trim(element_step_outcome_text(       &
                                        as_element_status))
            else if (.not. as_carrier_ok) then
               as_verd%accepted  = .false.
               as_verd%reason    = as_reject_carrier
               as_verd%operation = as_op_carriers
               as_verd%what      = 'the carrier transport interval was'//  &
                                   ' not covered'
            else
               call attempted_step_evaluate(as_chk, u, W, T, f_sp, heat,  &
                        cool, dt, u_hyd, L_hyd,                           &
                        n_cells_without_chemical_root(last_sweep%acc_n),  &
                        as_carrier_ok, as_verd)
            endif

            ! THE ENERGY IDENTITY: a
            ! sum over cells of the thermal energy change of the COUPLED
            ! SOURCE STEP ALONE against the source that step carries,
            ! printed every step in phys mode and a GATE there -- a failed
            ! closure refuses the attempt with as_reject_source_energy at
            ! operation 9.  The residual is the closure of that source step
            ! and not the size of a composition projection, which
            ! row 8 does not make.  d_u_th_transport is the thermal energy
            ! every other operation of the attempted step moved, measured
            ! between the two energies the loop is bracketed by rather than
            ! modeled, and it is on the right of the identity because T1.5
            ! constrains a local source step at fixed volume and fixed mass.
            ! d_u_form is the formation reservoir's own change, reported
            ! beside the row and not a term of it (the heating and cooling
            ! already carry every collisional transfer).
            print_energy_rows = .not.as_verd%accepted
            if (marching_diagnostic_interval .gt. 0) &
               print_energy_rows = print_energy_rows.or. &
                  mod(n_steps_accepted+1,marching_diagnostic_interval).eq.0
            if (print_energy_rows) call write_physical_energy_rows(marching_step)

            if (as_verd%accepted) exit outer_attempt

            ! ---- A REJECTED ATTEMPT ----
            call attempted_step_note_step(as_verd)
            ! WHICH TRANSACTION CARRIES THE RETRY BUDGET. Outside a sampled
            ! macrostep the unit is the single step, and the retry shortens
            ! its dt in place. Inside one the unit is the macrostep: the
            ! three passes must share the endpoint t + H, so a shorter
            ! interval in one pass is not admissible and the whole
            ! transaction restarts at a shorter H.
            if (n_err_passes .eq. 3) then
               n_retry_now = n_macro_retry
            else
               n_retry_now = n_step_retry
            endif
            if (n_retry_now .eq. 0)                                       &
               n_steps_with_rejection = n_steps_with_rejection + 1
            ! The history this transaction is building: which interval
            ! was tried, and what refused it. The interval recorded is the
            ! one the retry budget is spent on, so inside a sampled
            ! macrostep it is H and not the half a pass covered. Read only
            ! by the exhaustion report.
            if (n_retry_now .ge. 0 .and.                                  &
                n_retry_now .le. n_step_retry_max) then
               if (n_err_passes .eq. 3) then
                  as_hist_dt(n_retry_now)  = dt_macro
               else
                  as_hist_dt(n_retry_now)  = dt
               endif
               as_hist_reason(n_retry_now) = as_verd%reason
               as_hist_op(n_retry_now)     = as_verd%operation
            endif
            write(*,'(A,I0,A,A,A,A)') '   step ', marching_step,                  &
                 ' REFUSED at ', trim(attempted_step_operation_text(      &
                 as_verd%operation)), ': ',                               &
                 trim(attempted_step_reason_text(as_verd%reason))
            if (as_verd%jworst .gt. 0)                                    &
               write(*,'(A,I0,A,I0,A,ES12.5,A,ES12.5)')                   &
                    '     cell ', as_verd%jworst, ', row ',               &
                    as_verd%kworst, ', measure ', as_verd%measure,        &
                    ', tolerance ', as_verd%tol

            if (n_retry_now .ge. n_step_retry_max)                       &
               call stop_on_exhausted_retry_budget

            if (n_err_passes .eq. 3) then
               ! A REFUSAL INSIDE A SAMPLED MACROSTEP REJECTS THE WHOLE
               ! TRANSACTION. Shortening this pass would leave the three
               ! passes covering different intervals, and their difference
               ! would then not be a temporal error at a common time, so
               ! the state the macrostep began at is restored, H is
               ! shortened, and both comparison trajectories are recomputed
               ! from that state. No physical accumulation and no counter
               ! of the clock has moved: the adoption boundary is below the
               ! macrostep loop.
               call attempted_step_checkpoint_restore(as_entry, u, f_sp,  &
                                                      heat, cool, eta)
               if (.not. attempted_step_checkpoint_matches(as_entry, u,   &
                        f_sp, heat, cool, eta, as_bad_item)) then
                  write(*,'(A,A)') ' ATTEMPTED-STEP RESTORE INCOMPLETE:'//&
                       ' first item that did not come back: ',            &
                       trim(as_bad_item)
                  error stop 1
               endif
               call rebuild_state_from_checkpoint
               dt_reduced = attempted_step_reduced_dt(dt_macro,           &
                                                      as_verd%reason)
               ! In seconds, the unit the clock is printed in, so that
               ! the interval refused and the interval the clock later
               ! accepts are the same kind of number.
               write(*,'(A,I0,A,A,A,A,A,ES23.16,A,ES23.16)')              &
                    '   macrostep-reject: step=', marching_step, ' pass=',        &
                    trim(err_pass_name), ' reason=',                      &
                    trim(attempted_step_reason_text(as_verd%reason)),     &
                    ' H=', dt_macro*R0/v0,                                &
                    ' H_new=', dt_reduced*R0/v0
               if (dt_macro .gt. 0.0d0)                                   &
                  dtloc_macro = dtloc_macro*(dt_reduced/dt_macro)
               dt_macro = dt_reduced
               n_macro_retry = n_macro_retry + 1
               dt_bounded_by_rejection = .true.
               cycle macrostep
            endif

            call attempted_step_checkpoint_restore(as_chk, u, f_sp, heat, &
                                                   cool, eta)
            ! THE ROUND TRIP IS NOT ASSUMED. A restore that missed an item
            ! is a silent corruption of the next attempt, so it is checked
            ! here and it is loud.
            if (.not. attempted_step_checkpoint_matches(as_chk, u, f_sp,  &
                     heat, cool, eta, as_bad_item)) then
               write(*,'(A,A)') ' ATTEMPTED-STEP RESTORE INCOMPLETE:'//   &
                    ' first item that did not come back: ',               &
                    trim(as_bad_item)
               error stop 1
            endif
            call rebuild_state_from_checkpoint
            dt_reduced = attempted_step_reduced_dt(dt, as_verd%reason)
            if (dt .gt. 0.0d0) dt_loc = dt_loc*(dt_reduced/dt)
            dt = dt_reduced
            n_step_retry = n_step_retry + 1
            dt_bounded_by_rejection = .true.

            enddo outer_attempt
            enddo err_pass

            if (n_err_passes .eq. 3) then
               ! e = the local error of the FULL step this macrostep
               ! keeps, over its tolerance: the difference between the step
               ! at H and the two at H/2, divided by (1 - 2**-p) for the
               ! retained trajectory and by the row's own scale. p is the
               ! order of the ROW'S CLASS in the complete split step,
               ! one for the conservative rows and for the transported
               ! fractions, three for the electron fraction and the
               ! temperature (attempted_step.f90, err_order_p); the class
               ! whose lower bound the gate reads also sets the exponent of
               ! the reduction a refusal applies.
               call attempted_step_error_estimate(u_err_full,             &
                         f_sp_err_full, T_err_full, ne_err_full,          &
                         u, f_sp, T, ne, as_est)
               e_err  = as_est%e_resolved
               je_err = as_est%jworst
               ke_err = as_est%kworst
               write(*,'(A,I0,A,ES12.5,A,ES12.5,A,ES12.5,A,A,A,I0,'//    &
                     'A,I0,A,L1,A,A,A,I0)')                               &
                    '   integration-error estimate: step=', marching_step,        &
                    ' e=', as_est%e, ' e_lower=', as_est%e_lower,         &
                    ' e_upper=', as_est%e_upper,                          &
                    ' class=', trim(err_class_name(max(1,                 &
                                    as_est%worst_class))),                &
                    ' cell=', as_est%jworst, ' row=', as_est%kworst,      &
                    ' resolved=', as_est%resolved,                        &
                    ' deciding=', trim(err_class_name(max(1,              &
                                    as_est%deciding_class))),             &
                    ' p=', err_order_p(max(1, as_est%deciding_class))
               ! ONE LINE PER ROW CLASS, so that a rejection can be read
               ! back to the physics that caused it and a class that
               ! carries no difference is visibly absent.
               if (trace_step_clock) then
                  do i_ecl = 1, n_err_class
                     if (.not. as_est%class_present(i_ecl)) cycle
                     write(*,'(A,A,A,ES12.5,A,ES12.5,A,ES12.5,'//         &
                           'A,I0,A,I0,A,L1)')                             &
                          '     err-class: ',                             &
                          trim(err_class_name(i_ecl)), ' e=',             &
                          as_est%e_class(i_ecl), ' diff=',                &
                          as_est%d_class(i_ecl), ' scale=',               &
                          as_est%s_class(i_ecl), ' cell=',                &
                          as_est%j_class(i_ecl), ' row=',                 &
                          as_est%k_class(i_ecl), ' resolved=',            &
                          as_est%class_resolved(i_ecl)
                  enddo
               endif
               ! AN UNRESOLVED ESTIMATE JUDGES NOTHING. Where the inner
               ! nonlinear error of the passes is not below
               ! err_inner_fraction of the difference measured, the
               ! difference is the solvers' own error and not a temporal
               ! discretization error, so refusing on it would be a false
               ! rejection and accepting on it a false acceptance. The
               ! macrostep is adopted, the outcome is named, and the run
               ! reports how many of its steps were adopted this way: a
               ! trajectory with unresolved estimates in it is not an
               ! error-controlled trajectory.
               if (.not. as_est%resolved) then
                  write(*,'(A,I0,A,A,A,ES12.5,A,ES12.5,A,ES12.5)')        &
                       '   integration-error UNRESOLVED: step=', marching_step,   &
                       ' first unresolved class=',                        &
                       trim(err_class_name(max(1,                         &
                            as_est%unresolved_class))),                   &
                       ' inner/difference=',                              &
                       as_est%inner_over_difference,                      &
                       ' required below ', err_inner_fraction,            &
                       ' e_upper=', as_est%e_upper
               endif
               if (.not. ieee_is_finite(e_err) .or. e_err .gt. 1.0d0) then
                  ! THE ESTIMATE IS A REJECTION CRITERION. A scaled error
                  ! above one says the macrostep did not resolve the
                  ! trajectory to the tolerance it claims, so the state the
                  ! macrostep began at is restored and the whole
                  ! transaction is retaken at a shorter H. A NONFINITE
                  ! estimate is the same rejection and not a stop: the two
                  ! trajectories differing by a nonfinite amount is a
                  ! statement about this interval, not about the state,
                  ! and a state from which no interval works reaches the
                  ! named exhaustion above through the same retry budget.
                  ! The reduction policy uses the estimate only when it is
                  ! finite (attempted_step_reduced_dt).
                  as_verd%accepted  = .false.
                  as_verd%reason    = as_reject_int_error
                  as_verd%operation = as_op_boundary
                  as_verd%what      = 'the two comparison trajectories'// &
                                      ' of this macrostep differ by more'&
                                      //' than its tolerance'
                  err_pass_name = 'the error estimate'
                  call attempted_step_note_step(as_verd)
                  n_retry_now = n_macro_retry
                  if (n_retry_now .eq. 0)                                 &
                     n_steps_with_rejection = n_steps_with_rejection + 1
                  if (n_retry_now .ge. 0 .and.                            &
                      n_retry_now .le. n_step_retry_max) then
                     as_hist_dt(n_retry_now)     = dt_macro
                     as_hist_reason(n_retry_now) = as_reject_int_error
                     as_hist_op(n_retry_now)     = as_op_boundary
                  endif
                  if (n_retry_now .ge. n_step_retry_max)                  &
                     call stop_on_exhausted_retry_budget
                  call attempted_step_checkpoint_restore(as_entry, u,     &
                                                         f_sp, heat,      &
                                                         cool, eta)
                  ! THE ROUND TRIP IS NOT ASSUMED here either: the next
                  ! macrostep is computed from this state.
                  if (.not. attempted_step_checkpoint_matches(as_entry,   &
                           u, f_sp, heat, cool, eta, as_bad_item)) then
                     write(*,'(A,A)') ' ATTEMPTED-STEP RESTORE'//         &
                          ' INCOMPLETE: first item that did not come'//   &
                          ' back: ', trim(as_bad_item)
                     error stop 1
                  endif
                  call rebuild_state_from_checkpoint
                  dt_reduced = attempted_step_reduced_dt(dt_macro,        &
                                                    as_reject_int_error)
                  write(*,'(A,I0,A,A,A,A,A,ES23.16,A,ES23.16)')           &
                       '   macrostep-reject: step=', marching_step, ' pass=',     &
                       trim(err_pass_name), ' reason=',                   &
                       trim(attempted_step_reason_text(                   &
                            as_reject_int_error)),                        &
                       ' H=', dt_macro*R0/v0,                             &
                       ' H_new=', dt_reduced*R0/v0
                  if (dt_macro .gt. 0.0d0)                                &
                     dtloc_macro = dtloc_macro*(dt_reduced/dt_macro)
                  dt_macro = dt_reduced
                  n_macro_retry = n_macro_retry + 1
                  dt_bounded_by_rejection = .true.
                  cycle macrostep
               endif
               ! THE STARTING FRACTION OF THE NEXT SAMPLE, predicted from
               ! this accepted estimate only when it is resolved (an
               ! unresolved estimate judged nothing and predicts nothing),
               ! and committed only when this step is adopted below.
               if (as_est%resolved .and. dt_nominal_of_step .gt. 0.0d0) then
                  start_fraction_after_adoption =                         &
                     attempted_step_predicted_start_fraction(             &
                        dt_macro/dt_nominal_of_step)
                  start_fraction_pending = .true.
               endif
               ! THE TRAJECTORY THE RUN KEEPS IS THE ONE AT H, which is
               ! the state the acceptance predicate was evaluated on and
               ! the state the estimate above refers to; the two half steps
               ! were the measurement, not the step.
               call attempted_step_checkpoint_restore(as_full, u, f_sp,   &
                                                      heat, cool, eta)
               as_verd = as_verd_full
               call rebuild_state_from_checkpoint
               dt = dt_macro;  dt_loc = dtloc_macro
               error_estimate_seconds = error_estimate_seconds            &
                                        + (omp_get_wtime() - t_err0)
            endif

            exit macrostep
            enddo macrostep

            ! THE STEP IS ADOPTED HERE, and this is the only place the
            ! physical clock moves. Physical time advances by the GLOBAL dt of
            ! the step that was accepted -- never by the minimum pseudo-step,
            ! which belongs to no single trajectory, and never by an
            ! attempt the controller threw away, whose state the run does
            ! not keep.
            n_steps_accepted = n_steps_accepted + 1
            dt_last_accepted = dt
            if (start_fraction_pending) then
               sample_start_fraction  = start_fraction_after_adoption
               start_fraction_pending = .false.
            endif
            ! The code's time unit is R0/v0 (dr_j is in R0, v in v0), so
            ! the increment is stated in seconds here and the header needs
            ! no unit of its own.
            if (run_mode .eq. run_mode_phys) t_phys = t_phys + dt*R0/v0
            ! The state hash is the same functional the rollback test
            ! reads, so an exhaustion's restored state and the last state
            ! the clock accepted are comparable numbers.
            if (trace_step_clock)                                         &
               write(*,'(A,I0,A,I0,A,I0,A,I0,A,ES23.16,A,ES23.16,'//      &
                     'A,ES23.16)')                                        &
                    '   step-clock: count=', marching_step,                       &
                    ' outer_attempts=', n_outer_attempts,                 &
                    ' attempted=', n_steps_attempted,                     &
                    ' accepted=', n_steps_accepted,                       &
                    ' dt=', dt*R0/v0, ' t_phys=', t_phys,                 &
                    ' state=', attempted_step_checkpoint_checksum(u,      &
                                        f_sp, heat, cool, eta)

            if (update_map_n .gt. 0) call update_map_end_step

            ! The primitive state is the one the adoption boundary above
            ! evaluated on the state it adopted; only the energy row is
            ! taken here.
            E   = u(3,:)

            ! Is the lower boundary still admitting SUBSONIC inflow? Measured
            ! here because W now holds the state every Apply_BC of this step
            ! has finished writing. Diagnostic only: it reads W and changes
            ! nothing, so a run that never crosses is the run an unguarded
            ! build produces.
            call check_base_inflow_is_subsonic(W,marching_step)
            
            ! Base-cell startup diagnostic (first 500 steps): trace r, n, v, T,
            ! heat, cool for the lowest cells to expose IC-startup transients.
            if (base_cell_startup_on .and. marching_step .le. 500) then
               do j = 1,6
                  write(778,'(I7,I4,1X,F10.6,5(1X,ES13.6))') marching_step, j, r(j), &
                       W(1,j)*n0, W(2,j)*v0, T(j)*T0, heat(j), cool(j)
               enddo
            endif

		! Evaluate momentum
		mom = rho*v*r*r

        
            !--- Loop counters and escape condition ---!
            
            ! Update counter
            marching_step = marching_step + 1
            if (run_mode.eq.run_mode_phys.and.marching_snapshot_interval.gt.0) then
               ! A cap endpoint is retained as the final triple. Its final
               ! certificate refreshes derived heat/cool, so do not publish
               ! a second diagnostic representation at that same clock.
               if (marching_step.lt.marching_step_max.and. &
                   (max_steps.le.0.or.marching_step.lt.max_steps)) then
                  if (mod(n_steps_accepted,marching_snapshot_interval).eq.0) &
                     call write_marching_snapshot(marching_step,n_steps_accepted, &
                          u,f_sp,heat,cool)
               endif
            endif
            
            ! The convergence measure of the marching: the radial spread of
            ! the mass flux rho v r^2 over the window r >= r_esc, evaluated
            ! ONCE per step by the one functional (mass_flux_spread, below)
            ! that the reported flux spread also reads.
            du = mass_flux_spread(mom)

            ! Newton arming is evaluated on fspread_gate at monitor windows
            ! after the face flux has been assembled (see the handoff below).
            ! steps, where that spread is formed; see the hand-off below.)

            ! RELATIVE CHANGE OF THE CONSERVED STATE OVER THE STEP, as an
            ! infinity norm over the convergence window:
            !
            !     dtu = max over rows k and cells j in [j_min,N] of
            !           | 1 - u(k,j)/u_old(k,j) | .
            !
            ! The conserved state is written by the operator split alone --
            ! the Riemann fluxes, the geometric and gravitational sources,
            ! the semi-implicit energy update, the transport and diffusion
            ! steps and Apply_BC. A diagnostic evaluated afterwards reads u;
            ! it must not add to it, or the momentum row carries an increment
            ! no flux and no source produced, which then enters the next
            ! step's hydro, the steady residual and the mass flux the
            ! convergence test measures.
            !
            ! The denominator is guarded where it belongs, at the point of
            ! use: a row that was EXACTLY zero at the start of the step has
            ! no relative change defined, and the state did change, so the
            ! window is taken as unbounded rather than dropped. Dropping it
            ! would let the "state stopped changing" stop fire on a cell
            ! whose momentum moved away from zero.
            dtu = 0.0d0
            do krow = 1,3
               if (any(u_old(krow,j_min:N) .eq. 0.0d0)) then
                  dtu = huge(1.0d0)
               else
                  dtu = max(dtu, maxval(abs(1.0d0 - u(krow,j_min:N)         &
                                                   /u_old(krow,j_min:N))))
               endif
            enddo

            ! Every N_resid steps, measure R=-d(u)/dt on the current state,
            ! after rebuilding its boundary. The residual uses this step's
            ! heat/cool and each cell's own row scale. A small cell-centered
            ! du or one-step dtu does not establish a small R (the premature
            ! WASP state had R_energy about 30).
            !
            ! ATES (Caldiroli 2021) and CETIMB (Koskinen 2013a) use the
            ! constancy of rho*v*r^2 to judge continuum mass flow. Here the
            ! gate uses the numerical face mass-flux spread fspread_gate;
            ! cell-centered du is reported separately. When "Resid tol:" is
            ! set, steady_gates_met decides acceptance from the residual and
            ! the enabled flux, carrier, and chemistry gates. Before it,
            ! a WASP-121b march accepted spread 9.9e-2 while Newton rejected
            ! 1.9e-2 at its default threshold.
            monitor_now = (mod(marching_step, N_resid) .eq. 0)
            if (monitor_now) then
               ! THE STATE CHANGE OVER THE WINDOW (see chg_win at its
               ! declaration). Density and total energy are positive and
               ! their changes are relative; the momentum density passes
               ! through zero near the base, so its change is measured
               ! against the momentum scale of the cell, sqrt(rho E) (a
               ! density times a speed of the order of the sound speed),
               ! which is never zero for an admissible cell.
               if (win_ready) then
                  chg_win = 0.0d0;  j_chg_win = 0
                  do jj_win = 1, N
                     chg_cell = max(                                        &
                        abs(u(1,jj_win)/u_win(1,jj_win) - 1.0d0),           &
                        abs(u(3,jj_win)/u_win(3,jj_win) - 1.0d0),           &
                        abs(u(2,jj_win) - u_win(2,jj_win))                  &
                        /sqrt(u_win(1,jj_win)*u_win(3,jj_win)))
                     if (chg_cell .gt. chg_win) then
                        chg_win = chg_cell;  j_chg_win = jj_win
                     endif
                  enddo
               else
                  chg_win = huge(1.0d0)
               endif
               u_win     = u
               win_ready = .true.
            endif
            if (monitor_now) then
               ! ONE COMPOSITION, ONE BOUNDARY, ONE RESIDUAL, here as at the
               ! five evaluation sites. The step's last Apply_BC ran before
               ! the composition refresh that closes the step (the
               ! get_species_densities at the adoption boundary), so the
               ! ghost conserved state and the cached base face state left
               ! standing are those of the composition BEFORE that refresh,
               ! while the residual below takes its sources, its pressure map
               ! and its sound speeds from the composition this state is
               ! certified with. The boundary is therefore derived again
               ! here. It writes the ghosts and returns the interior bit for
               ! bit, so the marched state is untouched; on an atomic mixture
               ! it reproduces the standing boundary exactly.
               call Apply_BC(u)
               rho = u(1,:)
               call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii, &
                                          nheiii,nheiTR,nm,ne,n_tot)
               call assemble_residual(u, n_tot + ne, f_sp, heat, cool, Rres)
               call residual_norms(Rres, u, resid_c)
               resid_max   = maxval(resid_c)
               ! The spread the stop measured on this state, not a second
               ! functional of the same window: one quantity, one number.
               flux_spread = du
               ! carrier_is_unknown = .false.: the marching loop's carriers
               ! are moved by the operator-split transport step, not solved
               ! for, so this state has no carrier residual of a solve to
               ! gate on. A coupled-carrier run reaches its answer through
               ! the JFNK finish, which does state one.
               n_no_root_now = n_cells_without_chemical_root(               &
                                                last_sweep%acc_n)
               gates_met_now = steady_gates_met(resid_max, u, resid_th,      &
                                                fspread_gate,               &
                                                .false., 0.0d0,             &
                                                n_no_root_now)
               ! The face spread against the previous monitor window (the
               ! stall net, see flux_still_falling at its declaration).
               flux_still_falling = (fspread_gate .lt.                     &
                                     (1.0d0 - flux_fall_min)*fspread_win_prev)
               fspread_win_prev   = fspread_gate
               ! THE CERTIFICATION OF THE STATE THIS ROUTE WOULD DECLARE
               ! SOLVED. It measures every equation the configuration makes
               ! independent, on the state Rres was just assembled from, and
               ! decides nothing about the marching: a state that refuses
               ! certification is still marched on and still written, and the
               ! '# coupling:' header of the file says which it was. Reported
               ! in full the first time and whenever the verdict changes, so
               ! a long run states its verdict without printing one block per
               ! monitor step.
               call certification_evaluate(cert_context_stationary, u,      &
                        Rres, f_sp, resid_th, n_no_root_now, .true.,        &
                        cert_now)
               if (cert_first .or.                                          &
                   (cert_now%certified .neqv. cert_was_certified)) then
                  write(cert_label,'(A,I0)') 'marching state at step ',      &
                        marching_step
                  call certification_report_write(cert_now, cert_label)
                  cert_first         = .false.
                  cert_was_certified = cert_now%certified
               endif
               ! Reporting only, and it does not enter gates_met_now above:
               ! the gate window cannot show how far the non-flatness reaches.
               call flux_spread_above_radius(u, 1.03d0, fspread_103, dum)
               call flux_spread_above_radius(u, 1.10d0, fspread_110, dum)
               write(*,'(A,I0,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3)') &
                    '   [diag] step ', marching_step,                                 &
                    '  cell-centred rho*v*r^2 spread (du, diagnostic)=', flux_spread, &
                    ' (face spread, gate window ', fspread_gate,              &
                    '; r>=1.03 ', fspread_103,                                &
                    ', r>=1.10 ', fspread_110,                                &
                    ')   ||R||(ref)=', resid_max
               write(*,'(A,I0,A,ES10.3,A,ES10.3,A,ES10.3,A,I0,A,ES10.3,A)')  &
                    '   [stop] step ', marching_step,                         &
                    '  face mass-flux spread ', fspread_gate, ' (stop below', &
                    march_flux_th, ')  state change over the window ',       &
                    chg_win, ' at cell ', j_chg_win, ' (stop below',         &
                    march_change_th, ')'
            endif

            ! Time series of the FACE mass flux at fixed radii
            ! (env gate; assemble_residual first so face_flux belongs to
            ! the current u).
            if (face_flux_series_every .gt. 0) then
               if (mod(marching_step, face_flux_series_every) .eq. 0) then
                  call assemble_residual(u, n_tot + ne, f_sp, heat, cool, Rres)
                  call face_mass_flux_series_append
               endif
            endif

            ! Mass-flux LEVEL stability: du is the spread of rho*v*r^2 and is
            ! blind to a uniform drift of the whole profile; require the mean
            ! level over the wind to be unchanged across the last N_stall
            ! steps before any converged/stalled stop is accepted.
            if (lev_th .gt. 0.0d0) then
               lev_now = sum(abs(mom(j_min:N)))/dble(N - j_min + 1)
               if (lev_count .ge. N_stall) then
                  lev_rel = abs(lev_now - lev_hist(mod(lev_count, N_stall))) &
                            /max(lev_now, 1.0d-30)
                  is_level_stable = (lev_rel .lt. lev_th)
               endif
               lev_hist(mod(lev_count, N_stall)) = lev_now
               lev_count = lev_count + 1
            endif

            ! ---- PLM -> WENO3 continuation: advance lambda ----
            ! Placed before the stage logic below so that the hand-off step
            ! itself only starts the ramp; lambda is advanced from the step
            ! after it, once one step of the new operator has been measured.
            if (in_lambda_ramp) then
               lam_step_count = lam_step_count + 1
               if (recon_lambda_adaptive) then
                  if (dtu .le. recon_lambda_dtu_tol*max(dtu_ref,1.0d-300)) then
                     lam_good     = lam_good + 1
                     recon_lambda = min(1.0d0,                            &
                                        recon_lambda + recon_lambda_step)
                     ! The operator of the step changed: the predicted
                     ! starting fraction of a sample no longer applies.
                     call attempted_step_reset_start_fraction
                     if (lam_good .ge. 5) then
                        recon_lambda_step = min(recon_lambda_step0,       &
                                                2.0d0*recon_lambda_step)
                        lam_good = 0
                     endif
                  else
                     ! Too big a step in the state: halve the step in lambda
                     ! and do not advance it this time.
                     lam_good          = 0
                     recon_lambda_step = max(1.0d-6,                      &
                                             0.5d0*recon_lambda_step)
                     n_lambda_backoff  = n_lambda_backoff + 1
                  endif
               else
                  recon_lambda = min(1.0d0, recon_lambda + recon_lambda_step0)
                  call attempted_step_reset_start_fraction
               endif
               if (recon_lambda .ge. 1.0d0) then
                  ! Done: disarm, so that the JFNK finish and every gate see
                  ! the pure WENO3 operator with no blending left in it.
                  recon_lambda    = 1.0d0
                  in_lambda_ramp  = .false.
                  recon_lambda_on = .false.
                  call select_stationary_reconstruction
                  call attempted_step_reset_start_fraction
                  write(*,'(A,I0,A,I0,A,I0,A,ES12.4)')                    &
                     '    -> PLM -> WENO3 continuation reached lambda = '//&
                     '1 at step ', marching_step, ' (', lam_step_count,           &
                     ' ramp steps, ', n_lambda_backoff,                   &
                     ' back-offs), du =', du
               else if (mod(lam_step_count, 25) .eq. 0) then
                  write(*,'(A,I0,A,F8.5,A,ES10.3,A,ES10.3)')              &
                     '    [lambda] step ', marching_step, '  lambda=',            &
                     recon_lambda, '  du=', du, '  dtu=', dtu
               endif
            endif

            ! Adjust logicals for the loop (two-stage aware)
            if (in_plm_stage) then
               ! Stage 1 (PLM): do not converge; hand off to WENO3 once du has
               ! dropped below du_th_plm OR the PLM du has plateaued (stall).
               if (marching_step .gt. 1) then
                  ! THE SENTINEL IS KEPT OUT OF THE ARITHMETIC. du_prev
                  ! starts at huge(1.0d0) and is re-set to it at each stage
                  ! switch, so the first evaluation after either forms
                  ! huge/du, which overflows to +Inf. Unmasked that is
                  ! harmless (+Inf is not below stall_tol, so the count
                  ! resets, which is what the code wants), but it raises the
                  ! overflow trap once per stage of every run. The nested
                  ! form takes the same branch without forming the value.
                  ! Not rewritten as abs(du-du_prev) < stall_tol*max(du,..):
                  ! multiplying instead of dividing can move the comparison
                  ! by an ulp at the threshold, and this form cannot.
                  if (du_prev .lt. huge(1.0d0)) then
                     if (abs(du - du_prev)/max(du,1.0d-30) .lt. stall_tol) then
                        stall_count = stall_count + 1
                     else
                        stall_count = 0
                     endif
                  else
                     stall_count = 0
                  endif
               endif
               du_prev = du
               if (du .lt. du_th_plm .or. stall_count .ge. N_stall) then
                  ! What the change of operator does to the equations, on the
                  ! state it is about to be applied to, before any step is
                  ! taken with it.
                  if (opdiff_mode .gt. 0)                                  &
                     call write_operator_difference(marching_step, du)
                  if (recon_lambda_step0 .gt. 0.0d0) then
                     ! Walk the hand-off. The flags stay on PLM:
                     ! reconstruction_continuation_rhs supplies both
                     ! operators and combines them, and Apply_BC_W blends the
                     ! outer ghost, until lambda reaches 1 and the controller
                     ! above disarms both. dlambda = 1 puts lambda at 1 here,
                     ! which is the one-step switch this replaces.
                     in_lambda_ramp    = .true.
                     in_plm_stage      = .false.
                     call attempted_step_reset_start_fraction
                     recon_lambda_on   = .true.
                     recon_lambda      = min(1.0d0, recon_lambda_step0)
                     recon_lambda_step = recon_lambda_step0
                     lam_step_count    = 0
                     lam_good          = 0
                     n_lambda_backoff  = 0
                     dtu_ref           = dtu
                     stall_count       = 0
                     du_prev           = huge(1.0d0)
                     write(*,'(A,F8.5,A,ES12.4,A,I0)')                     &
                        '    -> started PLM -> WENO3 continuation at '//   &
                        'lambda =', recon_lambda, ', du =', du,            &
                        ', step ', marching_step
                  else
                     ! The discretization flags carry the scheme with
                     ! rec_method: Source, Num_Fluxes, RK_rhs and Apply_BC
                     ! read them and not the string, and a WENO3 stage
                     ! under PLM-style pressure flux and source terms is
                     ! neither scheme.
                     call select_stationary_reconstruction
                     in_plm_stage = .false.
                     call attempted_step_reset_start_fraction
                     stall_count  = 0
                     du_prev      = huge(1.0d0)
                     write(*,'(A,ES12.4,A,I0)') '    -> switched PLM -> WENO3 at du =', &
                                                du, ', step ', marching_step
                  endif
                  if (opdiff_mode .ge. 2) then
                     write(*,*) '(EXHALE_main) EXHALE_OPDIFF>=2: '//       &
                                'operator difference written, stopping.'
                     stop
                  endif
               endif
               mass_flux_converged    = .false.
               relaxation_stalled           = .false.
               steady_gates_converged = .false.
            else if (use_newton_solver) then
               ! Newton warm-up: never stop on du/dtu/stall (du dips are
               ! premature while the energy residual is still large); the
               ! R-based switch below hands over to the JFNK finish.
               ! DO track the du plateau: runs whose flux metric stalls just
               ! above the hand-off switch hand off on the settled state (the
               ! stall clause of the hand-off).
               if (marching_step .gt. 1) then
                  ! THE SENTINEL IS KEPT OUT OF THE ARITHMETIC. du_prev
                  ! starts at huge(1.0d0) and is re-set to it at each stage
                  ! switch, so the first evaluation after either forms
                  ! huge/du, which overflows to +Inf. Unmasked that is
                  ! harmless (+Inf is not below stall_tol, so the count
                  ! resets, which is what the code wants), but it raises the
                  ! overflow trap once per stage of every run. The nested
                  ! form takes the same branch without forming the value.
                  ! Not rewritten as abs(du-du_prev) < stall_tol*max(du,..):
                  ! multiplying instead of dividing can move the comparison
                  ! by an ulp at the threshold, and this form cannot.
                  if (du_prev .lt. huge(1.0d0)) then
                     if (abs(du - du_prev)/max(du,1.0d-30) .lt. stall_tol) then
                        stall_count = stall_count + 1
                     else
                        stall_count = 0
                     endif
                  else
                     stall_count = 0
                  endif
               endif
               du_prev      = du
               mass_flux_converged    = .false.
               relaxation_stalled           = .false.
               steady_gates_converged = .false.
            else if (resid_th .gt. 0.0d0) then
               ! Stage 2, residual-based convergence: the STEADY GATES decide
               ! convergence in place of du (which is blind to the
               ! operator-split energy imbalance). du/dtu kept for logging.
               ! The gates are steady_gates_met's pair, evaluated above -- the
               ! residual AND the flatness of rho v r^2 over the wind -- so
               ! this stop and the steady solvers' acceptance are the same
               ! statement about the same state.
               !
               ! It does NOT replace the stall net. A residual gate is one
               ! more stop condition, not a licence to switch the others off:
               ! a run whose du has stopped moving will not reach the gate by
               ! marching further, and with every other stop disabled it ran
               ! to marching_step_max = 1e6. Measured: jfnk_cold reaches du = 1.5e-4
               ! and ptc_warm du = 5.5e-5 -- both flux-converged by any
               ! ordinary standard -- and neither crossed its residual gate in
               ! 40,000 steps. So the plateau detector stays live here, and
               ! the stop it produces is reported as what it is: a stall with
               ! the gate target unmet, never a converged residual.
               mass_flux_converged    = .false.
               steady_gates_converged = gates_met_now
               if (marching_step .gt. 1) then
                  ! THE SENTINEL IS KEPT OUT OF THE ARITHMETIC. du_prev
                  ! starts at huge(1.0d0) and is re-set to it at each stage
                  ! switch, so the first evaluation after either forms
                  ! huge/du, which overflows to +Inf. Unmasked that is
                  ! harmless (+Inf is not below stall_tol, so the count
                  ! resets, which is what the code wants), but it raises the
                  ! overflow trap once per stage of every run. The nested
                  ! form takes the same branch without forming the value.
                  ! Not rewritten as abs(du-du_prev) < stall_tol*max(du,..):
                  ! multiplying instead of dividing can move the comparison
                  ! by an ulp at the threshold, and this form cannot.
                  if (du_prev .lt. huge(1.0d0)) then
                     if (abs(du - du_prev)/max(du,1.0d-30) .lt. stall_tol) then
                        stall_count = stall_count + 1
                     else
                        stall_count = 0
                     endif
                  else
                     stall_count = 0
                  endif
               endif
               du_prev    = du
               ! The stall net on the settled state (see the branch below).
               if (monitor_now .and. win_ready) then
                  if (chg_win .lt. march_change_th .and.                    &
                      .not. flux_still_falling) then
                     n_settled_windows = n_settled_windows + 1
                  else
                     n_settled_windows = 0
                  endif
               endif
               relaxation_stalled = (n_settled_windows*N_resid .ge. N_stall) &
                                    .and. is_level_stable
            else
               ! Stage 2 (WENO3) or single-stage: normal convergence + stall,
               ! each additionally gated on mass-flux level stability.
               ! THE FACE MASS FLUX FLAT AND THE STATE SETTLED, judged at
               ! the monitor steps where both are formed (see chg_win). A
               ! run with the face-flux half disabled (EXHALE_MARCH_FLUX_TH <= 0) is
               ! stopped on the settling alone.
               mass_flux_converged = .false.
               if (monitor_now .and. win_ready) then
                  if (chg_win .lt. march_change_th .and.                    &
                      (march_flux_th .le. 0.0d0 .or.                        &
                       fspread_gate .lt. march_flux_th)) then
                     mass_flux_converged = is_level_stable
                     n_settled_windows   = 0
                  else if (chg_win .lt. march_change_th .and.               &
                           .not. flux_still_falling) then
                     n_settled_windows = n_settled_windows + 1
                  else
                     n_settled_windows = 0
                  endif
               endif
               steady_gates_converged = .false.
               ! du plateau count (stall_count): a diagnostic kept for the
               ! printed record; the stall net that stops the march is
               ! relaxation_stalled (face spread and state change, above).
               if (marching_step .gt. 1) then
                  ! THE SENTINEL IS KEPT OUT OF THE ARITHMETIC. du_prev
                  ! starts at huge(1.0d0) and is re-set to it at each stage
                  ! switch, so the first evaluation after either forms
                  ! huge/du, which overflows to +Inf. Unmasked that is
                  ! harmless (+Inf is not below stall_tol, so the count
                  ! resets, which is what the code wants), but it raises the
                  ! overflow trap once per stage of every run. The nested
                  ! form takes the same branch without forming the value.
                  ! Not rewritten as abs(du-du_prev) < stall_tol*max(du,..):
                  ! multiplying instead of dividing can move the comparison
                  ! by an ulp at the threshold, and this form cannot.
                  if (du_prev .lt. huge(1.0d0)) then
                     if (abs(du - du_prev)/max(du,1.0d-30) .lt. stall_tol) then
                        stall_count = stall_count + 1
                     else
                        stall_count = 0
                     endif
                  else
                     stall_count = 0
                  endif
               endif
               du_prev    = du
               ! THE STALL NET: the state settled over N_stall steps of
               ! consecutive windows while the face flux stays above its gate.
               relaxation_stalled = (n_settled_windows*N_resid .ge. N_stall) &
                                    .and. is_level_stable
            endif

            ! The update map ends on its own step count (update_map_end_step
            ! sets max_steps) and on nothing else. Its smallest steps are the
            ! ones a step-order measurement needs, and a marching stop must
            ! not end the map early (a one-step dtu stop would end a six-step
            ! map after three blocks, measured 2026-09-23; the marching stop has
            ! no such test). Clearing the flags here
            ! also keeps the staged secondary ionization below from switching
            ! the physics between two steps of one map.
            if (update_map_n .gt. 0) then
               mass_flux_converged = .false.
               relaxation_stalled = .false.;  steady_gates_converged = .false.
            endif

            if (physical_trajectory .and. monitor_now) then
               if (mass_flux_converged.or.relaxation_stalled.or. &
                   steady_gates_converged) &
                  write(*,'(A,3(1X,L1))') ' trajectory stop diagnostics'// &
                     ' (report only): settled stall residual', &
                     mass_flux_converged, relaxation_stalled, steady_gates_converged
            endif

            ! Staged secondary ionization ("Secondary_ionization: Staged";
            ! the default "Immediate" applies the coupling from step 0,
            ! and this block is then never entered). The coupling is applied
            ! only after the wind has relaxed without it -- from a cold IC the
            ! secondary-ionization base feedback amplifies the startup transient
            ! into a runaway (NaN); on a relaxed state the coupling is benign
            ! and the run re-converges with the full physics included.
            ! WHEN THE TRANSIENT HAS DECAYED is a statement about the state,
            ! not about the stop: the switch is made the first time the state
            ! changes by less than march_change_th over a monitor window
            ! (chg_win), out of the PLM stage, and not at a stop flag of the
            ! cell-centred du: a march whose du sits at its discretization floor
            ! above du_th would never switch the coupling on (wasp_full with the
            ! local WENO3 floor, 26 803 steps;
            ! update log stage 3 section 127).
            if (use_sec_ion .and. .not.sec_ion_active .and.                   &
                .not. in_plm_stage .and. .not. in_lambda_ramp .and.           &
                ((monitor_now .and. win_ready .and.                           &
                  chg_win .lt. march_change_th) .or.                          &
                 steady_gates_converged)) then
               sec_ion_active = .true.
               sec_flip_step  = marching_step
               call attempted_step_reset_start_fraction
               sec_ion_armed_step = marching_step
               mass_flux_converged = .false.
               relaxation_stalled = .false.;  steady_gates_converged = .false.
               stall_count  = 0
               du_prev      = huge(1.0d0)
               ! restart the mass-flux level-stability history
               lev_count    = 0
               is_level_stable = (lev_th .le. 0.0d0)   ! gate disabled => always pass
               n_settled_windows = 0
               write(*,'(A,I0,A,ES10.2,A,ES10.2)') '    -> secondary'//    &
                    ' ionization activated at step ', marching_step,       &
                    ', state change over the window', chg_win,            &
                    ', cell-centred du (diagnostic)', du
            else if (sec_flip_step .ge. 0 .and.                               &
                     marching_step - sec_flip_step .lt. N_stall) then
               ! Hold any stop for N_stall steps after the flip: du reacts only
               ! once the base adjustment wave driven by the new coupling has
               ! formed, so an immediate stop would freeze a state that has not
               ! yet incorporated the secondary-ionization physics.
               mass_flux_converged = .false.
               relaxation_stalled = .false.;  steady_gates_converged = .false.
            endif

            if (regional_enabled) then
               mass_flux_converged=.false.
               relaxation_stalled=.false.;steady_gates_converged=.false.
               call regional_state_sample(dt*R0/v0)
               if (regional_passed.or.regional_exhausted) exit
            endif

            ! Enter Newton when the numerical face mass-flux spread crosses
            ! below newton_flux_switch after first reaching it. A settled
            ! monitor window below five times the switch may also enter.
            ! Refresh thermodynamics from the returned conserved state.
            if (use_newton_solver .and. monitor_now .and. win_ready .and.  &
                fspread_gate .ge. newton_flux_switch .and.                 &
                .not.du_newton_armed) then
               du_newton_armed = .true.
               write(*,'(A,ES12.4,A,I0)') '    -> Newton hand-off armed '// &
                    'at face spread =', fspread_gate, ', step ', marching_step
            endif
            if (use_newton_solver .and. .not.in_plm_stage .and.          &
                du_newton_armed .and. monitor_now .and. win_ready .and.   &
                (newton_fail_step .lt. 0 .or.                             &
                 marching_step - newton_fail_step .ge. N_stall) .and.             &
                (fspread_gate .lt. newton_flux_switch .or.                &
                 (n_settled_windows*N_resid .ge. N_stall .and.            &
                  fspread_gate .lt. 5.0d0*newton_flux_switch))) then
               if (use_sec_ion .and. .not.sec_ion_active) then
               ! Activate secondary ionization before Newton so the wind
               ! can relax under the same physics the steady solve evaluates.
               ! Simultaneous activation and Newton stalled GMRES on HD
               ! 209458 b (2026-08-10). Hold stops for N_stall steps;
               ! handoff resumes when face mass-flux spread meets its gate.
                  sec_ion_active = .true.
                  sec_flip_step  = marching_step
                  call attempted_step_reset_start_fraction
                  sec_ion_armed_step = marching_step
                  mass_flux_converged = .false.
                  relaxation_stalled = .false.;  steady_gates_converged = .false.
                  stall_count  = 0
                  du_prev      = huge(1.0d0)
                  lev_count    = 0
                  is_level_stable = (lev_th .le. 0.0d0)
                  write(*,'(A,I0,A,ES10.2)') '    -> secondary ionization '// &
                       'activated ahead of the Newton finish at step ',       &
                       marching_step, ', du =', du
               else if (sec_flip_step .lt. 0 .or.                         &
                        marching_step - sec_flip_step .ge. N_stall) then
               if (fspread_gate .ge. newton_flux_switch)                  &
                  write(*,'(A,ES10.2)') ' (EXHALE_main) the face spread'//&
                       ' settled near the hand-off threshold; engaging'// &
                       ' JFNK at face spread =', fspread_gate
               resid_max = resid_th
               if (resid_max .le. 0.0d0) resid_max = 1.0d-5
               write(*,'(A,I0,A,ES10.2)') ' (EXHALE_main) Newton finish '// &
                    'at step ', marching_step, ', target ||R|| <', resid_max
               ! A STATIONARY SOLVE IS CONTINUATION, WHATEVER MODE THE RUN
               ! IS IN. Its trials and iterates are
               ! numerical states, not states the flow passed through, so
               ! what they leave in the ledgers belongs to the
               ! initialization family and not to the history of accepted
               ! steps. The clock does not move across it either: no global
               ! dt is taken, so there is nothing to add.
               ledger_family_held = ledger_family
               ledger_family      = ledger_family_init
               call steady_wind_with_element_diffusion(                  &
                                     jfnk_outer_iterations_default,       &
                                     1.0d0, .true., j)
               ledger_family = ledger_family_held
               if (j .eq. 0) then
                  ! newton_finished is itself a stop condition of the loop,
                  ! so no other flag is set: the run reports the JFNK finish
                  ! and not a du criterion it never had to satisfy.
                  relaxation_stalled    = .false.
                  newton_finished = .true.
               else if (j .eq. 2) then
                  ! info = 2 IS NOT A SOLVER FAILURE. The solve converged;
                  ! what it says is that the state it hands back does not
                  ! meet the gate the loop top met, and it names the row
                  ! that refuses (B5pre). Marching on from it and retrying
                  ! makes the answer WORSE, not better: MEASURED by B5pre
                  ! on wasp_full_newton, the retry ends on a du plateau at
                  ! step 15886 with all three hydrodynamic rows refusing
                  ! (mass 1.078e-03, momentum 2.387e-01, energy 2.356e-01)
                  ! where the JFNK state refuses on the energy row alone
                  ! (4.221e-04 at cell 376).
                  !
                  ! So the JFNK state IS the state the run writes. It made a
                  ! stationarity claim and the certification refused it, and
                  ! the A2 rule for that is to write the state with
                  ! certified=F, name the refusing row, and exit 2. The
                  ! marching stop conditions are left alone; newton_finished
                  ! ends the loop.
                  relaxation_stalled    = .false.
                  newton_finished = .true.
                  newton_returned_uncertified = .true.
                  write(*,'(A)') ' (EXHALE_main) JFNK returned info = 2:'//&
                       ' the solve converged, and the state it hands back'
                  write(*,'(A)') '   does not meet the gate its last'//    &
                       ' iterate met. The refusing row is named above.'
                  write(*,'(A)') '   That state is written as the final'// &
                       ' state, uncertified: retrying from it produces a'
                  write(*,'(A)') '   state the certification measures as'//&
                       ' worse, not better.'
               else
                  ! A GENUINE SOLVER FAILURE (info = 1: no convergence at
                  ! all). It returned its best iterate. Do NOT accept
                  ! an unconverged state as the answer -- go back to plain
                  ! time-marching. The failure is a property of the STATE the
                  ! hand-off was given, not of the run, so the solver is not
                  ! disabled for the rest of the run: marching moves the wind,
                  ! and after N_stall further steps the hand-off is offered the
                  ! state it has reached by then. Only after n_newton_attempt_max
                  ! such attempts is the finish given up, because by then the
                  ! marching is not producing states the solver can use.
                  newton_attempts = newton_attempts + 1
                  newton_fail_step = marching_step
                  use_newton_solver = (newton_attempts .lt. n_newton_attempt_max)
                  if (use_newton_solver) then
                     write(*,'(A,I0,A,I0,A,I0,A)') ' (EXHALE_main) JFNK '//  &
                          'failed (info=', j, '); attempt ', newton_attempts, &
                          ' of ', n_newton_attempt_max,                       &
                          ' -- marching on and retrying'
                  else
                     write(*,'(A,I0,A,I0,A)') ' (EXHALE_main) JFNK failed '// &
                          '(info=', j, ') on all ', n_newton_attempt_max,     &
                          ' attempts; resuming time-marching with du-based'// &
                          ' stops'
                  endif
               endif
               endif   ! sec-ion pending / hold / engage
            endif

            ! Write to standard output (4th column: relative mass-flux level
            ! change over the last N_stall steps; -1 until the window fills)
            write(*,*) marching_step,du,dtu,lev_rel
				
            
            ! Detect NaNs
            do j = 1-Ng,N+Ng
            	do k = 1,3
            		dum = u(k,j)
            		if (dum.ne.dum) then
                              write(*,*)
            			write(*,'(A20,F8.6)') 'NaN detected at r = ',r(j)
                              write(*,'(A6,E13.6)') 'rho = ',W(1,j)*n0
                              write(*,'(A4,E13.6)') 'v = ',W(2,j)*v0/1.0e5
                              write(*,'(A4,E13.6)') 'p = ',W(3,j)*p0
                              write(*,'(A4,F8.1)')  'T = ',T(j)*T0
                              write(*,'(A6,E13.6)') 'nhi = ',nhi(j)*n0
                              write(*,'(A7,E13.6)') 'nhii = ',nhii(j)*n0
                              write(*,'(A7,E13.6)') 'nhei = ',nhei(j)*n0
                              write(*,'(A8,E13.6)') 'nheii = ',nheii(j)*n0
                              write(*,'(A9,E13.6)') 'nheiii = ',nheiii(j)*n0
                              write(*,'(A9,E13.6)') 'nheiTR = ',nheiTR(j)*n0
                              l_isnan = .true.
                        endif
            	enddo
         	enddo
            if(l_isnan) exit
            
            
            !--- Write to files every 1000th iteration---! 
            if (mod(marching_step,1000).eq.1) then
                  
                  ! Write thermodynamic and ionization profiles
                  ! The molecular columns are read from the sweep arrays: refresh
                  ! them from THIS state first, so one row is one state (the lower
                  ! ghosts' rho moves after the sweep; see the routine).
                  call molecular_carrier_densities_from_state(rho,f_sp)
                  ! The residual gate above may have rebuilt the ghosts.
                  call boundary_gas_state_from_conserved
                  ! A CERTIFICATE BELONGS TO THE STATE IT WAS MEASURED ON.
                  ! The run's certified pair is the verdict of the last
                  ! certification of the marching loop, made at a monitor
                  ! step on the state of that step, and the state written
                  ! here is a later one that nothing has measured. The
                  ! snapshot is therefore written certified=F with a reason
                  ! naming it, as the pass-state snapshot is
                  ! (publish_pass_state_generation, write_output.f90), and
                  ! the run's pair is put back after the write.
                  cert_pair_kept   = state_is_certified
                  cert_reason_kept = state_certification_reason
                  write(snapshot_reason,'(A,I0)') 'marching_snapshot_s',     &
                        marching_step
                  call set_state_certified(.false., trim(snapshot_reason))
                  call write_output(rho,v,p,T,heat,cool,eta,             &
                                    nhi,nhii,nhei,nheii,nheiii,          &
                                    nheiTR,nm,'eq',                      &
                                    conserved_u=u, conserved_f=f_sp)
                  call set_state_certified(cert_pair_kept,                   &
                                           trim(cert_reason_kept))
                                   
            endif     
            
            ! Exit from temporal loop if only post processing has to be done
	      if (do_only_pp) exit

            ! Force continue for the first 1000 loops if force_start is enabled
            if (force_start) force_start = marching_step .le. 1000

            ! Deterministic step cap for serial-vs-parallel verification.
            if (max_steps .gt. 0 .and. marching_step .ge. max_steps) then
               hit_max_steps = .true.
               exit
            endif

            if (do_profile) then
               tp_tot = tp_tot + (omp_get_wtime() - tp_step0)
               tp_step_pending = .false.
               if (mod(marching_step, 500) .eq. 0 .and. tp_tot .gt. 0.0d0)          &
                  write(*,'(A,I7,A,F6.1,A)') ' (profile) count=', marching_step,     &
                     '  ioniz_eq fraction=', 100.0d0*tp_ion/tp_tot, ' %'
            endif


      ! End of temporal while loop
      enddo
      if (do_profile.and.tp_step_pending) then
         tp_tot = tp_tot + (omp_get_wtime() - tp_step0)
         tp_step_pending = .false.
      endif
      write(*,*) '(EXHALE_main.f90) Time integration done.'
      ! A hard step limit can occur between plotting samples. Save the final
      ! adopted state without adding another interval to the statistics.
      if(regional_enabled.and.n_steps_accepted.gt.0.and. &
         regional_last_profile_step.ne.n_steps_accepted) call write_regional_profiles

      if(regional_enabled.and..not.regional_passed.and..not.regional_exhausted) &
         call regional_incomplete('step_limit_or_other_stop')

      ! ONE STATE PER OUTPUT FILE. Everything written from here on -- the
      ! profiles, the heating and cooling breakdowns, the '# coupling:'
      ! header and the advection-corrected post-process -- describes the
      ! state the loop reached, under the physics the loop reached it under.
      ! The secondary-ionization coupling is therefore left exactly as the
      ! loop left it: a run whose staged activation never fired writes a
      ! state that was relaxed WITHOUT the coupling, and says so
      ! (write_coupling_state_header, sec_ion=F).
      !
      ! The alternative, arming the coupling here so that the rates "carry
      ! the full physics", produces two states in one set of files: the heat
      ! and cool columns of Hydro_ioniz.txt come from the marching sweeps
      ! and have the coupling off, while Heating_breakdown.txt and the _adv
      ! profiles are rebuilt with it on. Measured on the mol_base_handoff
      ! snapshot, the two names for the heating differed by a median 72 per
      ! cent. Neither number is wrong about its own state; the file is
      ! wrong about which state it holds.
      !
      ! It also makes the restart consistent: the header a run writes is
      ! read back at EXHALE_main.f90 about line 862, and a state relaxed
      ! without the coupling is one the staged activation must be allowed to
      ! stage in again, exactly as it would from any other cold start.
      ! (Development plan rev 3, section 10.2 item 2.)
      if (do_profile) then
         write(*,'(A)')          ' (profile) phase breakdown over the run:'
         write(*,'(A,F10.3,A)')  '   ioniz_eq total :', tp_ion, ' s'
         write(*,'(A,F10.3,A)')  '   full step total:', tp_tot, ' s'
         write(*,'(A,F10.3,A)')  '   hydro (3 RK stages):', tp_hydro, ' s'
         write(*,'(A,F10.3,A)')  '   carrier transport  :', tp_trans, ' s'
         write(*,'(A,F10.3,A)')  '   energy semi-impl.  :', tp_energy, ' s'
         write(*,'(A,F10.3,A)')  '   other (difference) :',                &
              tp_tot - tp_ion - tp_hydro - tp_trans - tp_energy, ' s'
         write(*,'(A)') '   eval_cool sub-blocks (all calls, all callers):'
         do jj_ec = 1, 5
            write(*,'(A,A,F10.3,A)') '     ', ec_name(jj_ec), ec_t(jj_ec), ' s'
         enddo
         if (tp_tot .gt. 0.0d0) write(*,'(A,F6.1,A)')                        &
            '   ioniz_eq fraction:', 100.0d0*tp_ion/tp_tot, ' %'
      endif

      ! Report which criterion stopped the loop. The tests below are the
      ! stop FLAGS themselves, in the order the loop leaves on them, so the
      ! line printed names the condition that actually fired -- never a
      ! different criterion that happens to share a variable. (Before this,
      ! a "Resid tol:" stop set the du flag and was printed as "momentum
      ! constant (du < du_th)" at du = 3.2e-3 with du_th = 1e-3.)
      if (l_isnan) then
         ! A NaN invalidates any convergence the flags may also carry, so it
         ! is tested first.
         write(*,'(A)') '     -> stopped: NaN in the conserved state'//      &
              ' (see the cell dump above)'
      else if (regional_passed) then
         write(*,'(A)') '     -> regional stabilization: regional limits satisfied over the confirmation horizon;'// &
              ' stationary convergence not evaluated'
      else if (regional_exhausted) then
         write(*,'(A)') '     -> regional time budget exhausted WITHOUT satisfying regional limits'
      else if (newton_finished .and. newton_returned_uncertified) then
         write(*,'(A,ES10.3,A)')                                              &
              '     -> stopped: the JFNK solve converged and the state it'//  &
              ' hands back does not meet ||R|| <', resid_max,                 &
              '; it is written UNCERTIFIED'
      else if (newton_finished) then
         ! resid_max is the target the finish was actually GIVEN: it is
         ! resid_th where the run set one and the code's own 1e-5 where it
         ! did not. Printing resid_th here reported -1 for every run that
         ! never set "Resid tol".
         write(*,'(A,ES10.3,A,ES10.3,A)')                                     &
              '     -> converged: JFNK steady solution (||R|| <',             &
              resid_max, ' AND flux spread <', flux_spread_th, ')'
      else if (steady_gates_converged.and..not.physical_trajectory) then
         write(*,'(A,ES10.3,A,ES10.3,A)')                                     &
              '     -> converged: both steady gates met while marching '//    &
              '(||R||=', resid_max, ' , flux spread=', fspread_gate, ')'
         write(*,'(A,ES10.3,A,ES10.3)')                                       &
              '        targets: "Resid tol"', resid_th,                       &
              ' , "Flux spread tol"', flux_spread_th
      else if (mass_flux_converged.and..not.physical_trajectory) then
         write(*,'(A,ES10.3,A,ES10.3,A)')                                     &
              '     -> stopped: face mass flux flat over r >= r_flux '//      &
              '(spread=', fspread_gate, ' < ', march_flux_th, ')'
         write(*,'(A,I0,A,ES10.3,A,ES10.3,A)')                                &
              '        and the state settled (largest relative change over ',&
              N_resid, ' steps ', chg_win, ' < ', march_change_th, ')'
         call report_marching_stop
      else if (relaxation_stalled.and..not.physical_trajectory) then
         write(*,'(A,I0,A,ES10.3,A,ES10.3,A)') '     -> stopped: the state'// &
              ' settled for ', n_settled_windows*N_resid, ' steps (change'//  &
              ' over the window ', chg_win, ') while the face mass flux is'// &
              ' NOT flat (spread=', fspread_gate, '): stall, target not met'
         call report_marching_stop
      else if (do_only_pp) then
         write(*,'(A)') '     -> stopped: "Do only PP" -- no time'//         &
              ' integration was requested'
      else if (hit_max_steps .and. update_map_n .gt. 0) then
         ! update_map_end_step sets the cap once its last block is written.
         write(*,'(A,I0,A)') '     -> stopped: the update map wrote its ',  &
              update_map_n, ' requested step(s)'
         call report_marching_stop
      else if (hit_max_steps) then
         write(*,'(A,I0,A)') '     -> stopped: reached EXHALE_MAXSTEPS = ',  &
              max_steps, ' steps WITHOUT convergence'
         call report_marching_stop
      else if (marching_step .ge. marching_step_max) then
         write(*,'(A,I0,A)') '     -> stopped: reached count_max = ',          &
                             marching_step_max, ' iterations WITHOUT convergence'
         call report_marching_stop
      endif
      write(*,'(A,I0,A,ES11.4,A,ES11.4,A,ES11.4,A,ES11.4)')                 &
           '     final: count=', marching_step, '  face_spread=',             &
           fspread_gate, '  state_change=', chg_win,                         &
           '  du(cell-centred, diagnostic)=', du
      write(*,'(A,ES11.4)') '     final: dtu (one step, diagnostic)=', dtu
      ! The value of the convergence functional the run actually used at its
      ! last step, with the window it was taken over, so that it can be
      ! recomputed from the state this run writes.
      write(*,'(A,I0,A,I0,A,ES23.15)')                                        &
           '     cell-centred mass_flux_spread (diagnostic): window cells ',  &
           j_min, '..', N, '  value=', du

      ! Always report the returned final attempt. A refused attempt (or
      ! another sampled trajectory) can have the same step index, so its
      ! printed row cannot stand for this accepted final state. This adds
      ! one final record when the cadence already printed that attempt.
      call write_physical_energy_rows(marching_step-1)
      call write_run_counter_report
      ! Whether any flux assembly of this run stood on a base face state
      ! built from another composition (zero is the invariant holding).
      call report_base_face_cache_reads('marching run')


      ! The final physical u and composition are the accepted state. Derived
      ! sources and ghosts must be rebuilt from that pair before certification,
      ! exactly as a stationary reload does. A residual using old ghost
      ! averages is history dependent, even if the face cache was refreshed.


      ! Write final thermodynamic and ionization profiles
      write(*,*) '(EXHALE_main.f90) Writing final results to file..'
      call element_census_reservoir('output (final state)', rho, f_sp)

      ! DID THIS RUN CLAIM A STATIONARY STATE AT ALL? Two stops declare one:
      ! the residual gate met while marching, and the steady finish returning
      ! info = 0. The marching stop does not: it stops at a face spread of
      ! 4e-4 (march_flux_spread_th), twenty times the steady gate the
      ! stationary solvers accept with (update log stage 3 section 135). A
      ! marching stop, a stall, a step cap, a NaN and "Do only PP" declare
      ! nothing, and the state such a run writes is a relaxation snapshot:
      ! unless it certifies it is written certified=F with that as the reason,
      ! and the run exits 0, because there was no claim to refuse.
      call certification_note_stationarity_claim((newton_finished .or. &
                     steady_gates_converged).and..not.physical_trajectory)

      ! Optional measurements separate the standing boundary, a boundary
      ! rebuilt at the held composition, and the final source reconstruction.
      ! These measurements claim no stationary state and are default off.
      if (boundary_trace_armed()) then
         rho = u(1,:)
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,          &
                                    nheiii,nheiTR,nm,ne,n_tot)
         call conservation_budget_request_next('march_standing_boundary')
         call assemble_residual(u,n_tot+ne,f_sp,heat,cool,Rres)
         call write_stationary_residual_record('march_standing_boundary')
         call ghost_record_of_this_evaluation('march_standing_boundary', &
                                               u,Rres)
         call Apply_BC(u)
         rho = u(1,:)
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,          &
                                    nheiii,nheiTR,nm,ne,n_tot)
         call conservation_budget_request_next('march_rebuilt_boundary')
         call assemble_residual(u,n_tot+ne,f_sp,heat,cool,Rres)
         call write_stationary_residual_record('march_rebuilt_boundary')
         call ghost_record_of_this_evaluation('march_rebuilt_boundary',  &
                                               u,Rres)
      endif
      call certify_the_state_to_be_written((newton_finished .or. &
                        steady_gates_converged).and..not.physical_trajectory, &
                        'final marched state')
      ! The molecular columns are read from the sweep arrays: refresh
      ! them from THIS state first, so one row is one state (the lower
      ! ghosts' rho moves after the sweep; see the routine).
      call molecular_carrier_densities_from_state(rho,f_sp)
      call boundary_gas_state_from_conserved
      call write_output(rho,v,p,T,heat,cool,eta,                         &
                        nhi,nhii,nhei,nheii,nheiii,nheiTR,nm,'eq',       &
                        conserved_u=u, conserved_f=f_sp)

      call assert_written_state_is_the_accepted_one

      ! Diagnostic: radiative cooling in each channel vs radius
      ! (reuses eval_cool's coefficients; see Huang et al. 2023 Fig. 10).
      call write_cool_breakdown_eq(T,rho,f_sp)

      ! Diagnostic: volumetric heating in each channel vs radius
      ! (photoionization per absorber + Balmer + He-recomb + Penning).
      call write_heat_breakdown_eq(T,rho,f_sp)

      ! Diagnostic: H(n=2) populations, Balmer proton source, and
      ! photoelectric/de-excitation heating vs radius (Huang Figs. 11/27/10/26).
      if (use_excited_H) call write_excited_H

      ! Rewrite the resolved-configuration record now that the wind exists:
      ! the configuration in it is the same one written before the run, and
      ! the elemental fluxes over the overlap window are those of the state
      ! the certification above measured (write_element_flux_profile).
      call write_resolved_config


      ! Post processing to include advection
      write(*,*) '(EXHALE_main.f90) Starting the post processing routine..'

      call post_process_adv(rho,v,p,T,heat,cool,eta,    &
                            nhi,nhii,nhei,nheii,nheiii,nheiTR,nm,f_sp, &
                            adv_state)
      
      write(*,*) '(EXHALE_main.f90) Post processing routine done.'
      ! The record is in the _adv headers and in the log. The marching
      ! route's exit status stays the verdict on the solved state it wrote
      ! (certification_stop_uncertified below); a reader of the _adv
      ! products reads their own record.
      call adv_derived_state_report(adv_state, 'EXHALE_main')

      ! Cells at which the ground singlet n(1^1S) = n(He I) - n(2^3S) came out
      ! negative and was floored at zero (he_ground_singlet_density in
      ! composition.f90). Reported here rather than with the counters above
      ! because the post-process is one of the consumers, so this is the first
      ! point at which the count is complete. Silent for a run whose two
      ! helium columns never crossed -- which is every run in which the
      ! metastable stays well below the summed He I, and the statement that
      ! such a run is the one an unguarded build produces.
      if (n_cells_he_singlet_clamped .gt. 0) then
         write(*,'(A,I0,A)')                                                  &
            '     helium ground singlet: ', n_cells_he_singlet_clamped,       &
            ' cell evaluation(s) floored at zero'
      endif
      
                                    
      ! Get CPU time
      finish = omp_get_wtime()
      
      ! Write final execution time
      exec_time = finish - start
      n_hrs = floor(exec_time/3600.0)
      n_min = floor((exec_time - 3600.0*n_hrs)/60.0)
      n_sec = exec_time - 3600.0*n_hrs - 60.0*n_min

      write(*,*) ' '
      write(*,100) 'Execution Time = ', n_hrs,' h ', &
                                        n_min,' m ', &
                                        n_sec,' s'
100   format  (A17,I2,A3,I2,A3,F8.5,A2) 
      
      
      call steady_mass_loss_rate


      ! THE RUN'S EXIT STATUS SAYS WHETHER WHAT IT WROTE IS CERTIFIED.
      ! Everything is on disk by now -- the profiles, the breakdowns, the
      ! advection-corrected post-process, the resolved-configuration record
      ! and the mass-loss rate above -- so the status is a verdict about a
      ! complete set of files and never a reason for an incomplete one.
      !
      ! THE STATUS FOLLOWS THE CLAIM, NOT THE RUN MODE. A run that DECLARED a
      ! stationary state -- the marching residual gate or the JFNK finish --
      ! and then wrote a state the certification refused exits 2 and names
      ! the refusing entries, in EVERY run mode. A run that ended on the
      ! marching stop, a step cap, a stall or any other bound made no such
      ! claim and exits 0, in every run mode; a stationary solve that failed
      ! exits 3.
      ! The `init` exemption of the run-mode contract (section 2) covers the
      ! PHYSICAL-step claims -- the clock, the budgets, the histories -- which
      ! an initialization run does not make. Stationarity is not one of them:
      ! a Newton-finished initialization run asserts that its written state is
      ! stationary, and the status is what tells a caller whether that
      ! assertion was certified. Which stops count as a claim is recorded by
      ! certification_note_stationarity_claim above, and the routine below
      ! exits 0 by itself for a run that claimed nothing.
      if (regional_enabled.and..not.regional_passed) stop 4
      call certification_stop_uncertified
      if (physical_trajectory.and..not.l_isnan) &
         write(*,'(A)') ' (EXHALE_main) physical trajectory completed;'// &
              ' stationary certification is diagnostic;'// &
              ' acceptance requires the profile-history checker.'


      contains

      subroutine write_physical_energy_rows(step)
      ! Printing alone: identity/refusal computation remains unconditional.
      integer, intent(in) :: step
      if (.not.as_verd%identity_evaluated.or.run_mode.ne.run_mode_phys) return
               write(*,'(A,I0,A,ES12.5,A,ES12.5,A,ES12.5,A,ES12.5,'//     &
                     'A,ES12.5)')                                         &
                    '   energy-identity: step=', step,                   &
                    ' d_u_th=', as_verd%d_u_th,                           &
                    ' d_u_form=', as_verd%d_u_form,                       &
                    ' Q_ext_dt=', as_verd%q_ext_dt,                       &
                    ' d_u_th_transport=', as_verd%d_u_th_transport,       &
                    ' residual/scale=', as_verd%identity_residual         &
                                        /as_verd%identity_scale
               write(*,'(A,I0,A,ES12.5,A,I0,A,I0,A,L1)')                  &
                    '   hydro-time-row: step=', step,                    &
                    ' max=', as_verd%hydro_row_max,                       &
                    ' cell=', as_verd%hydro_jworst,                       &
                    ' row=', as_verd%hydro_kworst,                        &
                    ' above_tol=', as_verd%hydro_row_above

      end subroutine write_physical_energy_rows


      subroutine regional_state_sample(seconds)
      ! Read physical-cell state and the accepted step's RK-averaged mass flow.
      ! The sound-speed scale uses gamma_ad = 5/3: atomic gas only, where it
      ! is exact. The regional keys are refused in a molecular run
      ! (thereis_mol, the check after input_read in the main program), so caloric_mixture_active is
      ! false and adiabatic_index_from_state returns gamma_ad in every cell.
      real*8,intent(in) :: seconds
      ! Three regions, each with the fields after n_cell_fields.
      integer,parameter :: n_region_values=3*(n_regional_fields-n_cell_fields)
      real*8 :: values(n_cell_fields*N+n_region_values)
      real*8 :: scale(n_cell_fields*N+n_region_values)
      real*8 :: q(n_cell_fields),norm(n_cell_fields)
      real*8 :: vol,gas,acoustic,flow(0:N),cs,hnuc
      integer :: region(n_cell_fields*N+n_region_values)
      integer :: field(n_cell_fields*N+n_region_values)
      integer :: jj,kk,m,reg,lo,hi,pu
      if (.not.regional_enabled) return
      m=0;acoustic=0d0
      flow=(regional_flux(:,1)+regional_flux(:,2)+4d0*regional_flux(:,3))/6d0
      do jj=1,N
         reg=regional_region(jj)
         cs=sqrt(gamma_ad*p(jj)/rho(jj))*v0
         if(regional_initializing.and.regional_window.eq.0d0) then
            if(cs+v(jj)*v0.le.0d0) error stop 'no outward acoustic characteristic for automatic regional window'
            acoustic=acoustic+(r_edg(jj)-r_edg(jj-1))*R0/(cs+v(jj)*v0)
         endif
         q(1:6)=(/rho(jj)*n0*mu,v(jj)*v0,p(jj)*p0,T(jj)*T0,ne(jj)*n0,n_tot(jj)*n0/)
         q(7:n_cell_fields)=rho(jj)*n0*f_sp(jj,:)
         ! Atomic H nuclei: H I and H II.
         hnuc=rho(jj)*n0*(f_sp(jj,isp_HI)+f_sp(jj,isp_HII))
         norm=hnuc;norm(1:4)=(/q(1),cs,q(3),q(4)/)
         do kk=1,n_cell_fields
            m=m+1;values(m)=q(kk);scale(m)=norm(kk)
            region(m)=reg;field(m)=kk
         enddo
      enddo
      do reg=1,3
         if(.not.any(regional_region.eq.reg)) cycle
         lo=findloc(regional_region,reg,dim=1);hi=findloc(regional_region,reg,dim=1,back=.true.)
         values(m+1:m+2)=0d0
         do jj=lo,hi
            ! The finite-volume geometry omits the common solid angle.
            vol=4d0*acos(-1d0)*spherical_cell_volume(jj)*R0**3
            gas=u(3,jj)-0.5d0*u(2,jj)**2/u(1,jj)
            values(m+1)=values(m+1)+rho(jj)*n0*mu*vol
            values(m+2)=values(m+2)+gas*p0*vol
         enddo
         values(m+3)=flow(hi)*4d0*acos(-1d0)*n0*mu*v0*R0**2
         scale(m+1:m+2)=values(m+1:m+2)
         cs=sqrt(gamma_ad*p(hi)/rho(hi))*v0
         scale(m+3)=4d0*acos(-1d0)*rho(hi)*n0*mu*cs*r_edg(hi)**2*R0**2
         field(m+1:m+3)=(/field_mass_inventory,field_thermal_energy_inventory, &
                          field_mass_flow/);region(m+1:m+3)=reg;m=m+3
      enddo
      if(regional_initializing) then
         call regional_begin(values(:m),scale(:m),region(:m),field(:m),acoustic)
         open(newunit=pu,file=trim(output_dir)//'regional_profile_history.txt',status='replace')
         close(pu)
      else
         call regional_sample(seconds,values(:m))
      endif
      if(regional_initializing.or.mod(n_steps_accepted,regional_profile_every).eq.0.or. &
         regional_passed.or.regional_exhausted) then
         call write_regional_profiles
      endif
      end subroutine regional_state_sample

      subroutine write_regional_profiles
      ! One physical profile at an adopted state; no clock or statistics change.
      integer :: unit,jj
      if(.not.regional_enabled) return
      open(newunit=unit,file=trim(output_dir)//'regional_profile_history.txt',status='old',position='append')
      write(unit,'(A,I0,1X,ES25.17E3,1X,I0)') '# FRAME ',n_steps_accepted,t_phys,N
      write(unit,'(A)') '# columns r_R0 region rho_g_cm3 v_cm_s p_erg_cm3 T_K ne_cm3 ntot_cm3'
      do jj=1,N
         write(unit,'(ES25.17E3,1X,I0,6(1X,ES25.17E3))') r(jj),regional_region(jj), &
              rho(jj)*n0*mu,v(jj)*v0,p(jj)*p0,T(jj)*T0,ne(jj)*n0,n_tot(jj)*n0
      enddo
      write(unit,'(A)') '# END_FRAME'
      close(unit)
      regional_last_profile_step=n_steps_accepted
      end subroutine write_regional_profiles

      include 'stationary_state_capture.inc'
      include 'stationary_residual_record.inc'
      include 'gas_admissible_perturbation.inc'
      include 'carrier_balance_record.inc'
      include 'frozen_derivative_steps.inc'
      include 'live_residual_derivatives.inc'


      subroutine steady_mass_loss_rate
      ! THE MASS-LOSS RATE OF THE STATE NOW HELD, Mdot = 4 pi rho v r^2 [g/s],
      ! reported in log10 and appended to the run's report file.
      !
      ! WHERE IT IS EVALUATED.  Twenty cells below the top of the grid, so
      ! that the upper boundary closure is not what sets rho and v there; on
      ! a grid with fewer than 21 physical cells that index is held inside
      ! [1,N], because below cell 1 the base closure and not the wind sets
      ! them.
      !
      ! A logarithm exists only where the flow at that radius is directed
      ! outward: rho v <= 0 is an inflow, which is not a mass-loss rate, and
      ! log10 of it is not a number to report.
      !
      ! Every route that writes a state writes this line of the same state,
      ! so the routine is called from the marching route and from the
      ! stationary evaluation alike.
      integer :: j_mdot
      ! THE MACH NUMBER OF THE OUTERMOST PHYSICAL CELL
      ! (md/outer_boundary_subsonic_review_20261009.md). Where the
      ! outer face is subsonic, one acoustic characteristic enters the
      ! domain and the outer ghost condition (Apply_BC.f90, free_outflow_ghost)
      ! supplies it; it can then select the member of the subsonic family and
      ! with it Mdot. Past the sonic point no outer condition is needed. The
      ! number is reported with every Mdot, and below mach_outer_supersonic
      ! the line says what it means.
      !
      ! SUBSONIC OUTER FACE: it gets no other
      ! treatment. The escape models this code is compared with put the outer
      ! face past the sonic point and state no incoming condition (Salz et al.
      ! 2016, A&A 586, A75, sect. 3.2; Murray-Clay et al. 2009, ApJ 693, 23,
      ! sect. 2.2; Caldiroli et al. 2021, A&A 655, A30, sect. 5). A relaxed
      ! characteristic condition (Poinsot & Lele 1992, J. Comput. Phys. 101,
      ! 104) would make Mdot conditional on an exterior pressure that no such
      ! model states, so it is not implemented (project rule: physics the
      ! published models do not treat is recorded, not forced in). The Mdot of
      ! a run whose outermost cell is below mach_outer_supersonic is therefore
      ! NOT a quantitative result, and both the run log and EXHALE_setup.out
      ! say so.
      real*8 :: mach_outer, gam_outer
      real*8, parameter :: mach_outer_supersonic = 1.1d0

      j_mdot   = max(N - 20, 1)
      Mdot_cgs = 4.0*pi*rho(j_mdot)*v(j_mdot)*r(j_mdot)*r(j_mdot)          &
                 *n0*v0*mu*R0*R0
      outflow_at_mdot_cell = (Mdot_cgs .gt. 0.0d0)
      if (outflow_at_mdot_cell) then
         Mdot = log10(Mdot_cgs)
         ! Correct for the 2D approximation used
         if (appx_mth.eq.'Rate/2 + Mdot/2') Mdot = Mdot - log10(2.0)
         if (appx_mth.eq.'Mdot/4') Mdot = Mdot - log10(4.0)
      else
         Mdot = 0.0d0
      endif

      write(*,*) ' '
      write(*,*) '----- Results -----'
      write(*,*) ' '
      write(*,*) '---> 2D approximate method: ', appx_mth
      if (caloric_mixture_active) then
         gam_outer = adiabatic_index_from_state(N, rho(N), p(N))
      else
         gam_outer = gamma_ad
      endif
      mach_outer = abs(v(N))/sqrt(gam_outer*p(N)/rho(N))
      if (outflow_at_mdot_cell) then
         write(*,101) ' ---> Log10 of steady-state Mdot = ', Mdot, ' g/s'
      endif
      write(*,'(A,F8.3,A,F8.4,A)') ' ---> Mach number of the outermost'//  &
           ' cell = ', mach_outer, ' (r = ', r(N), ' R_p)'
      if (mach_outer .lt. mach_outer_supersonic) then
         write(*,'(A)') ' ---> NOT A QUANTITATIVE MDOT: the outer face is'//&
              ' subsonic or near sonic, so the outer ghost condition (a gas'
         write(*,'(A)') '      at rest at the p/rho of the outermost cell)'//&
              ' supplies the incoming acoustic characteristic and can set'
         write(*,'(A)') '      Mdot. Place the outer face past the sonic'//  &
              ' point ("Outer radius [R_p]:"; see'
         write(*,'(A)') '      md/outer_boundary_subsonic_review_20261009.md'//&
              ' section 6).'
      endif
      if (outflow_at_mdot_cell) then
         continue
      else
         write(*,'(A,ES11.3,A)') ' ---> no outward mass flux at the '//     &
              'evaluation radius: rho*v*r^2 = ', Mdot_cgs,                  &
              ' g/s, no steady-state Mdot'
      endif

      open(unit = outfile, file = trim(output_dir)//'EXHALE_setup.out', access = 'append' )
         write(outfile,101) ' '
         if (outflow_at_mdot_cell) then
            write(outfile,102) ' - Log10 of steady-state Mdot = ', Mdot,   &
                 ' g/s'
         else
            write(outfile,'(A,ES11.3,A)') ' - no outward mass flux at'//   &
                 ' the evaluation radius: rho*v*r^2 = ', Mdot_cgs, ' g/s'
         endif
         write(outfile,'(A,F8.3)') ' - Mach number of the outermost cell = ', &
              mach_outer
         if (mach_outer .lt. mach_outer_supersonic) then
            write(outfile,'(A)') ' - NOT A QUANTITATIVE MDOT: the outer'//  &
                 ' face is subsonic or near sonic and the outer ghost'//     &
                 ' condition can set Mdot'
         endif
      close(unit = outfile)

101   format (A35,F5.2,A4)
102   format (A32,F5.2,A4)
      end subroutine steady_mass_loss_rate


      subroutine stationary_claim_and_work_state_verdict(rep_stored,       &
                                                         rep_swept)
      ! THE ANSWERS OF A STATIONARY EVALUATION, AND WHICH STATE EACH IS OF.
      !
      !   (a) DOES THE FILE'S OWN STATIONARY CLAIM REPRODUCE?  A state file
      !       written as certified states a stationary claim about the pair
      !       it stores, as the pair (certified=, cert_reason=) of its
      !       '# coupling:' header; the loader keeps that pair as
      !       ic_certified and ic_cert_reason.  The certification of the
      !       STORED pair (rep_stored) answers it, and it is the verdict this
      !       run records: the certified pair of the files it writes and the
      !       exit status of the evaluation.  A file that claimed nothing has
      !       no claim to reproduce, and measuring it refuses nothing.
      !
      !   (b) WHAT DOES THE CERTIFICATION READ ONE COMPOSITION SWEEP LATER?
      !       rep_swept, the work state's.  It is a measure of how
      !       stationary the stored composition is under its own field,
      !       REPORTED ONLY: it sets no header and no exit status, and on the
      !       evaluate route the work state is not written.
      !
      ! A passing (b) is never a confirmation of a refused (a): the claim is
      ! about the stored pair, and the sweep has moved the composition.
      type(cert_report), intent(in) :: rep_stored, rep_swept
      write(*,'(A)') ' '
      write(*,'(A)') ' (EXHALE_main) the answers of this evaluation:'
      if (ic_certified) then
         write(*,'(A,A)') '   original claim of the file: certified=T'//    &
              ' cert_reason=', trim(ic_cert_reason)
         ! A claim is reproduced on the region it was made on: a file
         ! certified_in_wind claims the wind region, any other certified
         ! file (certified_all_cells, or no token from an older writer) the
         ! whole column. The pair RECORDED is the stored pair's own verdict:
         ! under "Certification region: all" the all-cell verdict
         ! (certified_all_cells), else the wind verdict (certified_in_wind,
         ! labeled, not refused), else the refusal; under
         ! "wind" the wind verdict; a state with no region-gated row on the
         ! whole column (the stored-pair certification of the evaluate
         ! route states the rule where it is applied).
         ! A wind claim made for another wind start radius asks another
         ! question: it is neither reproduced nor refuted here (the pair
         ! recorded follows this run's own regions all the same).
         if (trim(ic_cert_reason) .eq. 'certified_in_wind' .and.           &
             abs(ic_cert_wind_r - cert_regime_wind_r) .gt.                 &
             1.0d-12*cert_regime_wind_r) then
            write(*,'(A,F0.4,A,F0.4,A)') '   original claim: NOT'//        &
                 ' RE-JUDGED -- the file claims certified_in_wind for'//   &
                 ' r >= ', ic_cert_wind_r, ' R_p; this run measures the'// &
                 ' wind region from ', cert_regime_wind_r, ' R_p'
         else if (rep_stored%certified_all .or.                            &
             (trim(ic_cert_reason) .eq. 'certified_in_wind' .and.          &
              rep_stored%certified_wnd)) then
            write(*,'(A)') '   original claim: REPRODUCED -- the'//         &
                 ' certification of the stored pair certifies it on the'//&
                 ' region the claim names'
         else
            write(*,'(A)') '   original claim: NOT REPRODUCED -- the'//     &
                 ' certification of the stored pair refuses it on the'//  &
                 ' region the claim names'
         endif
      else
         write(*,'(A,A)') '   original claim of the file: certified=F'//    &
              ' cert_reason=', trim(ic_cert_reason)
         write(*,'(A)') '   original claim: NONE MADE -- the file states'// &
              ' no stationary claim, so nothing is reproduced or refused'
      endif
      if (rep_stored%certified) then
         if (rep_stored%region .eq. cert_region_in_wind .and.               &
             cert_gate_all_cells) then
            write(*,'(A)') '   stored pair verdict: CERTIFIED IN THE WIND'//&
                 ' -- the all-cell verdict does not hold; every active'//  &
                 ' equation is within its tolerance on the wind region'
         else
            write(*,'(A)') '   stored pair verdict: CERTIFIED -- every'//   &
                 ' active equation of the inventory is within its'//       &
                 ' tolerance'
         endif
      else
         write(*,'(A)') '   stored pair verdict: NOT CERTIFIED -- the'//    &
              ' certification report of the stored pair names the entries'
      endif
      if (rep_swept%certified) then
         write(*,'(A)') '   after one composition sweep (reported only):'// &
              ' CERTIFIED'
      else
         write(*,'(A)') '   after one composition sweep (reported only):'// &
              ' NOT CERTIFIED -- its report above names the entries'
      endif
      ! The verdict and the PAIR RECORDED are two statements and are printed
      ! as two: a run that measures a state whose file claimed nothing
      ! refuses nothing, so the recorded reason is 'no_stationary_claim'
      ! however the entries came out.
      write(*,'(A,A1,A,A)') '   the pair this evaluation records (the'//    &
           ' stored pair''s): certified=',                                 &
           merge('T','F',state_is_certified),                              &
           ' cert_reason=', trim(state_certification_reason)
      end subroutine stationary_claim_and_work_state_verdict


      subroutine evaluation_state_dump(label, u_in, f_in, p_in, T_in)
      ! Optional in-memory state record. When EXHALE_EVAL_STATE_DUMP is
      ! nonempty and not "0", write the supplied physical-cell state and
      ! the live composition-derived module counts and caloric flags to
      ! eval_state_dump.txt. Supplied columns may name the loaded state
      ! while module columns reflect the state held at this call; an
      ! unchanged input file cannot establish either in-memory property.
      character(len=*), intent(in) :: label
      real*8, dimension(3,1-Ng:N+Ng),         intent(in) :: u_in
      real*8, dimension(1-Ng:N+Ng,n_species), intent(in) :: f_in
      real*8, dimension(1-Ng:N+Ng),           intent(in) :: p_in, T_in
      character(len=64) :: dump_env
      character(len=1)  :: act
      integer :: j_d, k_d, mol_d
      logical, save :: dump_opened = .false.

      call get_environment_variable('EXHALE_EVAL_STATE_DUMP', dump_env)
      if (len_trim(dump_env) .eq. 0) return
      if (trim(dump_env) .eq. '0') return

      if (dump_opened) then
         open(unit = 77, file = trim(output_dir)//'eval_state_dump.txt',            &
              status = 'old', position = 'append')
      else
         open(unit = 77, file = trim(output_dir)//'eval_state_dump.txt')
         write(77,'(A)') '# the state of the stationary evaluation at'//   &
              ' named points, for an in-memory comparison'
         write(77,'(A)') '# columns j u1 u2 u3 p T f_sp(1..n_species)'//   &
              ' | n_tot n_e molecular_cell'
         write(77,'(A)') '#   the columns before the bar are the state'//  &
              ' this block names; the ones after it are the live'
         write(77,'(A)') '#   composition-derived module state at the'//   &
              ' moment of the call'
         dump_opened = .true.
      endif
      act = 'F';  if (caloric_mixture_active) act = 'T'
      write(77,'(A,A,A,I0,A,I0,A,A1)') '# block ', trim(label),            &
           ' ncell ', N, ' nspecies ', n_species,                          &
           ' caloric_mixture_active ', act
      do j_d = 1, N
         mol_d = 0
         if (allocated(molecular_cell)) then
            if (molecular_cell(j_d)) mol_d = 1
         endif
         write(77,'(I6,100ES26.16E3)', advance = 'no') j_d,                &
              u_in(1,j_d), u_in(2,j_d), u_in(3,j_d), p_in(j_d), T_in(j_d)
         do k_d = 1, n_species
            write(77,'(ES26.16E3)', advance = 'no') f_in(j_d,k_d)
         enddo
         write(77,'(2ES26.16E3,I4)') n_tot(j_d), ne(j_d), mol_d
      enddo
      close(77)
      end subroutine evaluation_state_dump


      subroutine base_mass_rows_of_this_evaluation(label, u_in, R_in)
      ! MEASUREMENT ONLY, default off. The signed continuity row of the base
      ! cells, the two face mass fluxes it differences, its own scale and its
      ! rounding floor, as the evaluation that has just assembled R_in holds
      ! them. Two evaluations of one state are compared cell by cell through
      ! these, as dimensional quantities over a common recorded scale.
      character(len=*), intent(in) :: label
      real*8, dimension(3,1-Ng:N+Ng), intent(in) :: u_in, R_in
      integer, parameter :: jl = 12
      real*8 :: R1(1:jl), Ffac(0:jl), sc(1:jl), fl(1:jl)
      real*8, dimension(1-Ng:N+Ng) :: Frho
      integer :: j
      if (.not. boundary_trace_armed()) return
      call face_mass_flux_of_state(u_in(1,:), Frho)
      do j = 0, jl
         Ffac(j) = Frho(j)
      enddo
      do j = 1, jl
         R1(j) = R_in(1,j)
         sc(j) = residual_row_scale(1, j, u_in)
         fl(j) = mass_row_rounding_floor(j, u_in)
      enddo
      call base_mass_row_trace(label, jl, R1, Ffac, sc, fl)
      end subroutine base_mass_rows_of_this_evaluation


      subroutine ghost_record_of_this_evaluation(label, u_in, R_in)
      ! MEASUREMENT ONLY, default off (EXHALE_GHOST_RECORD). One record of
      ! the lower ghost this evaluation stands on, with the base continuity
      ! row it produces, written where the residual has just been assembled.
      !
      ! The three thermodynamic numbers are taken from the conserved ghost
      ! rows the boundary LEFT, through the same caloric map the work state
      ! was built with, so the record describes the ghost the residual read
      ! and not the one the file was loaded with. The composition numbers and
      ! the residuals beside them are the sweep's own, stored cell by cell.
      character(len=*), intent(in) :: label
      real*8, dimension(3,1-Ng:N+Ng), intent(in) :: u_in, R_in
      real*8, dimension(1-Ng:N+Ng) :: Frho, p_now, T_now
      real*8 :: pg(1-Ng:0), rg(1-Ng:0), Tg(1-Ng:0)
      integer :: j
      if (.not. ghost_record_armed()) return
      do j = 1-Ng, N+Ng
         p_now(j) = pressure_from_energy_density(j, u_in(1,j),            &
                       u_in(3,j) - 0.5d0*u_in(2,j)*u_in(2,j)/u_in(1,j))
      enddo
      call comp_T_from_p(p_now, n_tot, ne, T_now)
      call face_mass_flux_of_state(u_in(1,:), Frho)
      do j = 1-Ng, 0
         pg(j) = p_now(j)
         rg(j) = u_in(1,j)
         Tg(j) = T_now(j)
      enddo
      call write_ghost_record(label, pg, rg, Tg, R_in(1,1), Frho(0),      &
                              Frho(1), residual_row_scale(1, 1, u_in),    &
                              mass_row_rounding_floor(1, u_in))
      end subroutine ghost_record_of_this_evaluation


      real*8 function mass_flux_spread(mom_in)
      ! THE RADIAL SPREAD OF THE MASS FLUX rho v r^2 over the convergence
      ! window r >= "Escape radius [R_p]" (cells j_min..N):
      !
      !     spread = ( max_j F_j - min_j F_j ) / | mean_j F_j | ,
      !     F_j    = rho_j v_j r_j^2 .
      !
      ! Continuum steady flow has constant rho v r^2. ATES (Caldiroli et
      ! al. 2021) and CETIMB (Koskinen et al. 2013a) use that condition.
      ! Here the cell-centered spread is recorded as du for reconstruction
      ! selection and diagnostics; the discrete marching stop, secondary-
      ! ionization staging, and Newton entry use numerical face mass flux
      ! or windowed state change instead.
      !
      ! THE SIGN IS KEPT AND THE NORMALIZATION IS THE MEAN. Taking |F|
      ! before the extrema reads a window whose flux reverses -- an inflow
      ! at one radius and an outflow at another, which is not a steady wind
      ! at all -- as flat, and normalizing by the minimum measures the
      ! spread against the least representative point of the window instead
      ! of its level. The floor on the denominator keeps a window whose mean
      ! flux vanishes (equal inflow and outflow) from returning Inf; that
      ! state is as far from steady as the window can be, and the floor
      ! makes the measure large rather than undefined.
      real*8, dimension(1-Ng:N+Ng), intent(in) :: mom_in
      mass_flux_spread = (maxval(mom_in(j_min:N))                         &
                          - minval(mom_in(j_min:N)))                      &
           /max(abs(sum(mom_in(j_min:N))/dble(N - j_min + 1)), 1.0d-30)
      end function mass_flux_spread


      subroutine write_operator_difference(step_no, du_now)
      ! Measure the PLM -> WENO3 operator change on one interior state.
      ! Assemble the stationary residual R=-du/dt with each scheme's own
      ! ghost fill, boundary reconstruction, and momentum-pressure split;
      ! write both rows with their scales and local time steps.
      ! The right-hand-side change is -(R_WENO3-R_PLM). Its magnitude times
      ! dt estimates the first post-handoff state change. On a hot-Uranus
      ! molecular run, dt |R|/|u| predicted the last PLM dtu within 0.5%
      ! and the first WENO3 dtu within 8%; the transient tracked the
      ! operator change.
      integer, intent(in) :: step_no
      real*8,  intent(in) :: du_now
      integer :: jj, uu
      logical :: sav_plm, sav_weno, sav_lam_on
      character(len=:), allocatable :: sav_method
      real*8  :: sc1, sc2, sc3

      sav_plm    = use_plm
      sav_weno   = use_weno3
      sav_method = rec_method
      sav_lam_on = recon_lambda_on
      recon_lambda_on = .false.       ! measure the two pure operators

      rec_method = 'PLM';    use_plm = .true.;  use_weno3 = .false.
      u_probe = u
      call Apply_BC(u_probe)
      call assemble_residual(u_probe, n_tot + ne, f_sp, heat, cool, R_plm)

      rec_method = 'WENO3';  use_plm = .false.; use_weno3 = .true.
      u_probe = u
      call Apply_BC(u_probe)
      call assemble_residual(u_probe, n_tot + ne, f_sp, heat, cool, R_weno)

      rec_method      = sav_method
      use_plm         = sav_plm
      use_weno3       = sav_weno
      recon_lambda_on = sav_lam_on

      open(newunit=uu, file=trim(output_dir)//'opdiff_profile.txt',                 &
           status='replace', action='write')
      write(uu,'(A,I0,A,ES12.4)') '# PLM -> WENO3 operator difference at '//&
           'step ', step_no, ', du = ', du_now
      write(uu,'(A)') '# same interior state, each operator with its own '//&
           'ghost fill and pressure split'
      write(uu,'(A,ES16.8)') '# dt = ', dt
      write(uu,'(A)') '# columns: r[Rp] n[cm-3] v[cm/s] T[K] '//          &
           'R_PLM_mass R_PLM_mom R_PLM_ene '//                            &
           'R_WENO3_mass R_WENO3_mom R_WENO3_ene '//                      &
           'scale_mass scale_mom scale_ene u_mass u_mom u_ene dt_loc'
      do jj = 1, N
         sc1 = residual_row_scale(1, jj, u)
         sc2 = residual_row_scale(2, jj, u)
         sc3 = residual_row_scale(3, jj, u)
         write(uu,'(1X,17(ES16.8,1X))') r(jj), W(1,jj)*n0, W(2,jj)*v0,   &
              T(jj)*T0,                                                  &
              R_plm(1,jj), R_plm(2,jj), R_plm(3,jj),                     &
              R_weno(1,jj), R_weno(2,jj), R_weno(3,jj), sc1, sc2, sc3,   &
              u(1,jj), u(2,jj), u(3,jj), dt_loc(jj)
      enddo
      close(uu)
      write(*,'(A,I0)') ' (EXHALE_main) wrote '//trim(output_dir)//'opdiff_profile.txt '//&
           'at step ', step_no

      end subroutine write_operator_difference


      subroutine write_run_counter_report
      ! Everything a finished run has to say about ITSELF: how often each
      ! guard, limiter and solver branch was taken over the whole run.
      ! It is one routine because there is one such report, and BOTH routes
      ! that end a run call it -- the marching loop below its stop line, and
      ! the direct steady route (EXHALE_PTC=1) before it stops. The direct
      ! route used to stop without printing any of it, so a PTC solve
      ! reported no ionization-solver ledger, no positivity-limiter count and
      ! no base-inflow Mach at all.
      ! A ledger nothing was recorded in stays silent, so an ordinary
      ! marching run prints exactly what it printed before.
      ! Domain record of the one-sided CO destruction model, cumulative over
      ! the run: cell visits out of domain, above the shielding table's
      ! excitation-temperature limit, and with He+ + CO the leading He+
      ! loss; and the two worst ratios of the ordering with the radius of
      ! the first.
      integer :: co_dom_out, co_dom_hot, co_dom_hep
      real*8  :: co_dom_ratio, co_dom_r, co_dom_form

      ! THE THREE COUNTERS OF THE RUN MODE, which are
      ! not one number: the steps tried, the steps kept, and, for a physical
      ! integration, the elapsed time those kept steps add up to. The gap
      ! between the first two is what a run spends in bisections; it is not
      ! part of any trajectory.
      if (spectral_basis_reuse_on) call spectral_basis_reuse_report()
      write(*,'(A,I0,A,I0,A)') '     steps: ', n_steps_accepted,          &
           ' accepted of ', n_steps_attempted, ' attempted'
      if (run_mode .eq. run_mode_phys) then
         write(*,'(A,ES14.7,A)') '     physical elapsed time: ', t_phys,  &
              ' s (sum of the accepted global dt)'
      else
         write(*,'(A)') '     initialization / continuation: no'//        &
              ' physical elapsed time is claimed'
      endif
      call attempted_step_report(n_dt_halvings)
      ! The rows the carrier solve left at the arithmetic round-off of
      ! their own full terms: accepted and flagged, informational, never a
      ! statement that a state is wrong.
      if (he_diffusion .and. n_element_refused_init .gt. 0)               &
         write(*,'(A,I0,A)') '     element steps refused inside the'//    &
              ' initialization march: ', n_element_refused_init,          &
              ' (the march went on from the entry composition each time)'
      if (transported_rows_exist()) then
         call carrier_roundoff_limited_record(nro_last, nro_total, nro_sub)
         if (nro_total .gt. 0)                                            &
            write(*,'(A,I0,A,I0,A)') '     carrier rows accepted at'//    &
                 ' their own round-off: ', nro_total, ' over ', nro_sub,  &
                 ' substep(s) (informational, never decisive)'
         ! Intervals the carrier retry could not cover. An attempt is what
         ! happened, so this ledger is never rolled back; a marked history
         ! is a statement about the states the run passed through and is
         ! reported as such.
         call carrier_exhausted_record(nex_n, nex_first, nex_last,        &
                  nex_j, nex_ic, nex_ratio, nex_phys, nex_full)
         if (nex_n .gt. 0) then
            write(*,'(A,I0,A,I0,A,I0)') '     carrier intervals NOT'//    &
                 ' covered: ', nex_n, ', first at step ', nex_first,      &
                 ', last at step ', nex_last
            write(*,'(A,I0,A,I0,A,ES12.5)') '       worst row: cell ',    &
                 nex_j, ', carrier ', nex_ic, ', |res|/physical terms ',  &
                 nex_ratio
            write(*,'(A,ES12.5,A,ES12.5)') '       physical terms ',      &
                 nex_phys, ', full terms ', nex_full
            if (.not. carrier_history_certifiable())                      &
               write(*,'(A)') '       THE CARRIER HISTORY OF THIS RUN'//  &
                    ' IS NOT CERTIFIABLE: an interval was left uncovered'
         endif
      endif

      ! Task 2: report how often the analytic-Jacobian Newton handled the
      ! ionization-equilibrium solve vs. fell back to MINPACK hybrd1.
      if (nt_calls .gt. 0) then
         write(*,'(A,I0,A,I0,A,F6.2,A)')                                       &
            '     ioniz-eq solver: Newton ', nt_calls - nt_fallback,           &
            ' / ', nt_calls, ' solves (',                                      &
            100.0d0*dble(nt_calls-nt_fallback)/dble(nt_calls),                 &
            '%); rest fell back to hybrd1'
      endif

      ! Acceptance ledger of the equilibrium solves, printed once per state
      ! kind: the states the marching loop held, the steady solver's own
      ! iterates, and the states the steady solver only probed to build its
      ! Newton model. Root validation, the molecular clamp and hybrd1 exit
      ! codes, the acceptance classes of section 113 with their largest
      ! normalized reaction residual and the longest non-root streak, the cost
      ! of the constrained element-conserving solve, the residual-decade
      ! histograms, and the admissibility signal of section 121 all belong to
      ! one ledger each. A ledger nothing was recorded in stays silent, so an
      ! ordinary marching run prints exactly what it printed before.
      call write_ioniz_eq_acceptance_report


      ! Cells whose semi-implicit energy update asked for a temperature below
      ! the range where the equation of state and the chemical network are
      ! defined (energy_semi_implicit). Such a cell has NOT converged to a
      ! physical temperature: the energy balance has no root inside the
      ! bracket, and at 0.01 T0 almost any composition satisfies its reaction
      ! balance, so a state built there is constrained by nothing. No state is
      ! assembled from one: the counters below are ATTEMPTS. Each activation
      ! refuses the attempted step it happened in, so a run can carry many of
      ! them and still end on accepted states -- what they count is how often
      ! the controller had to shorten a step for this reason. Silent for a run
      ! whose energy update stayed inside its bracket.
      if (n_energy_floor_hits .gt. 0) then
         write(*,'(A,I0,A,I0,A,I0,A,I0,A)')                                  &
            '     energy floor WARNING: ', n_energy_floor_hits,              &
            ' failed attempt(s) in ', n_energy_floor_cells(),                &
            ' distinct cell(s), steps ', energy_floor_first_step, ' to ',    &
            energy_floor_last_step, ''
      endif

      ! Cells whose Crank-Nicolson transport stage solved for a temperature
      ! below the same floor (viscous_conduction). The floor is the lower end
      ! of the range in which the equation of state and the transport
      ! coefficients are defined, and it is not a reservoir: returning it in
      ! place of the solved temperature would put c_v (T_floor - T_solved) per
      ! volume into the state that no term of the equation supplied. So no
      ! state is built there either, and the counters below are ATTEMPTS:
      ! each one refused its attempted step, which was retaken at half dt
      ! (a run that exhausted its retry budget has stopped before this
      ! report). Silent for a run whose transport stage
      ! stayed above the floor, and for every run without the
      ! "Viscosity:"/"Conduction:" keys, which never enters the stage.
      if (n_conduction_floor_hits .gt. 0) then
         write(*,'(A,I0,A,I0,A,I0,A,I0,A)')                                  &
            '     conduction floor WARNING: ', n_conduction_floor_hits,      &
            ' failed attempt(s) in ', n_conduction_floor_cells(),            &
            ' distinct cell(s), steps ', conduction_floor_first_step,        &
            ' to ', conduction_floor_last_step, ''
      endif

      ! Faces at which the high-order reconstruction produced a non-positive
      ! density or pressure and was scaled back toward the cell average
      ! (positivity_limited_faces). Silent for a run that never needed it --
      ! which is every run whose solution the reconstruction resolves, and the
      ! statement that such a run is the one an unguarded build produces.
      if (n_faces_positivity_limited .gt. 0) then
         write(*,'(A,I0,A)')                                                  &
            '     reconstruction: ', n_faces_positivity_limited,              &
            ' face state(s) scaled toward the cell average for positivity'
      endif

      ! Outer ghost cells whose boundary continuation produced a nonpositive
      ! or nonfinite density or pressure and was replaced by the zero-gradient
      ! copy of the outermost physical cell. Silent when every outer ghost
      ! state stayed admissible.
      if (n_ghost_cells_positivity_limited .gt. 0) then
         write(*,'(A,I0,A)')                                                  &
            '     boundary: ', n_ghost_cells_positivity_limited,              &
            ' ghost cell state(s) limited to zero gradient for positivity'
      endif

      ! The Mach number of the inflow the lower boundary admitted. Always
      ! reported for a run that had a base inflow at all: the maximum is a
      ! statement about how close the boundary came to over-specification,
      ! and it is worth having in the log of a run that never crossed as
      ! well as one that did.
      if (base_inflow_mach_max .gt. 0.0d0) then
         if (base_supersonic_inflow_first_step .ge. 0) then
            write(*,'(A,I0,A,I0,A,ES10.3)')                                   &
               '     base boundary WARNING: supersonic inflow on ',           &
               n_base_supersonic_inflow_steps, ' step(s), first at ',         &
               base_supersonic_inflow_first_step, ', max Mach ',              &
               base_inflow_mach_max
            write(*,*) '       The interior downstream of a supersonic'//     &
                       ' inflow is not a solution of'
            write(*,*) '       the stated problem; see section 117 of'//      &
                       ' docs/Update_EXHALE.'
         else
            write(*,'(A,ES10.3)')                                             &
               '     base boundary: inflow stayed subsonic, max Mach ',       &
               base_inflow_mach_max
         endif
      endif

      ! Cells in which the He recombination photons ionized H I faster than
      ! the stellar radiation field did, by three decades or more. The
      ! coupling is a correction to the direct photoionization integral, so
      ! this says the on-the-spot photon budget of those cells has run away.
      ! Silent for a run in which it never happened, which is every run whose
      ! cells keep an absorber for those photons.
      if (n_cells_he_rec_photoionization_dominant .gt. 0) then
         write(*,'(A,I0,A,ES10.2,A,ES8.1,A)')                                 &
            '     He recombination coupling WARNING: ',                      &
            n_cells_he_rec_photoionization_dominant,                         &
            ' cell-step(s) with dP_HI(He rec)/P_HI up to ',                  &
            he_rec_photoionization_ratio_max, ' (threshold ',                &
            he_rec_dominant_ratio, ')'
      endif

      ! The first-order flux correction that holds an RK stage inside
      ! rho > 0, rho e > 0 (positivity_limited_fluxes). Printed even when
      ! every count is zero: zero says that no stage of the run ever left the
      ! admissible set, so no interface carried a first-order flux and the
      ! trajectory is the one an unguarded build produces, and that is a
      ! statement about the run worth reading. The three numbers are
      ! different quantities:
      !   calls      = stages offered the repair, successful or not;
      !   faces      = interfaces repaired in the calls that succeeded;
      !   in accepted steps = those of them belonging to steps the marching
      !                loop kept, the repairs of an attempt discarded by the
      !                dt bisection being counted in "faces" but not here.
      write(*,'(A,I0,A,I0,A,I0,A)')                                           &
         '     flux correction: ', n_calls_flux_positivity_repair,            &
         ' positivity repair call(s), ', n_faces_flux_positivity_limited,     &
         ' face flux(es) dropped to first order, ',                           &
         n_faces_flux_positivity_limited_accepted, ' of them in accepted steps'
      ! Cells whose internal energy was taken from the advected adiabat
      ! (adiabatic_entropy_transport), summed over the accepted steps.
      write(*,'(A,I0)') '     internal energy from the adiabat (cold'//     &
         ' supersonic expanding cells), cell-steps: ',                     &
         n_cells_internal_energy_from_adiabat

      ! Faces evaluated with the Lax-Friedrichs flux because the run selected
      ! it. An LLF run prints it even when it is zero, for the same reason the
      ! Roe branch below prints its counter; no other flux reports it, the
      ! repair faces above being counted separately.
      if (flux .eq. 'LLF') then
         write(*,'(A,I0)')                                                    &
            '     LLF faces: ', n_faces_llf
      endif

      ! Faces at which the Roe flux was replaced by the HLLE flux because
      ! the estimated star state does not exist (separating flow leaves
      ! vacuum) or is not admissible.
      ! A Roe run prints it even when it is zero: zero is the statement that
      ! every face kept the Roe flux, and that is worth reading. The counter
      ! belongs to the Roe branch, so no other flux reports it.
      if (flux .eq. 'ROE') then
         write(*,'(A,I0)')                                                    &
            '     ROE faces on the HLLE branch: ', n_faces_roe_hlle
      endif

      ! Steps retaken at half dt because an RK stage left rho > 0, rho e > 0.
      ! Silent for a run that stayed inside the positivity bound of its CFL
      ! number, which is the run an unguarded build produces.
      if (n_steps_dt_halved .gt. 0) then
         write(*,'(A,I0,A,I0,A)')                                             &
            '     positivity step control: ', n_steps_dt_halved,              &
            ' step(s) retaken, ', n_dt_halvings, ' dt bisection(s)'
      endif

      ! The artificial stress is a numerical dissipation, so it is admissible
      ! only where it is negligible against the physical fluxes. Record on the
      ! final state how big it actually was and where its gate was still open.
      if (low_mach_damping_active()) then
         call contact_mode_dissipation_magnitude(u, lowmach_ratio,           &
                                     lowmach_r_peak, lowmach_r_gate)
         if (lowmach_r_gate .gt. 0.0d0) then
            write(*,'(A,ES9.2,A,F7.4,A,F7.4,A)')                             &
               '     low-Mach damping: peak |D_p|/|rho v^2+p| =',            &
               lowmach_ratio, ' at r =', lowmach_r_peak,                     &
               ' R_p; Mach gate open out to r =', lowmach_r_gate, ' R_p'
         else
            write(*,'(A)') '     low-Mach damping: Mach gate closed'//       &
               ' everywhere on the final state (term identically zero)'
         endif
      endif

      ! THE DOMAIN OF THE ONE-SIDED CO DESTRUCTION MODEL, OVER THE WHOLE
      ! RUN.  The CO row destroys CO and never forms it; that is legitimate
      ! in a cell where tau_dest << tau_res << tau_form, and both
      ! inequalities are measured on the state each accepted carrier step
      ! hands on.  The record is informational: the rates are on
      ! everywhere, and where the ordering fails the omitted formation
      ! fails with it, so the transported value stands.  The line is
      ! printed even when nothing was out of domain, because a zero in a
      ! cumulative record IS the statement that the model stayed in domain.
      if (carrier_transport .and. thereis_oxychem) then
         call carrier_co_domain_record(co_dom_out, co_dom_hot, co_dom_hep,&
                                       co_dom_ratio, co_dom_r, co_dom_form)
         write(*,'(A,ES9.2,A,I0,A,ES11.4,A,F8.4,A,ES11.4)')               &
            '     CO destruction domain: f_dom =',                       &
            carrier_co_domain_f_dom(), ', ', co_dom_out,                 &
            ' cell visits with tau_dest > f_dom tau_res, worst ratio ',  &
            co_dom_ratio, ' at r =', co_dom_r,                           &
            ' R_p; worst tau_res/tau_form ', co_dom_form
         write(*,'(A,I0,A,I0,A)')                                        &
            '       of the same visits, ', co_dom_hot,                   &
            ' above the 512 K excitation-temperature limit of the CO'//  &
            ' shielding table and ', co_dom_hep,                         &
            ' with He+ + CO the leading He+ loss of the cell'
      endif

      ! THE COUPLED SOURCE STEP, OVER THE WHOLE RUN.
      ! Three attempt statistics and one measured invariant. The pass count
      ! is the cost of the coupling; the cap count is the number of steps
      ! whose composition and temperature did not reach their fixed point,
      ! and it is a property of attempts, not of the adopted state. The mass
      ! residual is T2.2: the species mass sum against the density the step
      ! was given, which the chemistry may not write. Under the declared
      ! convention (the electron mass is carried with its ion) the bound
      ! implied by what is left out is n_e m_e / rho, at most m_e/m_H = 5.4e-4
      ! in a fully ionized hydrogen gas and smaller everywhere else.
      if (marching_step .gt. 0) then
         write(*,'(A,F6.2,A,I0,A,I0,A,I0,A)')                            &
            '     coupled source step: ', dble(n_csm_passes_total)/       &
            dble(max(n_csm_calls,1)), ' passes per coupled step on'//     &
            ' average over ', n_csm_calls, ' of them, worst ',            &
            n_csm_passes_worst, ' (step ', n_csm_worst_step, ')'
         if (n_csm_iter_cap .gt. 0) then
            write(*,'(A,I0,A,I0,A)')                                     &
               '     coupled source step: ', n_csm_iter_cap,             &
               ' step(s) reached the pass cap of ', csm_max_pass,        &
               ' without a fixed point'
         else
            write(*,'(A)') '     coupled source step: every step reached'&
               //' its fixed point within the pass cap'
         endif
         ! WHICH BOUND THE EXITS WERE TAKEN ON.  The stopping test is a
         ! statement about the error of the state it accepts: on a pass
         ! whose sequence gives an estimate the bound is
         ! |theta/(1-theta)| times the increment, and on a pass that gives
         ! none it is the increment itself, which is the stricter of the
         ! two wherever the guards admit a decaying mode.
         write(*,'(A,I0,A,I0,A)')                                        &
            '     coupled source step: ', n_csm_exit_est,                &
            ' exit(s) on the estimated error, ', n_csm_exit_incr,        &
            ' on the last increment'
         ! WHAT THE ACCEPTED STATE IS WORTH, MEASURED against the fixed
         ! point of the same sequence (csm_err_probe).  The two worst
         ! distances are in the two norms of the stopping test and belong
         ! beside its two tolerances; the counts say on how many steps the
         ! accepted state stood further away than the tolerance it was
         ! accepted under.
         if (csm_err_probe) then
            write(*,'(A,I0,A,ES10.3,A,ES10.3)')                          &
               '     accepted state against its fixed point: ',          &
               n_csm_probe, ' measured, worst distance dT/T ',           &
               csm_probe_worst_T, ', worst dcomp ', csm_probe_worst_c
            write(*,'(A,I0,A,I0,A,I0,A)')                                &
               '     accepted state against its fixed point: ',          &
               n_csm_probe_over_T, ' over csm_T_tol, ',                  &
               n_csm_probe_over_c, ' over csm_comp_tol, ',               &
               n_csm_probe_stall,                                        &
               ' probe(s) short of csm_probe_tol at the pass cap'
         endif
         write(*,'(A,ES10.3,A,I0)')                                      &
            '     chemistry mass closure: worst |sum n_s m_s - rho|/rho =',&
            csm_mass_resid_run, ' at step ', csm_mass_resid_step
         ! The size of the formation/excitation reservoir change against the
         ! step's own thermal source. It is NOT a term of the energy row
         ! under this code's definition of heat and cool (see the coupled
         ! source step), and this is what it would be worth if they were
         ! redefined as the gross exchange with the radiation field.
         write(*,'(A,ES10.3)')                                            &
            '     formation reservoir change, worst |du_form| /'//        &
            ' |dt (heat-cool)| =', csm_uform_frac_run
         ! The extrapolation of the pass sequence's geometric limit. The
         ! last line is the admissibility assertion: both records are
         ! identically zero when the ratio test that builds the candidate
         ! is right, so a nonzero value says an inadmissible state was
         ! handed to the next pass.
         if (csm_extrap_on) then
            write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)')                  &
               '     geometric limit of the pass sequence: ',             &
               n_csm_x_attempt, ' attempt(s), ', n_csm_x_guard,           &
               ' refused by the guards, ', n_csm_x_applied, ' taken, ',   &
               n_csm_x_kept, ' beat the pass they replaced, ',            &
               n_csm_x_slack, ' fell short of it and ', n_csm_x_refused,  &
               ' undone'
            write(*,'(A,I0,A,I0,A,F6.3)')                                 &
               '     geometric limit: ', n_csm_x_exit, ' of the ',        &
               n_csm_x_applied, ' taken were met by the stopping test'//  &
               ' on the very next pass; smallest damping of an'//         &
               ' extrapolation step ', csm_x_damp_min_seen
            write(*,'(A,ES10.3,A,ES10.3)')                                &
               '     geometric limit admissibility: worst species'//      &
               ' fraction outside [0,1] ', csm_x_worst_fneg,              &
               ', worst temperature outside its bracket ',                &
               csm_x_worst_T_out
         endif
      endif

      end subroutine write_run_counter_report


      subroutine coupled_pair_geometric_error_estimate
      ! From three pair iterates, form each block's Rayleigh ratio theta
      ! and return csm_err_safety*|theta/(1-theta)| times its last increment
      ! in the stopping norm. The stopping test and guarded extrapolation
      ! share this estimate. If the ratio is unavailable or refused by a
      ! guard, return the increment and mark csm_err_ok false.
      ! See ../EXHALE_v1.00/md/coupled_source_loop_cost.md sections 5-8.
      real*8  :: p11, p12, p22, q11, q12, q22, mT, mc
      integer :: j, isp
      logical :: geometric

      ! The increments of THIS pass, in the stopping test's own units:
      ! relative for the temperature, absolute mass fraction for the
      ! composition.  Over 1:N, because that is the range the test is taken
      ! over and the norm has to be the test's norm.
      do j = 1, N
         csm_geom_eT(j) = (T(j) - T_csm_prev(j))/max(abs(T(j)), 1.0d-99)
      enddo
      do isp = 1, n_species
         do j = 1, N
            csm_geom_ec(j,isp) = f_sp(j,isp) - f_sp_csm(j,isp)
         enddo
      enddo

      csm_err_ok       = .false.
      csm_err_T        = csm_dT
      csm_err_c        = csm_dcomp
      csm_geom_theta_T = 0.0d0
      csm_geom_theta_c = 0.0d0
      if (.not. csm_geom_have_prev) return
      if (i_csm .lt. csm_geom_first_pass) return

      p22 = sum(csm_geom_eT_prev(1:N)**2)
      p12 = sum(csm_geom_eT(1:N)*csm_geom_eT_prev(1:N))
      p11 = sum(csm_geom_eT(1:N)**2)
      q22 = sum(csm_geom_ec_prev(1:N,:)**2)
      q12 = sum(csm_geom_ec(1:N,:)*csm_geom_ec_prev(1:N,:))
      q11 = sum(csm_geom_ec(1:N,:)**2)

      geometric = (p22 .gt. 0.0d0) .and. (q22 .gt. 0.0d0)
      if (geometric) then
         csm_geom_theta_T = p12/p22
         csm_geom_theta_c = q12/q22
         ! A decaying mode of EITHER sign whose amplification is bounded,
         ! and an increment that has actually shrunk.  The sign is not a
         ! free choice: MEASURED on mol_base_handoff, the cosine between
         ! consecutive increments is -0.85 to -1.00, so the mode of this
         ! loop ALTERNATES and its ratio is negative (-0.06 to -0.16 in
         ! the L2 norm of the pair).  That is what an alternating solve of
         ! two blocks does, each of the two overshooting what the other
         ! asks for; the magnitudes COST5 measured (0.072 and 0.171) are
         ! |theta| and carry no sign.  The geometric sum holds for any
         ! |theta| < 1, and for theta negative it places the limit BETWEEN
         ! the last two iterates, at |theta|/(1+|theta|) of the way back.
         geometric = abs(csm_geom_theta_T) .gt. 0.0d0                    &
               .and. abs(csm_geom_theta_T) .lt. csm_geom_theta_max       &
               .and. abs(csm_geom_theta_c) .gt. 0.0d0                    &
               .and. abs(csm_geom_theta_c) .lt. csm_geom_theta_max       &
               .and. p11 .lt. p22 .and. q11 .lt. q22
      endif
      ! WHAT THE SEQUENCE LOOKS LIKE, for the measurement the guards rest
      ! on.  The magnitude ratio is || d_k || / || d_{k-1} ||, the cosine
      ! is the angle between the two increments, and the model residual
      ! below is what a single decaying mode leaves unexplained.  A
      ! magnitude ratio that decays while the cosine is small is a
      ! sequence whose ERROR NORM contracts geometrically without its
      ! error DIRECTION persisting, and no single-mode statement acts on
      ! it.
      if (csm_geom_debug .and. p22 .gt. 0.0d0 .and. q22 .gt. 0.0d0)     &
         write(*,'(a,i0,a,i0,a,f8.4,a,f8.4,a,f8.4,a,f8.4)')             &
            ' CSMXSEQ step ', marching_step, ' pass ', i_csm, ' ratioT= ',      &
            sqrt(p11/p22), ' cosT= ', p12/sqrt(max(p11*p22,1.0d-99)),   &
            ' ratioC= ', sqrt(q11/q22), ' cosC= ',                      &
            q12/sqrt(max(q11*q22,1.0d-99))
      if (geometric) then
         ! The geometric model's own residual, || d_k - theta d_{k-1} ||
         ! against || d_k ||.  This is the question a scalar ratio taken
         ! component by component cannot be asked, and for a
         ! Rayleigh-quotient theta it is exactly |sin| of the angle
         ! between the two increments.
         mT = max(p11 - 2.0d0*csm_geom_theta_T*p12                       &
                      + csm_geom_theta_T**2*p22, 0.0d0)
         mc = max(q11 - 2.0d0*csm_geom_theta_c*q12                       &
                      + csm_geom_theta_c**2*q22, 0.0d0)
         geometric = mT .le. csm_geom_model_tol**2*p11                    &
               .and. mc .le. csm_geom_model_tol**2*q11
      endif

      if (geometric) then
         csm_err_ok = .true.
         ! csm_err_safety carries the norm the estimate is taken in over
         ! to the norm the test is taken in; see its declaration for the
         ! measurement that sets it.
         csm_err_T  = csm_err_safety                                      &
                      *abs(csm_geom_theta_T/(1.0d0 - csm_geom_theta_T))   &
                      *csm_dT
         csm_err_c  = csm_err_safety                                      &
                      *abs(csm_geom_theta_c/(1.0d0 - csm_geom_theta_c))   &
                      *csm_dcomp
      endif

      end subroutine coupled_pair_geometric_error_estimate


      subroutine coupled_pair_fixed_point_distance
      ! HOW FAR THE ACCEPTED STATE STOOD FROM THE FIXED POINT, MEASURED.
      ! Called on the probe pass whose increment reached csm_probe_tol,
      ! four decades below the stopping tolerance, so the pair the loop
      ! stands at is the fixed point at this precision and the distance to
      ! the state the stopping test accepted is the error that test
      ! admitted.  Both norms are the test's own: relative max for the
      ! temperature, absolute mass fraction max for the composition.  One
      ! line per accepted state, so that the whole distribution can be read
      ! from a run and not just its worst entry.
      real*8  :: dist_T, dist_c
      integer :: j, isp

      dist_T = 0.0d0
      do j = 1, N
         dist_T = max(dist_T, abs(T(j) - csm_probe_T_acc(j))              &
                              /max(abs(T(j)), 1.0d-99))
      enddo
      dist_c = 0.0d0
      do isp = 1, n_species
         do j = 1, N
            dist_c = max(dist_c, abs(f_sp(j,isp) - csm_probe_f_acc(j,isp)))
         enddo
      enddo

      n_csm_probe = n_csm_probe + 1
      if (dist_T .gt. csm_T_tol)    n_csm_probe_over_T = n_csm_probe_over_T + 1
      if (dist_c .gt. csm_comp_tol) n_csm_probe_over_c = n_csm_probe_over_c + 1
      csm_probe_worst_T = max(csm_probe_worst_T, dist_T)
      csm_probe_worst_c = max(csm_probe_worst_c, dist_c)
      write(*,'(a,i0,a,i0,a,i0,a,es11.4,a,es11.4,a,es11.4,a,es11.4)')     &
         ' CSMERR step ', marching_step, ' accepted at pass ',                    &
         csm_probe_pass_accepted, ' fixed point at pass ', i_csm,         &
         ' distT= ', dist_T, ' distC= ', dist_c, ' dT= ', csm_dT,        &
         ' dC= ', csm_dcomp

      end subroutine coupled_pair_fixed_point_distance


      subroutine coupled_pair_geometric_limit
      ! THE LIMIT OF THE COUPLED PASS SEQUENCE AS THE NEXT ITERATE, from
      ! the ratio coupled_pair_geometric_error_estimate has just measured.
      ! Called at the end of a pass that did not meet the stopping test.
      ! Where the estimate exists and the error it reports is already
      ! within reach of the tolerance, the pair is moved to the limit of
      ! the geometric sequence it belongs to, damped to the largest
      ! multiple that keeps the state admissible.  Taking the move breaks
      ! the sequence deliberately, and the loop then collects a fresh pair
      ! before another estimate can be taken.
      real*8  :: aT, ac, sdamp, bnd, stp, gj, gstp
      real*8  :: t_floor_j, t_ceil_j, fx
      integer :: j, isp
      logical :: geometric

      if (csm_x_used .ge. csm_extrap_max) return
      ! No estimate, no limit: the two are the same statement about the
      ! same three terms.
      if (.not. csm_err_ok) return

      n_csm_x_attempt = n_csm_x_attempt + 1

      ! THE REACH OF THE MODEL, and this guard is what decides whether
      ! the extrapolation pays at all.  What the candidate removes is
      ! the modeled part of the error; what it LEAVES is the part the
      ! model does not explain, and MEASURED that part is of the same
      ! order as the modeled part itself unless the sequence is
      ! already close to its limit (see csm_x_reach).  So the candidate
      ! is taken only where the estimated error is already inside the
      ! ball the loop is aiming for, loosened by csm_x_reach: that is
      ! the stopping test itself at a looser tolerance, and it is why
      ! the window left to the extrapolation is now only the band
      ! between the tolerance and csm_x_reach times it.
      geometric = csm_err_T .le. csm_x_reach*csm_T_tol                    &
            .and. csm_err_c .le. csm_x_reach*csm_comp_tol

      if (geometric) then
         aT = csm_geom_theta_T/(1.0d0 - csm_geom_theta_T)
         ac = csm_geom_theta_c/(1.0d0 - csm_geom_theta_c)
         ! THE RATIO TEST.  sdamp is the largest multiple of the
         ! extrapolation step for which every constraint still holds.
         sdamp = 1.0d0
         do j = 1, N
            ! The temperature stays inside the bracket the energy solve
            ! solves in (energy_semi_implicit, T_floor / T_ceil).
            t_floor_j = max(T_floor_code_min, T_eos_floor_K/T0)
            t_ceil_j  = max(T_ceiling_K/T0, t_floor_j)
            stp = aT*(T(j) - T_csm_prev(j))
            if (stp .lt. 0.0d0) then
               bnd = (t_floor_j - T(j))/stp
               sdamp = min(sdamp, max(bnd, 0.0d0))
            elseif (stp .gt. 0.0d0) then
               bnd = (t_ceil_j - T(j))/stp
               sdamp = min(sdamp, max(bnd, 0.0d0))
            endif
            ! Every species fraction stays in [0,1].
            do isp = 1, n_species
               stp = ac*csm_geom_ec(j,isp)
               if (stp .lt. 0.0d0) then
                  bnd = -f_sp(j,isp)/stp
                  sdamp = min(sdamp, max(bnd, 0.0d0))
               elseif (stp .gt. 0.0d0) then
                  bnd = (1.0d0 - f_sp(j,isp))/stp
                  sdamp = min(sdamp, max(bnd, 0.0d0))
               endif
            enddo
            ! The He 2^3S column is a SUB-POPULATION of the He I column
            ! (species_table, bsp_is_excited_level), so the singlet
            ! population is their difference and it has to stay
            ! non-negative.  An affine step keeps each column
            ! non-negative on its own but not their difference.
            if (thereis_HeITR) then
               gj   = f_sp(j,isp_HeI) - f_sp(j,isp_HeTR)
               gstp = ac*(csm_geom_ec(j,isp_HeI)                          &
                          - csm_geom_ec(j,isp_HeTR))
               if (gstp .lt. 0.0d0) then
                  bnd = -gj/gstp
                  sdamp = min(sdamp, max(bnd, 0.0d0))
               endif
            endif
         enddo
         sdamp = min(1.0d0, csm_x_backoff*sdamp)
         geometric = sdamp .ge. csm_x_damp_min
      endif

      if (geometric) then
         csm_x_damp = sdamp
         csm_x_damp_min_seen = min(csm_x_damp_min_seen, sdamp)
         ! The iterate as it stands, so that a candidate whose pass turns
         ! out worse than the pass it replaced can be undone.
         csm_x_T_save(1:N)   = T(1:N)
         csm_x_f_save(1:N,:) = f_sp(1:N,:)
         ! What the unextrapolated pass would have moved, from the two
         ! ratios just measured.  The verdict one pass later is against
         ! this and against nothing else.
         csm_x_pred_dT = abs(csm_geom_theta_T)*csm_dT
         csm_x_pred_dc = abs(csm_geom_theta_c)*csm_dcomp
         ! The increments the iterate itself stands at, which is what the
         ! extrapolated pass has to improve on for its state to be worth
         ! keeping at all.
         csm_x_at_dT = csm_dT
         csm_x_at_dc = csm_dcomp
         do j = 1, N
            T(j) = T(j) + sdamp*aT*(T(j) - T_csm_prev(j))
         enddo
         do isp = 1, n_species
            do j = 1, N
               f_sp(j,isp) = f_sp(j,isp) + sdamp*ac*csm_geom_ec(j,isp)
            enddo
         enddo
         ! THE ADMISSIBILITY ASSERTION.  Both records are identically zero
         ! if the ratio test above is right; a nonzero value is the
         ! statement that an inadmissible state was handed on, and the run
         ! reports it.
         do j = 1, N
            fx = minval(f_sp(j,1:n_species))
            csm_x_worst_fneg = max(csm_x_worst_fneg, -fx)
            fx = maxval(f_sp(j,1:n_species))
            csm_x_worst_fneg = max(csm_x_worst_fneg, fx - 1.0d0)
            if (thereis_HeITR) csm_x_worst_fneg = max(                    &
               csm_x_worst_fneg,                                          &
               f_sp(j,isp_HeTR) - f_sp(j,isp_HeI))
            t_floor_j = max(T_floor_code_min, T_eos_floor_K/T0)
            t_ceil_j  = max(T_ceiling_K/T0, t_floor_j)
            csm_x_worst_T_out = max(csm_x_worst_T_out,                     &
                                    t_floor_j - T(j), T(j) - t_ceil_j)
         enddo
         n_csm_x_applied     = n_csm_x_applied + 1
         csm_x_used          = csm_x_used + 1
         csm_x_pending       = .true.
         csm_geom_seq_broken = .true.
         if (csm_geom_debug)                                              &
            write(*,'(a,i0,a,i0,a,f6.3,a,f6.3,a,f6.3,a,es10.3,a,'//       &
                  'es10.3)')                                              &
               ' CSMXTR step ', marching_step, ' pass ', i_csm, ' thetaT= ',      &
               csm_geom_theta_T, ' thetaC= ', csm_geom_theta_c,           &
               ' damp= ', sdamp, ' predT= ', csm_x_pred_dT, ' predC= ',   &
               csm_x_pred_dc
      else
         n_csm_x_guard = n_csm_x_guard + 1
      endif

      end subroutine coupled_pair_geometric_limit


      subroutine coupled_pair_extrapolation_verdict
      ! WHETHER THE EXTRAPOLATED STATE WAS WORTH THE PASS, read from the
      ! increment the pass taken FROM it just measured.  The pass the plain
      ! iteration would have taken instead would have moved the pair by
      ! theta times the previous increment, in each of the two norms, and
      ! that is what the candidate is held to.  A candidate that does not
      ! beat it is undone: the pair (T, f_sp) is the whole iterate of this
      ! loop, so restoring it puts the iteration back exactly where the
      ! extrapolated pass started and the next pass reproduces the pass the
      ! plain iteration would have taken.  Nothing is lost but that one
      ! pass, and no further limit is taken in this step.
      if (csm_dT .le. csm_x_pred_dT .and. csm_dcomp .le. csm_x_pred_dc)   &
      then
         n_csm_x_kept = n_csm_x_kept + 1
         if (csm_geom_debug)                                            &
            write(*,'(a,i0,a,i0,a,es10.3,a,es10.3)')                      &
               ' CSMXTR step ', marching_step, ' pass ', i_csm, ' KEPT dT= ',     &
               csm_dT, ' dC= ', csm_dcomp
      elseif (.not. csm_extrap_strict .and.                               &
              csm_dT .le. csm_x_at_dT .and.                               &
              csm_dcomp .le. csm_x_at_dc) then
         ! The candidate's own pass did not beat the pass it replaced, but
         ! it did contract: the state it left is closer to the fixed point
         ! than the iterate the candidate was taken from, so undoing it
         ! would throw away a pass of real progress to buy back a pass that
         ! was already spent.  It is kept and no further candidate is taken
         ! in this step, because the model has been shown not to hold here.
         ! MEASURED on mol_metals at 400 steps: undoing these instead
         ! reads 7.29 passes a step against 6.94 for keeping them and 6.99
         ! for not extrapolating at all, so the undone passes outweigh
         ! everything the accepted candidates win on that case.
         n_csm_x_slack = n_csm_x_slack + 1
         csm_x_blocked = .true.
         if (csm_geom_debug)                                            &
            write(*,'(a,i0,a,i0,a,es10.3,a,es10.3)')                      &
               ' CSMXTR step ', marching_step, ' pass ', i_csm, ' SLACK dT= ',    &
               csm_dT, ' dC= ', csm_dcomp
      else
         ! The candidate's own pass moved the pair further than the
         ! candidate itself stood from its predecessor: the extrapolation
         ! did not act on this sequence at all.  The pair (T, f_sp) is the
         ! whole iterate of this loop, so restoring it puts the iteration
         ! back exactly where the extrapolated pass started.
         n_csm_x_refused = n_csm_x_refused + 1
         T(1:N)      = csm_x_T_save(1:N)
         f_sp(1:N,:) = csm_x_f_save(1:N,:)
         csm_x_blocked = .true.
         ! The restored pair is the one the extrapolated pass started
         ! from, so this pass's increment does not continue the sequence
         ! the previous one belongs to and a fresh pair has to be
         ! collected before the next estimate.
         csm_geom_seq_broken = .true.
         if (csm_geom_debug)                                            &
            write(*,'(a,i0,a,i0,a,es10.3,a,es10.3)')                      &
               ' CSMXTR step ', marching_step, ' pass ', i_csm, ' UNDONE dT= ',   &
               csm_dT, ' dC= ', csm_dcomp
      endif
      end subroutine coupled_pair_extrapolation_verdict


      subroutine sources_and_ghosts_of_the_held_composition
      ! The same coupled lower ghost and held source operation as Newton.
      type(boundary_chemistry_result) :: boundary_result
      real*8 :: npart_boundary(1-Ng:N+Ng)
      call stationary_ghost_state(u,f_sp,heat,cool,eta,npart_boundary, &
                                   last_sweep,boundary_result)
      if (boundary_result%status.eq.boundary_thermodynamic_invalid) then
         write(*,'(A)') ' ERROR: stationary boundary is not a thermodynamic state'
         stop 1
      endif
      rho=u(1,:)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,nheiii, &
                                 nheiTR,nm,ne,n_tot)
      call U_to_W(u,W)
      rho=W(1,:); v=W(2,:); p=W(3,:)
      call comp_T_from_p(p,n_tot,ne,T)
      call molecular_carrier_densities_from_state(rho,f_sp)
      end subroutine sources_and_ghosts_of_the_held_composition


      subroutine certify_the_state_to_be_written(stationary_claim, tag)
      ! THE CERTIFICATION OF THE STATE A ROUTE IS ABOUT TO WRITE, made
      ! on that state and nothing else: the claim the route makes, the
      ! boundary derived again from the composition the state carries (the
      ! sweep inside the last solve moved the composition after the boundary
      ! that solve stood on was derived, and a steady solve holds the side of
      ! the base contact, base_boundary.f90, which is released by now), the
      ! residual assembled from that state, and the certification evaluated
      ! on it, so the 'certified=' field of the file is a statement about the
      ! file. Every steady route that writes a state calls this before
      ! write_output: the stationary restart, and the direct EXHALE_PTC=1
      ! route, which would otherwise write whatever certificate the solve
      ! had left (code audit md/CODE_AUDIT_20260929.md F3).
      logical,          intent(in) :: stationary_claim
      character(len=*), intent(in) :: tag
      real*8 :: u_physical(3,1:N)
      type(reconstruction_selection) :: final_reconstruction
      call select_stationary_reconstruction(final_reconstruction)
      u_physical = u(:,1:N)
      call certification_note_stationarity_claim(stationary_claim)
      ! The temperature, the sources and the lower ghost of the state to be
      ! written, from that state alone: what a reload of the written pair
      ! rebuilds, so the certificate written is the one a stored-pair
      ! evaluation of the file measures.
      call sources_and_ghosts_of_the_held_composition
      call Apply_BC(u)
      ! The order of the Newton residual (steady_newton.f90): the particle
      ! counts and the caloric mixture are formed from the conserved state
      ! after the boundary has written the ghost cells.
      rho = u(1,:)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,             &
                                 nheiii,nheiTR,nm,ne,n_tot)
      call report_base_face_state_consistency(tag, u)
      if (any(u(:,1:N) .ne. u_physical)) then
         write(*,'(A)') ' ERROR: final source evaluation changed physical u'
         stop 1
      endif
      if (boundary_trace_armed())                                      &
         call conservation_budget_request_next('final_certification')
      call assemble_residual(u, n_tot + ne, f_sp, heat, cool, Rres)
      call write_stationary_residual_record('final_certification')
      ! The same measurement records the stationary evaluation writes
      ! (default off), so the certification of a written state and that of
      ! its reload can be compared cell by cell.
      call evaluation_state_dump('final_certification', u, f_sp, p, T)
      call base_mass_rows_of_this_evaluation('final_certification', u,     &
                                             Rres)
      call ghost_record_of_this_evaluation('final_certification', u, Rres)
      call certification_evaluate(cert_context_stationary, u, Rres, f_sp,   &
               resid_th, n_cells_without_chemical_root(last_sweep%acc_n),   &
               .true., cert_now)
      if (transported_rows_exist() .and. bg_ready)                       &
         call write_carrier_balance_record('final_certification')
      call certification_report_write(cert_now, 'final state, as written')
      call restore_reconstruction_selection(final_reconstruction)
      end subroutine certify_the_state_to_be_written


      subroutine boundary_gas_state_from_conserved
      ! THE GHOST ROWS OF A WRITTEN STATE DESCRIBE THE CONSERVED GHOST CELLS.
      ! Apply_BC writes the ghost cells of u only; the primitive arrays the
      ! output routines read (rho, v, p, T, the species and carrier
      ! densities) keep the ghost values of the last conversion, which may
      ! precede the last boundary call. Here the ghost density is taken from
      ! u, the species densities, n_e, n_tot and the caloric mixture are
      ! formed at it (get_species_densities), the ghost velocity and
      ! pressure follow from u through that mixture (U_to_W), and the ghost
      ! temperature is T = p/(n_tot + n_e) (comp_T_from_p). Physical cells
      ! keep their rho, v, p and T; their species densities are re-formed
      ! from the same (rho, f_sp) and so do not move.
      real*8, dimension(3,1-Ng:N+Ng) :: w_from_u
      real*8, dimension(1-Ng:N+Ng)   :: t_from_p_ghost
      rho(1-Ng:0)   = u(1,1-Ng:0)
      rho(N+1:N+Ng) = u(1,N+1:N+Ng)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,             &
                                 nheiii,nheiTR,nm,ne,n_tot)
      call U_to_W(u, w_from_u)
      v(1-Ng:0)     = w_from_u(2,1-Ng:0)
      v(N+1:N+Ng)   = w_from_u(2,N+1:N+Ng)
      p(1-Ng:0)     = w_from_u(3,1-Ng:0)
      p(N+1:N+Ng)   = w_from_u(3,N+1:N+Ng)
      call comp_T_from_p(p,n_tot,ne,t_from_p_ghost)
      T(1-Ng:0)     = t_from_p_ghost(1-Ng:0)
      T(N+1:N+Ng)   = t_from_p_ghost(N+1:N+Ng)
      call molecular_carrier_densities_from_state(rho,f_sp)
      end subroutine boundary_gas_state_from_conserved


      subroutine stationary_state_of_the_loaded_restart
      ! Evaluate and certify the loaded (u, f_sp) pair before any physical
      ! step or composition update. Rebuild species densities, boundary,
      ! primitives, and temperature in that dependency order.
      ! Evaluate sources with the stored physical-cell composition held;
      ! report one subsequent sweep without using it for the file's verdict.
      ! "Restart intent: stationary evaluate" writes the stored pair and
      ! its certificate to the profile, conserved-state and channel files;
      ! the swept composition appears in the log only. The exit status is
      ! the stored pair's verdict. A stationary solve starts from that pair.
      ! See ../EXHALE_v1.00/md/Update_EXHALE_stage3.md section 88.
      real*8, dimension(3,1-Ng:N+Ng)         :: u_loaded
      real*8, dimension(1-Ng:N+Ng,n_species) :: f_sp_loaded
      real*8, dimension(1-Ng:N+Ng) :: p_loaded, T_loaded
      integer :: jj, info_jfnk
      real*8  :: dp_held, dT_held
      ! r_f^2 (rho v)_f of the stored pair under the stationary operator.
      type(face_mass_flux_budget) :: face_budget
      ! The two certifications of this route: the stored pair's, which is
      ! the verdict, and the one after a composition sweep, reported only.
      type(cert_report) :: cert_stored, cert_swept
      logical :: swept_projection_refused
      real*8, dimension(3,1-Ng:N+Ng)         :: u_stored_kept
      real*8, dimension(1-Ng:N+Ng,n_species) :: f_sp_stored_kept

      write(*,'(A)') ' (EXHALE_main) Restart intent: stationary -- the'//   &
           ' loaded state is measured as it stands; no CFL step is taken.'


      ! ONE DISCRETIZATION for the measurement and the solve, and it is the
      ! one a stationary state is a state of: a PLM+WENO3 run starts its
      ! marching in PLM and switches later, so without this the residual of
      ! a WENO3 solution would be assembled by the other operator.
      call select_stationary_reconstruction
      in_plm_stage = .false.

      if (stationary_equilibrate_loaded) then
         write(*,'(A)') '   "equilibrate" was asked for: the loaded'//      &
              ' composition is put on its own fixed point BEFORE the'
         write(*,'(A)') '   evaluation, so what is measured below is that'//&
              ' state and not the one the file carries.'
         call equilibrate_loaded_composition
      endif

      ! (1) THE LOADED STATE.  The conserved variables of the files and the
      ! composition beside them, with the quantities DERIVED from them
      ! rebuilt in the one order each consumer needs (composition, boundary,
      ! primitive variables, temperature).
      rho = u(1,:)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,             &
                                 nheiii,nheiTR,nm,ne,n_tot)
      call Apply_BC(u)
      call U_to_W(u,W)
      rho = W(1,:);  v = W(2,:);  p = W(3,:)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,             &
                                 nheiii,nheiTR,nm,ne,n_tot)
      call comp_T_from_p(p,n_tot,ne,T)
      u_loaded    = u
      f_sp_loaded = f_sp
      p_loaded    = p
      T_loaded    = T
      ! The stored pair itself, kept apart from u_loaded and f_sp_loaded,
      ! which the open-face seed blend below changes: what is restored when
      ! the outer iteration does not improve on a loaded wind solution.
      u_stored_kept    = u
      f_sp_stored_kept = f_sp
      call evaluation_state_dump('loaded', u_loaded, f_sp_loaded,        &
                                 p_loaded, T_loaded)

      ! Certify the stored (u, f_sp) pair with sources evaluated at its own
      ! composition and temperature. ioniz_eq_sources_of_held_composition
      ! leaves physical-cell fractions unchanged; the unstored lower ghosts
      ! are solved by the sweep and boundary. Mass and momentum use (u, f_sp).
      ! A sweep before certification would judge a different state.
      ! See ../EXHALE_v1.00/md/Update_EXHALE_stage3.md section 88.
      call sources_and_ghosts_of_the_held_composition
      dp_held = 0.0d0
      dT_held = 0.0d0
      do jj = 1, N
         dp_held = max(dp_held, abs(p(jj) - p_loaded(jj)))
         dT_held = max(dT_held, abs(T(jj) - T_loaded(jj)))
      enddo
      write(*,'(A,ES10.3,A,ES10.3)') '   the stored pair, its sources'//    &
           ' rebuilt: max |p - p_loaded| =', dp_held,                       &
           ', max |T - T_loaded| =', dT_held
      write(*,'(A)') '     (code units, physical cells; zero is the'//      &
           ' statement that nothing of the stored state moved)'

      resid_max = resid_th
      if (resid_max .le. 0.0d0) resid_max = 1.0d-5

      ! ONE COMPOSITION, ONE BOUNDARY, ONE RESIDUAL: the boundary derived
      ! from the composition the residual is assembled with (the same call
      ! the JFNK residual makes, steady_newton.f90, the second Apply_BC of
      ! eval_residual). Apply_BC writes the ghosts and returns the interior
      ! bit for bit unchanged.
      call Apply_BC(u)
      rho = u(1,:)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,             &
                                 nheiii,nheiTR,nm,ne,n_tot)
      call report_base_face_state_consistency(                            &
           'evaluate_route_at_assemble_residual', u)
      ! The boundary this evaluation stands on, as it was built: the model,
      ! the prescribed reservoir, the ghost's own counts beside it and the
      ! closure of the ghost's molecular partition.
      call report_base_boundary_model('the boundary of this evaluation')
      call report_base_face_cache_reads('evaluate route')
      if (boundary_trace_armed())                                      &
         call conservation_budget_request_next('stored_pair')
      call assemble_residual(u, n_tot + ne, f_sp, heat, cool, Rres)
      call write_stationary_residual_record('stored_pair')
      call base_mass_rows_of_this_evaluation('C_residual_rows', u, Rres)
      call ghost_record_of_this_evaluation('C_residual_rows', u, Rres)
      call residual_norms(Rres, u, resid_c)
      write(*,'(A)') '   stationary residual of the stored pair'//          &
           ' (conserved variables and composition as loaded, sources of'//  &
           ' that composition; max over cells of |R|/scale):'
      do jj = 1,3
         write(*,'(A,I2,4X,ES16.6)') '     k=', jj, resid_c(jj)
      enddo
      write(*,'(A,ES12.4)') '     ||R|| = max_k : ', maxval(resid_c)
      call write_residual_breakdown(Rres, u, heat, cool,                    &
           'the stored pair of the loaded restart (stationary intent)')

      ! THE CLAIM THIS EVALUATION ANSWERS IS THE FILE'S OWN. A state written
      ! as certified is a stationary claim about itself, and re-measuring it
      ! either confirms the claim or refuses it, which is what the exit
      ! status says. A relaxation snapshot claimed nothing, and measuring it
      ! refuses nothing.
      call certification_note_stationarity_claim(ic_certified)
      ! THE PAIR AN EVALUATION RECORDS. Under
      ! "Certification region: all" a stored pair that is not converged on
      ! all cells but is converged on the wind region is LABELED
      ! wind-converged, not refused: all-cell verdict -> certified_all_cells;
      ! else wind verdict -> certified_in_wind, with the exit status of a
      ! certified evaluation; else the verdict refuses it. An unsuccessful
      ! evaluation exits 2 when the input claimed certification; an
      ! unclaimed snapshot retains the diagnostic evaluation status. An
      ! evaluation takes no outer iteration, so the wind verdict is admitted
      ! directly (certification_admit_wind_verdict), and the header written
      ! and the console agree. Under "wind", and for a state with no
      ! region-gated row, the verdict is the run's region as before.
      if (stationary_evaluate_only)                                         &
         call certification_admit_wind_verdict(.true.)
      call certification_evaluate(cert_context_stationary, u, Rres, f_sp,   &
               resid_th, n_cells_without_chemical_root(last_sweep%acc_n),   &
               .true., cert_stored)
      call certification_admit_wind_verdict(.false.)
      if (stationary_evaluate_only .and. cert_gate_all_cells .and.         &
          cert_stored%certified .and. .not. cert_stored%certified_all .and. &
          cert_stored%region .eq. cert_region_in_wind) then
         write(*,'(A)') ' (EXHALE_main) the all-cell verdict does not hold'//&
              ' for the stored pair; the wind region is certified and the'//&
              ' pair is recorded there.'
         call write_wind_acceptance_details(cert_stored)
      endif
      if (transported_rows_exist() .and. bg_ready)                       &
         call write_carrier_balance_record('stored_pair')
      ! THE MASS FLUX THE SAME OPERATOR PUTS THROUGH EVERY FACE OF THE SAME
      ! STATE. On a stationary state r_f^2 (rho v)_f is the wind's own flux
      ! at every face; the budget is reported beside the hydrodynamic rows
      ! and gates nothing.
      call stationary_face_mass_flux(u, f_sp, face_budget)
      call certification_report_write(cert_stored,                          &
           'the stored pair of the loaded restart (Restart intent:'//       &
           ' stationary); the verdict', face_budget)

      if (stationary_evaluate_only) then
         ! The certification above measured the elemental flux windows
         ! (write_setup_report.f90); the resolved-configuration record is
         ! written after it, before this route stops.
         call write_resolved_config
         ! WHAT THIS ROUTE WRITES, AND WHICH STATE EACH PRODUCT DESCRIBES.
         ! The conserved variables and the composition are the file's own,
         ! and no step, no solve and no composition sweep is taken before
         ! the products, so what is written is a measurement of the state
         ! the file carries and not a continuation of it.
         !
         !   Hydro_ioniz.txt, Ion_species.txt, conserved_state.txt, the
         !     channel breakdowns and the 'certified=' pair of their header:
         !     the STORED pair, with its sources, and its own certificate;
         !   Hydro_ioniz_adv.txt, Ion_species_adv.txt: the composition the
         !     post-process DERIVES from the stored pair, carrying the stored
         !     pair's certificate as provenance and claiming nothing of its
         !     own (write_output, the 'ad' rows);
         !   the mass-loss rate: 4 pi rho v r^2 of the stored pair.
         call write_run_counter_report
         call element_census_reservoir('output (stationary evaluation)',    &
                                       rho, f_sp)
         call boundary_gas_state_from_conserved
         call write_output(rho,v,p,T,heat,cool,eta,                         &
                           nhi,nhii,nhei,nheii,nheiii,nheiTR,nm,'eq',       &
                           conserved_u=u, conserved_f=f_sp)
         call assert_written_state_is_the_accepted_one
         ! The same channel diagnostics the marching write emits, of the
         ! same state: a route that writes a heat and a cool column has to
         ! be able to say which channel each of them is made of, and this
         ! route is now the one a written state is re-measured through.
         call write_cool_breakdown_eq(T,rho,f_sp)
         call write_heat_breakdown_eq(T,rho,f_sp)
         if (use_excited_H) call write_excited_H

         ! THE ADVECTION-DERIVED COMPOSITION, from the stored pair and from
         ! nothing else.  The post-process is a function of the state it is
         ! handed, so it is handed the stored pair directly; the time
         ! integration is not entered, and no step is taken to reach it.
         call evaluation_state_dump('stored_before_products', u, f_sp, p, T)
         write(*,*) '(EXHALE_main) Starting the post processing'//          &
              ' routine..'
         call post_process_adv(rho,v,p,T,heat,cool,eta,                     &
                               nhi,nhii,nhei,nheii,nheiii,nheiTR,nm,f_sp,   &
                               adv_state)
         write(*,*) '(EXHALE_main) Post processing routine done.'
         call adv_derived_state_report(adv_state, 'EXHALE_main')
         if (n_cells_he_singlet_clamped .gt. 0)                             &
            write(*,'(A,I0,A)')                                             &
               '     helium ground singlet: ',                              &
               n_cells_he_singlet_clamped,                                  &
               ' cell evaluation(s) floored at zero'
         call evaluation_state_dump('stored_after_products', u, f_sp, p, T)

         call steady_mass_loss_rate

         ! MEASUREMENT ONLY, default off: the residual re-assembled on the
         ! SAME conserved array after the face-flux report has installed a
         ! boundary of its own. The cached face state carries no validity,
         ! so the rows below need not reproduce the rows above.
         if (boundary_trace_armed()) then
            call assemble_residual(u, n_tot + ne, f_sp, heat, cool, Rres)
            call base_mass_rows_of_this_evaluation(                        &
                 'F_residual_rows_after_report', u, Rres)
            call report_base_face_state_consistency(                       &
                 'evaluate_route_after_the_face_flux_report', u)
         endif

         ! (3) ONE COMPOSITION SWEEP FROM THE STORED PAIR, MEASURED AND
         ! REPORTED, after every product is written so that nothing written
         ! stands downstream of it.
         call composition_sweep_movement_of_the_stored_pair(u_loaded,      &
                                         f_sp_loaded, p_loaded, cert_swept,&
                                         swept_projection_refused)
         call certification_reports_side_by_side(cert_stored,              &
              'the stored pair: the verdict, and the state written',       &
              cert_swept, 'one composition sweep from it: reported only,'//&
              ' not written')
         call stationary_claim_and_work_state_verdict(cert_stored,         &
                                                      cert_swept)
         call evaluation_state_dump('loaded_kept', u_loaded, f_sp_loaded,   &
                                    p_loaded, T_loaded)

         if (run_mode.eq.run_mode_phys) &
            write(*,'(A)') ' (EXHALE_main) Marching acceptance uses retained'// &
               ' profiles; stationary certification here is a diagnostic.'
         write(*,'(A)') ' (EXHALE_main) Restart intent: stationary'//       &
              ' evaluate -- the stored pair was measured and written, with'
         write(*,'(A)') '   the profiles derived from it; no step and no'// &
              ' solve were taken, and the swept composition was measured only.'
         ! THE EXIT STATUS OF AN EVALUATION: 2 when the loaded state claimed
         ! to be stationary and the certification of the stored pair refuses
         ! it (the input product), 7 when the input is not refused but the
         ! derived product is (a rejected column energy solve or a failed row
         ! of the _adv files), 0 otherwise. The refusal of the input stands
         ! above that of the product derived from it, so both refused exits
         ! 2; the record of the derived product is in the _adv headers either
         ! way. The certification after the sweep never sets the status.
         ! 7 is used by no other stop of this code (1 errors, 2 the
         ! certification refusal and the exhausted retry budget, 3 the
         ! measurement stop of the pass-state publication, 4 and 701/704 the
         ! Wind-AE solver); a gfortran runtime error also exits 2 and an ifx
         ! one exits with its message number modulo 256, of which the
         ! numbers congruent to 7 (263, 519, 775) are not severe errors
         ! this code can raise.
         call certification_stop_uncertified
         if (adv_state%rejected .or. .not. adv_state%recorded) then
            write(*,'(A)') ' (EXHALE_main) the advection-derived product'//  &
                 ' is REJECTED (adv_derived_state above); the evaluation'//  &
                 ' exits with status 7.'
            flush(6)
            stop 7
         endif
         stop
      endif

      ! (2a) ACCEPTANCE AT OUTER PASS 0. A stored
      ! pair that, with this run's sources rebuilt, is certified on the
      ! region in force ("all": the all-cell verdict; "wind": the wind
      ! verdict; no region-gated row: the whole column) is the solution:
      ! no seed preparation, no composition sweep and no outer pass is
      ! taken, and the stored pair is written as it stands (the loaded
      ! conserved state and composition) with the certificate measured
      ! above, info 0. Under "all", a stored pair that holds only on the
      ! wind region is not accepted here; the iteration below aims at all
      ! cells, and the stored pair stands behind it (after the solve).
      if (cert_stored%certified) then
         if (cert_stored%region .eq. cert_region_in_wind) then
            write(*,'(A,F7.4,A)') ' (EXHALE_main) outer pass 0: ACCEPTED'//&
                 ' -- the stored pair of the loaded restart is within its'//&
                 ' tolerances on the wind region r >=', cert_regime_wind_r, &
                 ' R_p; no outer pass was taken.'
         else
            write(*,'(A)') ' (EXHALE_main) outer pass 0: ACCEPTED -- the'// &
                 ' stored pair of the loaded restart is within its'//       &
                 ' tolerances on all applicable cells; no outer pass was'// &
                 ' taken.'
         endif
         call certification_note_stationarity_claim(.true.)
         call certification_note_stationary_solve_failed(.false.)
         call write_run_counter_report
         call element_census_reservoir('output (stationary restart,'//     &
                                       ' outer pass 0)', rho, f_sp)
         call molecular_carrier_densities_from_state(rho,f_sp)
         call boundary_gas_state_from_conserved
         call write_output(rho,v,p,T,heat,cool,eta,                         &
                           nhi,nhii,nhei,nheii,nheiii,nheiTR,nm,'eq',       &
                           conserved_u=u, conserved_f=f_sp)
         call write_resolved_config
         write(*,'(A)') ' (EXHALE_main) Restart intent: stationary --'//    &
              ' the stationary solve returned info = 0; output written.'
         call certification_stop_uncertified
         stop
      endif

      ! (2b) THE HYDROGEN PARTITION OF THE BASE CELLS OF AN OPEN FACE RUNS
      ! CONTINUOUSLY FROM THE GHOST'S TO THE LOADED INTERIOR'S. With the base
      ! face open (base_h2_composition_imposed) the lower ghosts carry the
      ! stated partition of the matching level, and a seed produced under
      ! another boundary (a closed-face state, a state mapped from another
      ! grid) carries its own: n(H I)/n_tot 0.11 in cell 1 of the route B
      ! seed against 1e-5 in the ghost (MEASURED,
      ! md/cold_base_cell_diagnosis_20261009.md).  A STEP IN THAT PARTITION,
      ! WHEREVER IT STANDS, makes a cold cell: the H2 relative-transport
      ! enthalpy across the step is an energy sink (or source) no
      ! stationary composition carries, and the hydrodynamic solve at
      ! frozen composition balances it by cooling and compressing a cell.
      ! MEASURED both ways: with no seed rule the step is at face 0 and
      ! cell 1 falls to 57 K (route B, section 126) or 83 K (LHS 1140 b
      ! He/H 1.2, md/hydro_front_anomaly_codex_20261028.md); with the
      ! ghost's ratio imposed on cells 1..N_low_cells (the rule of section
      ! 126(a)) the step is at cells N_low/N_low+1 and cell
      ! 51 falls to 31-55 K (9.1e-5 against 15.6 there on the He/H 1.2
      ! state).  N_low_cells is the uniform base region of the mesh, not a
      ! region of prescribed composition.  So the seed's ratio is a
      ! GEOMETRIC BLEND over that region:
      !     ln r(j) = ln r_g + w_j (ln r_j - ln r_g),   w_j = j/(nb + 1),
      ! r_g the n(H I)/n(H2) of ghost 0 as the boundary sweep of step 2 left
      ! it, r_j the loaded cell's own, nb = min(N_low_cells, N): cell 1 is
      ! one blend step from the ghost, cell nb one step from its loaded
      ! value, cell nb+1 keeps its own, and neither end has a step.  Each
      ! cell keeps its hydrogen nuclei and its mass: f_sp is a number of
      ! particles per unit mass (the mass of a cell is sum_i f_i A_i), so
      ! f(H I) + 2 f(H2) is held.  A cell whose loaded H I or H2 is zero
      ! keeps its loaded values (its ratio has no logarithm).  Done here,
      ! on the stationary route only: a marching run evolves the seed in
      ! time and relaxes the partition physically, while the stationary
      ! alternation solves the hydrodynamic rows to a root at frozen
      ! composition.  Record: md/seed_partition_blend_20261028.md, update
      ! log stage 3 sections 126 and 161.  No carrier relaxation precedes
      ! the first solve: one run with the section 126 seed never acted
      ! (section 127.5).
      !
      ! "Restart composition: loaded" (default
      ! blended, which is the rule above unchanged) KEEPS THE LOADED
      ! PARTITION, for a restart that continues the same solution (same
      ! He/H, same spectrum) whose lower boundary moved only by the coupling
      ! update: the closure sets it for its iterations k >= 1, seeded from
      ! iteration k-1 of the same case. The blend is not idempotent: on such
      ! a state it replaces the loaded partition of cells 1..nb by its ramp.
      ! MEASURED on the LHS 1140 b He/H 10.8 sequence of v1.20 (2026-11-26):
      ! n(H I)/n(H2) lowered by up to a factor 2.85, a carrier balance H2 row
      ! of 0.37 at cell nb+1 on the first outer pass, 14 passes, and two
      ! first hydrodynamic solves failed; kept, the k01 runs certified in 6
      ! and 7 passes. As a safety the partition is kept only where the two
      ! ghosts agree:
      !     g = |ln(r_gf/r_g)| <= 0.3,
      ! r_gf the ghost-0 n(H I)/n(H2) the state file states (its two raw
      ! densities, captured by load_IC, capture_ghost_h_partition, and
      ! compared as log differences), r_g this run's ghost after the
      ! boundary sweep; with no usable r_gf (a legacy or headerless file, a
      ! mapped seed whose ghost-0 center is not the source's, no single H I or
      ! H2 column) or g > 0.3 it is blended, and the log line says why.
      ! WHAT 0.3 IS: a factor exp(0.3) = 1.35 in the ratio either way; in
      ! the H I fraction of the neutral hydrogen nuclei at the ghost,
      ! x = r/(r + 2), at most 0.075 (dx/d ln r = x(1 - x) <= 1/4). It is an
      ! EMPIRICAL value, not a physical tolerance: g of the LHS 1140 b
      ! restarts (k01 and later: median 0.015, 95th percentile 0.31) against
      ! one hot-Uranus pair reloaded with q_H2_base 0.84 (a state written
      ! with the imposed partition, g = 0.000; one written with the free
      ! equilibrium partition, g = 1.05). s = |ln(r_1/r_g)|, r_1 the loaded
      ! cell 1, is printed as a diagnostic and is not part of the test.
      ! A small g does not make a state of another case a better start: a
      ! k00 seed of another trial (g = 0.015) stalled with the loaded
      ! partition and certified blended, which is why the key, not g alone,
      ! decides. Keeping the partition only sets the initial guess; the
      ! certification decides acceptance as before.
      if (base_h2_composition_imposed() .and. f_sp(0,isp_H2) .gt. 0.0d0  &
          .and. f_sp(0,1) .gt. 0.0d0) then
         block
           real*8  :: r_g, r_j, r_new, w, x_h, x_h2_new
           real*8  :: r_first, r_last, r_next
           real*8  :: ghost_move, face_step
           logical :: loaded_partition_kept
           real*8  :: ln_r_g
           logical :: ln_r_g_ok
           character(len=80)  :: r_gf_text
           character(len=32)  :: g_text, s_text
           integer :: jb, nb
           real*8, parameter :: ghost_move_kept_max = 0.3d0
           r_g = f_sp(0,1)/f_sp(0,isp_H2)
           nb  = min(N_low_cells, N)
           loaded_partition_kept = .false.
           if (restart_composition_loaded) then
              ! Logarithms of the densities, never their quotient, and each
              ! positivity test in its own branch (Fortran does not
              ! short-circuit a logical expression).
              ln_r_g_ok = .false.
              if (f_sp(0,1) .le. huge(r_g)) then
                 if (f_sp(0,isp_H2) .le. huge(r_g)) then
                    ln_r_g    = log(f_sp(0,1)) - log(f_sp(0,isp_H2))
                    ln_r_g_ok = .true.
                 endif
              endif
              r_gf_text = 'not available'
              g_text    = 'n/a'
              s_text    = 'n/a'
              if (ic_ghost_h_partition_found .and. ln_r_g_ok) then
                 ghost_move = abs(log(ic_ghost_n_hi) - log(ic_ghost_n_h2)  &
                                  - ln_r_g)
                 loaded_partition_kept = (ghost_move .le. ghost_move_kept_max)
                 write(r_gf_text,'(A,ES24.16E3,A,ES24.16E3)') 'n(H I)',    &
                      ic_ghost_n_hi, ' / n(H2)', ic_ghost_n_h2
                 write(g_text,'(ES10.3)') ghost_move
              endif
              if (ln_r_g_ok) then
                 if (f_sp_loaded(1,1) .gt. 0.0d0) then
                    if (f_sp_loaded(1,isp_H2) .gt. 0.0d0) then
                       face_step = abs(log(f_sp_loaded(1,1))               &
                                       - log(f_sp_loaded(1,isp_H2)) - ln_r_g)
                       write(s_text,'(ES10.3)') face_step
                    endif
                 endif
              endif
              if (loaded_partition_kept) then
                 write(*,'(A,ES24.16E3,A)') ' (EXHALE_main) open base face,'// &
                      ' ghost-0 hydrogen partition: file '//                &
                      trim(adjustl(r_gf_text))//' ('//                        &
                      trim(ic_ghost_h_partition_note)//'), this run r_g =',   &
                      r_g,                                                    &
                      '; g = |ln(r_gf/r_g)| = '//trim(adjustl(g_text))//      &
                      ' <= 0.3, s = |ln(r_1/r_g)| = '//trim(adjustl(s_text))//&
                      ' (diagnostic): loaded, the loaded partition is kept.'
              else
                 write(*,'(A,ES24.16E3,A)') ' (EXHALE_main) open base face,'// &
                      ' ghost-0 hydrogen partition: file '//                &
                      trim(adjustl(r_gf_text))//' ('//                        &
                      trim(ic_ghost_h_partition_note)//'), this run r_g =',   &
                      r_g, '; g = |ln(r_gf/r_g)| = '//trim(adjustl(g_text))// &
                      ' (limit 0.3), s = |ln(r_1/r_g)| = '//                  &
                      trim(adjustl(s_text))//' (diagnostic): loaded'//         &
                      ' requested, blended.'
              endif
           endif
           if (.not. loaded_partition_kept) then
              r_first = 0.0d0
              r_last  = 0.0d0
              do jb = 1, nb
                 if (f_sp_loaded(jb,1) .le. 0.0d0 .or.                        &
                     f_sp_loaded(jb,isp_H2) .le. 0.0d0) cycle
                 r_j   = f_sp_loaded(jb,1)/f_sp_loaded(jb,isp_H2)
                 w     = dble(jb)/dble(nb + 1)
                 r_new = exp(log(r_g) + w*(log(r_j) - log(r_g)))
                 x_h      = f_sp_loaded(jb,1) + 2.0d0*f_sp_loaded(jb,isp_H2)
                 x_h2_new = x_h/(r_new + 2.0d0)
                 f_sp_loaded(jb,isp_H2) = x_h2_new
                 f_sp_loaded(jb,1)      = r_new*x_h2_new
                 if (jb .eq. 1)  r_first = r_new
                 if (jb .eq. nb) r_last  = r_new
              enddo
              ! 0 stands for a cell with no ratio (zero H I or H2), as for
              ! cells 1 and nb above.
              r_next = 0.0d0
              if (f_sp_loaded(min(nb+1,N),1) .gt. 0.0d0 .and.              &
                  f_sp_loaded(min(nb+1,N),isp_H2) .gt. 0.0d0)              &
                 r_next = f_sp_loaded(min(nb+1,N),1)                       &
                          /f_sp_loaded(min(nb+1,N),isp_H2)
              write(*,'(A,ES11.4,A,I0,A,ES11.4,A,ES11.4,A,ES11.4)')           &
                   ' (EXHALE_main) open base face: n(H I)/n(H2) blended'//   &
                   ' geometrically from the ghost''s', r_g, ' over cells 1..',&
                   nb, ': cell 1', r_first, ', cell nb', r_last,             &
                   ', cell nb+1 keeps', r_next
           endif
         end block
      endif

      ! (3) THE WORK STATE THE SOLVE STARTS FROM: one composition sweep from
      ! the stored pair, with its movement and its entries reported.
      call composition_sweep_movement_of_the_stored_pair(u_loaded,         &
                                      f_sp_loaded, p_loaded, cert_swept,   &
                                      swept_projection_refused)
      ! THE SOLVE HAS NO START where the sweep refused its projection: the
      ! work state's composition does not weigh its density.
      if (swept_projection_refused) then
         write(*,'(A)') ' (EXHALE_main) stationary restart: the work'//    &
              ' state the solve would start from is not a composition of'//&
              ' its density (mass projection refused). Aborting.'
         error stop 1
      endif
      call certification_reports_side_by_side(cert_stored,                 &
           'the stored pair: the answer to the file''s claim', cert_swept, &
           'one composition sweep from it: the start of the solve')
      call stationary_claim_and_work_state_verdict(cert_stored, cert_swept)
      ! THE SOLVE, ENTERED AT ONCE. dt here is not a step: eval_dt gives the
      ! CFL interval, which is the pseudo-time the continuation starts from
      ! (the direct steady route uses the same number for the same purpose).
      ! No hydro stage is taken with it.
      call eval_dt(W, dt, dt_loc)
      ! THE CONTINUATION OF A RELOADED STATE STARTS WHERE THE MARCHING
      ! HAND-OFF STARTS IT, at a pseudo-time of 1.0, not at the CFL interval:
      ! a state written by a run is already relaxed, and a continuation
      ! started at the CFL dt from it does not reach the root.  MEASURED
      ! (2026-09-11, docs/Update_EXHALE_stage2.pdf section 8, 8 threads): the
      ! hydrodynamic solve of the hot-Uranus carrier reload stands at
      ! ||R|| 1.13 after 40 iterations from the CFL start and at 1.5e-9 in
      ! 12 iterations from 1.0; the HD 209458 b element reload stagnates at
      ! 1.49 from the CFL start and reaches 1.2e-8 from 1.0.  The direct
      ! steady route keeps the CFL start, which is the pseudo-transient
      ! continuation it was designed as.  EXHALE_PTC_DTAU0=<val> replaces
      ! the start for measurement.
      dt = 1.0d0
      call get_environment_variable('EXHALE_PTC_DTAU0', diag_env)
      if (len_trim(diag_env) .gt. 0) read(diag_env,*) dt
      write(*,'(A,ES10.2)') ' (EXHALE_main) stationary restart: dtau0 = ', dt
      call steady_wind_with_element_diffusion(                            &
              jfnk_outer_iterations_default, dt, .true., info_jfnk)
      call write_run_counter_report
      ! Whether any flux assembly of this run stood on a base face state
      ! built from another composition (zero is the invariant holding).
      call report_base_face_cache_reads('stationary restart')
      call element_census_reservoir('output (stationary restart)',          &
                                    rho, f_sp)
      call molecular_carrier_densities_from_state(rho,f_sp)
      ! ONE COMPOSITION, ONE BOUNDARY, ONE RESIDUAL (the routine's comment).
      call certification_note_stationary_solve_failed(info_jfnk .ne. 0)
      call certify_the_state_to_be_written(info_jfnk .eq. 0,              &
           'stationary_restart_final_certification')
      ! THE LOADED WIND SOLUTION IS NOT REPLACED BY A WORSE STATE. Under
      ! "all", where the stored pair held the
      ! wind verdict but not the all-cell one and the outer iteration
      ! spent its pass cap with a final state that fails the wind verdict,
      ! the stored pair is restored and written, certified in the wind.
      ! Only the loaded stored pair is restored this way; an intermediate
      ! restored iterate stays not admitted.
      if (cert_gate_all_cells .and. outer_ended_at_pass_cap .and.         &
          info_jfnk .ne. 0 .and. cert_stored%certified_wnd .and.         &
          .not. cert_stored%certified_all .and.                           &
          .not. cert_now%certified_wnd) then
         write(*,'(A)') ' (EXHALE_main) the outer iteration did not'//     &
              ' improve on the loaded wind solution: its final state'//   &
              ' fails the wind verdict, which the loaded stored pair'//   &
              ' holds; the stored pair is restored and written.'
         u    = u_stored_kept
         f_sp = f_sp_stored_kept
         rho = u(1,:)
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,          &
                                    nheiii,nheiTR,nm,ne,n_tot)
         call Apply_BC(u)
         call U_to_W(u,W)
         rho = W(1,:);  v = W(2,:);  p = W(3,:)
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,          &
                                    nheiii,nheiTR,nm,ne,n_tot)
         call comp_T_from_p(p,n_tot,ne,T)
         info_jfnk = 0
         call certification_note_stationary_solve_failed(.false.)
         call certification_admit_wind_verdict(.true.)
         call certify_the_state_to_be_written(.true.,                     &
              'stationary_restart_loaded_wind_solution')
         call certification_admit_wind_verdict(.false.)
         call write_wind_acceptance_details(cert_now)
      endif
      call boundary_gas_state_from_conserved
      call write_output(rho,v,p,T,heat,cool,eta,                            &
                        nhi,nhii,nhei,nheii,nheiii,nheiTR,nm,'eq',          &
                        conserved_u=u, conserved_f=f_sp)
      call assert_written_state_is_the_accepted_one
      ! The certification above measured the elemental flux windows; the
      ! resolved-configuration record is written after it.
      call write_resolved_config
      write(*,'(A,I0,A)') ' (EXHALE_main) Restart intent: stationary --'//  &
           ' the stationary solve returned info = ', info_jfnk,             &
           '; output written.'
      call certification_stop_uncertified
      stop
      end subroutine stationary_state_of_the_loaded_restart


      subroutine composition_sweep_movement_of_the_stored_pair(u_stored,   &
                                          f_stored, p_stored, cert_swept,  &
                                          projection_refused)
      ! ONE COMPOSITION SWEEP FROM THE STORED PAIR: THE WORK STATE, HOW FAR
      ! ITS COMPOSITION MOVED, AND WHAT THE CERTIFICATION READS ON IT.
      ! REPORTED; IT NEVER SETS A VERDICT, A FILE HEADER OR AN EXIT STATUS.
      !
      ! The sweep is the one the residual of the stationary solve contains
      ! (eval_residual): from the stored composition at the stored
      ! temperature, the same secondary-ionization arming and excited
      ! hydrogen refresh. It is entered at the loaded state as step 1 of
      ! stationary_state_of_the_loaded_restart left it, lower ghosts
      ! included (u_stored, f_stored), and not at the ghosts the held sweep
      ! solved, so the work state is the loaded state, which is what this
      ! route measures, and the start of the stationary solve. The work state
      ! holds the conserved density,
      ! momentum and total energy of the stored pair, takes the composition
      ! the sweep returned, and derives p and T from THAT composition at THAT
      ! conserved energy through the caloric equation of state (the contract
      ! pressure_and_temperature_at_fixed_conserved_state states for the
      ! molecular relaxation). Holding p instead would assign the refreshed
      ! composition a thermal energy that is not the file's; the two rules
      ! coincide wherever the mixture is atomic.
      !
      ! What it measures is how stationary the stored COMPOSITION is under
      ! its own field: a composition that is the sweep's fixed point does not
      ! move, and one written by a solve moves by the cell solve's stopping
      ! tolerance (a relative step of sqrt(machine epsilon)) and by the
      ! thermal lag of the last sweep the solve took. The certification of
      ! the work state is formed without recording anything
      ! (record_verdict = .false.), and on the solve route the work state is
      ! where the solve starts.
      real*8, dimension(3,1-Ng:N+Ng),         intent(in) :: u_stored
      real*8, dimension(1-Ng:N+Ng,n_species), intent(in) :: f_stored
      real*8, dimension(1-Ng:N+Ng), intent(in) :: p_stored
      type(cert_report), intent(out) :: cert_swept
      ! Whether the sweep refused its mass projection: the work state is
      ! then reported as INVALID, and the solve route does not start.
      logical, intent(out) :: projection_refused
      real*8, dimension(1-Ng:N+Ng) :: npart_entry, T_sweep, T_at_held_p
      real*8  :: dnp, dp_fixed_u, dT_fixed_u, dT_closure, chem_closure
      real*8  :: df_rel, df_l1, dl1
      integer :: jm, km, j_rel, k_rel, j_l1

      write(*,'(A)') ' '
      write(*,'(A)') ' (EXHALE_main) one composition sweep from the stored'//&
           ' pair: reported, gates nothing'
      ! The loaded state, as step 1 left it.
      u    = u_stored
      f_sp = f_stored
      call U_to_W(u,W)
      rho = W(1,:);  v = W(2,:);  p = W(3,:)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,             &
                                 nheiii,nheiTR,nm,ne,n_tot)
      call comp_T_from_p(p,n_tot,ne,T)
      npart_entry = n_tot + ne
      T_sweep     = T
      if (use_excited_H) call excited_H_update(T,rho,f_sp,v,exc_rel)
      call ioniz_eq(T,rho,f_sp,heat,cool,eta,last_sweep)
      projection_refused = (last_sweep%n_projection_refused .gt. 0)
      if (projection_refused) then
         call report_refused_mass_projection('the composition sweep from'//&
              ' the stored pair', last_sweep)
         write(*,'(A)') '   INVALID WORK STATE: every measure below is of'//&
              ' a composition that does not weigh its density; it is'//    &
              ' reported, not a state.'
      endif
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,             &
                                 nheiii,nheiTR,nm,ne,n_tot)
      do jm = 1-Ng, N+Ng
         p(jm) = pressure_from_energy_density(jm, u(1,jm),                 &
                    u(3,jm) - 0.5d0*u(2,jm)*u(2,jm)/u(1,jm))
      enddo
      call comp_T_from_p(p,n_tot,ne,T)
      ! The temperature the discarded rule would have given, at the same
      ! refreshed particle count.
      call comp_T_from_p(p_stored,n_tot,ne,T_at_held_p)
      call molecular_carrier_densities_from_state(rho,f_sp)

      ! THE MOVEMENT OF THE COMPOSITION, in the physical cells. Two
      ! measures: the largest relative change where the stored f_sp is at
      ! least 1e-12, and the largest sum of absolute f_sp changes in a cell.
      ! f_sp is a species number density divided by rho; this sum does not
      ! apply species masses.
      df_rel = 0.0d0;  j_rel = 0;  k_rel = 0
      df_l1  = 0.0d0;  j_l1  = 0
      do jm = 1, N
         dl1 = 0.0d0
         do km = 1, n_species
            dl1 = dl1 + abs(f_sp(jm,km) - f_stored(jm,km))
            if (f_stored(jm,km) .ge. 1.0d-12) then
               if (abs(f_sp(jm,km) - f_stored(jm,km))/f_stored(jm,km)       &
                   .gt. df_rel) then
                  df_rel = abs(f_sp(jm,km) - f_stored(jm,km))/f_stored(jm,km)
                  j_rel  = jm
                  k_rel  = km
               endif
            endif
         enddo
         if (dl1 .gt. df_l1) then
            df_l1 = dl1
            j_l1  = jm
         endif
      enddo
      write(*,'(A,ES10.3,A,I0,A,I0,A)') '   composition movement: max'//    &
           ' |df|/f (f >= 1e-12) =', df_rel, ' at cell ', j_rel,            &
           ', f_sp column ', k_rel, ' (the Ion_species column order)'
      write(*,'(A,ES10.3,A,I0)') '   composition movement: max over'//      &
           ' cells of sum_k |df_k| =', df_l1, ' at cell ', j_l1

      dp_fixed_u = 0.0d0
      dT_fixed_u = 0.0d0
      do jm = 1, N
         dp_fixed_u = max(dp_fixed_u, abs(p(jm) - p_stored(jm))            &
                                      /max(abs(p_stored(jm)), 1.0d-99))
         dT_fixed_u = max(dT_fixed_u, abs(T(jm) - T_at_held_p(jm))         &
                                      /max(abs(T_at_held_p(jm)), 1.0d-99))
      enddo
      write(*,'(A)') '   the work state: the conserved density, momentum'// &
           ' and energy of the stored pair are held and p, T follow the'
      write(*,'(A,ES10.3,A,ES10.3)') '     refreshed composition.'//        &
           '  Against the rule that holds p instead: max |dp|/p =',         &
           dp_fixed_u, ', max |dT|/T =', dT_fixed_u
      if (.not. caloric_mixture_active)                                     &
         write(*,'(A)') '     (the mixture is atomic on every cell, where'//&
              ' the two rules are the same map)'

      ! HOW FAR THE STORED COMPOSITION IS FROM THE SWEEP'S OWN ROOT AT THIS
      ! (rho, T), in the particle count.
      dnp = 0.0d0
      do jm = 1, N
         dnp = max(dnp, abs((n_tot(jm) + ne(jm) - npart_entry(jm))          &
                            /max(npart_entry(jm), 1.0d-99)))
      enddo
      write(*,'(A,ES10.3)') '   the stored composition against the'//       &
           ' sweep''s own root: max |d(n_tot+n_e)|/(n_tot+n_e) =', dnp

      ! THE CLOSURE DEFECT OF THE WORK STATE.  One sweep is a single Picard
      ! step of a nonlocal coupling and not a closed chemical and thermal
      ! fixed point, so "refreshed" is not "closed":
      !   chemical -- the largest normalized reaction residual the sweep
      !     accepted a cell state at, over the acceptance classes
      !     (acc_resmax, the ledger the certification reads its rootless-
      !     cell count from);
      !   thermal  -- the sweep solved each cell at the temperature of the
      !     stored pair, while the work state's temperature is the one the
      !     returned composition has at the held conserved energy.
      chem_closure = 0.0d0
      do km = 1, 6
         chem_closure = max(chem_closure, last_sweep%acc_resmax(km))
      enddo
      dT_closure = 0.0d0
      do jm = 1, N
         dT_closure = max(dT_closure, abs(T(jm) - T_sweep(jm))             &
                                      /max(abs(T_sweep(jm)), 1.0d-99))
      enddo
      write(*,'(A)') '   the work state is one sweep from the stored'//     &
           ' composition and is NOT a closed fixed point; its defect:'
      write(*,'(A,ES10.3,A,I0,A)') '     chemical: largest accepted'//      &
           ' reaction residual =', chem_closure, ', cells without a'//      &
           ' chemical root: ',                                             &
           n_cells_without_chemical_root(last_sweep%acc_n), ''
      write(*,'(A,ES10.3)') '     thermal: max |T_work - T_sweep|/T_sweep'//&
           ' =', dT_closure

      ! ONE COMPOSITION, ONE BOUNDARY, ONE RESIDUAL, as for the stored pair.
      call Apply_BC(u)
      rho = u(1,:)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,             &
                                 nheiii,nheiTR,nm,ne,n_tot)
      call assemble_residual(u, n_tot + ne, f_sp, heat, cool, Rres)
      call residual_norms(Rres, u, resid_c)
      write(*,'(A)') '   stationary residual of the work state'//           &
           ' (max over cells of |R|/scale):'
      do jm = 1,3
         write(*,'(A,I2,4X,ES16.6)') '     k=', jm, resid_c(jm)
      enddo
      call certification_evaluate(cert_context_stationary, u, Rres, f_sp,   &
               resid_th, n_cells_without_chemical_root(last_sweep%acc_n),   &
               .true., cert_swept, record_verdict = .false.)
      call certification_report_write(cert_swept,                           &
           'the work state one composition sweep from the stored pair'//    &
           ' (REPORTED ONLY: not the verdict, not written)')
      end subroutine composition_sweep_movement_of_the_stored_pair


      subroutine equilibrate_loaded_composition
      ! Before the first marching step, equilibrate a loaded state at
      ! fixed rho, v and p:
      !   f_sp <- ioniz_eq(rho, T),  T = p/(n_tot(f_sp)+n_e(f_sp)).
      ! Independently rounded restart composition otherwise causes a finite
      ! first-step energy jump that does not scale with dt. The same sweep
      ! and secondary-ionization state are used as in marching; iteration
      ! is capped because the Picard map need not contract. Report the
      ! achieved particle-count change. At its fixed point the marching
      ! pressure rebuild is the identity to rounding.
      ! See ../EXHALE_v1.00/md/Update_EXHALE_stage1.md section 144.
      integer, parameter :: nsweep_max = 64
      ! Floor of the iteration, not a target accuracy: the cell solve stops at
      ! its own xtol = sqrt(machine epsilon), so the particle count it returns
      ! cannot be reproduced from one sweep to the next below about 1e-11.
      ! Measured on both states; the sweep history is printed when the cap is
      ! reached so a state that is NOT contracting is
      ! visible rather than silently accepted.
      real*8,  parameter :: dnpart_tol = 1.0d-10
      real*8, dimension(1-Ng:N+Ng) :: npart_prev
      real*8, dimension(64) :: dnp_hist
      integer :: isw
      real*8  :: dnp

      call U_to_W(u,W)
      rho = W(1,:);  v = W(2,:);  p = W(3,:)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,             &
                                 nheiii,nheiTR,nm,ne,n_tot)
      ! A1: the restart equilibration re-solves the composition of a loaded
      ! state, so the element ratios it carries must survive it.
      call element_census_take('restart equilibration', rho, f_sp, cen_main)
      reload_eq_sweeps = 0
      reload_eq_dnpart = huge(1.0d0)
      do isw = 1, nsweep_max
         npart_prev = n_tot + ne
         call comp_T_from_p(p,n_tot,ne,T)
         if (use_excited_H) call excited_H_update(T,rho,f_sp,v,exc_rel)
         call ioniz_eq(T,rho,f_sp,heat,cool,eta,last_sweep)
         ! A refused projection hands back a composition that does not
         ! weigh the loaded density: there is no equilibrated restart state
         ! to hand on, and the run stops before anything is built on it.
         if (last_sweep%n_projection_refused .gt. 0) then
            call report_refused_mass_projection('the restart'//            &
                 ' equilibration', last_sweep)
            write(*,'(A,I0,A)') ' (EXHALE_main) restart equilibration'//  &
                 ' sweep ', isw, ': no equilibrated composition of the'//  &
                 ' loaded state exists. Aborting.'
            error stop 1
         endif
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,          &
                                    nheiii,nheiTR,nm,ne,n_tot)
         reload_eq_sweeps = isw
         dnp = 0.0d0
         do j = 1, N
            dnp = max(dnp, abs((n_tot(j) + ne(j) - npart_prev(j))          &
                               /max(npart_prev(j), 1.0d-99)))
         enddo
         reload_eq_dnpart = dnp
         dnp_hist(isw)    = dnp
         if (dnp .lt. dnpart_tol) exit
      enddo
      ! rho is an output of the sweep (calc_rho on the equilibrium species),
      ! and p is the file's pressure, held: the conserved state is rebuilt
      ! from the two so that u and the composition describe one state.
      call comp_T_from_p(p,n_tot,ne,T)
      W(1,:) = rho
      W(2,:) = v
      W(3,:) = p
      call W_to_U(W,u)
      call Apply_BC(u)
      write(*,'(A,I0,A,ES10.3,A,ES10.3)') ' (EXHALE_main) restart'//        &
           ' composition equilibrated in ', reload_eq_sweeps,               &
           ' sweeps; max |d(n_tot+n_e)|/(n_tot+n_e) removed =',             &
           dnp_hist(1), ', left =', reload_eq_dnpart
      if (reload_eq_dnpart .ge. dnpart_tol) then
         write(*,'(A)') '     WARNING: the composition did not reach the'// &
              ' fixed point within the sweep cap; the first hydro step'//   &
              ' still carries part of the restart projection.'
         write(*,'(A,64(1X,ES9.2))') '     sweep history:',                 &
              (dnp_hist(isw), isw = 1, reload_eq_sweeps)
      endif
      call element_census_verify(cen_main, rho, f_sp)
      end subroutine equilibrate_loaded_composition

      subroutine physical_handoff_check
      ! THE STATE A PHYSICAL INTEGRATION STARTS FROM, TESTED BEFORE IT STARTS
      !
      ! A trajectory is a sequence of states the equations describe. If the
      ! first one is not such a state, every later one inherits that: the
      ! elapsed time then labels a sequence of numerical iterates, which is
      ! the confusion the run modes exist to remove. So four things are
      ! required of the handoff state, and a failure stops the run rather
      ! than repairing anything.
      !
      !  1. ADMISSIBLE. Positive density, pressure and temperature in every
      !     physical cell, and a positive internal energy in the conserved
      !     state: outside that set the Euler equations have no sound speed
      !     and the equation of state no temperature.
      !  2. SOURCE-CONSISTENT CHEMISTRY. Every cell's composition is a ROOT
      !     of the chemical network it is solved from. The sweep's acceptance
      !     classes carry this: classes 1, 2, 3 and 5 each passed the same
      !     two tests, a state inside the element simplex and a normalized
      !     reaction residual at or below ieq_res_tol, and classes 4 and 6
      !     are the two that are not roots -- the state accepted under the
      !     relaxation amnesty, and a state without an admissible root
      !     candidate (above the cap, or no in-simplex candidate whose
      !     projection is admissible and a root), where the cell kept the
      !     composition it entered the sweep with. The amnesty is a device of
      !     initialization and has no place in a trajectory, and a kept
      !     entry composition solved an earlier cell state and not this
      !     one. A projection that cannot satisfy the element budget with
      !     transported fractions imposed also keeps the entry state.
      !     The element and charge constraints come with it:
      !     the simplex test IS the element budget, and the electron density
      !     is formed from the stage charges of that same composition.
      !  3. CARRIER BACKGROUNDS ESTABLISHED. Where the molecular carriers are
      !     transported, their frozen background must have been filled by a
      !     sweep; a transport step before that runs on zeros.
      !  4. CACHES REBUILT FROM THIS STATE. The sweep below is taken on the
      !     handoff state itself, so the rates, the photon columns, the
      !     excited populations and the molecular columns that the first step
      !     reads belong to it and not to the last initialization iterate.
      !
      ! Steps 1 to 4 of the routine are that list in order.
      integer :: jj, n_bad_chem, j_bad, n_nonpos
      logical :: ok, found_bad_chem

      write(*,'(A)') ' (EXHALE_main) physical integration: testing the'//  &
           ' handoff state'

      ! 4 first: the caches are rebuilt, and the tests below then measure the
      ! state as the first step will see it. f_sp is this state's here for
      ! the same reason as in the residual diagnostic above: init and
      ! equilibrate_loaded_composition, the only two paths that reach this
      ! call, each end with get_species_densities, so the caloric arrays
      ! U_to_W reads already hold this composition.
      call Apply_BC(u)
      call U_to_W(u,W)
      rho = W(1,:);  v = W(2,:);  p = W(3,:)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,            &
                                 nheiii,nheiTR,nm,ne,n_tot)
      call comp_T_from_p(p,n_tot,ne,T)
      if (use_excited_H) call excited_H_update(T,rho,f_sp,v,exc_rel)
      call ioniz_eq(T,rho,f_sp,heat,cool,eta,last_sweep)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,            &
                                 nheiii,nheiTR,nm,ne,n_tot)
      call comp_T_from_p(p,n_tot,ne,T)
      call molecular_carrier_densities_from_state(rho,f_sp)

      ok = .true.

      ! 0. A composition that weighs the density: the handoff sweep did not
      !    refuse its mass projection.
      if (last_sweep%n_projection_refused .gt. 0) then
         ok = .false.
         call report_refused_mass_projection('the handoff sweep',          &
                                             last_sweep)
         write(*,'(A)') '   REFUSED: the handoff composition does not'//   &
              ' weigh the density of the state.'
      endif

      ! 1. Admissibility.
      n_nonpos = 0
      j_bad    = 0
      do jj = 1, N
         if (.not. (rho(jj) .gt. 0.0d0 .and. p(jj) .gt. 0.0d0             &
                    .and. T(jj) .gt. 0.0d0)) then
            n_nonpos = n_nonpos + 1
            if (j_bad .eq. 0) j_bad = jj
         endif
      enddo
      if (n_nonpos .gt. 0) then
         ok = .false.
         write(*,'(A,I0,A,I0,A,F9.5)') '   REFUSED: ', n_nonpos,          &
              ' cell(s) are not admissible; first is cell ', j_bad,       &
              ' at r =', r(j_bad)
         write(*,'(A,3(1X,ES12.5))') '     rho, p, T (code units):',      &
              rho(j_bad), p(j_bad), T(j_bad)
      endif
      if (.not. positive_density_and_internal_energy(u)) then
         ok = .false.
         write(*,'(A)') '   REFUSED: the conserved state does not have a'//&
              ' positive density and internal energy in every cell.'
      endif

      ! 2. Source-consistent chemistry.
      n_bad_chem = n_cells_without_chemical_root(last_sweep%acc_n)
      if (n_bad_chem .gt. 0) then
         ok = .false.
         j_bad = first_cell_without_chemical_root(                    &
              ieq_cell_acceptance_class,found_bad_chem)
         write(*,'(A,I0,A)') '   REFUSED: ', n_bad_chem, ' cell(s) of the'//&
              ' handoff sweep were accepted as class 4 or class 6, the two'
         write(*,'(A)') '     acceptance classes that are NOT roots of'//  &
              ' the chemical network (the relaxation amnesty, and the'
         write(*,'(A)') '     no admissible root candidate: residual above'// &
              ' its cap, or no in-simplex candidate whose projection is'
         write(*,'(A)') '     admissible and a root; the cell kept its'// &
              ' entry state).'
         if (found_bad_chem) then
            write(*,'(A,I0,A,F9.5,A,ES11.4)') '     first such cell: ',   &
                 j_bad, ' at r =', r(j_bad), ' R_p, T =', T(j_bad)*T0
         else
            write(*,'(A)') '     the sweep did not leave an acceptance'// &
                 ' class index for the refused cell.'
         endif
      endif

      ! 3. Carrier backgrounds.
      if (transported_rows_exist() .and. .not. bg_ready) then
         ok = .false.
         write(*,'(A)') '   REFUSED: the molecular carriers are'//         &
              ' transported but their frozen background is not'
         write(*,'(A)') '     established, so the first transport step'//  &
              ' would run on zeros.'
      endif

      if (.not. ok) then
         write(*,'(A)') '   The state is not one the equations describe,'//&
              ' so no trajectory starts from it. Relax it first with'
         write(*,'(A)') '   "Run mode: init" and restart the physical'//   &
              ' integration from the state that run writes. Aborting.'
         error stop 1
      endif

      ! The handoff is made. From here the ledgers of accepted steps are the
      ! ones being written: what was counted while the
      ! state was being reached is a diagnostic of a relaxation and is kept
      ! under the initialization family.
      ledger_family = ledger_family_phys
      write(*,'(A,ES14.7,A)') '   handoff accepted; physical time'//       &
           ' origin t_phys =', t_phys, ' s'
      end subroutine physical_handoff_check


      subroutine parse_update_map_request(spec)
      ! EXHALE_UPDATE_MAP=<f1,f2,...>, the time step sizes as FRACTIONS of
      ! the CFL step, at most 8 of them; "1" alone means the default triple
      ! 1, 0.1, 0.01 the review asks for ("at least three decreasing time
      ! steps").
      character(len=*), intent(in) :: spec
      integer :: i, i0, ln, ios
      character(len=64) :: tok
      ln = len_trim(spec)
      if (trim(spec) .eq. '1') then
         update_map_n = 3
         update_map_f(1) = 1.0d0;  update_map_f(2) = 0.1d0;  update_map_f(3) = 0.01d0
         return
      endif
      update_map_n = 0;  i0 = 1
      do i = 1, ln+1
         if (i .gt. ln .or. spec(i:i) .eq. ',') then
            if (i .gt. i0) then
               tok = spec(i0:i-1)
               if (update_map_n .lt. 8) then
                  read(tok,*,iostat=ios) update_map_f(update_map_n+1)
                  if (ios .eq. 0) update_map_n = update_map_n + 1
               endif
            endif
            i0 = i + 1
         endif
      enddo
      end subroutine parse_update_map_request


      subroutine update_map_begin_step
      ! Restore the state, and (once) measure the steady residual of it.
      !
      ! The comparison the review asks for is between the STEADY
      ! RESIDUAL of a state and the PRODUCTION UPDATE MAP applied to the same
      ! state. The production map here is the marching loop's own body -- the
      ! step that follows this call is the step the run takes, with stop
      ! logic and file output suppressed by the caps set at startup -- and NOT
      ! a copy of it, which is the only way the comparison can be trusted.
      if (update_map_done .eq. 0) then
         u_umSave    = u
         f_sp_umSave = f_sp
         ! The record below follows the H2 ROW alone, cell by cell, so it
         ! exists where H2 is a transported row and nowhere else. The two
         ! row arrays are handed to carrier_steady_residual, which fills a
         ! column for every carrier the module can carry, so they are
         ! dimensioned by that count and not by the four molecular ones.
         if (thereis_mol .and. carrier_transport) then
            update_map_carrier = .true.
            allocate(nH2_um0(1:N), R_carr_um(1:N), T_carr_um(1:N))
            allocate(res_um_all(1:N,n_carrier_max),                       &
                     terms_um_all(1:N,n_carrier_max))
            allocate(y_um0(1:N), nrho_um0(1:N))
         endif
         ! The residual of the state, by the same route eval_residual takes.
         ! The state here is the handoff state, or a state a refused
         ! attempt restored, and both leave f_sp and the caloric arrays
         ! agreeing (rebuild_state_from_checkpoint refreshes the
         ! composition first), so the pressure map below reads this
         ! composition and not the previous one.
         !
         ! THE INVARIANT Apply_BC CARRIES is measured on the way past, not
         ! assumed: it writes the ghost cells and hands the interior back
         ! unchanged, bit for bit, so the number below is required to be
         ! EXACTLY ZERO and anything else is that invariant broken. It is
         ! not a caloric round trip: no interior cell is converted to
         ! primitive variables and back.
         u_umA = u
         call Apply_BC(u)
         update_map_bc_interior = 0.0d0
         do j = 1, N
            do k = 1, 3
               if (u_umA(k,j) .ne. 0.0d0)                                  &
                  update_map_bc_interior = max(update_map_bc_interior,     &
                       abs(u(k,j)-u_umA(k,j))/abs(u_umA(k,j)))
            enddo
         enddo
         write(*,'(A,ES10.3,A)') ' [update map] Apply_BC moves the'//     &
              ' INTERIOR by, at most, a relative', update_map_bc_interior, &
              ' (required exactly zero: it writes only the ghosts)'
         call U_to_W(u,W)
         rho = W(1,:);  v = W(2,:);  p = W(3,:)
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,          &
                                    nheiii,nheiTR,nm,ne,n_tot)
         call comp_T_from_p(p,n_tot,ne,T)
         if (use_excited_H) call excited_H_update(T,rho,f_sp,v,exc_rel)
         call ioniz_eq(T,rho,f_sp,heat,cool,eta,last_sweep)
         ! The update map is measured on a state; a sweep that refused its
         ! projection leaves none, and the measurement stops.
         if (last_sweep%n_projection_refused .gt. 0) then
            call report_refused_mass_projection('the update-map'//         &
                 ' reference state', last_sweep)
            write(*,'(A)') ' [update map] the reference state is not a'//  &
                 ' composition of its density. Aborting the measurement.'
            error stop 1
         endif
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,          &
                                    nheiii,nheiTR,nm,ne,n_tot)
         ! ONE COMPOSITION, ONE BOUNDARY, ONE RESIDUAL: the boundary derived
         ! again from the composition this residual is assembled with. The
         ! statement is at the evaluate route's assembly
         ! (stationary_state_of_the_loaded_restart).
         call Apply_BC(u)
         call report_base_face_state_consistency(                          &
              'update_map_at_the_steady_residual', u)
         call assemble_residual(u, n_tot + ne, f_sp, heat, cool, R_um)
         ! The carrier row's steady residual of the SAME state, per cell,
         ! with the row's own terms beside it.
         if (update_map_carrier) then
            call carrier_steady_residual(rho, v, f_sp, update_map_crmax,   &
                 update_map_cj, update_map_cic, res_out=res_um_all,        &
                 terms_out=terms_um_all)
            R_carr_um = res_um_all(1:N,1)
            T_carr_um = terms_um_all(1:N,1)
         endif
         u_umSave    = u
         f_sp_umSave = f_sp
      else
         ! COMPOSITION BEFORE PRESSURE. This branch INSTALLS a saved state,
         ! so the caloric arrays of caloric_eos still hold the composition
         ! of whatever state the code last refreshed them from, and
         ! U_to_W's energy-to-pressure map reads them. rho is u(1,:)
         ! exactly, which is the assignment U_to_W itself makes, so the
         ! density the composition needs is available before the pressure
         ! map is built.
         !
         ! THE LOWER BOUNDARY WITH IT (the order of
         ! rebuild_state_from_checkpoint: composition, boundary, primitive
         ! state). The installed u carries the ghost cells and the base face
         ! state of whatever state the code last applied the boundary to,
         ! and Rec_BC reads that face state in EVERY Reconstruct, so the
         ! first Reconstruct of the step that follows would build the base
         ! flux of this step from another state's boundary. Apply_BC derives
         ! the ghosts from the interior alone and writes nothing else, so on
         ! the installed interior it restates this state's own boundary.
         u    = u_umSave
         f_sp = f_sp_umSave
         rho  = u(1,:)
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,          &
                                    nheiii,nheiTR,nm,ne,n_tot)
         call Apply_BC(u)
         call U_to_W(u,W)
         rho = W(1,:);  v = W(2,:);  p = W(3,:)
         call comp_T_from_p(p,n_tot,ne,T)
      endif
      u_um0 = u
      if (update_map_carrier) then
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,          &
                                    nheiii,nheiTR,nm,ne,n_tot)
         do j = 1, N
            nH2_um0(j)  = f_sp(j,isp_H2)*rho(j)*n0
            y_um0(j)    = f_sp(j,isp_H2)
            nrho_um0(j) = rho(j)*n0
         enddo
      endif
      end subroutine update_map_begin_step


      subroutine stop_on_exhausted_retry_budget
      ! THE RETRY BUDGET OF THE TRANSACTION IS SPENT. Reached from the
      ! rejection of a pass and from the rejection of the error estimate,
      ! so that one exhaustion is reported one way whichever refused it;
      ! the caller has set as_verd, err_pass_name, n_retry_now and the
      ! retry history before calling.
      !
      ! IN BOTH MODES AND IN EVERY PASS. The step has
      ! been refused at every interval the policy offered, so the
      ! code cannot produce an acceptable state from the one it
      ! holds, and that is the same statement in a physical run
      ! and in a relaxation: neither has anywhere to go. Inside a
      ! sampled macrostep the exhausted budget is the macrostep's
      ! and the state restored is the one the macrostep began at,
      ! which is the last accepted state; outside one it is the
      ! step's own and the checkpoint of the attempt is that same
      ! state. Either way the run says what refused it, in which
      ! pass, at which interval, and how the refusals changed as
      ! the interval was narrowed; then it exits with status 2,
      ! the status certification.f90 also uses for a refused
      ! stationary claim. The accompanying diagnostic distinguishes an
      ! exhausted step retry from a certification refusal. No fabricated
      ! state, floor clamp, or continuation follows.
      n_step_exhaustions = n_step_exhaustions + 1
      if (n_err_passes .eq. 3) then
         call attempted_step_checkpoint_restore(as_entry, u,     &
                                                f_sp, heat,      &
                                                cool, eta)
      else
         call attempted_step_checkpoint_restore(as_chk, u, f_sp, &
                                                heat, cool, eta)
      endif
      call rebuild_state_from_checkpoint
      write(*,*)
      write(*,'(A,I0,A,I0,A)') ' ATTEMPTED STEP EXHAUSTED at'//  &
           ' step ', marching_step, ' after ', n_retry_now + 1,          &
           ' attempts.'
      if (n_err_passes .eq. 3)                                   &
         write(*,'(A,A,A)') '   the pass that refused it: ',     &
              trim(err_pass_name), ' of the error-control'//     &
              ' macrostep'
      write(*,'(A,A)') '   the operation that refused it: ',     &
           trim(attempted_step_operation_text(as_verd%operation))
      write(*,'(A,A)') '   the reason: ',                        &
           trim(attempted_step_reason_text(as_verd%reason))
      write(*,'(A,A)') '   ', trim(as_verd%what)
      if (as_verd%jworst .gt. 0 .or.                             &
          as_verd%reason .eq. as_reject_imposed_input)            &
         write(*,'(A,I0,A,I0,A,ES12.5,A,ES12.5)')                &
              '   cell ', as_verd%jworst, ', row ',              &
              as_verd%kworst, ', measure ', as_verd%measure,     &
              ', tolerance ', as_verd%tol
      if (n_err_passes .eq. 3) then
         write(*,'(A,ES12.5,A,I0,A)') '   the macro-interval'//  &
              ' reached ', dt_macro*R0/v0, ' s after ',          &
              n_step_retry_max, ' reductions.'
      else
         write(*,'(A,ES12.5,A,I0,A)') '   the step reached ',    &
              dt, ' (code units), the floor of dt/2**',          &
              n_step_retry_max, '.'
      endif
      write(*,'(A)') '   The state restored is the LAST ACCEPTED'&
           //' one and carries its own elapsed time.'
      write(*,'(A,ES23.16)') '   restored-state: state=',       &
           attempted_step_checkpoint_checksum(u, f_sp, heat,    &
                                              cool, eta)
      write(*,'(A)') '   the retry history of this step:'
      do k_as = 0, n_retry_now
         write(*,'(A,I2,A,ES12.5,A,A,A,A)') '     attempt ',     &
              k_as + 1, '  dt = ', as_hist_dt(k_as),             &
              '  refused at ',                                   &
              trim(attempted_step_operation_text(               &
                   as_hist_op(k_as))), ': ',                     &
              trim(attempted_step_reason_text(                   &
                   as_hist_reason(k_as)))
      enddo
      write(*,'(A)') '   The code could not produce an'//        &
           ' acceptable state, so the run exits with status 2.'
      flush(6)
      stop 2
      end subroutine stop_on_exhausted_retry_budget

      subroutine rebuild_state_from_checkpoint
      ! After a restore, the quantities operation 3 derives from u and f_sp
      ! are put back on the restored state. They are NOT in the checkpoint,
      ! deliberately: the membership rule is that an item is saved only if
      ! something reads it before the step rewrites it, and these are
      ! rewritten by operation 3 of the next attempt. Rebuilding them here
      ! rather than saving them is what makes that rule a checked property:
      ! the rollback test hashes them, so a read of one of them before its
      ! rewrite would show up as a hash that does not come back.
      !
      ! THE ORDER BELOW IS THE PHYSICS, NOT A CONVENIENCE. Three maps are
      ! rebuilt and each needs the previous one to be the restored state's:
      !
      !  (1) The composition first. The pressure of a molecular cell is the
      !      inverse of the caloric equation of state, so
      !      pressure_from_energy_density -- and through it U_to_W -- is a
      !      function of the mixture (caloric_eos: nk_per_mass, x_h2,
      !      molecular_cell, caloric_mixture_active). Those arrays are
      !      refreshed only inside get_species_densities, so a U_to_W that
      !      preceded it would map the restored energy density through the
      !      composition of some other state, and the p and T of the
      !      restored state would not be the restored state's. rho is
      !      u(1,:) exactly, which is what U_to_W assigns, so the density
      !      the composition needs is available before the map is built.
      !
      !  (2) The lower boundary next. base_boundary derives the state AT the
      !      base face, the ghost cell averages and the state at the next
      !      face down from the first interior cell average, and Rec_BC
      !      reads that face state in EVERY Reconstruct: it IS the left
      !      state of the base face and therefore one input of the base
      !      HLLC flux. The first Reconstruct after a restore precedes the
      !      pass's own Apply_BC, so the boundary is restated here, on the
      !      restored interior, and the face the next attempt sees belongs
      !      to the state it starts from. Apply_BC writes the ghosts and
      !      nothing else and derives them from the interior alone, so on a
      !      state whose ghosts already state this boundary it returns the
      !      same doubles; what it always does is put base_face_W and
      !      base_face_lower_W back on the restored interior.
      !
      !  (3) The primitive state and the temperature last, from the state
      !      the two steps above have made consistent.
      rho = u(1,:)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,           &
                                 nheiii,nheiTR,nm,ne,n_tot)
      call Apply_BC(u)
      call U_to_W(u,W)
      rho = W(1,:)
      v   = W(2,:)
      p   = W(3,:)
      call comp_T_from_p(p,n_tot,ne,T)
      end subroutine rebuild_state_from_checkpoint


      subroutine update_map_end_step
      ! Compare G_dt = [Phi_dt(q)-q]/dt with the steady residual R(q)
      ! by cell, row, and production step stage:
      !   hydro: SSP-RK3 with each stage boundary;
      !   chem: composition, pressure, thermal source, and species transport;
      !   boundary: Apply_BC(u) only;
      !   transport: viscosity/conduction when enabled;
      !   filter: Shapiro increment when enabled.
      ! A nonzero stage does not by itself identify a missing steady term;
      ! the filter has no corresponding steady-residual term.
      ! See ../EXHALE_v1.00/md/Update_EXHALE_stage2.md section 16.
      integer :: j, k
      real*8  :: dtl, g, gmax(3), rmax(3), dmax(3)
      real*8  :: smax(5,3)
      character(len=9), parameter :: sname(5) = (/'hydro    ', 'chem     ', &
           'boundary ', 'transport', 'filter   '/)
      character(len=8), parameter :: rname(3) = (/'mass    ', 'momentum',   &
           'energy  '/)
      if (.not. update_map_open()) return
      dtl = dt
      gmax = 0.0d0;  rmax = 0.0d0;  dmax = 0.0d0;  smax = 0.0d0
      do j = 1, N
         do k = 1, 3
            g = (u(k,j) - u_um0(k,j))/dt_loc(j)
            gmax(k) = max(gmax(k), abs(g))
            rmax(k) = max(rmax(k), abs(R_um(k,j)))
            dmax(k) = max(dmax(k), abs(g + R_um(k,j)))
            smax(1,k) = max(smax(1,k), abs(u_umA(k,j)-u_um0(k,j))/dt_loc(j))
            smax(2,k) = max(smax(2,k), abs(u_umB(k,j)-u_umA(k,j))/dt_loc(j))
            smax(3,k) = max(smax(3,k), abs(u_umC(k,j)-u_umB(k,j))/dt_loc(j))
            smax(4,k) = max(smax(4,k), abs(u_umD(k,j)-u_umC(k,j))/dt_loc(j))
            smax(5,k) = max(smax(5,k), abs(u(k,j)   -u_umD(k,j))/dt_loc(j))
            write(update_map_unit,'(1X,ES12.5,1X,I5,1X,I2,1X,10(ES16.8,1X))') &
                 dtl, j, k, r(j), R_um(k,j), g,                            &
                 (u_umA(k,j)-u_um0(k,j))/dt_loc(j),                        &
                 (u_umB(k,j)-u_umA(k,j))/dt_loc(j),                        &
                 (u_umC(k,j)-u_umB(k,j))/dt_loc(j),                        &
                 (u_umD(k,j)-u_umC(k,j))/dt_loc(j),                        &
                 (u(k,j)   -u_umD(k,j))/dt_loc(j)
         enddo
      enddo
      flush(update_map_unit)
      write(*,'(A,ES11.4,A,ES9.2,A,ES11.4)') ' [update map] dt =', dtl,   &
           '  (', update_map_scale, ' x CFL)   dt_loc(1) =', dt_loc(1)
      write(*,'(A)') '   max over cells, code units 1/t_s'
      write(*,'(A)') '   row       |R|        |G_dt|     |G_dt+R|   '//    &
           'hydro      chem       boundary   transport  filter     '//     &
           'Apply_BC interior movement (relative, measured once)'
      do k = 1, 3
         write(*,'(A,A,A,9(ES11.3))') '   ', rname(k), ' ', rmax(k),       &
              gmax(k), dmax(k), smax(1,k), smax(2,k), smax(3,k),           &
              smax(4,k), smax(5,k),                                        &
              update_map_bc_interior
      enddo
      write(*,'(A,ES10.3)') '   largest change of any species fraction'//  &
           ' in the step:', update_map_dfsp
      if (update_map_carrier) call update_map_carrier_row
      update_map_done = update_map_done + 1
      if (update_map_done .ge. update_map_n) max_steps = marching_step
      end subroutine update_map_end_step


      subroutine update_map_carrier_row
      ! G_c = rho_before [f(H2)_after - f(H2)_before]/dt against
      ! -R_carrier of the starting state, cell by cell, in cm^-3 s^-1.
      ! The output also records the full H2 density difference over dt;
      ! that separate rate includes the hydrodynamic change of rho.
      integer :: j, jw, jr
      real*8  :: gc, gmx, rmx, dmx, drel
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,             &
                                 nheiii,nheiTR,nm,ne,n_tot)
      gmx = 0.0d0;  rmx = 0.0d0;  dmx = 0.0d0;  drel = 0.0d0
      jw  = 0;  jr = 0
      do j = 1, N
         ! THE MAP IS MEASURED IN THE ROW'S OWN UNKNOWN -- the carrier
         ! fraction per unit mass, which is what f_sp stores and what the
         ! hydrodynamic stage leaves alone.  The rate of change of the
         ! carrier DENSITY is written beside it: it differs by
         ! n_c d(ln rho)/dt, a hydrodynamic rate that no carrier row
         ! contains and that does not fall with the step (sec. 158).
         gc  = nrho_um0(j)*(f_sp(j,isp_H2) - y_um0(j))/(dt_loc(j)*t_s)
         gmx = max(gmx, abs(gc))
         rmx = max(rmx, abs(R_carr_um(j)))
         if (abs(gc + R_carr_um(j)) .gt. dmx) then
            dmx = abs(gc + R_carr_um(j));  jw = j
         endif
         if (abs(gc + R_carr_um(j))/max(T_carr_um(j),1.0d-300)             &
             .gt. drel) then
            drel = abs(gc + R_carr_um(j))/max(T_carr_um(j),1.0d-300)
            jr   = j
         endif
         write(update_map_unit,'(1X,ES12.5,1X,I5,1X,I2,1X,6(ES16.8,1X))')  &
              dt, j, 4, r(j), R_carr_um(j), gc, gc + R_carr_um(j),         &
              T_carr_um(j),                                                &
              (f_sp(j,isp_H2)*rho(j)*n0 - nH2_um0(j))/(dt_loc(j)*t_s)
      enddo
      write(*,'(A,3(ES11.3),A,I4,A,ES11.3,A,I4,A,F8.4)')                   &
           '   carrier   ', rmx, gmx, dmx, '   worst cell j=', jw,         &
           '   |G+R|/row terms, max =', drel, ' at j=', jr,                &
           ' r=', r(max(jr,1))
      end subroutine update_map_carrier_row

      logical function update_map_open()
      ! Open output/update_map.txt on first use.
      if (.not. update_map_file_open) then
         open(newunit=update_map_unit, file=trim(output_dir)//'update_map.txt',       &
              status='replace', action='write')
         update_map_file_open = .true.
         write(update_map_unit,'(A)') '# dt j k r  R  G_dt  hydro chem'//  &
              ' boundary transport filter  (k = 1 mass, 2 momentum,'//     &
              ' 3 energy; all rates in code units 1/t_s)'
      endif
      update_map_open = .true.
      end function update_map_open

      subroutine put_back_a_valid_state_after_a_state_not_finite(what,    &
                 it_pass, update_entry_taken, u_upd, f_upd, cms_upd,      &
                 wind_held, pass_wind, u_w, f_w, cms_w, u_c, f_c, cms_c)
      ! THE OUTER PASS it_pass FOUND ITS STATE NOT FINITE (what names
      ! where).  The most recent valid complete state held is put back
      ! (nonfinite_state_restore, certification.f90 states the order):
      ! the conserved state, the composition and the carrier module state,
      ! and every quantity the loop reads rebuilt from them
      ! (put_back_a_held_state_and_its_composition).  A candidate is
      ! usable only where it was taken and its u and every species are
      ! finite; an earlier converged wind only from a pass before this
      ! one.  With none usable the run stops.
      character(len=*), intent(in) :: what
      integer,          intent(in) :: it_pass, pass_wind
      logical,          intent(in) :: update_entry_taken, wind_held
      real*8, allocatable, intent(in) :: u_upd(:,:), f_upd(:,:)
      real*8, allocatable, intent(in) :: u_w(:,:), f_w(:,:)
      real*8, allocatable, intent(in) :: u_c(:,:), f_c(:,:)
      type(carrier_module_state), intent(in) :: cms_upd, cms_w, cms_c
      logical :: upd_ok, wind_ok, call_ok
      upd_ok = .false.;  wind_ok = .false.;  call_ok = .false.
      if (update_entry_taken .and. allocated(u_upd)) upd_ok =             &
         all(abs(u_upd) .le. huge(1.0d0)) .and. every_species_is_finite(f_upd)
      if (wind_held .and. pass_wind .lt. it_pass .and. allocated(u_w))    &
         wind_ok = all(abs(u_w) .le. huge(1.0d0)) .and.                   &
                   every_species_is_finite(f_w)
      if (allocated(u_c)) call_ok = all(abs(u_c) .le. huge(1.0d0)) .and.  &
                                    every_species_is_finite(f_c)
      select case (nonfinite_state_restore(upd_ok, wind_ok, call_ok))
      case (nonfinite_restore_update_entry)
         call put_back_a_held_state_and_its_composition(u_upd, f_upd,     &
                                                        cms_upd)
         write(*,'(A,I0,A,A,A)') ' (EXHALE_main) outer pass ', it_pass,  &
              ': REFUSED -- ', what, ' is not finite; the state the'//    &
              ' composition update of this pass was entered with is'//    &
              ' handed back with its composition, NOT accepted.'
      case (nonfinite_restore_earlier_wind)
         call put_back_a_held_state_and_its_composition(u_w, f_w, cms_w)
         write(*,'(A,I0,A,A,A,I0,A)') ' (EXHALE_main) outer pass ',      &
              it_pass, ': REFUSED -- ', what, ' is not finite; the'//     &
              ' wind converged on pass ', pass_wind, ' is handed back'//  &
              ' with its composition, NOT accepted.'
      case (nonfinite_restore_call_entry)
         call put_back_a_held_state_and_its_composition(u_c, f_c, cms_c)
         write(*,'(A,I0,A,A,A)') ' (EXHALE_main) outer pass ', it_pass,  &
              ': REFUSED -- ', what, ' is not finite; the state the'//    &
              ' stationary iteration was called with is handed back,'//   &
              ' NOT accepted.'
      case default
         write(*,'(A,I0,A,A,A)') ' (EXHALE_main) outer pass ', it_pass,  &
              ': ', what, ' is not finite and no finite state of this'//  &
              ' iteration is held to hand back: the run stops.'
         error stop 1
      end select
      end subroutine put_back_a_valid_state_after_a_state_not_finite


      subroutine put_back_a_held_state_and_its_composition(u_entry, f_entry,  &
                                                       cms_entry)
      ! A STATE OF THE STATIONARY ALTERNATION THAT WAS HELD BEFORE A SWEEP
      ! REFUSED ITS MASS PROJECTION, put back: the state a composition
      ! update was entered with, or the state the hydrodynamic solve of a
      ! pass was entered with.  The conserved state, the composition and
      ! the carrier module state are restored, and every quantity the loop
      ! reads is rebuilt from them
      ! (sources_and_ghosts_of_the_held_composition), as for a restored
      ! converged wind.
      real*8, dimension(3,1-Ng:N+Ng),         intent(in) :: u_entry
      real*8, dimension(1-Ng:N+Ng,n_species), intent(in) :: f_entry
      type(carrier_module_state),             intent(in) :: cms_entry
      u    = u_entry
      f_sp = f_entry
      call restore_carrier_module_state(cms_entry)
      call sources_and_ghosts_of_the_held_composition
      E = u(3,:)
      end subroutine put_back_a_held_state_and_its_composition


      subroutine report_refused_mass_projection(where, led)
      ! ONE LINE FOR A SWEEP THAT REFUSED ITS MASS PROJECTION, in the terms
      ! the ledger of that call records it: where, why, the cell and |s-1|.
      character(len=*),      intent(in) :: where
      type(ioniz_eq_ledger), intent(in) :: led
      character(len=48) :: why
      if (led%projection_cause .eq. ieq_projection_cause_unusable) then
         why = 'a mixture mass is not a usable number'
      else
         why = 'the mass departure is above the limit'
      endif
      write(*,'(A,A,A,A,A,I0,A,ES10.3,A,ES10.3)') ' (EXHALE_main) ',       &
           trim(where), ': the sweep REFUSED its mass projection (',      &
           trim(why), ') at cell ', led%projection_refusal_cell,          &
           ', |s-1| =', led%projection_refusal_measure, ', limit',        &
           ieq_mass_projection_refuse
      end subroutine report_refused_mass_projection


      subroutine report_invalid_transported_partition(where,led)
      character(len=*), intent(in) :: where
      type(ioniz_eq_ledger), intent(in) :: led
      write(*,'(A,A,A,I0,2A,ES12.5)') ' (EXHALE_main) ',trim(where), &
           ': INVALID IMPOSED INPUT at cell ',led%invalid_imposed_cell, &
           ', species ',trim(led%invalid_imposed_species),              &
           led%invalid_imposed_excess
      write(*,'(A)') '   excess is in units of the element nuclei fraction'
      end subroutine report_invalid_transported_partition


      subroutine report_marching_stop
      ! Report residual, face-flux, and active carrier measures on a
      ! marching stop, stall, or step cap. Recompute them on the stopping
      ! state: the in-loop monitor runs every N_resid steps and may be stale.
      ! "Resid tol:" controls acceptance, not measurement. A marching stop
      ! does not itself certify a stationary state; the enabled steady gates
      ! and certification decide that (Update_EXHALE_stage1.pdf section 145).
      real*8, dimension(3) :: rc_now
      real*8 :: fsp_now, fmean_now, dist_c
      type(cert_report) :: crep
      integer :: n_cev, n_cfail, n_cunav, iw_c, ic_c
      call assemble_residual(u, n_tot + ne, f_sp, heat, cool, Rres)
      call residual_norms(Rres, u, rc_now)
      call flux_spread_of_state(u, fsp_now, fmean_now)
      write(*,'(A)') '        THIS IS A MARCHING STOP, NOT AN ACCEPTED'//    &
           ' STEADY STATE. The three gates on this state:'
      if (resid_th .gt. 0.0d0) then
         write(*,'(A,ES10.3,A,ES10.3,A)')                                    &
              '          residual (max over cells of |R|/scale) ',           &
              maxval(rc_now), '   target "Resid tol" ', resid_th,            &
              merge('  MET    ', '  NOT MET', maxval(rc_now) .lt. resid_th)
      else
         write(*,'(A,ES10.3,A)')                                             &
              '          residual (max over cells of |R|/scale) ',           &
              maxval(rc_now), '   no "Resid tol" was set: this run never'//  &
              ' tested it'
      endif
      if (flux_spread_th .gt. 0.0d0) then
         write(*,'(A,ES10.3,A,ES10.3,A)')                                    &
              '          flux spread over r >= r_flux             ',         &
              fsp_now, '   target "Flux spread tol" ', flux_spread_th,       &
              merge('  MET    ', '  NOT MET', fsp_now .lt. flux_spread_th)
      else
         write(*,'(A,ES10.3,A)')                                             &
              '          flux spread over r >= r_flux             ',         &
              fsp_now, '   the flux gate is disabled in this run'
      endif
      if (transported_rows_exist()) then
         ! Measured here, on this state. The marching's carriers are moved by
         ! the operator-split transport step and are not solved for, so no
         ! carrier residual OF A SOLVE exists for a marched state; these are
         ! the rows evaluated on the state, in the two measures the code
         ! has for them.
         ! (i) THE REGIONAL-VOLUME MEASURE (carrier_steady_residual, rvol):
         !     the larger of two regional ratios of the summed |residual|
         !     to the summed row terms, the sums taken over the cells of a
         !     region AND over every carrier. It is not a cell maximum nor
         !     any one carrier's measure. Its target is the one the
         !     stationary solver gates it against ("Carrier resid tol").
         call carrier_steady_residual(rho, v, f_sp, crc_max,              &
                                      crc_j, crc_ic, rvol=crc_vol)
         write(*,'(A,ES10.3,A,ES10.3,A,A)')                                  &
              '          carrier rows, regional-volume measure     ',        &
              crc_vol, '   target "Carrier resid tol" ', carrier_resid_th,   &
              '  ', trim(measure_against_target_text(crc_vol,              &
                                                    carrier_resid_th))
         ! (ii) THE CELLWISE CARRIER CERTIFICATE: each carrier's own row,
         !     |res|/terms in every applicable cell against the
         !     certification tolerance, with the certificate's own
         !     applicability and absence rules; an unavailable equation is
         !     named, not read as a zero.
         call carrier_certificate_of_state(rho, v, f_sp, crep)
         call carrier_certificate_worst(crep, n_cev, n_cfail, n_cunav,     &
                                        iw_c, dist_c)
         if (iw_c .gt. 0) then
            write(*,'(A,A,A,I0,A,ES10.3,A,ES10.3,A,ES10.3,A,A)')            &
                 '          carrier certificate (cellwise), worst: ',     &
                 trim(crep%e(iw_c)%name(17:)), ' at cell ',               &
                 crep%e(iw_c)%jworst_gate, ', |res|/terms ',             &
                 crep%e(iw_c)%row_max_gate, ' against ',                  &
                 crep%e(iw_c)%tol, ' (distance ', dist_c, ')  ',          &
                 trim(merge('MET    ', 'NOT MET',                         &
                            crep%e(iw_c)%within_tol))
         else
            write(*,'(A)') '          carrier certificate (cellwise):'//  &
                 ' no carrier row was evaluated on an applicable cell'
         endif
         write(*,'(A,I0,A,I0,A,I0,A,A)') '          carriers evaluated ',  &
              n_cev, ', not within their tolerance ', n_cfail,            &
              ', unavailable ', n_cunav, ': the certificate is ',         &
              trim(merge('MET    ', 'NOT MET',                            &
                         n_cev .gt. 0 .and. n_cfail .eq. 0 .and.          &
                         n_cunav .eq. 0))
         do ic_c = 1, crep%n
            if (crep%e(ic_c)%name(1:16) .ne. 'carrier balance ') cycle
            if (crep%e(ic_c)%status .ne. cert_unavailable .and.          &
                .not. row_unavailable_in_selected_region(crep%e(ic_c)))   &
               cycle
            write(*,'(A,A,A,A)') '            unavailable: ',             &
                 trim(crep%e(ic_c)%name(17:)), ' -- ',                    &
                 trim(crep%e(ic_c)%reason)
         enddo
      endif
      write(*,'(A)') '        (a state that has to be quoted as steady'//    &
           ' must pass all three; see Update_EXHALE_stage1.pdf section 145)'
      call write_residual_breakdown(Rres, u, heat, cool, 'marching stop')
      end subroutine report_marching_stop


      subroutine assert_written_state_is_the_accepted_one
      ! THE FLUX SPREAD OF THE WRITTEN STATE BESIDE THE ONE THE SOLVE
      ! ACCEPTED.
      !
      ! The spread (flux_spread_of_state, steady_residual.f90) is formed from
      ! the Riemann face mass flux F_{j+1/2} r_{j+1/2}^2 (face_mass_flux_r2),
      ! not from rho v r^2 at the cell centers. A face flux is a function of
      ! the reconstructed face states, so it depends on u and also on the
      ! composition, the caloric map from energy to pressure and the ghost
      ! cells the boundary writes. The steady solve does not assign u after
      ! its return, but the final certification rebuilds the boundary and
      ! the composition refresh moves the caloric map, so the two numbers
      ! can differ while u in the physical cells is unchanged. A difference
      ! is therefore reported as a warning to inspect, not as proof that u
      ! changed; the certification of the written state is made separately
      ! (certify_the_state_to_be_written and the final marching write).
      real*8 :: fspread_now, fmean_now
      if (gate_fspread_accepted .lt. 0.0d0) return   ! no steady solve ran
      call flux_spread_of_state(u, fspread_now, fmean_now)
      write(*,'(A,ES11.4,A,ES11.4)') ' (EXHALE_main) flux gate: '//       &
           'accepted', gate_fspread_accepted, '   as written', fspread_now
      call flux_spread_above_radius(u, 1.03d0, fspread_103, fmean_now)
      call flux_spread_above_radius(u, 1.10d0, fspread_110, fmean_now)
      write(*,'(A,ES11.4,A,ES11.4,A)') ' (EXHALE_main) flux spread by '//  &
           'window: r>=1.03', fspread_103, '   r>=1.10', fspread_110,      &
           '  (reporting only; the gate is the r>=r_flux window above)'
      ! The comparison carries an ABSOLUTE floor beside the relative one:
      ! the spread is a difference of O(1) face fluxes over the window
      ! divided by their mean, so two evaluations of one state agree only to
      ! the rounding of that difference, of order N epsilon ~ 1e-13.
      ! Measured on the partitioned hot-Uranus carrier reload: a state flat
      ! to fourteen digits reads 3.0982e-14 as written against 2.7487e-14
      ! accepted, which a relative test alone reports as a change. The floor
      ! 1e-12 stands a decade above that rounding; accepted spreads reach
      ! the rounding level itself (1.5e-15 on the well-balanced
      ! wasp_full_newton state), so no relative test can separate rounding
      ! from a change at those values.
      if (abs(fspread_now - gate_fspread_accepted) .gt.                   &
          max(1.0d-10*abs(gate_fspread_accepted), 1.0d-12))               &
         write(*,'(A)') ' (EXHALE_main) WARNING: the face-flux spread '// &
              'of the written state differs from the value the solve'//   &
              ' accepted; inspect the conserved state, the composition'// &
              ' and the boundary evaluation.'
      end subroutine assert_written_state_is_the_accepted_one


      subroutine write_wind_acceptance_details(rep)
      ! THE TWO LINES THAT FOLLOW A WIND-REGION ACCEPTANCE under
      ! "Certification region: all" (the pass-cap admission and the record
      ! of an evaluation): the wind region it was taken on, and the worst
      ! carrier or elemental transport row below the wind start radius,
      ! reported and not gating.
      type(cert_report), intent(in) :: rep
      character(len=52) :: wb_name
      real*8  :: wb_meas, wb_tol
      integer :: wb_cell
      call certification_worst_below_wind(rep, wb_name, wb_meas, wb_tol,   &
                                          wb_cell)
      write(*,'(A,F7.4,A)') '    every row is within its tolerance on'//   &
           ' the wind region r >=', cert_regime_wind_r, ' R_p'//           &
           ' (certified_in_wind).'
      if (wb_cell .gt. 0) then
         write(*,'(A,A,A,ES10.3,A,ES8.1,A,I0,A,F9.5,A)') '    worst'//     &
              ' row below the wind start radius: ', trim(wb_name),         &
              ', measure ', wb_meas, ' against ', wb_tol, ' at cell ',     &
              wb_cell, ', r =', r(wb_cell), ' R_p (reported, not gating)'
      else
         write(*,'(A)') '    no applicable cell lies below the wind'//     &
              ' start radius.'
      endif
      end subroutine write_wind_acceptance_details


      subroutine steady_wind_with_element_diffusion(maxit, dtau0,       &
                                                   use_jfnk, jfnk_info)
      ! THE STATIONARY STATE OF THE WIND AND OF EVERY SPECIES IT CARRIES,
      ! ACCEPTED BY ONE JOINT TEST.
      !
      ! WHICH EQUATIONS ARE ALTERNATED WITH THE WIND. The steady residual
      ! (steady_residual.f90) carries the three hydrodynamic rows and, where
      ! the run registers them, the transported species rows. A species the
      ! run moves by an operator-split transport step instead -- the
      ! diffusing elements always, the molecular carriers where
      ! "Coupled carrier solve" is off -- has a stationary balance that no
      ! hydrodynamic solve touches, so a single steady solve would freeze it
      ! at whatever state it was handed. Those balances are alternated with
      ! the wind: solve the wind at fixed composition, relax the composition
      ! to ITS steady state in that wind, solve again.
      !
      ! WHAT IS ACCEPTED, AND BY WHICH EVALUATION. Only a state on which the
      ! certification of the FULL set of active equations passes: the three
      ! hydrodynamic rows, the transported carrier balances, the elemental
      ! transport balances, the level populations, the eliminated-species
      ! closure and the conservation records, each against its own tolerance
      ! (certification.f90). It is evaluated on the REFRESHED state, the one
      ! this routine would hand back, from a residual assembled here. A
      ! hydrodynamic solve returning info = 0 while an alternated species row
      ! refuses is NOT an accepted state: that flag is a statement about the
      ! rows in the Newton registry, and the alternated rows stand outside it
      ! by construction.
      !
      ! WHAT ENDS THE LOOP, what jfnk_info then means, and which state
      ! u and f_sp hold on return (each ending prints one line naming it):
      !   the joint certification passes                    -> 0: the
      !        refreshed state of the pass, accepted;
      !   a row of the state, or the composition a carrier
      !   update returned, is not finite                    -> 1: the
      !        last valid state held, put back at once with its
      !        composition and carrier module state, nothing evaluated on
      !        the refused one (nonfinite_state_restore: this pass's
      !        update entry, else an earlier pass's converged wind, else
      !        the state the routine was called with; none valid: the run
      !        stops);
      !   the refresh of the state the solve returned
      !   refused its mass projection                       -> 1: the
      !        converged wind held with its composition, else the state
      !        the solve of the pass was entered with;
      !   the element relaxation found no admissible advance -> 1: the
      !        state of the solve, the relaxation's entry composition
      !        restored;
      !   a composition update refused its mass projection
      !   or its held-pressure closure                      -> 1: the
      !        state that update was entered with;
      !   no solve of the alternation converged             -> the solve's
      !        flag: its last iterate;
      !   a failed solve whose update cannot be shortened   -> the solve's
      !        flag: the converged wind held, restored with its
      !        composition;
      !   the joint measure stops falling                   -> 1: the
      !        refreshed state of the pass;
      !   the pass budget ends uncertified                  -> 1: the
      !        refreshed state of the last solve, or the converged wind
      !        restored where that solve failed;
      !   the run has already taken its EXHALE_JFNK_MAXIT solve -> 1: the
      !        state the routine was called with, untouched.
      ! No caller separates 1 from 2, and every ending but the first is a
      ! refusal: none of those states is accepted.
      !
      ! A nonzero hydrodynamic flag alone does not end the alternation:
      ! a valid returned wind can still support a productive composition
      ! update. The flag is printed on every pass.
      ! See ../EXHALE_v1.00/md/lhs1140b_stationary_L4e_20260914.md section 3.
      !
      ! WHAT CONTROLS THE PASSES. The quantity the joint acceptance waits on
      ! is the worst gated species row of the certification: the elemental
      ! and carrier balances, judged on the certification region of the run
      ! ("Certification region": every applicable cell, or r >=
      ! cert_regime_wind_r), and driving that measure down is the whole
      ! purpose of the alternation. A pass that leaves it where it was is
      ! not by itself a stalled alternation, because a composition still far from the fixed
      ! point of its own operator changes the wind that row is a residual
      ! of; so a pass is counted as one without progress only where the
      ! composition's own distance to that fixed point ALSO failed to
      ! fall, and outer_no_fall_max consecutive such
      ! passes end the loop rather than spend the budget on a fixed point
      ! the alternation is not approaching. A pass whose carrier update
      ! ended on its movement bound, on a converged wind, while the bound
      ! can still grow, is not judged by those two relative measures, which
      ! cannot move on it; the bound is lengthened instead. The two step
      ! lengths of the composition half -- the element relaxation's
      ! under-relaxation omega (floor 0.125, up to its starting value) and
      ! the carrier movement bound (floor carrier_trust_floor, up to
      ! carrier_trust_max) -- answer to the hydrodynamic solve that
      ! consumes the update: they grow after it converged and shrink after
      ! it failed following a converged one; omega also shrinks on a pass
      ! judged without progress on a converged wind, and the bound on one
      ! whose carrier moved short of the bound and did not help, or whose
      ! bound-limited update raised the joint distance of a solved wind. The
      ! measurements behind these rules, and why shortening a step on a
      ! flat relative measure makes the alternation slower rather than
      ! steadier, are at the progress control itself.
      !
      ! WITH THE REGION "all", A PASS CAP SPENT WITHOUT ALL-CELL ACCEPTANCE
      ! is not yet a refusal: the state handed back (the certified state of
      ! the last pass; no update is taken on it) is judged on the wind
      ! region, and if it is within tolerance there the iteration ends as a
      ! wind-region acceptance (jfnk_info = 0), the console says so, and the
      ! certification of the state written records it as
      ! certified_in_wind (certification_admit_wind_verdict).
      !
      ! THE COMPOSITION DRIFT AND THE VOLUME-WEIGHTED CARRIER RESIDUAL ARE
      ! REPORTED AND ARE NOT ACCEPTANCES. The transport operator's smallest
      ! step, one cell crossing time, already moves the composition by
      ! 1.1e-2 on the He/H = 0.0793 hot Uranus, so a drift gate below that
      ! stands under anything a pass can produce; and an average over a
      ! column says nothing about the cell in which the equation is worst
      ! satisfied, which is what every row of the certification is measured
      ! by. Neither can be an acceptance. The progress control below reads
      ! the drift for the one thing it does measure -- whether the
      ! alternation is still closing on its own fixed point -- and never as
      ! a verdict on the state.
      !
      ! EVERY ENDING OF THIS ROUTINE HANDS BACK A STATE WHOSE COMPOSITION,
      ! PARTICLE DENSITIES, TEMPERATURE AND RESIDUAL BELONG TOGETHER; A PASS
      ! THAT ENDS THE ITERATION TAKES NO COMPOSITION UPDATE. The caller
      ! certifies and writes the arrays this routine leaves behind
      ! (stationary_state_of_the_loaded_restart reads f_sp for the
      ! certification and n_HI ... n_m and T for the output files), so a
      ! composition that had moved past the particle densities, the
      ! temperature and the residual beside it would be certified as one
      ! state and written as another. This is why the progress control
      ! stands AHEAD of the composition update: the pass it ends takes no
      ! update, and what is handed back is the very state the certification
      ! of that pass was evaluated on. The other endings hold the same way:
      ! a certified or non-finite pass reaches no update, the refused
      ! element update is the entry composition restored, and the pass
      ! budget's last pass takes none for the reason below.
      !
      ! THE LAST PASS TAKES NO COMPOSITION UPDATE. An update exists to be
      ! consumed by the next hydrodynamic solve; with no pass left there is
      ! none, and taking it would replace a stationary wind by a state whose
      ! hydrodynamic rows the update itself spoiled (MEASURED on the
      ! molecular reload: mass row 4.99e-12 after a hydrodynamic solve,
      ! 1.54e-1 after the update that followed it, same document sec. 3).
      !
      ! WITH NO ALTERNATED SPECIES the body is one steady solve followed by
      ! the state refresh and the flag is the solve's own; no joint
      ! evaluation is made and none of the lines below is printed. That is
      ! what an atomic run and a coupled carrier solve both do.
      !
      ! maxit / dtau0 / use_jfnk select the steady solver and its budget.
      ! The marching hand-off passes dtau0 = 1. The stationary restart
      ! passes 1 by default, or EXHALE_PTC_DTAU0 when set. The direct PTC
      ! route passes its chosen CFL-based starting interval.
      integer, intent(in)  :: maxit
      real*8,  intent(in)  :: dtau0
      logical, intent(in)  :: use_jfnk
      integer, intent(out) :: jfnk_info

      ! The named endings of the outer iteration.
      integer, parameter :: outer_running                = 0
      integer, parameter :: outer_certified              = 1
      integer, parameter :: outer_state_not_finite       = 2
      integer, parameter :: outer_element_update_refused = 3
      integer, parameter :: outer_no_progress            = 4
      integer, parameter :: outer_pass_budget            = 5
      ! The hydrodynamic solve failed and no converged wind exists in this
      ! alternation to return to (the first solve, or every solve so far).
      integer, parameter :: outer_no_converged_wind      = 6
      ! A solve failed after a converged one, the converged wind was
      ! restored, and no step length of the composition update it consumed
      ! can be shortened: the next pass would repeat the failed one.
      integer, parameter :: outer_failed_update_unshortenable = 7
      ! A sweep of the composition update (after the element relaxation,
      ! or in the chemistry closed at the held pressure) refused its mass
      ! projection: the composition it returned does not weigh the density.
      ! The composition, the conserved state and the carrier module state
      ! the update was entered with are restored, and the iteration ends.
      integer, parameter :: outer_composition_closure_refused = 8
      ! How many consecutive passes may leave the joint measure not falling
      ! before the loop ends. A single rise is the alternation's own
      ! feedback and not stagnation: MEASURED on the atomic reload the worst
      ! elemental wind row went 2.78e-4 -> 3.81e-3 across a hydrodynamic
      ! solve and 3.81e-3 -> 7.57e-5 across the update that followed it.
      integer, parameter :: outer_no_fall_max = 3
      ! The floor of the carrier movement bound. The bound is enforced on
      ! the accepted step (diffusive_photochemistry.f90) and a shorter step
      ! is always admissible, so halving it cannot make a pass refuse; below
      ! this floor a pass would move the composition by less than a tenth of
      ! what the front covers in one cell crossing time.
      real*8, parameter  :: carrier_trust_floor = 1.0d-3
      ! THE LARGEST VALUE THE MOVEMENT BOUND GROWS TO. The bound is the
      ! largest relative change of one cell's particle count n_tot + n_e
      ! over one pass. 0.5 is the value at which the LHS 1140 b molecular
      ! He/H = 1.8 state with transported ionization stages certified in
      ! 14 passes (MEASURED, .P1/iontr_diag/E2_unthrottled_7db5, the bound
      ! held there): the carriers reached their own fixed point at the
      ! wind of every pass, the first update moved the outer wind's
      ! particle count by 35 percent, and the hydrodynamic solve that
      ! consumed it converged. It stays below a factor-two change of a
      ! cell's particle count in one pass, which the diagnostic interval
      ! mask of the relaxation treats as outside any regime a held wind can
      ! be read in (its safety stop, diffusive_photochemistry.f90).
      real*8, parameter  :: carrier_trust_max = 0.5d0
      ! HOLDING THE MOVEMENT BOUND AT ONE VALUE, a diagnostic and not an
      ! input key.  EXHALE_CARRIER_TRUST_HOLD=<value> sets the bound to
      ! that value and takes every change of it below out of the pass, so
      ! the composition may move by the same fraction at every pass; unset,
      ! which is every run by default, nothing here is reached and the
      ! bound is the one the progress control leaves.  It exists to
      ! separate a relaxation the bound throttles from a mode the
      ! alternation cannot damp: the first decays at a rate proportional
      ! to the bound, the second at the same rate whatever the bound.
      logical :: carrier_trust_held
      real*8  :: carrier_trust_hold
      ! WHAT THE HYDRODYNAMIC SOLVE OF A PASS CONSUMED, read by the
      ! progress control of that pass (the step lengths of the composition
      ! half answer to the solve that consumes the update, below).
      ! hydro_info_prev is the flag of the previous pass's solve, so that
      ! a failed solve can be told apart as the first failure after a
      ! converged wind (the update it consumed is then the only thing new)
      ! or one of a run of failures that the update did not start.
      ! element_update_ran says the element relaxation of the previous pass
      ! handed back a composition (it did not restore its entry).
      ! comp_omega_start is the under-relaxation factor the run starts at,
      ! the largest value omega recovers to.
      integer :: hydro_info_prev
      logical :: element_update_ran, update_on_bound, bound_throttled
      logical :: pass_without_progress, hydro_failure_after_solved
      logical :: bound_step_harmed
      ! WHERE THE UPDATE A SOLVE CONSUMED MOVED THE GAS, and whether the
      ! cell that carries the joint distance is one of those places.
      ! update_count_move(j) is |Delta(n_tot + n_e)|/(n_tot + n_e) of cell j
      ! over the last carrier relaxation (the quantity its movement bound is
      ! written on), update_count_move_max its largest value over the
      ! column, and prog_cell the cell at which the joint distance
      ! prog_worst is read (0 where no entry names one).  A rise of the
      ! joint distance is attributed to a bound-limited step only where
      ! the step moved the gas at that cell (the rule at bound_step_harmed).
      real*8, allocatable :: update_count_move(:)
      real*8  :: update_count_move_max
      integer :: prog_cell
      logical :: rise_at_moved_cell
      ! HOW FAR A RELATIVE MEASURE MAY RISE ON A THROTTLED PASS AND STILL
      ! COUNT AS FLAT. A pass whose carrier update the bound limited is read
      ! as throttled, and the bound lengthened, only while the joint
      ! distance stays below this factor times its previous value; a larger
      ! rise on a solved wind, at a cell the update moved at the scale of
      ! its step (rise_at_moved_cell), says the step itself made the state
      ! worse, and the bound is halved instead. MEASURED: the throttled He++ measure of
      ! the LHS 1140 b He/H = 1.8 transported-stage state moved by +1.4
      ! percent over its flat stretch (2.17e-2 to 2.20e-2); the H2 row at the
      ! outer cells of the molecular He/H = 0.083 continuation rose by 20
      ! percent a pass (4.07e-4, 4.95e-4, 6.04e-4, 7.20e-4) at the floor of
      ! the bound, and by a factor 4 after one doubling of it
      ! (.P1/progress_control/b_kzz1e9_0.083, pass 3).
      real*8, parameter :: throttled_flat_band = 1.1d0
      real*8  :: comp_omega_start
      ! The stage export of the alternation (EXHALE_STAGE_EXPORT=1, default
      ! off) and the label of the conservation-budget export it requests.
      logical :: stage_export_on
      character(len=96) :: stage_label

      integer :: hydro_info, elem_status, carrier_outcome, outer_ending
      ! THE LAST CONVERGED WIND OF THIS ALTERNATION, AND ITS COMPOSITION.
      ! Definition: the conserved state u (ghosts included) and the species
      ! fractions f_sp of the most recent pass whose hydrodynamic solve
      ! converged (hydro_info = 0), taken where the joint test of that pass
      ! takes them, after sources_and_ghosts_of_the_held_composition, with
      ! the carrier module state (the frozen background the carrier
      ! relaxation reads) beside them. The pair (u, f_sp) IS the state: the
      ! primitive, thermal, excited-hydrogen, radiative (heat, cool, eta, the
      ! sweep ledger) and ghost quantities the outer loop uses are functions
      ! of it, rebuilt by sources_and_ghosts_of_the_held_composition, which
      ! holds the composition fixed, so they are not stored twice. The wind
      ! is a solution FOR THAT COMPOSITION: the composition is restored with
      ! it, never the wind alone under a newer composition. The boundary
      ! inputs (the base handoff, the reservoirs, the stellar field) do not
      ! change inside this routine, and the record lives only for one call
      ! of it, so it always belongs to the boundary inputs in force.
      ! After a failed solve the state is put back to this pair, the failure
      ! stays the flag of that pass, and the next composition update is
      ! taken from it with a shortened step; where no pass has converged yet
      ! there is nothing to return to, and the alternation ends
      ! (outer_no_converged_wind) with the solve's iterate and its flag.
      real*8, allocatable :: u_wind_conv(:,:), f_sp_wind_conv(:,:)
      type(carrier_module_state) :: cms_wind_conv
      logical :: wind_conv_held, wind_restored, step_shortened
      integer :: first_wind_solves
      real*8  :: trust_entry_of_control, omega_entry_of_control
      integer :: pass_wind_conv
      real*8  :: prog_worst_wind_conv
      ! The acceptance record of the solve that produced that wind (the
      ! residual norm and flux spread its gate accepted), restored with it so
      ! that the record compared against the written state belongs to the
      ! state written (assert_written_state_is_the_accepted_one).
      real*8  :: gate_rnorm_wind_conv, gate_fspread_wind_conv
      integer :: n_no_fall, icert, sp_cell, ref_cell, cell_here, pass_cap
      integer :: n_unjudged
      real*8  :: sp_worst, sp_worst_prev, sp_meas, sp_tol, trust_pass
      real*8  :: row_mass, row_mom, row_ene, t_pass0
      ! THE COST OF ONE PASS, by part ("(pass_cost)" lines after the pass
      ! summary): the wall clock of the hydrodynamic solve(s), of the element
      ! relaxation and of the carrier relaxation, the work record of the
      ! carrier composition (carrier_work_count) and that of the boundary
      ! closure (boundary_closure_work), the latter split into the part done
      ! inside the hydrodynamic solve(s) and the part done elsewhere in the
      ! pass. Read for the log only; nothing decides on them.
      real*8  :: t_part0, hydro_seconds, element_seconds, carrier_seconds
      real*8  :: pass_seconds
      type(boundary_closure_work) :: closure_entry, closure_in_hydro
      type(boundary_closure_work) :: closure_pass
      type(carrier_work_count)    :: carrier_cost
      real*8  :: ref_worst, ref_meas, ref_tol, row_here
      ! THE PROGRESS OF THE WHOLE STATE: the largest distance from its own
      ! tolerance over every active entry of the certification, each read
      ! at the cell that binds it (the continuity row's tolerance is a
      ! function of the cell, so its distance is dist_bind at jbind, never
      ! the largest measure over another cell's tolerance).  An entry that
      ! could not be judged, or is not finite, counts as not fallen.
      real*8  :: prog_worst, prog_worst_prev, dist_here
      logical :: species_alternated, pass_certified, rows_finite
      logical :: update_taken
      ! The primitive state and the total energy density of the state the
      ! composition update is entered at ("Composition update holds:
      ! pressure"): rho, v and p are what that contract holds, and E is the
      ! reference the energy it adds is measured against.
      real*8, allocatable :: W_comp_hold(:,:), E_comp_hold(:)
      ! The state the composition update of a pass was entered with, put
      ! back where a sweep of the update refuses its mass projection.
      real*8, allocatable :: u_update_entry(:,:), f_sp_update_entry(:,:)
      real*8, allocatable :: relaxation_entry_count(:), carrier_entry_count(:)
      real*8, allocatable :: previous_carrier_change(:,:)
      integer :: last_composition_pass, hold_passes
      logical :: damp_pass, adaptive_weight
      character(len=56) :: relaxation_reason
      character(len=6) :: trigger_species
      real*8 :: trigger_amplitude, reversal_score
      logical :: relaxation_closed
      real*8 :: relaxation_count_move
      character(len=160) :: relaxation_status
      type(carrier_module_state) :: cms_update_entry
      ! THE STATE THE HYDRODYNAMIC SOLVE OF A PASS WAS ENTERED WITH, while
      ! no converged wind is held: put back where the refresh of the state
      ! the solve returned refuses its mass projection
      ! (returned_state_disposition, certification.f90).
      real*8, allocatable :: u_pass_entry(:,:), f_sp_pass_entry(:,:)
      type(carrier_module_state) :: cms_pass_entry
      ! THE STATE THIS ROUTINE WAS CALLED WITH, and whether the composition
      ! update of the current pass has saved its entry: the states a
      ! pass whose state is not finite may put back
      ! (nonfinite_state_restore, certification.f90).
      real*8, allocatable :: u_call_entry(:,:), f_sp_call_entry(:,:)
      type(carrier_module_state) :: cms_call_entry
      logical :: update_entry_this_pass
      logical :: refresh_refused
      logical :: refresh_invalid_imposed
      integer :: returned_disposition
      logical :: held_closure_refused
      ! HOW FAR THE COMPOSITION STILL IS FROM THE FIXED POINT OF ITS OWN
      ! OPERATORS, over the last two updates whose measure was available,
      ! and how many of those there have been.  It is the RESIDUAL of each
      ! operator at the plain composition return g(x_k), so neither the
      ! damping factor nor the movement bound can make it small by moving
      ! less.  The progress control below reads it beside the certification
      ! rows.  A pass in which neither half could be measured records
      ! nothing here: it is not evidence either way about the contraction.
      real*8  :: comp_residual_last, comp_residual_before
      integer :: n_comp_updates
      logical :: composition_closing
      real*8  :: hydro_worst_dist
      character(len=52) :: sp_name, ref_name, unjudged_name
      character(len=76) :: unjudged_why
      character(len=64) :: elem_text
      ! WHICH MEASURE DECIDED THE PROGRESS OF THIS PASS, in words, for the
      ! log line of the pass.
      character(len=120) :: progress_decided_by
      ! What each half's measure is, and why it is unavailable where it is.
      character(len=64) :: carrier_measure_state, element_measure_state
      ! THE CARRIER RELAXATION'S ENDING IN THE OUTCOME TABLE OF THE
      ! CONTRACT.  The inner endings and the outer verdict are separate
      ! statements.  A relaxation
      ! that kept admissible steps and then met the excursion bound has made
      ! an ADMISSIBLE PARTIAL update at the wind it was given: the
      ! composition may need a refreshed wind before it can go further, and
      ! requiring the carrier residual to close before every hydrodynamic
      ! update would defeat the bounded fixed-hydro update this alternation
      ! is built on.  Two endings are failures: no admissible advance at
      ! all, and a returned composition that is not finite.  A nonzero
      ! physical row still cannot pass the FINAL certification, which is a
      ! statement about the state and not about this pass.
      integer, parameter :: carrier_ending_block_closed   = 0
      integer, parameter :: carrier_ending_partial_update = 1
      integer, parameter :: carrier_ending_no_advance     = 2
      integer, parameter :: carrier_ending_not_finite     = 3
      integer, parameter :: carrier_ending_nothing_to_do  = 4
      integer :: carrier_ending
      character(len=76) :: carrier_ending_text
      ! WHICH ROUTE THIS PASS TAKES. carrier_in_newton at entry; set true
      ! at the handover of "Coupled carrier solve: On stall", where the
      ! remaining passes solve the wind and the transported balances as one
      ! block instead of alternating them.
      logical :: block_now, handed_over
      ! Consecutive passes whose carrier relaxation ended on the composition
      ! movement bound. The handover asks for three of them, the same number
      ! outer_no_fall_max asks of the joint progress rule, because the two
      ! statements are the same stall seen from the two halves.
      integer :: n_bound_endings, n_no_fall_at_handover
      ! THE SIDE OF THE BASE CONTACT HELD THROUGH EACH STEADY SOLVE
      ! (base_boundary, hold_base_contact_direction_from_entry): whether a
      ! side was held, which (.true. = the interior owns the level), what
      ! the rule reads on the returned state, and the counts of the solve.
      logical :: held_side_on, held_side_reverse, rule_side_reverse
      logical :: held_given_reverse, held_side_given
      integer :: held_side_evals, held_side_other, contact_solves
      ! THE ENTRY STATE OF THE COUPLED BLOCK. One immutable record, written
      ! by the last pass in which a relaxation actually ran and read at the
      ! transition; the pass that declares the stall runs no relaxation, so
      ! the live outcome token of that pass says nothing about the bound and
      ! the transition is taken on this record instead (module
      ! coupled_block_handover).
      type(coupled_entry_snapshot)     :: entry_snapshot
      type(alternation_stall_evidence) :: stall_evidence
      integer :: entry_state, entry_why, entry_generation
      logical :: entry_written, entry_restored, carrier_relaxation_ran
      ! The two balances RE-EVALUATED on the entry state at the transition,
      ! on the snapshot's own arrays, so that a recorded number cannot
      ! authorize a state that is no longer the one the stall was declared
      ! on.
      real*8  :: cres_entry, eres_entry, cgap_entry, egap_entry
      logical :: cres_entry_ok, eres_entry_ok
      integer :: cres_entry_j, cres_entry_ic
      integer :: eres_entry_j, eres_entry_ielem
      real*8  :: eres_entry_abs, eres_entry_scale
      ! The elemental transport residual of the returned composition, before
      ! it is judged admissible.
      real*8  :: etr_norm
      logical :: etr_ok
      ! THE EXTRAPOLATION OF THE COMPOSITION ("Composition extrapolation:
      ! secant" or "anderson <m>"; the methods, their conditions and the
      ! meaning of each bound are stated at composition_extrapolated_by_secant
      ! and composition_mixed_by_anderson). With the key at its default
      ! none, none of these is set or read, except
      ! extrapolation_failed_solve, which every call sets false at its entry.
      ! The pairs of the last passes whose composition half was a clean
      ! evaluation of the alternation's map G, newest first (index 1 =
      ! the last pass): the relaxed composition g_{k-i} and its change
      ! r_{k-i} = g_{k-i} - x_{k-i} over the composition half, as species
      ! fractions (physical cells) and as the element mass fractions of the
      ! inner product; how many are stored (pairs_held, at most
      ! history_depth: 1 for the secant, m for the Anderson mixing); the
      ! omega and movement bound they were taken at (one for all: a change
      ! of either drops them all); whether this pass is a clean evaluation.
      real*8, allocatable :: f_sp_relaxed_stored(:,:,:)
      real*8, allocatable :: f_sp_change_stored(:,:,:)
      real*8, allocatable :: y_elem_relaxed_stored(:,:,:)
      real*8, allocatable :: y_elem_change_stored(:,:,:)
      real*8  :: omega_of_pair_last, trust_of_pair_last
      integer :: pairs_held, history_depth
      logical :: pair_now_clean
      ! The particle count n_tot + n_e of every cell at the entry of the
      ! carrier relaxation (the reference of the carrier operator's own
      ! movement bound and of update_count_move), the same count at the
      ! entry of the composition update (x_k, the reference the
      ! extrapolated state is bounded against), and the extrapolated
      ! composition of the physical cells.
      real*8, allocatable :: count_carrier_entry(:), count_update_entry(:)
      real*8, allocatable :: f_sp_extrapolated(:,:)
      ! Whether the key asks for an extrapolation at all; whether the
      ! composition handed to the next solve is an extrapolated one;
      ! whether the solve of this pass failed on such a composition;
      ! the cap on the extrapolation step, as a factor on the plain step
      ! (halved at each such failure; below 2 the extrapolation is off for
      ! the rest of this call); the joint distance (worst gated row of all
      ! rows) at the pass that took the step.
      logical :: extrapolation_on
      logical :: extrapolation_step_taken, extrapolation_off
      logical :: extrapolation_closed, extrapolation_failed_solve
      real*8, parameter :: extrapolation_factor_cap_start = 20.0d0
      real*8  :: extrapolation_factor_cap, joint_dist_at_step
      ! What the extrapolation of a pass measured and did, for its log
      ! lines: common to both methods, then the secant's, then the
      ! Anderson mixing's (columns used, condition number and fit residual
      ! of the least-squares problem, coefficients gamma and the weights
      ! w_0..w_p of the relaxed compositions g_k..g_{k-p} and their
      ! absolute sum).
      real*8  :: extrapolation_decrease, extrapolation_step_ratio
      real*8  :: extrapolation_displacement, extrapolation_kappa
      real*8  :: extrapolation_count_move_max
      logical :: extrapolation_measured, extrapolation_applied
      character(len=120) :: extrapolation_verdict, extrapolation_limit
      character(len=120) :: extrapolation_history_text
      character(len=120) :: extrapolation_closure_text
      real*8  :: secant_gamma, secant_lambda, secant_alignment
      real*8  :: secant_entry_gap
      logical :: secant_ratio_defined, secant_last_was_step
      integer :: anderson_columns, anderson_pairs_offered
      real*8  :: anderson_condition, anderson_fit_residual
      real*8  :: anderson_weight_sum
      real*8  :: anderson_gamma(3), anderson_weights(0:3)

      ! THE CAP NAMED FOR A MEASUREMENT IS THE RUN'S, NOT EACH SOLVE'S (see
      ! jfnk_run_cap_named at the declarations). Read once, at the first
      ! entry; after the first solve under a named cap the run does not
      ! enter the solver again, and says so where it would have.
      if (n_stationary_solves_run .eq. 0) then
         ! EXHALE_JFNK_MAXIT: Overrides the stationary JFNK iteration cap when set. Unset uses the caller
         ! cap; can change returned state.
         call get_environment_variable('EXHALE_JFNK_MAXIT', jfnk_cap_env)
         jfnk_run_cap_named = (len_trim(jfnk_cap_env) .gt. 0)
      endif
      if (jfnk_run_cap_named .and. n_stationary_solves_run .ge. 1) then
         write(*,'(A,A,A)') ' (EXHALE_main) EXHALE_JFNK_MAXIT = ',        &
              trim(jfnk_cap_env), ' caps the stationary solving of this'// &
              ' RUN, and the run has taken its solve: this entry is not'
         write(*,'(A)') '   taken, so the measurement is of one solve'//   &
              ' from one state.'
         jfnk_info = 1
         return
      endif
      n_stationary_solves_run = n_stationary_solves_run + 1
      if (allocated(u_call_entry)) deallocate(u_call_entry, f_sp_call_entry)
      allocate(u_call_entry(3,1-Ng:N+Ng), f_sp_call_entry(1-Ng:N+Ng,n_species))
      u_call_entry    = u
      f_sp_call_entry = f_sp
      call save_carrier_module_state(cms_call_entry)
      update_entry_this_pass = .false.

      comp_omega      = 0.5d0
      ! Diagnostic override (EXHALE_DIFF_OMEGA=<val>): pins the starting
      ! under-relaxation factor, so the undamped loop (1.0) can be compared
      ! against the damped one without a rebuild.
      call get_environment_variable('EXHALE_DIFF_OMEGA', diag_env)
      if (len_trim(diag_env) .gt. 0) read(diag_env,*) comp_omega
      comp_omega_start = comp_omega
      comp_residual                    = 0.0d0
      element_map_distance          = 0.0d0
      element_residual_returned     = 0.0d0
      element_displacement_pass     = 0.0d0
      carrier_residual_returned     = 0.0d0
      carrier_displacement_pass     = 0.0d0
      composition_displacement_pass = 0.0d0
      element_res_abs               = 0.0d0
      element_scale_abs             = 0.0d0
      carrier_res_abs               = 0.0d0
      carrier_scale_abs             = 0.0d0
      element_res_j                 = 0
      element_res_ielem             = 0
      carrier_measure_available     = .false.
      element_measure_available     = .false.
      comp_measure_available        = .false.
      carrier_measure_state = 'not measured on this pass'
      element_measure_state = 'not measured on this pass'
      carrier_ending        = carrier_ending_nothing_to_do
      carrier_ending_text   = 'no carrier relaxation was run on this pass'
      progress_decided_by   = 'not asked on this pass'

      ! No wind verdict stands for an all-cell one until this iteration
      ! spends its pass cap and admits it (below the pass loop).
      call certification_admit_wind_verdict(.false.)
      outer_ended_at_pass_cap = .false.
      ! EXHALE_CARRIER_TRUST: Overrides the carrier trust bound when set. Unset retains the initialized
      ! bound; can change accepted carrier updates.
      call get_environment_variable('EXHALE_CARRIER_TRUST', diag_env)
      if (len_trim(diag_env) .gt. 0) read(diag_env,*) carrier_trust
      ! EXHALE_STAGE_EXPORT: Set to 1 to write stage populations. Unset omits the export; diagnostic
      ! output only.
      call get_environment_variable('EXHALE_STAGE_EXPORT', diag_env)
      stage_export_on = (trim(diag_env) .eq. '1')
      ! The bound one pass may move the carriers by is shortened by the
      ! progress control below; the run's own setting is left where a later
      ! entry can read it.
      trust_pass = carrier_trust
      carrier_trust_held = .false.
      carrier_trust_hold = 0.0d0
      ! EXHALE_CARRIER_TRUST_HOLD: Overrides the held carrier trust bound when set. Unset retains the
      ! initialized bound; can change outer updates.
      call get_environment_variable('EXHALE_CARRIER_TRUST_HOLD', diag_env)
      if (len_trim(diag_env) .gt. 0) then
         read(diag_env,*) carrier_trust_hold
         if (carrier_trust_hold .gt. 0.0d0) then
            carrier_trust_held = .true.
            trust_pass = carrier_trust_hold
            write(*,'(A,ES9.2,A)') ' (EXHALE_main) the carrier movement'// &
                 ' bound is HELD at', trust_pass,                          &
                 ' for every pass (EXHALE_CARRIER_TRUST_HOLD)'
         endif
      endif
      ! Transport steps the previous pass's carrier relaxation kept. The
      ! shortening of the movement bound below reads it, so it must exist
      ! before the first pass, where no relaxation has run.
      carrier_steps_last = 0
      ! The first pass's solve consumed no update: no relaxation ending,
      ! no element update, and no earlier solve to compare its flag with.
      carrier_outcome       = carrier_relax_nothing_to_advance
      element_update_ran    = .false.
      hydro_info_prev       = 0
      if (allocated(update_count_move)) deallocate(update_count_move)
      allocate(update_count_move(1:N))
      update_count_move     = 0.0d0
      update_count_move_max = 0.0d0
      prog_cell             = 0

      block_now       = carrier_in_newton
      handed_over     = .false.
      n_bound_endings = 0
      n_no_fall_at_handover = 0
      carrier_relaxation_ran = .false.
      entry_state = alternation_running
      entry_why   = 0
      species_alternated = he_diffusion .or.                              &
                           (transported_rows_exist() .and. .not. block_now)
      pass_cap      = merge(jfnk_max_iter, 1, species_alternated)
      outer_ending  = outer_running
      hydro_info    = 0
      wind_conv_held = .false.;  wind_restored = .false.
      pass_wind_conv = 0;        prog_worst_wind_conv = huge(1.0d0)
      if (allocated(u_wind_conv)) deallocate(u_wind_conv)
      if (allocated(f_sp_wind_conv)) deallocate(f_sp_wind_conv)
      allocate(u_wind_conv(3,1-Ng:N+Ng), f_sp_wind_conv(1-Ng:N+Ng,n_species))
      n_no_fall     = 0
      sp_worst      = -1.0d0
      sp_worst_prev = huge(1.0d0)
      prog_worst_prev = huge(1.0d0)
      prog_worst    = huge(1.0d0)
      sp_meas       = 0.0d0
      sp_tol        = 0.0d0
      sp_cell       = 0
      sp_name       = 'no applicable species transport row'
      ref_cell      = 0
      ref_name      = 'none'
      ref_meas      = 0.0d0
      ref_tol       = 0.0d0
      n_unjudged    = 0
      unjudged_name = 'none'
      unjudged_why  = ''
      row_mass      = 0.0d0
      row_mom       = 0.0d0
      row_ene       = 0.0d0
      comp_residual_last   = huge(1.0d0)
      comp_residual_before = huge(1.0d0)
      n_comp_updates    = 0
      ! THE EXTRAPOLATION STARTS EVERY CALL WITHOUT HISTORY: a call (and a
      ! restart, which is a new call) hands on a plain composition at its
      ! first pass, and a history needs two map evaluations (pairs) before
      ! a step can be taken, so the earliest extrapolated composition is the
      ! one the second pass hands on. extrapolation_failed_solve is set
      ! here whatever the key, because the progress control reads it.
      extrapolation_failed_solve = .false.
      extrapolation_on = composition_extrapolation_secant .or.             &
                         composition_anderson_depth .gt. 0
      if (extrapolation_on) then
         if (composition_extrapolation_secant) then
            history_depth = 1
         else
            history_depth = composition_anderson_depth
         endif
         if (allocated(f_sp_relaxed_stored))                              &
            deallocate(f_sp_relaxed_stored, f_sp_change_stored,           &
                       y_elem_relaxed_stored, y_elem_change_stored,       &
                       count_carrier_entry, count_update_entry,           &
                       f_sp_extrapolated)
         allocate(f_sp_relaxed_stored(1:N,n_species,history_depth),       &
                  f_sp_change_stored(1:N,n_species,history_depth),        &
                  y_elem_relaxed_stored(1:N,1+n_melem,history_depth),     &
                  y_elem_change_stored(1:N,1+n_melem,history_depth),      &
                  count_carrier_entry(1:N), count_update_entry(1:N),      &
                  f_sp_extrapolated(1:N,n_species))
         f_sp_relaxed_stored   = 0.0d0
         f_sp_change_stored    = 0.0d0
         y_elem_relaxed_stored = 0.0d0
         y_elem_change_stored  = 0.0d0
         count_carrier_entry   = 0.0d0
         count_update_entry    = 0.0d0
         f_sp_extrapolated     = 0.0d0
         omega_of_pair_last    = 0.0d0
         trust_of_pair_last    = 0.0d0
         pairs_held            = 0
         pair_now_clean        = .false.
         extrapolation_step_taken = .false.
         extrapolation_off        = .false.
         extrapolation_factor_cap = extrapolation_factor_cap_start
         joint_dist_at_step       = huge(1.0d0)
      endif

      ! NO CARRIER RELAXATION BEFORE PASS 1 ON AN OPEN BASE FACE. One
      ! taken there (change 4 (b), update log stage 3 sections 126 and
      ! 127.5) never acts. With the seed of change 4 (a) in its first form
      ! (the base cells take the ghost hydrogen partition; the seed is now a
      ! geometric blend from it, step (2b) of stationary_state_of_the_loaded_restart)
      ! all the hydrogen of the seeded cells is in H2, and a carrier relaxation at
      ! FROZEN element densities then asks for up to 1.31 times a cell's
      ! hydrogen (MEASURED, route B k00), so the element limiter clips
      ! every trial and every entry relaxation is refused; route B
      ! converged 49 solves in a row with (a) alone and no relaxation
      ! before pass 1.

      adaptive_weight = relax_when_oscillating .and. composition_relaxation < 1.d0
      last_composition_pass = -1
      hold_passes = 0
      trigger_species = 'none'
      trigger_amplitude = 0.d0
      do it_diff = 1, pass_cap
         damp_pass = composition_relaxation < 1.d0 .and. .not. adaptive_weight
         if (adaptive_weight) relaxation_closed = .false.
         relaxation_reason = 'no eligible composition update'
         reversal_score = 0.d0
         t_pass0 = omp_get_wtime()
         update_entry_this_pass = .false.
         hydro_seconds   = 0.0d0
         element_seconds = 0.0d0
         carrier_seconds = 0.0d0
         closure_in_hydro = boundary_closure_work()
         call boundary_closure_work_reset()
         call carrier_work_reset()
         if (stage_export_on) then
            call write_stage_state(it_diff, 'hydro_entry', .false.)
            call write_stationary_stage_restart(it_diff, 'hydro_entry')
            write(stage_label,'(A,I0,A)') 'pass ', it_diff,               &
                 ' hydro_entry: the first assembly of the hydrodynamic'// &
                 ' solve of this pass'
            call conservation_budget_request_next(stage_label)
         endif
         ! THE SIDE OF THE BASE CONTACT IS HELD THROUGH THE SOLVE, and the
         ! root is accepted only on the side its own rule selects (the block
         ! "THE DIRECTION OF THE CONTACT, HELD THROUGH ONE STEADY SOLVE" in
         ! base_boundary.f90 gives the reason and the measurement). The first
         ! solve holds the side of its entry state; where it converges on a
         ! state whose rule reads the other side, one more solve from that
         ! state holds the rule's side. A solve that did not converge is not
         ! repeated: its returned state is an iterate, and the next pass
         ! enters from it.
         ! THE FIRST WIND IS SOLVED AGAIN ONCE BEFORE THE ALTERNATION
         ! GIVES UP ON IT. Where no solve of this alternation has converged
         ! there is no wind to restore, but no composition update has been
         ! taken either, so the iterate the solve returned is a state of the
         ! SAME equations and continuing the solve from it relabels nothing.
         ! One further solve is made from it; if that also fails the
         ! alternation ends (outer_no_converged_wind). MEASURED: the He/H 0.65
         ! open-face k00 entry, whose first solve stopped at info = 2 with
         ! the mass row of cell 1 at 7.24e-9 against its tolerance 6.8e-9.
         first_wind_solves = 0
         refresh_refused   = .false.
         refresh_invalid_imposed = .false.
         if (.not. wind_conv_held) then
            if (.not. allocated(u_pass_entry))                            &
               allocate(u_pass_entry(3,1-Ng:N+Ng),                        &
                        f_sp_pass_entry(1-Ng:N+Ng,n_species))
            u_pass_entry    = u
            f_sp_pass_entry = f_sp
            call save_carrier_module_state(cms_pass_entry)
         endif
         first_wind: do
         first_wind_solves = first_wind_solves + 1
         contact_solves  = 0
         held_side_given = .false.
         held_given_reverse = .false.
         do
            contact_solves = contact_solves + 1
            if (held_side_given) then
               call hold_base_contact_direction(held_given_reverse)
            else
               call hold_base_contact_direction_from_entry()
            endif
            if (use_jfnk) then
               ! THE COUPLED ROUTE (section 139). With the carrier row among
               ! the unknowns the outer loop is not an alternation at all: one
               ! solve returns a wind and a carrier partition that are steady
               ! states of each other, and the loop below runs once.
               ! WHICH BALANCES BECOME ROWS is the registry's own question,
               ! answered from the configuration: the carriers where they are
               ! transported, the elements where they diffuse.  What is asked
               ! here is only whether the transported balances are to be solved
               ! WITH the wind instead of alternated with it, which is one
               ! choice for all of them.
               ! THE I1 MEASUREMENT REGISTERS THE BLOCK AND NOTHING ELSE
               ! DOES. With EXHALE_COUPLED_JAC_ACTION set the run writes the
               ! block's Jacobian action on the state it was entered at and
               ! stops there, so the rows are registered for that measurement
               ! whichever route the input asked for; with the key unset this
               ! is the route's own choice and nothing changes.
               call set_transported_species_rows(block_now .or.              &
                    coupled_block_jacobian_action_requested())
               closure_entry = boundary_closure_work_count()
               t_part0 = omp_get_wtime()
               call solve_steady_jfnk(u, f_sp, resid_max, maxit, dtau0,    &
                                      40, hydro_info)
            else
               closure_entry = boundary_closure_work_count()
               t_part0 = omp_get_wtime()
               call solve_steady_ptc(u, f_sp, resid_max, maxit, dtau0,     &
                                     hydro_info)
            endif
            hydro_seconds = hydro_seconds + (omp_get_wtime() - t_part0)
            closure_pass = boundary_closure_work_count()
            closure_in_hydro%calls = closure_in_hydro%calls               &
                 + (closure_pass%calls - closure_entry%calls)
            closure_in_hydro%iterations = closure_in_hydro%iterations     &
                 + (closure_pass%iterations - closure_entry%iterations)
            closure_in_hydro%full_sweeps = closure_in_hydro%full_sweeps   &
                 + (closure_pass%full_sweeps - closure_entry%full_sweeps)
            closure_in_hydro%ghost_only_sweeps =                          &
                 closure_in_hydro%ghost_only_sweeps                       &
                 + (closure_pass%ghost_only_sweeps                        &
                    - closure_entry%ghost_only_sweeps)
            closure_in_hydro%seconds = closure_in_hydro%seconds           &
                 + (closure_pass%seconds - closure_entry%seconds)
            call release_base_contact_direction(held_side_on,                &
                 held_side_reverse, held_side_evals, held_side_other)
            call set_transported_species_rows(.false.)
            ! The composition the solve handed back sets the caloric mixture
            ! U_to_W reads; the last get_species_densities inside the solve may
            ! have been made at a trial composition, so it is refreshed first.
            rho = u(1,:)
            call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,       &
                                       nheiii,nheiTR,nm,ne,n_tot)
            call U_to_W(u,W)
            rho = W(1,:);  v = W(2,:);  p = W(3,:);  E = u(3,:)
            call comp_T_from_p(p,n_tot,ne,T)
            if (use_excited_H) call excited_H_update(T,rho,f_sp,v,exc_rel)
            call ioniz_eq(T,rho,f_sp,heat,cool,eta,last_sweep,           &
                          transported_state_is_trial=.true.)
            if (last_sweep%n_invalid_imposed .gt. 0) then
               call report_invalid_transported_partition('the refresh'// &
                    ' of the state the stationary solve returned',last_sweep)
               refresh_refused = .true.
               refresh_invalid_imposed = .true.
               exit
            endif
            ! THE RETURNED STATE IS NOT A STATE where the refresh refused
            ! its projection or imposed input. The refusal leaves both loops
            ! (refresh_refused): the contact is not re-solved from it, the
            ! first wind is not solved again from it, and the state handed
            ! on is not it (returned_state_disposition, below).
            if (last_sweep%n_projection_refused .gt. 0) then
               call report_refused_mass_projection('the refresh of the'//  &
                    ' state the stationary solve returned', last_sweep)
               refresh_refused = .true.
               exit
            endif
            call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,       &
                                       nheiii,nheiTR,nm,ne,n_tot)
            ! T IS THE TEMPERATURE OF THE COMPOSITION BESIDE IT. Without this
            ! line T is still p/(n_tot + n_e) evaluated at the particle count
            ! BEFORE the sweep above, so the T column of the file written from
            ! here belongs to a composition one sweep behind its own species
            ! columns. Measured on the hot Uranus steady solution: the two
            ! disagree by up to 1.8e-5, by ~1e-7 elsewhere, and nothing but the
            ! T column moves. p is not touched -- it is the conserved state's
            ! own pressure -- so this makes (p, T, f_sp) a consistent triple.
            call comp_T_from_p(p,n_tot,ne,T)
            if (.not. held_side_on) exit
            rule_side_reverse = base_contact_reverses_in_state(W)
            write(*,'(A,A,A,I0,A,I0,A,A,A)') ' (base boundary) the contact'//  &
                 ' was held on the ',                                         &
                 trim(merge('interior side  ', 'reservoir side ',             &
                            held_side_reverse)),                              &
                 ' through the solve (', held_side_evals, ' evaluations; the'// &
                 ' rule read the other side at ', held_side_other,            &
                 '); on the returned state the rule reads the ',              &
                 trim(merge('interior side  ', 'reservoir side ',             &
                            rule_side_reverse)), '.'
            if (rule_side_reverse .eqv. held_side_reverse) exit
            if (hydro_info .ne. 0 .or. contact_solves .ge. 2) then
               ! A root of the held equations that its own rule puts on the
               ! other side is not a root of the equations the model states,
               ! so a converged solve is not reported as one (code audit of
               ! 2026-09-29, F3); every caller reads hydro_info = 2 as a
               ! solve whose state does not meet the gate.
               if (hydro_info .eq. 0) hydro_info = 2
               write(*,'(A,I0,A)') '    the returned state is not a root'// &
                    ' on the side its own rule selects: the solve reports'// &
                    ' info = ', hydro_info, ', and the certification'//     &
                    ' judges the state with the rule.'
               exit
            endif
            write(*,'(A)') '    the root is on the other side of its own'//    &
                 ' rule: solved again from it with the rule''s side held.'
            held_side_given    = .true.
            held_given_reverse = rule_side_reverse
         enddo
         returned_disposition = returned_state_disposition(               &
              refresh_refused .and.                                      &
              last_sweep%n_projection_refused .gt. 0,                  &
              hydro_info, wind_conv_held,                                &
              species_alternated, first_wind_solves,                      &
              refresh_refused .and.                                      &
              last_sweep%n_invalid_imposed .gt. 0)
         if (returned_disposition .ne. returned_state_solved_again)       &
            exit first_wind
         write(*,'(A,I0,A,I0,A)') ' (EXHALE_main) outer pass ', it_diff,  &
              ': the solve failed (info ', hydro_info, ') before any'//   &
              ' wind of this alternation converged; it is solved again'// &
              ' from its own iterate, at the same composition.'
         enddo first_wind
         ! THE OPTIONAL STAGE EXPORT IS A DIAGNOSTIC RECORD OF THE STATE
         ! THE SOLVE RETURNED, AND IT IS UNCERTIFIED.  It is written before
         ! the disposition below is acted on, so it may hold a failed
         ! iterate or a state whose refresh refused projection or input,
         ! i.e. a state this routine then discards.  Its files say so (the
         ! restart pair is written with certified = F and the statement
         ! "(not certified)", write_stationary_stage_restart); a restart
         ! taken from it is a numerical iterate, not a solution.
         if (stage_export_on) then
            call write_stage_state(it_diff, 'hydro_return', .false.)
            call write_stationary_stage_restart(it_diff, 'hydro_return')
         endif
         ! A FAILED SOLVE HANDS ON NOTHING. Its returned state is an
         ! iterate, not a wind, and a composition update taken on it, or a
         ! solve entered from it, inherits whatever it carries (MEASURED, the
         ! open-face LHS 1140 b route B closure: base cells at 2929, 46 and
         ! 1181 K handed on by the failed pass 3, and the solve entered from
         ! them evaluated a trial at -1.4e-5 K; md/osc_diagnosis_20261008.md
         ! sections 2 and 5). The last converged wind and its composition
         ! (u_wind_conv, defined at its declaration) are put back, every
         ! quantity the loop reads is rebuilt from them, and hydro_info keeps
         ! the failure.
         wind_restored = .false.
         if (returned_disposition .eq. returned_state_wind_restored .or.  &
             returned_disposition .eq.                                    &
             returned_state_refused_wind_restored) then
            u    = u_wind_conv
            f_sp = f_sp_wind_conv
            call restore_carrier_module_state(cms_wind_conv)
            gate_rnorm_accepted   = gate_rnorm_wind_conv
            gate_fspread_accepted = gate_fspread_wind_conv
            call sources_and_ghosts_of_the_held_composition
            E = u(3,:)
            wind_restored = .true.
            if (.not. refresh_refused)                                    &
               write(*,'(A,I0,A,I0,A,I0,A)') ' (EXHALE_main) outer pass ', &
                 it_diff, ': the hydrodynamic solve failed (info ',        &
                 hydro_info, '); its iterate is discarded and the wind'//  &
                 ' converged on pass ', pass_wind_conv, ' is restored'//   &
                 ' WITH ITS COMPOSITION. The pass keeps the failure.'
         endif
         ! A SOLVE THAT FAILED ON AN EXTRAPOLATED COMPOSITION failed on
         ! what was new in it, the extrapolation: the restoration above is
         ! the existing one, the history is dropped, the factor cap is
         ! halved (below 2 the extrapolation is off for the rest of this
         ! call), and the progress control below neither halves omega nor
         ! the movement bound for it and counts the switch-off as the
         ! shortening of the update it retries, which is then a plain one.
         if (extrapolation_on) then
            extrapolation_failed_solve = wind_restored .and.              &
                                         extrapolation_step_taken
            if (extrapolation_failed_solve) then
               pairs_held               = 0
               extrapolation_step_taken = .false.
               extrapolation_factor_cap = 0.5d0*extrapolation_factor_cap
               if (extrapolation_factor_cap .lt. 2.0d0)                   &
                  extrapolation_off = .true.
               write(*,'(A,I0,A,F6.2)') ' (composition extrapolation)'//    &
                    ' pass ', it_diff, ': the solve failed on the'//       &
                    ' extrapolated composition; history dropped, factor'// &
                    ' cap', extrapolation_factor_cap
               if (extrapolation_off) write(*,'(A)') '    the factor'//   &
                    ' cap is below 2: the extrapolation is OFF for the'// &
                    ' rest of this call'
            endif
         endif
         ! A REFRESH THAT REFUSED ITS MASS PROJECTION OR INVALID IMPOSED
         ! TRANSPORT PARTITION ENDS THE ITERATION,
         ! whatever the solve's flag and on any pass: the state it returned
         ! is neither handed on nor solved again.  Where no converged wind
         ! is held, the state the solve of this pass was entered with goes
         ! back (on the first pass, the state this routine was called with),
         ! so the caller never receives the refused composition; a held
         ! wind was put back above.  The flag is 1, the code every caller
         ! reads as a solve with no state to accept (a marching hand-off
         ! marches on from the state it handed over).
         if (refresh_refused) then
            if (returned_disposition .eq.                                 &
                returned_state_refused_entry_restored)                    &
               call put_back_a_held_state_and_its_composition(            &
                    u_pass_entry, f_sp_pass_entry, cms_pass_entry)
            jfnk_info = 1
            if (refresh_invalid_imposed) then
               write(*,'(A,I0,A)') ' (EXHALE_main) outer pass ',it_diff, &
                    ': REFUSED -- the returned state has invalid imposed'// &
                    ' transported fractions; the prior state is restored.'
               return
            endif
            if (wind_restored) then
               write(*,'(A,I0,A,I0,A)') ' (EXHALE_main) outer pass ',     &
                    it_diff, ': REFUSED -- the refresh of the state the'//&
                    ' hydrodynamic solve returned refused its mass'//     &
                    ' projection; the wind converged on pass ',           &
                    pass_wind_conv, ' is handed back with its'//          &
                    ' composition, NOT accepted.'
            else
               write(*,'(A,I0,A)') ' (EXHALE_main) outer pass ', it_diff, &
                    ': REFUSED -- the refresh of the state the'//         &
                    ' hydrodynamic solve returned refused its mass'//     &
                    ' projection and no converged wind is held; the'//    &
                    ' state the solve was entered with is handed back,'// &
                    ' NOT accepted.'
            endif
            return
         endif
         ! A1: the state this pass would hand on as accepted, against the
         ! reservoirs the run resolved.
         call element_census_reservoir('steady outer pass (accepted '//   &
              'state)', rho, f_sp)
         ! WITH NOTHING ALTERNATED there is one solve and the flag is its
         ! own: the transported balances, where the run has any, were rows
         ! of that solve.
         if (.not. species_alternated) then
            jfnk_info = hydro_info
            return
         endif

         ! ---- THE JOINT TEST, ON THE STATE THIS PASS WOULD HAND BACK ----
         ! The residual is assembled here, so that every row measured below
         ! -- and the face mass flux the elemental and carrier balances ride
         ! on, which store_row_terms leaves behind for them -- belongs to
         ! the refreshed state and not to the last state the solver happened
         ! to evaluate inside its iteration.
         ! ONE COMPOSITION, ONE BOUNDARY, ONE RESIDUAL: the boundary
         ! derived from the composition the sweep above returned, which is
         ! the composition this residual and every row measured on it are
         ! taken at. The statement is at the evaluate route's assembly
         ! (stationary_state_of_the_loaded_restart). The temperature, the
         ! sources and the lower ghost are rebuilt from the state itself
         ! first (sources_and_ghosts_of_the_held_composition), so that the
         ! state this test accepts is certified as its reload will be.
         call sources_and_ghosts_of_the_held_composition
         call Apply_BC(u)
         rho = u(1,:)
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,          &
                                    nheiii,nheiTR,nm,ne,n_tot)
         ! The last converged wind and its composition, as the joint test
         ! sees them (the definition is at the declaration of u_wind_conv).
         if (hydro_info .eq. 0) then
            u_wind_conv    = u
            f_sp_wind_conv = f_sp
            call save_carrier_module_state(cms_wind_conv)
            wind_conv_held = .true.
            pass_wind_conv = it_diff
            gate_rnorm_wind_conv   = gate_rnorm_accepted
            gate_fspread_wind_conv = gate_fspread_accepted
         endif
         call report_base_face_state_consistency(                         &
              'steady_wind_joint_test_at_assemble_residual', u)
         if (stage_export_on) then
            write(stage_label,'(A,I0,A)') 'pass ', it_diff,               &
                 ' certification: the joint test of this pass'
            call conservation_budget_request_next(stage_label)
         endif
         call assemble_residual(u, n_tot + ne, f_sp, heat, cool, Rres)
         call certification_evaluate(cert_context_stationary, u, Rres,     &
                  f_sp, resid_th,                                         &
                  n_cells_without_chemical_root(last_sweep%acc_n),        &
                  .true., cert_now)
         if (stage_export_on) then
            call write_stage_state(it_diff, 'certification', .true.)
            call write_stationary_stage_restart(it_diff, 'certification')
         endif
         pass_certified = cert_now%certified
         ! The worst GATED species row of this state is the measure the
         ! joint acceptance waits on, ranked by distance from its own
         ! tolerance because the elemental and the carrier rows carry
         ! tolerances of their own. The worst REFUSING entry of the whole
         ! inventory is read in the same pass over it, so that a refusal
         ! names an equation and a cell and not a count.
         rows_finite = .true.
         sp_worst = -1.0d0;  sp_meas = 0.0d0;  sp_tol = 0.0d0
         sp_cell  = 0
         sp_name  = 'no applicable species transport row'
         ref_worst = -1.0d0;  ref_meas = 0.0d0;  ref_tol = 0.0d0
         ref_cell  = 0
         ref_name  = 'none'
         n_unjudged = 0
         unjudged_name = 'none';  unjudged_why = ''
         prog_worst = 0.0d0
         prog_cell  = 0
         hydro_worst_dist = 0.0d0
         do icert = 1, cert_now%n
            if (cert_now%e(icert)%status .eq. cert_unavailable .or.       &
                row_unavailable_in_selected_region(cert_now%e(icert))) then
               n_unjudged = n_unjudged + 1
               prog_worst = huge(1.0d0)
               prog_cell  = 0
               if (n_unjudged .eq. 1) then
                  unjudged_name = cert_now%e(icert)%name
                  unjudged_why  = cert_now%e(icert)%reason
               endif
               cycle
            endif
            if (cert_now%e(icert)%status .ne. cert_evaluated) cycle
            if (.not. cert_now%e(icert)%finite) then
               rows_finite = .false.
               prog_worst  = huge(1.0d0)
               prog_cell   = 0
            endif
            if (cert_now%e(icert)%regime_gated) then
               row_here  = cert_now%e(icert)%row_max_gate
               cell_here = cert_now%e(icert)%jworst_gate
            else
               row_here  = cert_now%e(icert)%row_max
               cell_here = cert_now%e(icert)%jworst
            endif
            if (cert_now%e(icert)%tol .le. 0.0d0) cycle
            ! The distance of this entry from its own tolerance, at the
            ! cell that binds it: where the tolerance is a function of the
            ! cell (jbind > 0) the verdict was taken cell by cell and its
            ! measure, tolerance and cell are the binding ones.
            if (cert_now%e(icert)%jbind .gt. 0) then
               dist_here = cert_now%e(icert)%dist_bind
               row_here  = cert_now%e(icert)%row_at_bind
               cell_here = cert_now%e(icert)%jbind
            else
               dist_here = row_here/cert_now%e(icert)%tol
            endif
            if (dist_here .gt. prog_worst) prog_cell = cell_here
            prog_worst = max(prog_worst, dist_here)
            ! The largest distance a HYDRODYNAMIC row of this state stands
            ! at, in the same units as prog_worst, so the progress control
            ! below can ask which half of the alternation carries the
            ! state's distance from certification.
            ! The test is on the PREFIX, by index, not on a fixed slice:
            ! `name(1:14) .eq. 'hydrodynamic '` compared fourteen characters
            ! against a thirteen-character literal, which Fortran pads with a
            ! blank, so it asked for 'hydrodynamic  ' and could never match
            ! 'hydrodynamic mass row' or its two companions. hydro_worst_dist
            ! was identically zero and the progress control below could not
            ! see that the hydrodynamic half carried the state's distance
            ! (defect 10.7 of PLAN_20260920_rev9, MEASURED on the two scalar
            ! x0.01 cases over twelve passes).
            if (index(cert_now%e(icert)%name, 'hydrodynamic ') .eq. 1)     &
               hydro_worst_dist = max(hydro_worst_dist, dist_here)
            ! Transport rows can apply to the whole column. Their identity,
            ! rather than a radius restriction, selects the species summary.
            if ((index(cert_now%e(icert)%name,'carrier balance ').eq.1.or.&
                 index(cert_now%e(icert)%name,'elemental transport ').eq.1).and.&
                dist_here .gt. sp_worst) then
               sp_worst = dist_here
               sp_meas  = row_here
               sp_tol   = cert_now%e(icert)%tol
               sp_cell  = cell_here
               sp_name  = cert_now%e(icert)%name
            endif
            if (.not. cert_now%e(icert)%within_tol .and.                  &
                dist_here .gt. ref_worst) then
               ref_worst = dist_here
               ref_meas  = row_here
               ref_tol   = row_here/max(dist_here, 1.0d-300)
               ref_cell  = cell_here
               ref_name  = cert_now%e(icert)%name
            endif
         enddo
         icert = certification_entry_index(cert_now,                      &
                                           'hydrodynamic mass row')
         if (icert .gt. 0) row_mass = cert_now%e(icert)%row_max
         icert = certification_entry_index(cert_now,                      &
                                           'hydrodynamic momentum row')
         if (icert .gt. 0) row_mom = cert_now%e(icert)%row_max
         icert = certification_entry_index(cert_now,                      &
                                           'hydrodynamic energy row')
         if (icert .gt. 0) row_ene = cert_now%e(icert)%row_max
         if (pass_certified) then
            outer_ending = outer_certified
         else if (.not. rows_finite) then
            outer_ending = outer_state_not_finite
         else if (hydro_info .ne. 0 .and. .not. wind_conv_held) then
            outer_ending = outer_no_converged_wind
         endif
         ! A STATE THAT IS NOT FINITE IS NEVER CARRIED FURTHER: nothing
         ! more is evaluated on it, a valid state is put back and the
         ! iteration ends refused (nonfinite_state_restore).
         if (outer_ending .eq. outer_state_not_finite) then
            call put_back_a_valid_state_after_a_state_not_finite(        &
                 'a row of the refreshed state', it_diff,                  &
                 update_entry_this_pass,                                   &
                 u_update_entry, f_sp_update_entry, cms_update_entry,      &
                 wind_conv_held, pass_wind_conv, u_wind_conv,              &
                 f_sp_wind_conv, cms_wind_conv, u_call_entry,              &
                 f_sp_call_entry, cms_call_entry)
            jfnk_info = 1
            return
         endif
         if (hydro_info .eq. 0) prog_worst_wind_conv = prog_worst
         if (wind_restored) write(*,'(A,ES12.5,A,I0,A,ES12.5)')            &
              '    the restored state stands at the joint distance',      &
              prog_worst, '; pass ', pass_wind_conv, ' recorded',         &
              prog_worst_wind_conv

         ! ---- THE PROGRESS CONTROL, AHEAD OF ANY UPDATE OF THIS PASS ----
         ! The joint measure is what the passes are spent on, and the
         ! hydrodynamic solve of this pass is what consumed the last
         ! update, so those two are what the step lengths are chosen by.
         ! omega damps the element relaxation and trust_pass bounds the
         ! carrier pass. On a pass judged without progress both are
         ! shortened together, because which of the two failed to move the
         ! measure is not a question this loop can answer; what each one
         ! does after the solve that consumed it is stated at the rules
         ! below. It is decided
         ! here, before the update, so that the pass which ends the
         ! iteration takes no update and hands back the state its own
         ! certification above was evaluated on (the invariant in the
         ! header); the ending itself is announced with the others, below
         ! the summary line of the pass.
         !
         ! prog_worst is the whole state's distance from certification;
         ! comp_residual_last is the composition's transport residual at
         ! fixed wind. The earlier endpoint-map distance is a different
         ! diagnostic (EXHALE_ELEMENT_DRIFT_IS_MAP_DISTANCE=1).
         ! Count progress when the joint distance falls, or when a
         ! nonhydrodynamic row dominates and composition distance falls.
         ! Before two updates there is no contraction measurement. End at
         ! outer_no_fall_max consecutive passes without either progress.
         ! Decide before updating, so an ending returns its certified state.
         ! See ../EXHALE_v1.00/md/Update_EXHALE_stage2.md section 11 (L14).
         !
         ! A PASS THROTTLED BY THE MOVEMENT BOUND IS NOT JUDGED BY THOSE
         ! TWO MEASURES, because neither can move on it. When the carrier
         ! relaxation that the solve of this pass consumed ended on the
         ! movement bound, the composition moved exactly as far as the bound
         ! let it, and both measures are RELATIVE: each row residual over
         ! that row's own terms. Where the whole outer wind is away from the
         ! fixed point of the carriers by a similar fraction, the residual
         ! and its scale fall together and the ratio stays where it was.
         ! MEASURED on LHS 1140 b, molecular He/H = 1.8 with transported
         ! ionization stages (.P1/s2_continuation/iontr_HeH1.8{,_c2}): every
         ! relaxation ended on the bound, n_e at cell 380 fell by a constant
         ! 1.5 percent a pass, the He++ residual at cell 416 fell by 32
         ! percent and its row terms by 31 percent over the continuation,
         ! and the gated measure stood at 2.17e-2 to 2.20e-2; the control
         ! read that as stagnation, halved the bound to its floor and ended
         ! the loop. Held at 0.5, the same state certified in 14 passes
         ! (.P1/iontr_diag/E2_unthrottled_7db5). What moves on such a pass
         ! is the state itself, by the full bound, so the pass is read by
         ! that: it is neither counted toward the ending nor taken as a fall
         ! of the measure, and the bound is lengthened (below) as long as it
         ! can still grow. At its largest value, or with the bound held, or
         ! when the solve that consumed the update failed, or when the joint
         ! distance rose by more than throttled_flat_band at a cell the
         ! update moved (the step then made the state worse, which a
         ! throttle does not), the pass is judged by the two measures as
         ! any other.
         !
         ! THE STEP LENGTHS OF THE COMPOSITION HALF ANSWER TO THE SOLVE
         ! THAT CONSUMES THE UPDATE. The movement bound doubles, up to
         ! carrier_trust_max, after a converged solve (info = 0) that
         ! consumed an update the bound had limited, unless the joint
         ! distance rose past throttled_flat_band at a cell the update
         ! moved at the scale of its step (rise_at_moved_cell), when it is
         ! halved; it is
         ! halved after the first failed solve following a converged one,
         ! when the update it consumed ended on the bound. The failure does
         ! not lower the largest value the bound may grow back to: the size
         ! of the update does not predict whether the solve fails (MEASURED
         ! on the LHS 1140 b He/H = 1.8 transported-stage state with the
         ! interdiffusion enthalpy flux off, .P1/progress_control: after an
         ! update limited to 1e-2 the solve of pass 2 failed, and held at
         ! 0.5 the same state converged every solve, a1 and a1h). Since a
         ! failed solve puts the last converged wind and its composition
         ! back (wind_restored), EVERY failed solve after the first
         ! converged one started from an update of a solved wind, so the
         ! update is what failed it: the step lengths of that update are
         ! shortened, the carrier bound whether or not the update ended on
         ! it, and where neither can be shortened the alternation ends
         ! (outer_failed_update_unshortenable), because the next pass would
         ! take the same update from the same wind. A solve that fails
         ! before any has converged consumed no update of a solved wind and
         ! ends the alternation (outer_no_converged_wind; MEASURED: on the
         ! atomic He/H = 9.7 rungs at 0.06 and 0.0624 of the GJ 1132
         ! spectrum the solve of the very first pass, which consumed no
         ! update, already ended info = 2).
         ! omega shortens on the same attributable failure, and on a pass
         ! judged without progress whose wind was solved (the element update
         ! moved on a solved wind and did not help); it recovers by doubling,
         ! up to the value the run started at, after a converged solve on a
         ! pass not judged without progress. The start is its upper limit
         ! because it is the damping the alternation needs against its own
         ! limit cycle (relax_element_composition).
         ! A pass that reaches the progress control below replaces this;
         ! a pass that ends the iteration before it never asks.
         progress_decided_by = 'not asked: this pass did not reach the'// &
              ' progress control'
         if (outer_ending .eq. outer_running) then
            ! WHAT THE SOLVE OF THIS PASS CONSUMED: the carrier relaxation
            ! and the element relaxation of the previous pass (none on the
            ! first), and whether it failed after a converged solve.
            update_on_bound = carrier_relaxation_ran .and.                 &
                 (carrier_outcome .eq. carrier_relax_movement_bound) .and. &
                 transported_rows_exist() .and. .not. block_now
            hydro_failure_after_solved = wind_restored
            ! The step lengths before this control, so that whether the
            ! failure shortened one of them can be read afterwards.
            trust_entry_of_control = trust_pass
            omega_entry_of_control = comp_omega
            ! A RISE IS HARM OF THE STEP ONLY WHERE THE STEP MOVED THE GAS.
            ! The update the bound limited is a composition move at the
            ! cells the bound held back; the wind solve that consumed it
            ! responds everywhere, and at a cell whose own composition the
            ! update hardly moved a row then reads the frozen-composition
            ! response of that cell to a wind changed elsewhere.  Where that
            ! row is a near-cancelling fast balance (high Damkohler number)
            ! the response is amplified by the ratio of the gross rates to
            ! the transport term, and the next relaxation, which is not
            ! bound-limited at that cell, removes it.  Such a rise measures
            ! the size of the step, not harm done by it; halving the bound
            ! on it and doubling it on the fall that follows is a limit
            ! cycle of this control that keeps the bound-limited cells from
            ! ever reaching their fixed point.  MEASURED on LHS 1140 b,
            ! molecular photochemical He/H 2.09 with conduction, ionization
            ! transport switched on (.P2/ew_fit/phase3/iontrans_diag): every
            ! relaxation ended on the bound at 5.7-13.8 R_p, the joint
            ! distance sat on the H2 row at 1.20-1.33 R_p, the bound
            ! alternated 1e-2 ... 4e-2 for twelve passes and the run was
            ! refused, while the same equations with the bound held at 0.32
            ! certified in 24 passes.  At each of the five halvings the
            ! update had moved the particle count of the joint-distance cell
            ! by 0.002 to 0.17 of its largest move in the column.  So a rise
            ! counts as harm only where the cell that carries the joint
            ! distance is one the update moved at the scale of the step: by
            ! at least half its largest relative move of n_tot + n_e (the
            ! quantity the bound is written on).  Where no entry names a
            ! cell, or no move was recorded, the rise counts as before.
            rise_at_moved_cell = .true.
            if (prog_cell .ge. 1 .and. prog_cell .le. N .and.              &
                update_count_move_max .gt. 0.0d0)                          &
               rise_at_moved_cell = update_count_move(prog_cell) .ge.      &
                                    0.5d0*update_count_move_max
            bound_step_harmed = update_on_bound .and.                     &
                 (hydro_info .eq. 0) .and. (.not. carrier_trust_held) .and.&
                 (prog_worst/throttled_flat_band .gt. prog_worst_prev)     &
                 .and. rise_at_moved_cell
            if (update_on_bound .and. (hydro_info .eq. 0) .and.            &
                (.not. carrier_trust_held) .and.                           &
                (prog_worst/throttled_flat_band .gt. prog_worst_prev)      &
                .and. (.not. rise_at_moved_cell))                          &
               write(*,'(A,I0,A,ES9.2,A,ES9.2,A)') '    -> the joint'//    &
                    ' distance rose at cell ', prog_cell, ', which the'//  &
                    ' update moved by', update_count_move(prog_cell),     &
                    ' against its largest move', update_count_move_max,  &
                    ': the wind''s response there, not harm of the step'
            bound_throttled = update_on_bound .and. (hydro_info .eq. 0)    &
                 .and. (.not. carrier_trust_held) .and.                   &
                 (trust_pass .lt. carrier_trust_max) .and.                &
                 (.not. bound_step_harmed)
            composition_closing = (hydro_worst_dist .lt. prog_worst) .and. &
                                  ((n_comp_updates .lt. 2) .or.           &
                                   (comp_residual_last .lt. comp_residual_before))
            ! WHICH OF THE MEASURES DECIDED IT, for the log line of the
            ! pass: the throttle, the joint distance of the whole state, or
            ! the composition's own residual where the state's distance is
            ! carried by something other than a hydrodynamic row.
            if (bound_throttled) then
               progress_decided_by = 'not judged: the carrier update'//   &
                    ' this solve consumed ended on its movement bound,'// &
                    ' which is lengthened'
            else if (prog_worst .lt. prog_worst_prev) then
               progress_decided_by = 'the coupled residual fell'
            else if (composition_closing) then
               if (n_comp_updates .lt. 2) then
                  progress_decided_by = 'the composition residual, not '// &
                       'yet measured twice, and the state''s distance '//  &
                       'is not carried by a hydrodynamic row'
               else
                  progress_decided_by = 'the composition residual fell '// &
                       'while the state''s distance is carried by a '//    &
                       'row that is not hydrodynamic'
               endif
            else
               progress_decided_by = 'neither the coupled residual nor '// &
                    'the composition residual fell'
            endif
            pass_without_progress = (.not. bound_throttled) .and.         &
                 (prog_worst .ge. prog_worst_prev) .and.                  &
                 (.not. composition_closing)
            if (pass_without_progress) then
               n_no_fall = n_no_fall + 1
               if (he_diffusion .and. hydro_info .eq. 0 .and.             &
                   comp_omega .gt. 0.125d0) then
                  comp_omega = max(0.5d0*comp_omega, 0.125d0)
                  write(*,'(A,F6.3)') '    -> neither the joint distance'//&
                       ' nor the composition distance fell;'//            &
                       ' under-relaxation omega =', comp_omega
               endif
               ! SHORTENING THE MOVEMENT BOUND IS THE PRESCRIPTION FOR A
               ! CARRIER THAT MOVED AND DID NOT HELP, and it is the wrong
               ! one for a carrier that kept no step at all: the bound is
               ! then the only thing standing between the relaxation and a
               ! step, and halving it tightens exactly that. A pass whose
               ! relaxation kept no transport step therefore leaves the
               ! bound where it is; it is still counted as a pass without a
               ! fall, so the loop still ends on outer_no_fall_max of them.
               ! Nor is it the prescription for a carrier the bound itself
               ! stopped: that bound answers to the solve (below). And a
               ! carrier that moved on a wind the solve did not converge
               ! was not shown not to help, so on such a pass the bound,
               ! like omega, is left where it is (MEASURED on the certified
               ! E2 state continued with the interdiffusion enthalpy flux,
               ! .P1/progress_control/a2_E2certified_interdiff: the entry
               ! solve failed on passes 1 to 3 whatever the update, and
               ! halving the bound there left it at 5e-3 for the passes
               ! that followed).
               if (carrier_trust_held) then
                  write(*,'(A,ES9.2)') '    -> neither the joint'//        &
                       ' distance nor the composition distance fell;'//   &
                       ' the carrier movement bound is held at',          &
                       trust_pass
               else if (update_on_bound) then
                  write(*,'(A,ES9.2)') '    -> neither the joint'//        &
                       ' distance nor the composition distance fell on'// &
                       ' an update the bound limited; the bound'//        &
                       ' answers to the solve, and stands at', trust_pass
               else if (transported_rows_exist() .and.                    &
                   .not. block_now .and. hydro_info .eq. 0 .and.          &
                   carrier_steps_last .gt. 0 .and.                        &
                   trust_pass .gt. carrier_trust_floor) then
                  trust_pass = max(0.5d0*trust_pass, carrier_trust_floor)
                  write(*,'(A,ES9.2)') '    -> neither the joint'//        &
                       ' distance nor the composition distance fell;'//   &
                       ' carrier movement bound =', trust_pass
               else if (transported_rows_exist() .and.                    &
                        .not. block_now .and.                     &
                        carrier_steps_last .le. 0) then
                  write(*,'(A,ES9.2)') '    -> the carrier kept no'//      &
                       ' transport step last pass; the movement bound'//  &
                       ' is left at', trust_pass
               endif
               if (n_no_fall .ge. outer_no_fall_max)                      &
                  outer_ending = outer_no_progress
            else if (.not. bound_throttled) then
               n_no_fall = 0
            endif
            ! THE MOVEMENT BOUND, KEYED TO THE SOLVE THAT CONSUMED IT.
            if (.not. carrier_trust_held .and. update_on_bound) then
               if (bound_throttled) then
                  trust_pass = min(2.0d0*trust_pass, carrier_trust_max)
                  write(*,'(A,ES9.2)') '    -> the carrier update ended'// &
                       ' on its movement bound and the solve that'//      &
                       ' consumed it converged; movement bound =',        &
                       trust_pass
               else if (bound_step_harmed .and.                           &
                        trust_pass .gt. carrier_trust_floor) then
                  trust_pass = max(0.5d0*trust_pass, carrier_trust_floor)
                  write(*,'(A,ES9.2)') '    -> an update the bound limited'//&
                       ' raised the joint distance of a solved wind;'//   &
                       ' movement bound =', trust_pass
               else if (hydro_failure_after_solved .and.                  &
                        trust_pass .gt. carrier_trust_floor .and.         &
                        .not. extrapolation_failed_solve) then
                  trust_pass = max(0.5d0*trust_pass, carrier_trust_floor)
                  write(*,'(A,ES9.2)') '    -> the solve that consumed'//  &
                       ' an update the bound limited failed after a'//    &
                       ' converged one; movement bound =', trust_pass
               endif
            endif
            ! THE UNDER-RELAXATION OF THE ELEMENT UPDATE, BY THE SAME RULE.
            if (he_diffusion .and. element_update_ran) then
               if (hydro_info .eq. 0 .and. .not. pass_without_progress   &
                   .and. comp_omega .lt. comp_omega_start) then
                  comp_omega = min(2.0d0*comp_omega, comp_omega_start)
                  write(*,'(A,F6.3)') '    -> the solve that consumed'//  &
                       ' the element update converged on a pass not'//    &
                       ' judged without progress; under-relaxation'//     &
                       ' omega =', comp_omega
               else if (hydro_failure_after_solved .and.                  &
                        comp_omega .gt. 0.125d0 .and.                     &
                        .not. extrapolation_failed_solve) then
                  comp_omega = max(0.5d0*comp_omega, 0.125d0)
                  write(*,'(A,F6.3)') '    -> the solve that consumed'//  &
                       ' the element update failed after a converged'//   &
                       ' one; under-relaxation omega =', comp_omega
               endif
            endif
            ! THE CARRIER BOUND OF A FAILED UPDATE THAT DID NOT END ON IT.
            ! The branches above shorten the bound only where the update
            ! ended on it; the update a restored pass retries is taken from
            ! the same wind, so an unshortened one would be the same update.
            if (wind_restored .and. carrier_relaxation_ran .and.          &
                .not. carrier_trust_held .and.                            &
                trust_pass .eq. trust_entry_of_control .and.              &
                trust_pass .gt. carrier_trust_floor .and.                 &
                .not. extrapolation_failed_solve) then
               trust_pass = max(0.5d0*trust_pass, carrier_trust_floor)
               write(*,'(A,ES9.2)') '    -> the solve that consumed the'// &
                    ' carrier update failed; the update is retried from'// &
                    ' the restored wind with movement bound', trust_pass
            endif
            ! A failure on an extrapolated composition is answered by
            ! switching the extrapolation off for the retried update, which
            ! is the shortening (extrapolation_failed_solve, above).
            step_shortened = (trust_pass .lt. trust_entry_of_control) .or. &
                             (comp_omega .lt. omega_entry_of_control) .or. &
                             extrapolation_failed_solve
            if (wind_restored .and. .not. step_shortened .and.            &
                outer_ending .eq. outer_running)                          &
               outer_ending = outer_failed_update_unshortenable
            sp_worst_prev   = sp_worst
            prog_worst_prev = prog_worst
         endif
         hydro_info_prev = hydro_info

         ! ---- THE COMPOSITION UPDATE THE NEXT SOLVE WILL CONSUME ----
         update_taken = .false.
         comp_residual   = 0.0d0
         kd           = 0
         element_map_distance      = 0.0d0
         element_residual_returned = 0.0d0
         element_displacement_pass = 0.0d0
         carrier_residual_returned = 0.0d0
         carrier_displacement_pass = 0.0d0
         composition_displacement_pass = 0.0d0
         element_res_abs   = 0.0d0;  element_scale_abs = 0.0d0
         carrier_res_abs   = 0.0d0;  carrier_scale_abs = 0.0d0
         element_res_j     = 0;      element_res_ielem = 0
         carrier_measure_available = .false.
         element_measure_available = .false.
         comp_measure_available    = .false.
         carrier_measure_state = 'the run carries no relaxed carrier'
         element_measure_state = 'the run carries no diffusing element'
         carrier_ending      = carrier_ending_nothing_to_do
         carrier_ending_text = 'no carrier relaxation was run on this'//   &
              ' pass'
         ! The ending of the relaxation of THIS pass, so that a pass in
         ! which no relaxation runs cannot be read as one that ended on
         ! the movement bound, nor as one that moved any cell.
         carrier_outcome     = carrier_relax_nothing_to_advance
         update_count_move     = 0.0d0
         update_count_move_max = 0.0d0
         ! WHETHER A CARRIER RELAXATION RAN ON THIS PASS AT ALL. The pass
         ! that ends the iteration reaches no update, so on it the token
         ! above is the reset value and not an ending; only a pass in
         ! which the relaxation actually ran may write the entry state the
         ! handover below is judged on.
         carrier_relaxation_ran = .false.
         ! Whether the element relaxation of THIS pass hands back a
         ! composition, read by the progress control of the next pass.
         element_update_ran = .false.
         if (outer_ending .eq. outer_running .and. it_diff .lt. pass_cap) &
             then
            update_taken = .true.
            if (.not. allocated(u_update_entry))                          &
               allocate(u_update_entry(3,1-Ng:N+Ng),                      &
                        f_sp_update_entry(1-Ng:N+Ng,n_species))
            u_update_entry    = u
            f_sp_update_entry = f_sp
            if (composition_relaxation < 1.d0) then
               if (.not. allocated(relaxation_entry_count))               &
                  allocate(relaxation_entry_count(N), carrier_entry_count(N))
               call get_species_densities(u_update_entry(1,:),             &
                    f_sp_update_entry,nhi,nhii,nhei,nheii,nheiii,nheiTR,   &
                    nm,ne,n_tot)
               relaxation_entry_count = n_tot(1:N) + ne(1:N)
            endif
            call save_carrier_module_state(cms_update_entry)
            update_entry_this_pass = .true.
            ! WHAT THE UPDATE HOLDS, taken before anything moves: under
            ! "Composition update holds: pressure" the rho, v and p of the
            ! state certified above, which the rebuild after the two
            ! relaxations restores at the new composition.
            if (composition_update_holds_pressure) then
               if (.not. allocated(W_comp_hold))                           &
                  allocate(W_comp_hold(3,1-Ng:N+Ng), E_comp_hold(1-Ng:N+Ng))
               call hold_state_before_composition_update(W_comp_hold,     &
                                                         E_comp_hold)
            endif
            ! Element composition relaxed to its steady state at the fixed
            ! wind. The wind is the face mass flux of THIS state, read from
            ! the mass row this state assembled and handed to the operator:
            ! the element module is given its advecting flux and does not
            ! reach into the steady residual for one. A run with no helium
            ! relaxes nothing, and no flux is fetched for it.
            if (he_diffusion) then
               ! THE WIND THE ELEMENT BALANCE RIDES ON IS READ ONCE, HERE,
               ! and the same array is handed to the relaxation and to the
               ! residual measured at the end of the pass: the face mass
               ! flux belongs to the mass row of THIS state, which a
               ! composition update at fixed u does not move.
               Frho_elem = 0.0d0
               if (thereis_He) call face_mass_flux_of_state(rho, Frho_elem)
               t_part0 = omp_get_wtime()
               call relax_element_composition(rho,T,f_sp,Frho_elem,       &
                                              comp_omega,                 &
                                              element_map_distance,kd,    &
                                              status=elem_status,         &
                                     displacement=element_displacement_pass)
               element_seconds = element_seconds + (omp_get_wtime() - t_part0)
               ! The ending of the element relaxation, in the same outcome
               ! table the carrier ending is read in: the fixed point of the
               ! operator, an admissible partial advance that ran out of
               ! steps, and no admissible advance at all.
               select case (elem_status)
               case (element_relaxation_converged)
                  elem_text = 'the fixed point of the element operator'
               case (element_relaxation_step_budget)
                  elem_text = 'the step budget: an admissible partial'//  &
                              ' update, the fixed point not reached'
               case default
                  elem_text = 'NO ADMISSIBLE ADVANCE: the entry'//        &
                              ' composition was restored'
               end select
               if (elem_status .eq. element_relaxation_failed) then
                  ! The composition this routine holds is the one the
                  ! relaxation was entered with, restored by the operator,
                  ! so the state handed back is the hydrodynamic solve's
                  ! own and no chemical refresh is due on a composition
                  ! that was never adopted.
                  outer_ending = outer_element_update_refused
               else
                  element_update_ran = .true.
                  ! THE SWEEP IS ENTERED AT THE RELAXED COMPOSITION'S OWN
                  ! PARTICLE COUNT AND TEMPERATURE. The relaxation moved
                  ! f_sp, so n_tot, n_e and T = p/(n_tot + n_e) still
                  ! belong to the composition it was entered with, and a
                  ! sweep taken at that T equilibrates the new composition
                  ! at another state's temperature. p is the conserved
                  ! state's own pressure and is not touched. The carrier
                  ! update below has the same shape for the same reason.
                  call get_species_densities(rho,f_sp,nhi,nhii,nhei,      &
                                       nheii,nheiii,nheiTR,nm,ne,n_tot)
                  call comp_T_from_p(p,n_tot,ne,T)
                  call ioniz_eq(T,rho,f_sp,heat,cool,eta,last_sweep,     &
                                transported_state_is_trial=.true.)
                  if (last_sweep%n_invalid_imposed .gt. 0) then
                     call report_invalid_transported_partition(          &
                          'the sweep of the relaxed element composition', &
                          last_sweep)
                     call put_back_a_held_state_and_its_composition(     &
                          u_update_entry,f_sp_update_entry,cms_update_entry)
                     outer_ending = outer_composition_closure_refused
                     element_update_ran = .false.
                  endif
                  if (last_sweep%n_projection_refused .gt. 0) then
                     call report_refused_mass_projection('the sweep of'// &
                          ' the relaxed element composition', last_sweep)
                     call put_back_a_held_state_and_its_composition(u_update_entry,  &
                          f_sp_update_entry, cms_update_entry)
                     outer_ending = outer_composition_closure_refused
                     element_update_ran = .false.
                  endif
               endif
            endif
            ! The molecular carriers are a THIRD participant in the same
            ! Picard iteration, relaxed towards their own steady state at
            ! the same fixed wind, bounded by trust_pass rather than
            ! damped. The header records why the damping exists at all --
            ! nothing in a Picard iteration of two solves keeps them from
            ! chasing each other -- and a third participant makes that risk
            ! larger.
            !
            ! THE PASS CARRIES THE CHEMISTRY WITH IT. It equilibrates the
            ! eliminated species, the electron density, the temperature and
            ! the rate coefficients on every step it keeps, at this pass's
            ! fixed conserved state u, so the state it hands back is already a
            ! state the chemistry has closed on and the sweep that used to
            ! stand here would re-solve its own answer. What is left is to
            ! fill the density columns this routine keeps beside the
            ! composition.
            if (outer_ending .eq. outer_running .and.                     &
                transported_rows_exist() .and. .not. block_now) then
               ! The conserved state u is what the relaxation holds; the
               ! pressure and temperature it returns are those of the
               ! composition it hands back at that u, and U_to_W below
               ! forms the same pressure by the same equation of state,
               ! so the conserved variables the next solve consumes and
               ! the primitive state beside them describe one gas.
               ! The particle count of every cell at the entry of the
               ! relaxation, held in update_count_move until the relaxation
               ! returns and turned there into the relative move of each
               ! cell, which the progress control of the next pass reads.
               call get_species_densities(u(1,:),f_sp,nhi,nhii,nhei,nheii,&
                                          nheiii,nheiTR,nm,ne,n_tot)
               update_count_move = n_tot(1:N) + ne(1:N)
               if (composition_relaxation < 1.d0) carrier_entry_count = update_count_move
               if (extrapolation_on)                                      &
                  count_carrier_entry = update_count_move
               t_part0 = omp_get_wtime()
               call relax_photochemical_composition(u,v,f_sp,p,T,         &
                                              heat,cool,eta,              &
                                              trust_pass,                 &
                                              carrier_displacement_pass,  &
                                              kc, outcome=carrier_outcome)
               carrier_seconds = carrier_seconds + (omp_get_wtime() - t_part0)
               call U_to_W(u,W)
               rho = W(1,:);  v = W(2,:);  p = W(3,:)
               call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,   &
                                          nheiii,nheiTR,nm,ne,n_tot)
               call comp_T_from_p(p,n_tot,ne,T)
               where (update_count_move .gt. 0.0d0)
                  update_count_move = abs((n_tot(1:N) + ne(1:N))          &
                                          /update_count_move - 1.0d0)
               elsewhere
                  update_count_move = 0.0d0
               end where
               update_count_move_max = maxval(update_count_move)
               kd = max(kd, kc)
               carrier_steps_last = kc
               carrier_relaxation_ran = .true.
               ! THE COMPOSITION HALF ON ITS BOUND, counted: a pass whose
               ! relaxation ended on the movement bound moved the
               ! composition as far as a held wind admits and no further,
               ! so its own residual is not what stopped it.
               if (carrier_outcome .eq. carrier_relax_movement_bound) then
                  n_bound_endings = n_bound_endings + 1
               else
                  n_bound_endings = 0
               endif
               ! THE ENDING OF THE CARRIER RELAXATION, READ INTO THE
               ! OUTCOME TABLE OF THE CONTRACT.  A relaxation that kept
               ! transport steps and then met the excursion bound, its step
               ! budget or a refusal has made an admissible PARTIAL update
               ! at the wind it was given, and the hydrodynamic solve of the
               ! next pass is what lets it go further; only a relaxation
               ! that kept no step at all obtained nothing, and only a
               ! composition that is not a vector of ordinary reals is
               ! unusable.
               select case (carrier_outcome)
               case (carrier_relax_fixed_point)
                  carrier_ending = carrier_ending_block_closed
                  carrier_ending_text = 'the carrier block closed at'//    &
                       ' this background'
               case (carrier_relax_nothing_to_advance)
                  carrier_ending = carrier_ending_nothing_to_do
                  carrier_ending_text = 'nothing to advance: no carrier'// &
                       ', or no frozen background'
               case default
                  if (kc .gt. 0) then
                     carrier_ending = carrier_ending_partial_update
                     carrier_ending_text = 'an admissible PARTIAL'//       &
                          ' update: the pass kept transport steps and'//   &
                          ' is not stationary'
                  else
                     carrier_ending = carrier_ending_no_advance
                     carrier_ending_text = 'NO ADMISSIBLE ADVANCE: the'//  &
                          ' pass kept no transport step'
                  endif
               end select
               if (.not. every_species_is_finite(f_sp)) then
                  carrier_ending = carrier_ending_not_finite
                  carrier_ending_text = 'a RETURNED COMPOSITION THAT IS'// &
                       ' NOT FINITE'
                  outer_ending = outer_state_not_finite
                  ! Never carried further (see the certification ending).
                  call put_back_a_valid_state_after_a_state_not_finite(     &
                       'the composition the carrier update returned',     &
                       it_diff, update_entry_this_pass,                   &
                       u_update_entry, f_sp_update_entry,                 &
                       cms_update_entry, wind_conv_held, pass_wind_conv,  &
                       u_wind_conv, f_sp_wind_conv, cms_wind_conv,        &
                       u_call_entry, f_sp_call_entry, cms_call_entry)
                  jfnk_info = 1
                  return
               endif
            endif

            ! ---- THE HELD PRESSURE, RESTORED AT THE NEW COMPOSITION ----
            ! Under "Composition update holds: pressure", after every
            ! composition change of the pass and before anything is
            ! measured on the plain return: rho, v and p as the
            ! certified state had them, T and E of the new composition. A
            ! refused element update restored the entry composition and a
            ! non-finite one is not a gas, so neither is rebuilt.
            if (composition_update_holds_pressure .and.                   &
                outer_ending .eq. outer_running) then
               call rebuild_energy_at_held_pressure(it_diff, W_comp_hold,  &
                                                    E_comp_hold,           &
                                                    held_closure_refused)
               if (held_closure_refused) then
                  call put_back_a_held_state_and_its_composition(u_update_entry,  &
                          f_sp_update_entry, cms_update_entry)
                  outer_ending = outer_composition_closure_refused
               endif
            endif

            ! Joint progress uses the residuals on the plain return
            ! g(x_k), before whole-composition relaxation or extrapolation.
            ! Each half is the RESIDUAL of its own
            ! operator at that composition, |res| divided by the sum of that
            ! row's own physical terms, which is the scale the certification
            ! divides the same row by and which no iteration control can
            ! move: a movement bound and an under-relaxation factor shorten
            ! what is APPLIED, and reading either of those as progress
            ! reports "the composition is closing" exactly when the loop has
            ! stopped letting it move.
            !
            ! WHAT IS MEASURED IS NOT WHAT IS APPLIED, and the two
            ! displacements are logged beside the residuals rather than in
            ! place of them.
            !
            ! UNAVAILABLE IS AN OUTCOME.  A missing frozen background, or a
            ! value that is not a finite nonnegative norm, leaves that half
            ! without a measurement: the joint progress rule is then not
            ! applied to it and no other quantity is read in its place.
            !
            ! The control keys restore the superseded measures, one half at
            ! a time, for a comparison without a rebuild:
            ! EXHALE_CARRIER_DRIFT_IS_DISPLACEMENT=1 reads the carrier
            ! displacement the pass kept, and
            ! EXHALE_ELEMENT_DRIFT_IS_MAP_DISTANCE=1 the distance to the
            ! endpoint of the element relaxation's inner map.
            if (outer_ending .eq. outer_running .or. outer_ending .eq.     &
                outer_state_not_finite) then
               if (transported_rows_exist() .and.                          &
                   .not. block_now) then
                  call get_environment_variable(                           &
                       'EXHALE_CARRIER_DRIFT_IS_DISPLACEMENT', diag_env)
                  if (trim(diag_env) .eq. '1') then
                     carrier_residual_returned = carrier_displacement_pass
                     carrier_measure_available =                           &
                          residual_norm_is_admissible(                     &
                                          carrier_displacement_pass)
                     carrier_measure_state = 'the displacement the pass'// &
                          ' kept (control key)'
                  else if (.not. bg_ready .or. carrier_ending .eq.        &
                           carrier_ending_nothing_to_do) then
                     ! No frozen background, or no carrier to advance: the
                     ! balance has no measurement on this state, and a zero
                     ! returned for the absence of one is not a closed row.
                     carrier_measure_available = .false.
                     if (bg_ready) then
                        carrier_measure_state = 'UNAVAILABLE: this'//      &
                             ' state carries no carrier to advance'
                     else
                        carrier_measure_state = 'UNAVAILABLE: the'//       &
                             ' frozen background is not ready'
                     endif
                  else
                     ! The isolated workspace the certification measures
                     ! this balance in, so the frozen background, the
                     ! photolysis rates and the row terms the next step
                     ! reads are the ones it would have read.
                     call save_carrier_module_state(cms_hold)
                     call carrier_steady_residual(rho, v, f_sp, crc_max,   &
                                       crc_j, crc_ic, res_out = crc_res,   &
                                       terms_out = crc_terms)
                     call restore_carrier_module_state(cms_hold)
                     carrier_measure_available =                           &
                          residual_norm_is_admissible(crc_max)
                     if (carrier_measure_available) then
                        carrier_residual_returned = crc_max
                        carrier_measure_state = 'the carrier residual of'//&
                             ' the plain return g(x_k)'
                        if (crc_j .gt. 0) then
                           carrier_res_abs   = abs(crc_res(crc_j,crc_ic))
                           carrier_scale_abs = crc_terms(crc_j,crc_ic)
                        endif
                     else
                        carrier_measure_state = 'UNAVAILABLE: the'//       &
                             ' returned value is not a finite'//           &
                             ' nonnegative norm'
                     endif
                  endif
               endif
               if (he_diffusion .and. thereis_He) then
                  call get_environment_variable(                           &
                       'EXHALE_ELEMENT_DRIFT_IS_MAP_DISTANCE', diag_env)
                  if (trim(diag_env) .eq. '1') then
                     element_residual_returned = element_map_distance
                     element_measure_available =                           &
                          residual_norm_is_admissible(element_map_distance)
                     element_measure_state = 'the inner map distance'//    &
                          ' (control key)'
                  else
                     call element_transport_residual_norm(rho, T, f_sp,    &
                              Frho_elem, etr_norm, element_res_j,          &
                              element_res_ielem, element_res_abs,          &
                              element_scale_abs, etr_ok)
                     element_measure_available = etr_ok .and.              &
                          residual_norm_is_admissible(etr_norm)
                     if (element_measure_available) then
                        element_residual_returned = etr_norm
                        element_measure_state = 'the elemental transport'//&
                             ' residual of the plain return g(x_k)'
                     else if (.not. etr_ok) then
                        element_measure_state = 'UNAVAILABLE: no'//        &
                             ' elemental row could be measured'
                     else
                        element_measure_state = 'UNAVAILABLE: the'//       &
                             ' returned value is not a finite'//           &
                             ' nonnegative norm'
                     endif
                  endif
               endif
               if (element_measure_available) then
                  comp_residual = max(comp_residual, element_residual_returned)
                  comp_measure_available = .true.
               endif
               if (carrier_measure_available) then
                  comp_residual = max(comp_residual, carrier_residual_returned)
                  comp_measure_available = .true.
               endif
               composition_displacement_pass =                             &
                    max(element_displacement_pass,                         &
                        carrier_displacement_pass)
            endif

            ! ---- THE ENTRY STATE OF THE COUPLED BLOCK, RECORDED ----
            ! Written by every pass in which a carrier relaxation actually
            ! ran, so that the pass which later declares the stall -- and
            ! which runs no relaxation of its own -- has a complete state
            ! and the evidence measured on it to be judged by.
            !
            ! ONE COHERENT STATE. Both relaxations hold the conserved
            ! state: the element relaxation is given rho and v and does
            ! not write them, and the carrier relaxation is given u and
            ! does not write it. So (u, f_sp) here is one state and not
            ! two stages, and p, T, rho, v were re-formed from that pair
            ! above. Under "Composition update holds: pressure" the energy
            ! row of u was rebuilt at the held pressure after both
            ! relaxations, and p, T, rho, v were re-formed from the rebuilt
            ! pair, so it is still one state. Frho_elem is the face mass
            ! flux of the same rho. The
            ! two residuals recorded beside them were measured on that
            ! same pair.
            !
            ! Nothing here is reached unless "Coupled carrier solve: On
            ! stall" is set, so the default route neither records nor
            ! reads any of it.
            if (carrier_newton_on_stall .and. .not. handed_over .and.     &
                carrier_relaxation_ran) then
               stall_evidence%pass = it_diff
               stall_evidence%carrier_outcome = carrier_outcome
               stall_evidence%carrier_outcome_text =                      &
                    carrier_relax_outcome_text(carrier_outcome)
               stall_evidence%ended_on_movement_bound =                   &
                    (carrier_outcome .eq. carrier_relax_movement_bound)
               stall_evidence%movement_bound    = trust_pass
               stall_evidence%bound_cell        = bound_last_j
               stall_evidence%bound_carrier     = bound_last_ic
               stall_evidence%bound_measure     = bound_last_dabs
               stall_evidence%bound_entry       = bound_last_entry
               stall_evidence%bound_is_fraction = bound_last_fraction
               stall_evidence%carrier_residual_available =                &
                    carrier_measure_available
               stall_evidence%carrier_residual   = carrier_residual_returned
               stall_evidence%carrier_res_abs    = carrier_res_abs
               stall_evidence%carrier_scale_abs  = carrier_scale_abs
               stall_evidence%carrier_worst_cell = crc_j
               stall_evidence%carrier_worst_carrier = crc_ic
               stall_evidence%element_residual_available =                &
                    element_measure_available
               stall_evidence%element_residual   = element_residual_returned
               stall_evidence%element_res_abs    = element_res_abs
               stall_evidence%element_scale_abs  = element_scale_abs
               stall_evidence%element_worst_cell = element_res_j
               stall_evidence%element_worst_element = element_res_ielem
               stall_evidence%progress_reference = prog_worst
               stall_evidence%n_no_fall          = n_no_fall
               stall_evidence%n_bound_endings    = n_bound_endings
               stall_evidence%reconstruction_operator =                   &
                    reconstruction_operator_label()
               stall_evidence%reconstruction_is_plm =                     &
                    assembled_reconstruction_is_plm()
               call record_coupled_entry_state(entry_snapshot,            &
                    stall_evidence, u, f_sp, rho, v, p, T, Frho_elem,     &
                    entry_written)
               if (.not. entry_written) write(*,'(A)') '    the entry'//  &
                    ' state of the coupled block is sealed; this pass'//  &
                    ' did not rewrite it'
            endif

            ! Compare g(x)-x on consecutive successful wind solves before
            ! modifying the plain return. Each transported species has its
            ! own radial vector: a moving trace-ion front can reverse while
            ! hydrogen and helium elsewhere still approach their solution.
            if (adaptive_weight .and. carrier_relaxation_ran .and.         &
                outer_ending == outer_running .and. hydro_info == 0 .and.  &
                .not. wind_restored) then
               block
                 integer :: ic, isp
                 real*8 :: change(N), abundance, score
                 if (.not. allocated(previous_carrier_change))            &
                    allocate(previous_carrier_change(N,n_carrier))
                 if (last_composition_pass /= it_diff-1) hold_passes = 0
                 do ic = 1, n_carrier
                    if (.not. carrier_solved(ic)) cycle
                    isp = carrier_species_index(ic)
                    change = f_sp(1:N,isp) - f_sp_update_entry(1:N,isp)
                    if (last_composition_pass == it_diff-1) then
                       abundance = maxval(abs(f_sp(1:N,isp)))
                       score = carrier_reversal_score(change, previous_carrier_change(:,ic), &
                                                      abundance, carrier_accept_tol)
                       if (score > reversal_score) then
                          reversal_score = score
                          if (score >= 0.5d0) then
                             trigger_species = carrier_name(ic)
                             trigger_amplitude = maxval(abs(change))/max(abundance,tiny(1.d0))
                          endif
                       endif
                    endif
                    previous_carrier_change(:,ic) = change
                 enddo
               end block
               if (reversal_score >= 0.5d0) then
                  ! Opposite vectors pass at amplitude ratios 0.268 through 3.732.
                  ! This threshold and three further updates are empirical choices
                  ! from the LHS 1140 b front stall and contracting wind cases.
                  hold_passes = 4
                  relaxation_reason = 'opposing carrier corrections'
               else if (hold_passes > 0) then
                  relaxation_reason = 'hold after a reversal'
               else if (last_composition_pass /= it_diff-1) then
                  relaxation_reason = 'first plain correction'
               else
                  relaxation_reason = 'no resolved reversal'
               endif
               last_composition_pass = it_diff
               damp_pass = hold_passes > 0
               hold_passes = max(0, hold_passes-1)
            endif
            ! ---- THE EXTRAPOLATION OF THE COMPOSITION ----
            ! ("Composition extrapolation: secant" or "anderson <m>";
            ! method, conditions and bounds at
            ! composition_extrapolated_by_secant and
            ! composition_mixed_by_anderson.) It acts after every measure of
            ! the pass and the entry record of the coupled block were taken
            ! on the relaxed composition g_k, so nothing the progress
            ! control or a handover reads is measured on an extrapolated
            ! state; the pair (x_k, g_k) is (u_update_entry,
            ! f_sp_update_entry) and (u, f_sp).
            ! Damped passes offer no extrapolation pair. On release the fit
            ! starts again with the first plain pair from the new interval.
            if (adaptive_weight .and. damp_pass .and. extrapolation_on) then
               pairs_held = 0
               extrapolation_step_taken = .false.
            endif
            if (extrapolation_on .and. .not. damp_pass .and.              &
                outer_ending .eq. outer_running) then
               ! THE PASS IS A CLEAN EVALUATION OF THE MAP G: a converged
               ! solve, no wind restored, the element relaxation not failed
               ! (outer_running), and the carrier relaxation ended on its
               ! fixed point or its step budget, never on the movement
               ! bound (a bound-limited G is another map).
               pair_now_clean = (hydro_info .eq. 0) .and.                 &
                                (.not. wind_restored)
               if (transported_rows_exist() .and. .not. block_now)        &
                  pair_now_clean = pair_now_clean .and.                   &
                       carrier_relaxation_ran .and.                       &
                       (carrier_outcome .eq. carrier_relax_fixed_point .or.&
                        carrier_outcome .eq. carrier_relax_step_budget)
               ! THE HISTORY IS DROPPED, every stored pair, where the map
               ! changed (omega or the movement bound is not the one the
               ! stored pairs were taken at) and where the worst gated row
               ! of all rows (the joint distance prog_worst) rose after an
               ! extrapolated step.
               extrapolation_history_text = ''
               if (pairs_held .gt. 0 .and.                                &
                   (omega_of_pair_last .ne. comp_omega .or.              &
                    trust_of_pair_last .ne. trust_pass)) then
                  pairs_held = 0
                  extrapolation_history_text = 'history dropped: omega'// &
                       ' or the movement bound changed since the stored'//&
                       ' pair'
               endif
               if (pairs_held .gt. 0 .and. extrapolation_step_taken .and. &
                   prog_worst .gt. joint_dist_at_step) then
                  pairs_held = 0
                  extrapolation_history_text = 'history dropped: the'//   &
                       ' joint distance rose after the extrapolated step'
               endif
               secant_last_was_step   = extrapolation_step_taken
               anderson_pairs_offered = pairs_held
               if (composition_extrapolation_secant) then
                  call composition_extrapolated_by_secant(u_update_entry, &
                       f_sp_update_entry,                                 &
                       pair_now_clean .and. .not. extrapolation_off,      &
                       pairs_held .gt. 0, pair_now_clean,                 &
                       f_sp_relaxed_stored(:,:,1),                        &
                       f_sp_change_stored(:,:,1),                         &
                       y_elem_relaxed_stored(:,:,1),                      &
                       y_elem_change_stored(:,:,1),                       &
                       extrapolation_factor_cap, trust_pass,              &
                       count_update_entry, f_sp_extrapolated,             &
                       extrapolation_measured, secant_ratio_defined,      &
                       extrapolation_applied, secant_gamma,               &
                       secant_lambda, secant_alignment,                   &
                       extrapolation_decrease, secant_entry_gap,          &
                       extrapolation_step_ratio,                          &
                       extrapolation_displacement, extrapolation_kappa,   &
                       extrapolation_limit, extrapolation_verdict)
               else
                  call composition_mixed_by_anderson(u_update_entry,      &
                       f_sp_update_entry,                                 &
                       pair_now_clean .and. .not. extrapolation_off,      &
                       pairs_held, pair_now_clean, history_depth,         &
                       f_sp_relaxed_stored, f_sp_change_stored,           &
                       y_elem_relaxed_stored, y_elem_change_stored,       &
                       extrapolation_factor_cap, trust_pass,              &
                       count_update_entry, f_sp_extrapolated,             &
                       extrapolation_measured, extrapolation_applied,     &
                       anderson_columns, anderson_condition,              &
                       anderson_fit_residual, anderson_gamma,             &
                       anderson_weights, anderson_weight_sum,             &
                       extrapolation_decrease, extrapolation_step_ratio,  &
                       extrapolation_displacement, extrapolation_kappa,   &
                       extrapolation_limit, extrapolation_verdict)
               endif
               ! The pair of this pass is the newest stored one from here
               ! on (the routine stored it), or there is none.
               if (pair_now_clean) then
                  pairs_held = min(pairs_held + 1, history_depth)
                  omega_of_pair_last = comp_omega
                  trust_of_pair_last = trust_pass
               else
                  pairs_held = 0
               endif
               extrapolation_closed = .false.
               extrapolation_closure_text = ''
               extrapolation_count_move_max = 0.0d0
               if (extrapolation_applied) then
                  call composition_closed_at_fixed_energy(            &
                       f_sp_extrapolated, count_update_entry, trust_pass, &
                       carrier_relaxation_ran, count_carrier_entry,       &
                       update_count_move, update_count_move_max,          &
                       extrapolation_closed,                              &
                       extrapolation_count_move_max,                      &
                       extrapolation_closure_text)
               endif
               extrapolation_step_taken = extrapolation_closed
               joint_dist_at_step       = prog_worst
               ! THE LINES OF THE PASS: what was done, what was measured,
               ! and the bound that set the step.
               if (extrapolation_off) then
                  write(*,'(A,I0,A)') ' (composition extrapolation) pass ',&
                       it_diff, ': OFF for the rest of this call (the'//   &
                       ' factor cap fell below 2)'
               else if (extrapolation_closed) then
                  write(*,'(A,I0,A)') ' (composition extrapolation) pass ',&
                       it_diff, ': EXTRAPOLATED composition handed to'//   &
                       ' the next solve'
               else if (extrapolation_applied) then
                  write(*,'(A,I0,A,A)') ' (composition extrapolation)'//   &
                       ' pass ', it_diff, ': the PLAIN composition was'//  &
                       ' handed on; the re-closure of the extrapolated'//  &
                       ' one was refused: ',                              &
                       trim(extrapolation_closure_text)
               else
                  write(*,'(A,I0,A,A)') ' (composition extrapolation)'//   &
                       ' pass ', it_diff, ': plain pass -- ',             &
                       trim(extrapolation_verdict)
               endif
               if (extrapolation_measured .and.                           &
                   composition_extrapolation_secant) then
                  if (.not. secant_ratio_defined) then
                     write(*,'(A,ES11.4,A)') '    gamma', secant_gamma,    &
                          ', ratio undefined (gamma = 1)'
                  else if (secant_last_was_step) then
                     write(*,'(A,ES11.4,A,ES11.4,A)') '    gamma',         &
                          secant_gamma, ', lambda', secant_lambda,         &
                          ' (an estimate from two residuals; the last'//   &
                          ' pass was extrapolated)'
                  else
                     write(*,'(A,ES11.4,A,ES11.4,A)') '    gamma',         &
                          secant_gamma, ', lambda', secant_lambda,         &
                          ' (the mode ratio: the last pass was plain)'
                  endif
                  write(*,'(A,ES10.3,A,ES10.3,A,ES10.3)') '    |r_k|/'//   &
                       '|r_k-1|', extrapolation_decrease,                 &
                       ', alignment |r_k - q r_k-1|/|r_k|',               &
                       secant_alignment,                                  &
                       ', |x_k - g_k-1|/|r_k-1|', secant_entry_gap
               else if (extrapolation_measured) then
                  ! The Anderson mixing: the columns kept of the pairs held,
                  ! the fit, the coefficients and the weights of g_k ..
                  ! g_{k-p} (w_j of the full step, before kappa).
                  write(*,'(A,I0,A,I0,A,ES10.3,A,ES10.3,A,ES10.3)')       &
                       '    Anderson columns ', anderson_columns, ' of ', &
                       anderson_pairs_offered, ' held'//                  &
                       ' before this pass; condition', anderson_condition,&
                       ', fit residual |r_k - dR gamma|/|r_k|',           &
                       anderson_fit_residual, ', |r_k|/|r_k-1|',          &
                       extrapolation_decrease
                  write(*,'(A,3ES11.3)') '    gamma',                     &
                       anderson_gamma(1:max(anderson_columns,1))
                  write(*,'(A,4ES11.3)') '    weights w_0..w_p of'//      &
                       ' g_k..g_k-p (kappa = 1)',                         &
                       anderson_weights(0:anderson_columns)
                  write(*,'(A,ES10.3)') '    sum of |w_j| (kappa = 1)',   &
                       anderson_weight_sum
               endif
               if (extrapolation_measured)                                &
                  write(*,'(A,ES10.3,A,A,A,ES10.3,A,F6.2,A,F8.4,A)')      &
                       '    kappa', extrapolation_kappa, ' set by ',      &
                       trim(extrapolation_limit),                         &
                       '; step |kappa s|/|r_k|',                          &
                       extrapolation_step_ratio, ' against its cap',      &
                       extrapolation_factor_cap - 1.0d0, '; proposed'//   &
                       ' displacement from x_k (before the closure)',     &
                       extrapolation_displacement, ' |r_k|'
               if (extrapolation_applied)                                 &
                  write(*,'(A,ES10.3,A,ES9.2,A,A)')                       &
                    '    move of n_tot + n_e from x_k of the extrapolated'//&
                    ' state', extrapolation_count_move_max, ' against'//  &
                    ' the bound', trust_pass, '; re-closure: ',           &
                    trim(extrapolation_closure_text)
               if (len_trim(extrapolation_history_text) .gt. 0)           &
                  write(*,'(A,A)') '    ', trim(extrapolation_history_text)
            endif
            ! Krasnoselskii-Mann step: x_next = (1-w)x + w*g(x).
            ! R10 and H3+ cooling can alternate the H2 front. Gain -1
            ! becomes 1-2w. Positive contracting modes approach the same
            ! fixed point more slowly (gain l becomes 1-w+w*l).
            ! With He_diffusion, the element step carries w*comp_omega.
            if (damp_pass .and. carrier_relaxation_ran                        &
                .and. outer_ending == outer_running .and. hydro_info == 0 &
                .and. .not. wind_restored) then
               call composition_closed_at_fixed_energy(                   &
                    relaxed_species_fraction(f_sp_update_entry(1:N,:),    &
                         f_sp(1:N,:), composition_relaxation),            &
                    relaxation_entry_count, trust_pass, .true.,           &
                    carrier_entry_count, update_count_move,               &
                    update_count_move_max, relaxation_closed,             &
                    relaxation_count_move, relaxation_status)
               write(*,'(A,I0,4(A,ES12.5),2A)')                          &
                    ' (composition relaxation) pass ', it_diff,            &
                    ' weight ', composition_relaxation,                    &
                    ' element factor ', comp_omega,                        &
                    ' move of n_tot + n_e ', relaxation_count_move,        &
                    ' against bound ', trust_pass, ': ', trim(relaxation_status)
            endif
         endif

         if (adaptive_weight) then
            if (.not. damp_pass) then
               trigger_species = 'none'
               trigger_amplitude = 0.d0
            endif
            write(*,'(A,I0,A,L1,2A,A,F7.4,3A,ES12.4)') ' (adaptive composition) pass ', &
                 it_diff, ' damped=', relaxation_closed, ': ',            &
                 trim(relaxation_reason), ' score ',                      &
                 reversal_score, ' trigger=', trim(trigger_species), ' max |d|/abundance=', trigger_amplitude
         endif

         ! The two most recent residuals of the composition at the fixed
         ! point of its own operators, which the progress control of the
         ! NEXT pass reads. A pass that took no update leaves them where
         ! they are: it measured nothing, so it is not evidence either way
         ! about the alternation's contraction. A pass in which no half
         ! could be measured leaves them for the same reason.
         if (update_taken .and. outer_ending .ne.                         &
             outer_element_update_refused .and.                           &
             outer_ending .ne. outer_composition_closure_refused .and.    &
             comp_measure_available) then
            comp_residual_before = comp_residual_last
            comp_residual_last   = comp_residual
            n_comp_updates    = n_comp_updates + 1
         endif

         ! ---- ONE LINE PER PASS ----
         write(*,'(A,I0,A,I0,A,ES9.2,A,ES8.1,A,I0,A,A,A,ES9.2,A,ES9.2,A,ES9.2,A,F6.3,A,ES8.1,A,F8.2,A)') &
              ' (EXHALE_main) outer pass ', it_diff, ': hydro info=',     &
              hydro_info, ', worst gated species row ', sp_meas, ' of ',  &
              sp_tol, ' at cell ', sp_cell, ' (', trim(sp_name),          &
              '), mass ', row_mass, ', momentum ', row_mom, ', energy ',  &
              row_ene, ', omega', comp_omega, ', trust', trust_pass,      &
              ',', omp_get_wtime() - t_pass0, ' s'
         ! ---- THE COST OF THE PASS, by part (always printed) ----
         ! Times in seconds of wall clock. The first line: the hydrodynamic
         ! solve(s), the two relaxations, what is left of the pass, and the
         ! work of the carrier relaxation. The second: the boundary closure
         ! inside the hydrodynamic solve(s) and elsewhere in the pass.
         pass_seconds = omp_get_wtime() - t_pass0
         carrier_cost = carrier_work_of_pass()
         closure_pass = boundary_closure_work_count()
         write(*,'(A,I0,6(A,F0.2),18(A,I0))')                            &
              ' (pass_cost) pass ', it_diff,                              &
              ' hydro_s ', hydro_seconds,                                 &
              ' element_s ', element_seconds,                             &
              ' carrier_s ', carrier_seconds,                             &
              ' rest_s ', pass_seconds - hydro_seconds - element_seconds  &
                          - carrier_seconds,                              &
              ' carrier_transport_s ', carrier_cost%transport_seconds,    &
              ' carrier_closure_s ', carrier_cost%closure_seconds,        &
              ' trials ', carrier_cost%trials,                            &
              ' trials_accepted ', carrier_cost%trials_accepted,          &
              ' refused_interval ', carrier_cost%trials_refused_interval, &
              ' refused_chemistry ',                                      &
              carrier_cost%trials_refused_chemistry,                      &
              ' refused_bound ', carrier_cost%trials_refused_bound,       &
              ' intervals ', carrier_cost%intervals,                      &
              ' intervals_not_covered ',                                  &
              carrier_cost%intervals_not_covered,                         &
              ' intervals_retried ', carrier_cost%intervals_retried,      &
              ' substeps ', carrier_cost%substeps_attempted,              &
              ' substeps_accepted ', carrier_cost%substeps_accepted,      &
              ' substeps_refused ', carrier_cost%substeps_refused,        &
              ' carrier_solves ', carrier_cost%carrier_solves,            &
              ' newton_iterations ', carrier_cost%newton_iterations,      &
              ' damped_residuals ',                                       &
              carrier_cost%damped_residual_evaluations,                   &
              ' closures ', carrier_cost%closures,                        &
              ' closures_reached ', carrier_cost%closures_reached,        &
              ' closures_refused ', carrier_cost%closures_refused,        &
              ' closure_cycles ', carrier_cost%closure_cycles
         write(*,'(A,I0,4(A,I0),A,F0.2,4(A,I0),A,F0.2)')                &
              ' (pass_cost) pass ', it_diff,                              &
              ' boundary_in_hydro_calls ', closure_in_hydro%calls,        &
              ' boundary_in_hydro_iterations ',                           &
              closure_in_hydro%iterations,                                &
              ' boundary_in_hydro_full_sweeps ',                          &
              closure_in_hydro%full_sweeps,                               &
              ' boundary_in_hydro_ghost_sweeps ',                         &
              closure_in_hydro%ghost_only_sweeps,                         &
              ' boundary_in_hydro_s ', closure_in_hydro%seconds,          &
              ' boundary_elsewhere_calls ',                               &
              closure_pass%calls - closure_in_hydro%calls,                &
              ' boundary_elsewhere_iterations ',                          &
              closure_pass%iterations - closure_in_hydro%iterations,      &
              ' boundary_elsewhere_full_sweeps ',                         &
              closure_pass%full_sweeps - closure_in_hydro%full_sweeps,    &
              ' boundary_elsewhere_ghost_sweeps ',                        &
              closure_pass%ghost_only_sweeps                              &
              - closure_in_hydro%ghost_only_sweeps,                       &
              ' boundary_elsewhere_s ',                                   &
              closure_pass%seconds - closure_in_hydro%seconds
         if (update_taken .and. he_diffusion)                             &
            write(*,'(A,A,A,ES10.2,A,ES10.2,A,I0,A)') '    element'//     &
                 ' relaxation ended on ', trim(elem_text),                &
                 '; inner map distance', element_map_distance,            &
                 ', displacement applied', element_displacement_pass,     &
                 ' in ', kd, ' steps'
         if (update_taken .and. outer_ending .ne.                         &
             outer_element_update_refused .and.                           &
             transported_rows_exist() .and. .not. block_now) then
            write(*,'(A,A,A,ES10.2,A,I0,A)') '    carrier relaxation'//   &
                 ' ended on ', trim(carrier_relax_outcome_text(           &
                 carrier_outcome)), '; displacement kept',                &
                 carrier_displacement_pass, ' in ', kc,                   &
                 ' transport steps'
            ! The ending in the outcome table: what the outer iteration
            ! does with it, as opposed to what ended the relaxation.
            write(*,'(A,A)') '      which is ', trim(carrier_ending_text)
         endif
         ! ---- THE FOUR MEASURES OF THE PASS, EACH BY ITS OWN NAME ----
         ! Two residuals of two operators at the composition this pass hands
         ! back, the displacement that composition actually moved by, and
         ! the distance of the WHOLE state from its own certification. The
         ! last is the one the acceptance is taken on; the first two are
         ! what one pass of the alternation removes; the third is what a
         ! bound or a damping factor shortens, and it decides nothing.
         ! A pass that took no composition update measured no residual of
         ! one, and says so where the measure would stand.
         if (.not. update_taken) then
            carrier_measure_state = 'not measured: this pass took no'//   &
                 ' composition update'
            element_measure_state = carrier_measure_state
         endif
         write(*,'(A,ES10.2,A,ES10.2,A,ES10.2,A,A)')                   &
              '    carrier residual of the returned composition',      &
              carrier_residual_returned, ' = |res|', carrier_res_abs,  &
              ' over its own row terms', carrier_scale_abs, '  [',     &
              trim(carrier_measure_state)//']'
         if (element_res_ielem .gt. 0) then
            write(*,'(A,ES10.2,A,ES10.2,A,ES10.2,A,I0,A,I0,A,A)')      &
                 '    element residual of the returned composition',   &
                 element_residual_returned, ' = |res|',                &
                 element_res_abs, ' over its own row terms',           &
                 element_scale_abs, ' at cell ', element_res_j,        &
                 ', trace element ', element_res_ielem, '  [',         &
                 trim(element_measure_state)//']'
         else
            write(*,'(A,ES10.2,A,ES10.2,A,ES10.2,A,I0,A,A)')           &
                 '    element residual of the returned composition',   &
                 element_residual_returned, ' = |res|',                &
                 element_res_abs, ' over its own row terms',           &
                 element_scale_abs, ' at cell ', element_res_j,        &
                 ', He/H partition  [',                                &
                 trim(element_measure_state)//']'
         endif
         write(*,'(A,ES10.2,A,ES10.2,A,ES10.2,A)')                     &
              '    accepted composition displacement',                 &
              composition_displacement_pass, ' (element',              &
              element_displacement_pass, ', carrier',                  &
              carrier_displacement_pass, ')'
         write(*,'(A,ES10.2,A,A)')                                     &
              '    coupled residual of the whole state',               &
              prog_worst, ' (the largest certification entry over'//   &
              ' its own tolerance); progress decided by: ',            &
              trim(progress_decided_by)
         ! WHAT THE CHEMISTRY REFUSED, when that is what ended the
         ! relaxation.  "The chemistry did not close" is not a diagnosis:
         ! the closure names a reason and counts the cells that carry it,
         ! and without them a carrier that never advances cannot be told
         ! from one that advances and is undone.
         if (update_taken .and. transported_rows_exist() .and.           &
             .not. block_now .and.                                &
             carrier_outcome .eq. carrier_relax_chemistry_refused)        &
            write(*,'(A,A,A,I0,A,I0,A,I0,A,ES9.2,A,ES9.2)')              &
                 '      the closure refused it: ',                        &
                 trim(chem_closure_reason_text(n_chem_last_reason)),      &
                 '; cells nonfinite ', chem_last_nonfinite,               &
                 ', off the element simplex ', chem_last_offsimplex,      &
                 ', molecular clamps ', chem_last_mol_clamped,            &
                 ', worst violation ', chem_last_viol_worst,              &
                 ', last |dT|/T ', chem_last_increment
         ! WHICH CELL REFUSED IT, when the movement bound did: the bound is
         ! a statement about a cell, so the pass names the cell it was made
         ! about (carrier_worst_composition_change).
         if (update_taken .and. transported_rows_exist() .and.           &
             .not. block_now .and.                                &
             carrier_outcome .eq. carrier_relax_movement_bound .and.       &
             bound_last_j .gt. 0) then
            if (bound_last_fraction) then
               write(*,'(A,A,A,I0,A,F8.4,A,ES9.2,A,ES9.2)')               &
                 '      the bound was refused on carrier ',                &
                 trim(carrier_name(bound_last_ic)), ' at cell ',           &
                 bound_last_j, ', r ', r(bound_last_j),                    &
                 ': carrier change over the column maximum ',              &
                 bound_last_dabs, ', from an entry fraction of ',          &
                 bound_last_entry
            else
               write(*,'(A,I0,A,F8.4,A,ES9.2,A,ES9.2)')                    &
                 '      the bound was refused at cell ',                   &
                 bound_last_j, ', r ', r(bound_last_j),                    &
                 ': relative change of the cell particle count ',          &
                 bound_last_dabs, ', from an entry n_tot + n_e of ',       &
                 bound_last_entry
            endif
         endif
         ! AND WHICH ROW THE TRANSPORT OPERATOR COULD NOT COVER, when that
         ! is what ended it: the interval is refused because no substep of
         ! it produced a state its own acceptance would take, and the row
         ! that refused is the statement of why.
         if (update_taken .and. transported_rows_exist() .and.           &
             .not. block_now .and.                                &
             carrier_outcome .eq. carrier_relax_interval_refused) then
            call carrier_exhausted_record(exh_n, exh_first, exh_last,      &
                 exh_j, exh_ic, exh_ratio, exh_phys, exh_full)
            if (exh_j .gt. 0)                                             &
               write(*,'(A,A,A,I0,A,F8.4,A,ES9.2,A,ES9.2)')               &
                 '      the interval was refused on carrier ',             &
                 trim(carrier_name(exh_ic)), ' at cell ', exh_j, ', r ',   &
                 r(exh_j), ': |res| over its physical terms ', exh_ratio,  &
                 ', physical terms ', exh_phys
         endif
         if (.not. update_taken) then
            if (outer_ending .eq. outer_running) then
               write(*,'(A)') '    no composition update was taken:'//    &
                    ' this is the last pass and no solve is left to'//    &
                    ' consume one'
            else
               write(*,'(A)') '    no composition update was taken:'//    &
                    ' this pass ends the iteration, so the state handed'//&
                    ' back is the state certified above'
            endif
         endif

         ! ---- THE DIAGNOSTICS OF THE PASS ----
         ! Is the state a steady state of the CARRIER equation, and where is
         ! it least so? The gated carrier row of the certification is the
         ! acceptance; these numbers say how the refusal is distributed over
         ! the column and where the front now stands.
         if (transported_rows_exist() .and. rows_finite) then
            call carrier_steady_residual(rho, v, f_sp, crc_max,       &
                                         crc_j, crc_ic, rvol=crc_vol,    &
                                         rlegacy=crc_leg)
            if (crc_j .gt. 0)                                            &
               write(*,'(A,ES10.2,A,ES10.2,A,I4,A,F7.3,A,A)')            &
                    '    carrier steady residual: volume-weighted',      &
                    crc_vol, ', worst cell', crc_max, ' at ', crc_j,     &
                    ' r=', r(crc_j), ' carrier ',                        &
                    trim(carrier_name(crc_ic))
            if (crc_j .gt. 0)                                            &
               write(*,'(A,ES10.2)') '    (on the retired '//            &
                    'n_H(|v|+c_s)/dr scale the same residual reads', crc_leg
            ! Where the H2 front stands after this pass: the innermost cell
            ! with 2 n(H2)/n_H below 0.5 and below 1e-2.  The alternation is
            ! a continuation in the front's position, so the position is the
            ! quantity to read per pass.
            block
              integer :: jf, j50, j01
              real*8  :: x2
              j50 = 0;  j01 = 0
              do jf = 1, N
                 x2 = 2.0d0*f_sp(jf,isp_H2)/max(f_sp(jf,1) + f_sp(jf,2)  &
                      + 2.0d0*f_sp(jf,isp_H2), 1.0d-300)
                 if (j50 .eq. 0 .and. x2 .lt. 0.5d0)  j50 = jf
                 if (j01 .eq. 0 .and. x2 .lt. 1.0d-2) j01 = jf
              enddo
              ! A front that has left the domain (no cell below the level)
              ! is reported as such, not as the radius of the first cell.
              block
                character(len=12) :: s50, s01
                if (j50 .gt. 0) then
                   write(s50,'(F8.4)') r(j50)
                else
                   s50 = ' > r(N)'
                endif
                if (j01 .gt. 0) then
                   write(s01,'(F8.4)') r(j01)
                else
                   s01 = ' > r(N)'
                endif
                write(*,'(A,A,A,A,A,I0,A,ES9.2,A)')                        &
                     '    H2 front: x2=0.5 at r=', trim(s50),              &
                     '  x2=1e-2 at r=', trim(s01), '  (pass ', it_diff,    &
                     ', trust', trust_pass, ')'
              end block
            end block
            ! The balance just printed uses the composition kept for the
            ! wind. Drift and bound locations come from the carrier solve
            ! on the plain return, before whole-composition relaxation.
            ! THREE CELLS, AND THEY ARE THREE DIFFERENT QUESTIONS (the
            ! review of 2026-09-15).  Where the composition MOVED
            ! most, where the movement bound was HELD, and where the
            ! carrier's own balance is WORST are not the same cell, and a
            ! pass that names only one of them cannot say whether the bound
            ! is what holds the residual.  The worst BALANCE cell is printed
            ! by the carrier steady residual above; the worst DRIFT cell and
            ! the cell that last held the BOUND are the two below.
            call carrier_drift_location(cdl_j, cdl_ic)
            if (cdl_j .gt. 0)                                            &
               write(*,'(A,I4,A,F7.3,A,A)') '    carrier displacement'// &
                    ' worst at cell ', cdl_j, ' r=', r(cdl_j),           &
                    ' carrier ',                                         &
                    trim(carrier_name(cdl_ic))
            call carrier_transport_diagnostics(ctd_n, ctd_res, ctd_nlim, &
                                               ctd_worst)
            if (bound_last_j .gt. 0)                                     &
               write(*,'(A,I4,A,F7.3,A,A,A,ES10.3,A,I0,A)') '    '//     &
                    'particle-count bound last held at cell ',           &
                    bound_last_j, ' r=', r(bound_last_j), ' carrier ',   &
                    trim(carrier_name(bound_last_ic)), '  measure ',     &
                    bound_last_dabs, '  (', ctd_nlim,                    &
                    ' cell(s) limited in the last solve)'
         endif
         if (stage_export_on .and. update_taken) then
            call write_stage_state(it_diff, 'composition_return', .false.)
            call write_stationary_stage_restart(it_diff, 'composition_return')
         endif
         ! EXHALE_DIFFUSION_CHECK: Set to 1 to write the diffusion-pass profile. Unset omits the profile;
         ! diagnostic only.
         call get_environment_variable('EXHALE_DIFFUSION_CHECK', diag_env)
         if (trim(diag_env) .eq. '1')                                    &
            call write_diffusion_pass_profile(it_diff)

         ! ---- THE HANDOVER TO THE COUPLED BLOCK ----
         ! The alternation has no step between a composition good enough for
         ! the carrier rows and one inside the range in which holding the
         ! wind is admissible: at the bound the carrier rows stay where they
         ! are, and off it the base pressure, temperature and mean particle
         ! mass stand several times the bound away from the state the
         ! hydrodynamic rows were last solved at, and that wind does not
         ! converge. That is a property of the splitting and not of the
         ! bound's value, so where the alternation gives up the state is
         ! handed to the block, in which the wind is not held and the two
         ! halves are one map of one vector. The three conditions are the
         ! ones that document
         ! states: the pass did not count as progress under the joint rule,
         ! on outer_no_fall_max consecutive passes, which is what
         ! outer_no_progress already says, AND the carrier relaxation of
         ! the recorded pass and of the two before it ended on the movement
         ! bound.
         !
         ! WHY THE SECOND CONDITION IS READ FROM A RECORD AND NOT FROM THE
         ! PASS THAT ASKS. This pass took no composition update -- the
         ! progress control stands ahead of the update, so the pass that
         ! declares the stall runs no relaxation -- and its outcome token
         ! therefore reads "nothing to advance" whatever the relaxations
         ! before it did. The two statements are read from the entry
         ! snapshot of the last pass in which a relaxation actually ran.
         !
         ! AND THE STATE IS RE-MEASURED BEFORE IT IS HANDED OVER. The
         ! carrier balance, and the elemental one where the recorded pass
         ! had it, are evaluated again on the snapshot's OWN arrays and
         ! compared with the numbers recorded beside them, so a recorded
         ! number cannot authorize a state that is no longer the one the
         ! stall was declared on. The evaluation carries the snapshot
         ! generation and the acceptance refuses a generation that moved,
         ! so no re-evaluated residual can combine fields of two passes.
         !
         ! WHAT FIRES HERE CHANGES TWO THINGS AT ONCE. Registering the
         ! transported balances as rows puts them in the Newton vector AND
         ! switches the step control to the scaled trust region, because
         ! use_tr is (nspec_row > 0) at the solve's own reading of the
         ! switches (steady_newton.f90). A comparison against the
         ! alternation therefore compares two solves that differ in the
         ! unknown space and in the globalization together, and neither
         ! difference can be attributed alone.
         !
         ! Without "Coupled carrier solve: On stall" nothing here fires and
         ! the ending below is the refusal it is today.
         if (carrier_newton_on_stall .and. .not. block_now) then
            call coupled_entry_stall_transition(entry_snapshot,           &
                 carrier_newton_on_stall, handed_over,                    &
                 transported_rows_exist(),                                &
                 outer_ending .eq. outer_no_progress,                     &
                 outer_no_fall_max, entry_state, entry_why)
         else
            entry_state = alternation_running
            entry_why   = entry_refused_option_off
         endif
         if (entry_state .eq. alternation_stalled_at_bound) then
            ! The two balances of the ENTRY STATE, evaluated now, on the
            ! snapshot's own arrays. The carrier module's own workspace is
            ! held and put back, so a refused handover leaves this pass as
            ! it found it.
            entry_generation = entry_snapshot%generation
            cres_entry    = 0.0d0;  cres_entry_ok = .false.
            cres_entry_j  = 0;      cres_entry_ic = 0
            eres_entry    = 0.0d0;  eres_entry_ok = .false.
            eres_entry_j  = 0;      eres_entry_ielem = 0
            eres_entry_abs = 0.0d0; eres_entry_scale = 0.0d0
            call save_carrier_module_state(cms_hold)
            call carrier_steady_residual(entry_snapshot%rho,              &
                 entry_snapshot%v, entry_snapshot%f_sp, cres_entry,       &
                 cres_entry_j, cres_entry_ic)
            call restore_carrier_module_state(cms_hold)
            cres_entry_ok = residual_norm_is_admissible(cres_entry)
            if (he_diffusion .and. thereis_He) then
               call element_transport_residual_norm(entry_snapshot%rho,   &
                    entry_snapshot%T, entry_snapshot%f_sp,                &
                    entry_snapshot%Frho_elem, eres_entry, eres_entry_j,   &
                    eres_entry_ielem, eres_entry_abs, eres_entry_scale,   &
                    eres_entry_ok)
               eres_entry_ok = eres_entry_ok .and.                        &
                    residual_norm_is_admissible(eres_entry)
            endif
            call accept_coupled_block_entry(entry_snapshot,               &
                 entry_generation,                                        &
                 coupled_entry_state_fits(entry_snapshot, u, f_sp, rho,   &
                                          v, p, T, Frho_elem),            &
                 cres_entry, cres_entry_ok,                               &
                 eres_entry, eres_entry_ok, entry_state, entry_why,       &
                 cgap_entry, egap_entry)
         endif
         if (entry_state .eq. coupled_block_entry) then
            ! THE STATE THE COUPLED SOLVE CONSUMES IS THE ENTRY SNAPSHOT,
            ! whole: the conserved state and the composition it was
            ! recorded with, and the primitive arrays re-formed from that
            ! pair below so that nothing the next assembly reads comes
            ! from another pass.
            call restore_coupled_entry_state(entry_snapshot, u, f_sp,     &
                 rho, v, p, T, Frho_elem, entry_restored)
            if (.not. entry_restored) then
               write(*,'(A)') ' (EXHALE_main) the entry state of the'//   &
                    ' coupled block does not match the arrays of this'//  &
                    ' run and was not restored; the alternation keeps'//  &
                    ' its refusal.'
               entry_state = alternation_running
            endif
         endif
         if (entry_state .eq. coupled_block_entry) then
            ! In the order of rebuild_state_from_checkpoint: the composition
            ! of the snapshot first, since get_species_densities refreshes
            ! the caloric mixture (nk_per_mass, x_h2, molecular_cell) that
            ! U_to_W reads; then the boundary on the restored interior; the
            ! primitive state and the temperature last.
            rho = u(1,:)
            call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,      &
                                       nheiii,nheiTR,nm,ne,n_tot)
            call Apply_BC(u)
            call U_to_W(u,W)
            rho = W(1,:);  v = W(2,:);  p = W(3,:);  E = u(3,:)
            call comp_T_from_p(p,n_tot,ne,T)
            handed_over  = .true.
            block_now    = .true.
            ! From here the transported balances are unknowns of the
            ! Newton vector, so the state this run writes came out of the
            ! block and its carrier_newton token must say so.
            carrier_rows_entered_newton = .true.
            outer_ending = outer_running
            ! The count of consecutive passes without a fall is the one
            ! of the pass that DECLARES the stall; the count of
            ! consecutive bound endings is the one of the pass that
            ! produced the entry state, which is where a relaxation last
            ! ran. The two are counted on different passes because they
            ! are statements about different halves of the alternation.
            n_no_fall_at_handover = n_no_fall
            n_no_fall    = 0
            n_bound_endings = entry_snapshot%evidence%n_bound_endings
            write(*,'(A,I0,A,I0,A)') ' (EXHALE_main) outer pass ',        &
                 it_diff, ': HANDOVER to the coupled block, from the'//   &
                 ' state of pass ', entry_snapshot%evidence%pass,         &
                 '. The joint distance of the state has not fallen in'
            write(*,'(A,I0,A,I0,A)') '    ', n_no_fall_at_handover,       &
                 ' consecutive passes and the carrier relaxation ended'// &
                 ' on the composition movement bound in ',                &
                 n_bound_endings, ' consecutive passes, so the'//         &
                 ' composition the carrier rows need is outside the'
            write(*,'(A,ES10.3,A)') '    range in which holding the'//    &
                 ' wind is admissible. The remaining passes solve the'//  &
                 ' wind and the transported balances as one block, on'//  &
                 ' the scaled trust region, at a movement bound of ',     &
                 entry_snapshot%evidence%movement_bound,                  &
                 ' no longer read.'
            write(*,'(A,A)') '    the relaxation of that pass ended on ', &
                 trim(entry_snapshot%evidence%carrier_outcome_text)
            write(*,'(A,ES10.3,A,ES10.3,A,ES9.2)') '    the carrier'//    &
                 ' balance of the entry state, re-evaluated here, reads', &
                 cres_entry, ' against the recorded ',                    &
                 entry_snapshot%evidence%carrier_residual,                &
                 ', a relative distance of ', cgap_entry
            write(*,'(A,ES9.2)') '    the two agree within the bound'//   &
                 ' one operator at one state is held to,',                &
                 coupled_entry_residual_rel_tol
            if (entry_snapshot%evidence%element_residual_available)       &
               write(*,'(A,ES10.3,A,ES10.3,A,ES9.2)') '    the'//         &
                    ' elemental transport balance reads', eres_entry,     &
                    ' against the recorded ',                             &
                    entry_snapshot%evidence%element_residual,             &
                    ', a relative distance of ', egap_entry
            write(*,'(A,A,A,ES10.3,A,ES10.3,A,I0)') '    the entry'//     &
                 ' that refuses the state is ', trim(sp_name),            &
                 ', measure ', sp_meas, ' against ', sp_tol,              &
                 ' at cell ', sp_cell
         else if (carrier_newton_on_stall .and. .not. handed_over .and.   &
                  outer_ending .eq. outer_no_progress) then
            ! The alternation stopped and the block was NOT entered: the
            ! reason is named, so a refusal is never read as an option
            ! that did not exist.
            write(*,'(A,A)') '    the coupled block was not entered: ',   &
                 trim(coupled_entry_refusal_text(entry_why))
         endif

         ! ---- THE STATE THE NEXT PASS STARTS FROM, KEPT ON DISK ----
         ! Every pass after which the iteration goes on publishes the state
         ! the next pass will consume -- the accepted composition update of
         ! this pass, or the entry state of the coupled block where the
         ! handover above restored it -- as one generation
         ! output/pass_state/<state_id>/, named by output/pass_state/current,
         ! so that a run stopped from outside keeps its last completed pass
         ! (write_state_of_the_pass). A pass that ends the iteration
         ! writes nothing here: the run writes its final state next, and the
         ! last pass of the budget takes no update, so its state is that
         ! final state.
         if (outer_ending .eq. outer_running .and. it_diff .lt. pass_cap)  &
            call write_state_of_the_pass(it_diff, trust_pass, comp_omega)

         ! ---- THE ENDING OF THIS PASS, NAMED ----
         if (outer_ending .eq. outer_certified) then
            jfnk_info = 0
            write(*,'(A,I0,A)') ' (EXHALE_main) outer pass ', it_diff,   &
                 ': ACCEPTED -- every active equation of this state is'// &
                 ' within its own tolerance.'
            call certification_report_write(cert_now,                     &
                 'accepted state of the stationary outer iteration')
            return
         else if (outer_ending .eq. outer_element_update_refused) then
            jfnk_info = 1
            write(*,'(A,I0,A)') ' (EXHALE_main) outer pass ', it_diff,   &
                 ': REFUSED -- the element composition relaxation found'// &
                 ' no admissible advance and its entry composition was'//  &
                 ' restored, so no further pass could differ from this'//  &
                 ' one.'
            return
         else if (outer_ending .eq. outer_composition_closure_refused) then
            jfnk_info = 1
            write(*,'(A,I0,A)') ' (EXHALE_main) outer pass ', it_diff,   &
                 ': REFUSED -- a sweep of the composition update refused'//&
                 ' its mass projection; the state the update was entered'//&
                 ' with is restored.'
            return
         else if (outer_ending .eq. outer_no_converged_wind) then
            jfnk_info = hydro_info
            write(*,'(A,I0,A,I0,A)') ' (EXHALE_main) outer pass ',        &
                 it_diff, ': REFUSED -- the hydrodynamic solve failed'//  &
                 ' (info ', hydro_info, ') and no solve of this'//        &
                 ' alternation has converged, also when solved again'//   &
                 ' from its own iterate, so there is no wind to'//        &
                 ' return to and no composition update can be taken on'// &
                 ' one. The state handed back is the solve''s iterate,'// &
                 ' with its flag.'
            return
         else if (outer_ending .eq. outer_failed_update_unshortenable) then
            jfnk_info = hydro_info
            write(*,'(A,I0,A,I0,A,I0,A)') ' (EXHALE_main) outer pass ',   &
                 it_diff, ': REFUSED -- the hydrodynamic solve failed'//  &
                 ' (info ', hydro_info, '), the wind converged on pass ', &
                 pass_wind_conv, ' was restored with its composition,'//  &
                 ' and no step length of the update the solve consumed'// &
                 ' can be shortened, so the next pass would repeat this'//&
                 ' one. The state handed back is that restored wind, NOT'//&
                 ' accepted.'
            return
         else if (outer_ending .eq. outer_no_progress) then
            jfnk_info = 1
            write(*,'(A,I0,A,I0,A)') ' (EXHALE_main) outer pass ',        &
                 it_diff, ': REFUSED -- the joint distance of the state'//&
                 ' (its largest entry over its own tolerance) has not'//   &
                 ' fallen in ', n_no_fall, ' consecutive'//                &
                 ' passes; the alternation is not approaching a joint'//   &
                 ' fixed point at these step lengths.'
            write(*,'(A,ES10.3,A,ES10.3,A,A,A,I0)') '    it stands'//     &
                 ' at ', sp_meas, ' against ', sp_tol, ' (',              &
                 trim(sp_name), ') at cell ', sp_cell
            return
         endif
      enddo

      ! ---- THE PASS BUDGET ENDED WITHOUT AN ACCEPTED STATE ----
      ! The state handed back is the refreshed state of the last
      ! hydrodynamic solve. It is not accepted, and the entry that refuses
      ! it is named, so that the next budget, omega or movement bound is
      ! chosen against an equation and a cell.
      outer_ending = outer_pass_budget
      jfnk_info    = 1
      outer_ended_at_pass_cap = .true.
      ! THE WIND REGION OF THE STATE HANDED BACK. With the region "all" the
      ! state of the last pass is judged on the wind region as well; within
      ! tolerance there, the iteration ends as a wind-region acceptance and
      ! the certification of the state written records certified_in_wind.
      ! A restored wind is not the state the last certification measured,
      ! so it is not admitted.
      if (cert_gate_all_cells .and. .not. wind_restored .and.          &
          cert_now%certified_wnd) then
         jfnk_info = 0
         call certification_admit_wind_verdict(.true.)
         ! The verdict the certification of the state written will take,
         ! stated on this pass's report so that its print reads it.
         cert_now%region    = cert_region_in_wind
         cert_now%certified = .true.
         cert_now%n_failing = cert_now%n_failing_wnd
         write(*,'(A,I0,A)') ' (EXHALE_main) all-cell convergence was NOT'//&
              ' reached in ', pass_cap, ' outer passes; the wind region'// &
              ' is converged and the state is accepted there.'
         call write_wind_acceptance_details(cert_now)
         call certification_report_write(cert_now,                        &
              'state of the last outer pass, accepted on the wind region')
         return
      endif
      if (wind_restored) write(*,'(A,I0,A)') ' (EXHALE_main) the solve'//  &
           ' of the last pass failed; the state handed back is the wind'// &
           ' converged on pass ', pass_wind_conv, ', restored with its'//  &
           ' composition, NOT accepted.'
      write(*,'(A,I0,A,I0,A)') ' (EXHALE_main) the stationary outer'//    &
           ' iteration spent its budget of ', pass_cap, ' passes'//       &
           ' without an accepted state: ', cert_now%n_failing,            &
           ' active equations refuse it.'
      if (ref_cell .gt. 0) then
         write(*,'(A,A,A,ES10.3,A,ES10.3,A,I0,A,F8.4)') '    worst'//     &
              ' refusing entry: ', trim(ref_name), ', measure ',          &
              ref_meas, ' against ', ref_tol, ' at cell ', ref_cell,      &
              ', r =', r(ref_cell)
      else
         write(*,'(A)') '    no measured row carries the refusal.'
      endif
      if (n_unjudged .gt. 0)                                              &
         write(*,'(A,I0,A,A,A,A)') '    and ', n_unjudged, ' active'//    &
              ' equations could not be judged on this state, the first'// &
              ' of them ', trim(unjudged_name), ': ', trim(unjudged_why)
      if (cert_now%n_no_chem_root .ne. 0)                                 &
         write(*,'(A,I0,A)') '    and ', cert_now%n_no_chem_root,         &
              ' cells hold a composition that is not a root of the'//     &
              ' chemical network.'
      call certification_report_write(cert_now,                           &
           'state of the last outer pass, NOT accepted')

      end subroutine steady_wind_with_element_diffusion


      subroutine write_diffusion_pass_profile(pass)
      ! Diagnostic (EXHALE_DIFFUSION_CHECK=1): append the element ratio and
      ! the mass flux of one outer pass to output/diffusion_pass_profiles.txt.
      ! Written so that successive passes can be compared directly -- the
      ! question a non-converging outer loop raises is whether it is cycling
      ! between two states or wandering, and that is a question about the
      ! profiles, not about the scalar drift.
      integer, intent(in) :: pass
      real*8, dimension(1-Ng:N+Ng) :: heh_l
      real*8 :: nh_l, x2_l
      logical, save :: dpp_opened = .false.
      integer :: j, uu
      logical :: first

      heh_l = element_ratio_HeH(f_sp)
      uu    = 773
      first = (pass .eq. 1) .and. (.not. dpp_opened)
      dpp_opened = .true.
      if (first) then
         open(unit=uu, file=trim(output_dir)//'diffusion_pass_profiles.txt',          &
              status='replace')
         write(uu,'(A)') '# outer-pass composition profiles '//            &
              '(EXHALE_DIFFUSION_CHECK=1)'
         write(uu,'(A)') '# columns: pass  r[Rp]  (He/H)/HeH  '//          &
              'r^2 rho v [n0 mH cm/s Rp^2]  T[K]  x_H2[2nH2/nH]  '//      &
              'n_H3p[cm^-3]  n_HeII[cm^-3]  n_e[cm^-3]'
      else
         open(unit=uu, file=trim(output_dir)//'diffusion_pass_profiles.txt',          &
              status='old', position='append')
      endif
      do j = 1, N
         ! The carrier partition belongs here too: with the molecular
         ! carriers transported it is the composition the outer loop is
         ! iterating on, and a scalar drift cannot say whether the passes
         ! cycle or wander.
         nh_l  = rho(j)*n0*(f_sp(j,1) + f_sp(j,2)                         &
               + 2.0d0*(f_sp(j,isp_H2) + f_sp(j,isp_H2p))                 &
               + 3.0d0*f_sp(j,isp_H3p) + f_sp(j,isp_HeHp))
         x2_l  = 2.0d0*rho(j)*n0*f_sp(j,isp_H2)/max(nh_l, 1.0d-99)
         write(uu,'(I5,8ES16.7)') pass, r(j), heh_l(j)/HeH,               &
              r(j)**2*rho(j)*v(j), T(j)*T0, x2_l,                         &
              rho(j)*n0*f_sp(j,isp_H3p), nheii(j)*n0, ne(j)*n0
      enddo
      close(uu)

      end subroutine write_diffusion_pass_profile


      subroutine write_stage_state(pass, stage, with_residual)
      ! THE STATE THE STATIONARY ALTERNATION HOLDS AT A NAMED STAGE OF ONE
      ! PASS (EXHALE_STAGE_EXPORT=1, default off).  Four stages, in the
      ! order of a pass: hydro_entry, before the hydrodynamic solve (from the
      ! second pass on, the state the previous composition update handed
      ! over); hydro_return, the state the solve returned after the
      ! ionization sweep that follows it, written before its disposition is
      ! acted on and therefore uncertified (it may be a failed iterate or a
      ! state whose refresh refused its mass projection); certification, the joint test, with its residual
      ! rows; composition_return, after the element and carrier updates and
      ! the rebuild of p and T at the fixed conserved state (the default),
      ! or of E and T at the held rho, v and p under "Composition update
      ! holds: pressure", which the file then states in its header.  The label
      ! names the state, where a count of assemblies would not: probes and
      ! trial evaluations also assemble.  The calls at hydro_entry and at
      ! the certification ask conservation_budget for the next assembly
      ! under the same name.
      !
      ! It writes the arrays as the driver holds them and calls nothing that
      ! sets a module variable, so a run with the export on follows the
      ! trajectory of a run without it.  One file for each pass and stage,
      ! output/stage_state_p<pass>_<stage>.txt, every row including ghosts.
      integer, intent(in)          :: pass
      character(len=*), intent(in) :: stage
      logical, intent(in)          :: with_residual
      character(len=8192) :: fname
      integer :: uu, j, ios

      write(fname,'(A,I3.3,A,A,A)') trim(output_dir)//'stage_state_p', pass, '_',    &
                                    trim(stage), '.txt'
      open(newunit=uu, file=trim(fname), status='replace',               &
           action='write', iostat=ios)
      if (ios .ne. 0) then
         write(*,'(A)') ' (EXHALE_main) cannot open '//trim(fname)//      &
              '; the stage is not exported'
         return
      endif
      write(uu,'(A)') '# EXHALE stage state (EXHALE_STAGE_EXPORT=1)'
      write(uu,'(A,I0,A,A)') '# pass ', pass, ', stage ', trim(stage)
      write(uu,'(A)') '# the arrays the stationary alternation holds at'// &
           ' this stage: densities in cm^-3, T in K; rho, v, p, heat,'//   &
           ' cool, u and R in code units'
      ! heat and cool are those of the last cycle of the chemistry closure
      ! at the held pressure, taken at the temperature of that cycle.
      if (composition_update_holds_pressure .and.                         &
          trim(stage) .eq. 'composition_return') then
         write(uu,'(A)') '# the composition update held rho, v and p of'// &
              ' every cell; T and E (u3) were rebuilt at the new'//       &
              ' composition ("Composition update holds: pressure")'
         write(uu,'(A)') '# the eliminated species were closed at the'//  &
              ' held pressure; heat and cool are those of the last'//     &
              ' cycle of that closure'
      endif
      if (with_residual) then
         write(uu,'(A)') '# columns: j r[Rp] rho v p T[K] heat cool'//    &
              ' n_tot n_e n_HI n_HII n_HeI n_HeII n_HeIII n_He23S n_H2'//  &
              ' n_H2+ n_H3+ n_HeH+ u1 u2 u3 R_mass R_momentum R_energy'
      else
         write(uu,'(A)') '# columns: j r[Rp] rho v p T[K] heat cool'//    &
              ' n_tot n_e n_HI n_HII n_HeI n_HeII n_HeIII n_He23S n_H2'//  &
              ' n_H2+ n_H3+ n_HeH+ u1 u2 u3'
      endif
      do j = 1-Ng, N+Ng
         write(uu,'(I5,22ES17.9)', advance='no') j, r(j), rho(j), v(j),   &
              p(j), T(j)*T0, heat(j), cool(j), n_tot(j)*n0, ne(j)*n0,     &
              nhi(j)*n0, nhii(j)*n0, nhei(j)*n0, nheii(j)*n0,             &
              nheiii(j)*n0, nheiTR(j)*n0,                                 &
              rho(j)*n0*f_sp(j,isp_H2), rho(j)*n0*f_sp(j,isp_H2p),        &
              rho(j)*n0*f_sp(j,isp_H3p), rho(j)*n0*f_sp(j,isp_HeHp),      &
              u(1,j), u(2,j), u(3,j)
         if (with_residual) write(uu,'(3ES17.9)', advance='no')           &
              Rres(1,j), Rres(2,j), Rres(3,j)
         write(uu,'(A)') ''
      enddo
      close(uu)
      end subroutine write_stage_state


      subroutine write_state_of_the_pass(pass_now, bound_now, omega_now)
      ! THE STATE ONE OUTER PASS HANDS TO THE NEXT, published as a
      ! restartable pair in one generation of output/pass_state/
      ! (publish_pass_state_generation, write_output.f90).
      !
      ! WHAT IS WRITTEN IS WHAT THE NEXT PASS CONSUMES: the conserved state u
      ! and the composition f_sp, since the hydrodynamic solve of the next
      ! pass is entered with that pair and nothing else. The primitive state
      ! and the densities are formed from it here in the order of
      ! rebuild_state_from_checkpoint -- the composition first, because the
      ! pressure of a molecular cell is the inverse of the caloric equation
      ! of state of that cell's mixture and get_species_densities is what
      ! refreshes the mixture; then U_to_W; then T = p/(n_tot + n_e) -- into
      ! arrays of this routine, not into the driver's. The boundary is not
      ! rebuilt: the ghost rows a file carries are not read by a restart,
      ! which derives them from the column and the reservoir (load_IC).
      !
      ! NOTHING HERE IS READ BY THE RUN AFTERWARDS. get_species_densities
      ! rewrites the caloric mixture and n_part_cell1, and both are put back
      ! as they were found; the certification pair, nmol_eq and nox_eq are
      ! put back by the writer. So a run follows the same trajectory, and
      ! writes the same final state, with the pass state written or not.
      !
      ! The pass line of the files records, beside the pass, the carrier
      ! movement bound and the element under-relaxation factor the
      ! iteration will use next: a restart from the pair starts from the
      ! run's own settings (EXHALE_CARRIER_TRUST, EXHALE_DIFF_OMEGA
      ! restore these by hand).
      integer, intent(in) :: pass_now
      real*8,  intent(in) :: bound_now, omega_now
      real*8 :: W_pass(3,1-Ng:N+Ng), T_pass(1-Ng:N+Ng)
      real*8, dimension(1-Ng:N+Ng) :: nhi_pass, nhii_pass, nhei_pass,     &
                                      nheii_pass, nheiii_pass,            &
                                      nheiTR_pass, ne_pass, ntot_pass
      real*8 :: nm_pass(1-Ng:N+Ng,n_mion)
      type(caloric_mixture_record) :: mixture_hold
      real*8 :: npart1_hold, t_write_start
      character(len=200) :: pass_state_text
      character(len=24)  :: bound_text, omega_text
      character(len=96)  :: pass_state_id
      logical :: pair_written

      t_write_start = omp_get_wtime()
      call hold_caloric_mixture(mixture_hold)
      npart1_hold = n_part_cell1
      nhei_pass = 0.0d0;  nheii_pass = 0.0d0;  nheiii_pass = 0.0d0
      nheiTR_pass = 0.0d0
      call get_species_densities(u(1,:), f_sp, nhi_pass, nhii_pass,       &
                                 nhei_pass, nheii_pass, nheiii_pass,      &
                                 nheiTR_pass, nm_pass, ne_pass, ntot_pass)
      call U_to_W(u, W_pass)
      call comp_T_from_p(W_pass(3,:), ntot_pass, ne_pass, T_pass)
      write(bound_text,'(ES23.16)') bound_now
      write(omega_text,'(ES23.16)') omega_now
      write(pass_state_text,'(A,I0,A,A,A)') 'pass_snapshot pass=',          &
           pass_now, ' carrier_movement_bound='//trim(adjustl(bound_text)),&
           ' element_omega='//trim(adjustl(omega_text)),                  &
           ' (the state after the composition update of this pass;'//     &
           ' not certified)'
      call publish_pass_state_generation(pass_now, trim(pass_state_text), &
                                 W_pass(1,:), W_pass(2,:), W_pass(3,:),   &
                                 T_pass, heat, cool, nhi_pass, nhii_pass, &
                                 nhei_pass, nheii_pass, nheiii_pass,      &
                                 nheiTR_pass, nm_pass, f_sp, pair_written,&
                                 pass_state_id, u)
      call restore_caloric_mixture(mixture_hold)
      n_part_cell1 = npart1_hold
      if (pair_written)                                                   &
         write(*,'(A,I0,A,F8.3,A)') '    state of pass ', pass_now,       &
              ' published as '//trim(output_dir)//'pass_state/'//trim(pass_state_id)//   &
              ' (', omp_get_wtime() - t_write_start, ' s)'
      end subroutine write_state_of_the_pass


      subroutine hold_state_before_composition_update(W_hold, E_hold)
      ! The state the composition update of the stationary alternation is
      ! entered at, in the form "Composition update holds: pressure"
      ! restores after it: the primitive array of u at the composition
      ! installed now, and the total energy density E.
      !
      ! THE CALORIC MAPS ARE REFRESHED FIRST. The pressure of a molecular
      ! cell is the inverse of the caloric equation of state of that cell's
      ! mixture, and only get_species_densities writes the arrays that map
      ! reads; refreshing them from the (rho, f_sp) the joint test was taken
      ! on makes W_hold(3,:) the pressure that state's rows were assembled
      ! with. On a composition they already describe, the refresh returns
      ! the same numbers.
      real*8, intent(out) :: W_hold(3,1-Ng:N+Ng), E_hold(1-Ng:N+Ng)

      rho = u(1,:)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,           &
                                 nheiii,nheiTR,nm,ne,n_tot)
      call U_to_W(u, W_hold)
      E_hold = u(3,:)
      end subroutine hold_state_before_composition_update


      subroutine rebuild_energy_at_held_pressure(pass_now, W_hold, E_hold, &
                                                 refused)
      ! "Composition update holds: pressure": keep rho, rho v and p of
      ! the certified state while composition changes. Recompute
      ! T = p/(n_tot + n_e) and
      ! E = (rho v)^2/(2 rho) + (rho e)(rho,p; new composition)
      ! with the mixture caloric equation of state. Holding p preserves the
      ! near-hydrostatic base face. Close eliminated chemistry at this T on
      ! the fixed-pressure pair using chem_cycle_tol/chem_cycles_max; undo
      ! a nonfinite sweep. If p already agrees bitwise, leave E untouched.
      ! Rebuild ghosts with Apply_BC and derive W and T from the new u.
      ! THE RECORD, one block for each pass. The energy the rebuild adds,
      ! the sum over the physical cells of (E_new - E_hold) V_j with V_j the
      ! shell volume of the cell (spherical_cell_volume, R_p^3 per
      ! steradian, with E in the code unit p0), also as a fraction of the
      ! thermal energy of the domain; the closure's cycles and increments;
      ! the largest relative pressure step the fixed-energy contract would
      ! have handed over (u unchanged, at the composition the relaxations
      ! returned); the largest relative departure of the rebuilt pressure
      ! from the held one (the precision of the inverse caloric map); and
      ! both for the first three cells. The rebuild is a change of the
      ! relaxation path and not of the stationary equations: at a fixed
      ! point the composition does not move, nothing is rebuilt and the
      ! sum is zero.
      ! See ../EXHALE_v1.00/md/lhs1140b_composition_update_pressure_20260924.md section 1.
      integer, intent(in) :: pass_now
      real*8,  intent(in) :: W_hold(3,1-Ng:N+Ng), E_hold(1-Ng:N+Ng)
      ! A sweep refused its mass projection or imposed input: nothing is
      ! rebuilt, the relaxed composition is put back, and the caller
      ! restores the state the update was entered with.
      logical, intent(out) :: refused
      real*8  :: W_fixed_energy(3,1-Ng:N+Ng), W_after_closure(3,1-Ng:N+Ng)
      real*8  :: p_held(1-Ng:N+Ng), T_cycle(1-Ng:N+Ng)
      real*8  :: f_sp_relaxed(1-Ng:N+Ng,n_species)
      real*8  :: dE_domain, Eth_domain, vol_cell, rel_now
      real*8  :: dp_step_worst, dp_held_worst
      real*8  :: closure_dT, closure_dT_first
      integer :: jcell, n_rebuilt_cells, j_step_worst, j_held_worst
      integer :: n_pressure_moved, kcycle, closure_cycles
      logical :: closure_ok
      character(len=48) :: closure_text
      type(ioniz_eq_ledger) :: ledger_held

      refused = .false.
      ! The caloric maps of the composition the relaxations returned, and
      ! the pressure the unchanged u has under them.
      rho = u(1,:)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,           &
                                 nheiii,nheiTR,nm,ne,n_tot)
      call U_to_W(u, W_fixed_energy)
      n_pressure_moved = count(W_fixed_energy(3,1:N) .ne. W_hold(3,1:N))
      if (n_pressure_moved .eq. 0) then
         write(*,'(A,I0,A)') '    composition update held the pressure'// &
              ' (pass ', pass_now, '): the update moved no cell''s'//      &
              ' pressure; nothing rebuilt'
         return
      endif

      ! The chemistry of the new composition, closed at the held pressure.
      p_held           = W_hold(3,:)
      f_sp_relaxed     = f_sp
      closure_ok       = .false.
      closure_text     = 'the cycle budget was spent'
      closure_cycles   = 0
      closure_dT       = 0.0d0
      closure_dT_first = 0.0d0
      call comp_T_from_p(p_held,n_tot,ne,T)
      do kcycle = 1, chem_cycles_max
         T_cycle = T
         call ioniz_eq(T,rho,f_sp,heat,cool,eta,ledger_held,            &
                       transported_state_is_trial=.true.)
         closure_cycles = kcycle
         if (ledger_held%n_invalid_imposed .gt. 0) then
            call report_invalid_transported_partition(                 &
                 'the chemistry closed at the held pressure',ledger_held)
            f_sp = f_sp_relaxed
            call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,   &
                                       nheiii,nheiTR,nm,ne,n_tot)
            refused = .true.
            return
         endif
         if (ledger_held%n_projection_refused .gt. 0) then
            call report_refused_mass_projection('the chemistry closed at'// &
                 ' the held pressure', ledger_held)
            f_sp = f_sp_relaxed
            call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,     &
                                       nheiii,nheiTR,nm,ne,n_tot)
            refused = .true.
            return
         endif
         if (ledger_held%n_nonfinite .gt. 0 .or.                          &
             .not. every_species_is_finite(f_sp)) then
            f_sp = f_sp_relaxed
            call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,     &
                                       nheiii,nheiTR,nm,ne,n_tot)
            call comp_T_from_p(p_held,n_tot,ne,T)
            closure_text = 'NOT FINITE: the relaxed composition kept'
            exit
         endif
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,        &
                                    nheiii,nheiTR,nm,ne,n_tot)
         call comp_T_from_p(p_held,n_tot,ne,T)
         closure_dT = maxval(abs(T(1:N) - T_cycle(1:N))                   &
                             /max(T(1:N), 1.0d-300))
         if (kcycle .eq. 1) closure_dT_first = closure_dT
         if (closure_dT .lt. chem_cycle_tol) then
            closure_ok   = .true.
            closure_text = 'closed'
            exit
         endif
      enddo

      ! E at the held pressure, in every cell where u does not already
      ! carry it.
      call U_to_W(u, W_after_closure)
      n_rebuilt_cells = 0
      do jcell = 1, N
         if (W_after_closure(3,jcell) .ne. W_hold(3,jcell)) then
            u(3,jcell) = 0.5d0*u(2,jcell)*u(2,jcell)/u(1,jcell)           &
                       + energy_density_from_pressure(jcell, u(1,jcell),  &
                                                      W_hold(3,jcell))
            n_rebuilt_cells = n_rebuilt_cells + 1
         endif
      enddo
      call Apply_BC(u)
      call U_to_W(u,W)
      rho = W(1,:);  v = W(2,:);  p = W(3,:);  E = u(3,:)
      call comp_T_from_p(p,n_tot,ne,T)

      dE_domain     = 0.0d0
      Eth_domain    = 0.0d0
      dp_step_worst = 0.0d0;  j_step_worst = 0
      dp_held_worst = 0.0d0;  j_held_worst = 0
      do jcell = 1, N
         vol_cell   = spherical_cell_volume(jcell)
         dE_domain  = dE_domain + (u(3,jcell) - E_hold(jcell))*vol_cell
         Eth_domain = Eth_domain + (E_hold(jcell)                         &
                    - 0.5d0*u(2,jcell)*u(2,jcell)/u(1,jcell))*vol_cell
         rel_now = abs(W_fixed_energy(3,jcell) - W_hold(3,jcell))         &
                   /W_hold(3,jcell)
         if (rel_now .gt. dp_step_worst) then
            dp_step_worst = rel_now;  j_step_worst = jcell
         endif
         rel_now = abs(p(jcell) - W_hold(3,jcell))/W_hold(3,jcell)
         if (rel_now .gt. dp_held_worst) then
            dp_held_worst = rel_now;  j_held_worst = jcell
         endif
      enddo
      write(*,'(A,I0,A,I0,A,I0,A)') '    composition update held the'//   &
           ' pressure (pass ', pass_now, '): E rebuilt in ',              &
           n_rebuilt_cells, ' of ', N, ' cells'
      write(*,'(A,A,A,I0,A,ES10.3,A,ES10.3)') '      chemistry at the'//  &
           ' held pressure: ', trim(closure_text), ' in ', closure_cycles, &
           ' cycle(s); max |dT|/T of the first cycle', closure_dT_first,  &
           ', of the last', closure_dT
      write(*,'(A,ES11.3,A,ES11.3,A,ES10.3,A)') '      energy the'//      &
           ' rebuild adds: sum of dE V =', dE_domain, ' (code units per'//&
           ' sr; ', dE_domain*p0*R0**3*4.0d0*pi, ' erg over 4 pi sr), ',  &
           dE_domain/max(abs(Eth_domain), tiny(1.0d0)),                   &
           ' of the thermal energy of the domain'
      write(*,'(A,ES10.3,A,I0,A,ES10.3,A,I0)') '      |dp|/p the'//      &
           ' fixed-energy contract would have handed over: largest',      &
           dp_step_worst, ' at cell ', j_step_worst,                      &
           '; rebuilt against held p: largest', dp_held_worst,            &
           ' at cell ', j_held_worst
      write(*,'(A,3ES11.3,A,3ES11.3)') '      cells 1-3, (p - p_held)/'// &
           'p_held at fixed energy:',                                     &
           (W_fixed_energy(3,jcell)/W_hold(3,jcell) - 1.0d0, jcell = 1, 3),&
           '; as rebuilt:', (p(jcell)/W_hold(3,jcell) - 1.0d0, jcell = 1, 3)
      end subroutine rebuild_energy_at_held_pressure


      subroutine composition_extrapolated_by_secant(u_entry, f_sp_entry,  &
                     step_allowed, pair_last_held, pair_now_usable,        &
                     f_sp_relaxed_last, f_sp_change_last,                  &
                     y_elem_relaxed_last, y_elem_change_last,              &
                     factor_cap, count_trust, count_entry,                 &
                     f_sp_extrapolated, measured, ratio_defined, applied,  &
                     secant_gamma, secant_lambda, secant_alignment,        &
                     secant_decrease, secant_entry_gap, step_ratio,        &
                     displacement, secant_kappa, secant_limit,             &
                     secant_verdict)
      ! THE SECANT EXTRAPOLATION OF THE COMPOSITION OF THE STATIONARY
      ! ALTERNATION ("Composition extrapolation: secant", default none).
      !
      ! WHAT IS ITERATED. One outer pass of steady_wind_with_element_diffusion
      ! is a map g = G(x) of the composition: x = the composition the
      ! composition half of the pass is entered with (f_sp_update_entry, the
      ! refreshed state of the solve), g = the composition the element and
      ! carrier relaxations return at that wind (f_sp here). The plain
      ! alternation hands g to the next solve. Near the stationary state the
      ! error of that fixed-point iteration is dominated by one slowly
      ! decaying mode (MEASURED on the LHS 1140 b He/H sequence: the H2+
      ! carrier row at r = 1.019 R_p falls by a factor 0.936 a pass at He/H
      ! 22.2 and 0.954 at 21.2, over 125 and over 150 passes). THE MODE IS
      ! AN OSCILLATION: the ratio of successive composition changes measured
      ! here is NEGATIVE, lambda = -0.89 at He/H 22.2 and -0.91 at 21.2
      ! (replays of 2026-11-25), so the composition overshoots the fixed
      ! point by a little less each pass.
      !
      ! THE METHOD: Anderson mixing of type II and depth 1, the secant form
      ! of the Aitken / Irons-Tuck relaxation. From this pass's pair
      ! (x_k, g_k) and the stored pair of the last one,
      !    r_k = g_k - x_k,   dr = r_k - r_{k-1},   dg = g_k - g_{k-1},
      !    gamma = <dr, r_k>/<dr, dr>,   s = -gamma dg,
      !    x_{k+1} = g_k + kappa s = (1 - kappa gamma) g_k + kappa gamma g_{k-1},
      ! with 0 < kappa <= 1 the only bound. For a single linear mode of
      ! ratio lambda, after a plain pass gamma = lambda/(lambda - 1) and
      ! kappa = 1 lands on the fixed point; the composition handed on then
      ! lies 1/(1 - lambda) plain steps |r_k| from x_k: 15.6 for lambda =
      ! 0.936, but 0.53 for the measured lambda = -0.89, where the step is a
      ! weighted mean of the last two relaxed compositions (weights 0.53 and
      ! 0.47), not a long extrapolation. lambda = gamma/(gamma - 1) is
      ! printed every pass ("ratio undefined" at gamma = 1); after an
      ! extrapolated pass it is an estimate from the residuals at two
      ! sampled states, not the error ratio of that step.
      !
      ! THE INNER PRODUCT is taken over the independent part of the
      ! composition only, physical cells, equal weights: every transported
      ! carrier column (carrier_species_index of each solved carrier), each
      ! divided by its maximum over the column of g_k, and, where helium
      ! diffuses, the element mass fractions (element_mass_fractions), each
      ! divided by its reservoir value (helium: the input He/H as a mass
      ! fraction, X_base of relax_element_composition; a diffusing trace
      ! metal: its base cell). Each component is scaled before any product
      ! is formed, and <dr, dr> and <dr, r_k> are summed from dr itself, so
      ! neither a small column maximum nor two nearly equal residuals lose
      ! the estimate; a sum that is not finite, or a <dr, dr> not resolved
      ! against the residuals, is no estimate and the pass is plain. The
      ! eliminated species are not in the product: they are closed again
      ! from the others.
      !
      ! THE STEP IS APPLIED TO EVERY SPECIES COLUMN of the physical cells as
      ! the affine combination above, whose weights sum to one, so every
      ! constraint linear in f_sp -- the H and He nucleus totals of a cell,
      ! the mass closure, the stage sums -- is the same combination of the
      ! two inventories and holds to rounding. Not logarithmic (that breaks
      ! those sums) and no component is clipped (that breaks the affine
      ! property). The upper ghosts take the outflow continuation and the
      ! lower ones keep the reservoir prescription
      ! (composition_closed_at_fixed_energy).
      ! It is formed as g_k + kappa s, the expression the positivity bound
      ! and the trial particle count use, and checked as realized
      ! (mixed_composition_formed, module composition_mixing; the same rule
      ! as composition_mixed_by_anderson states).
      !
      ! WHEN A PASS IS EXTRAPOLATED (all must hold; otherwise the pass is
      ! plain and hands on g_k, as without the key):
      !  - step_allowed (decided by the caller): the key is on, the
      !    alternation runs and this is not the last pass, the solve
      !    converged (info = 0) and no wind was restored on this pass, the
      !    carrier relaxation ended on its fixed point or its step budget
      !    (never on the movement bound), the element relaxation did not
      !    fail, and the factor cap has not fallen below 2;
      !  - pair_last_held: the stored pair is valid and was taken at the
      !    same omega and movement bound (the caller drops it on a change of
      !    either, and when the joint distance rose after an extrapolated
      !    step). A call starts without one, so a new history needs two map
      !    evaluations before its first step;
      !  - an estimate exists (finite, resolved: above);
      !  - lambda < 1, i.e. gamma < 1, and either |r_k| < |r_{k-1}| (the
      !    residual falls) or the mode is an oscillation with
      !    secant_growing_lambda_min <= lambda < 0 (a growing oscillation
      !    is extrapolated like a decaying one). A ratio near +1 may mark a
      !    turning point of the stationary family, which no extrapolation
      !    crosses;
      !  - the two residuals describe one mode: |r_k - q r_{k-1}| <= 0.1
      !    |r_k| with q = <r_{k-1}, r_k>/<r_{k-1}, r_{k-1}>
      !    (secant_alignment_max).
      ! VALIDITY: one dominant real mode, the same over two passes, with
      ! -3 <= lambda < 1. MEASURED on the LHS 1140 b He/H sequence: the
      ! mode is an oscillation whose ratio passes -1 near He/H 18.5 (-0.93
      ! to -1.04 there, -1.01 to -1.06 at He/H 17), where the plain
      ! alternation no longer converges at all; the secant step converged
      ! He/H 17 in 13 passes (replay of 2026-11-25). Two competing modes or
      ! a moving binding cell fail the alignment test. A monotone mode with
      ! a growing residual, or an oscillation faster than lambda = -3, is
      ! refused and not covered.
      ! "Composition update holds: pressure" is refused at input: its
      ! rebuild does not report whether the chemistry of a proposed
      ! composition closed.
      !
      ! THE BOUNDS, each by shrinking the one scalar kappa (the smallest
      ! wins and is printed as the bound that set it):
      !  - the step cap: kappa |s| <= (factor_cap - 1) |r_k| (factor_cap 20
      !    at the start of a call, halved at each solve that fails on an
      !    extrapolated composition). It limits how far a mode estimate
      !    from two residuals is trusted; 1 + kappa |s|/|r_k| bounds the
      !    displacement from x_k in units of |r_k| from above, and the
      !    displacement itself is printed beside it;
      !  - positivity: no species fraction with g > 0 falls below half of
      !    g, and kappa = 0 if a fraction with g = 0 would turn negative.
      !    This keeps every population, and so every closing stage (H I,
      !    He I), inside its simplex without clipping;
      !  - the movement bound: the particle count n_tot + n_e of every cell
      !    stays within count_trust (the movement bound trust_pass of the
      !    pass) of its value at x_k, the entry of the composition update;
      !    where the plain update already moved a cell beyond it, kappa = 0.
      !    The count is linear in f_sp at fixed rho, so kappa is set from
      !    one trial evaluation; the closed state is measured again.
      !
      ! WHAT IS STORED: the pair of this pass (g_k and r_k, as fractions and
      ! as element mass fractions) whenever pair_now_usable, whether or not
      ! a step is taken; the caller records omega and the movement bound
      ! beside it. The closure of the extrapolated composition and its
      ! refusals are in composition_closed_at_fixed_energy.
      real*8,  intent(in)    :: u_entry(3,1-Ng:N+Ng)
      real*8,  intent(in)    :: f_sp_entry(1-Ng:N+Ng,n_species)
      logical, intent(in)    :: step_allowed, pair_last_held
      logical, intent(in)    :: pair_now_usable
      real*8,  intent(inout) :: f_sp_relaxed_last(1:N,n_species)
      real*8,  intent(inout) :: f_sp_change_last(1:N,n_species)
      real*8,  intent(inout) :: y_elem_relaxed_last(1:N,1+n_melem)
      real*8,  intent(inout) :: y_elem_change_last(1:N,1+n_melem)
      real*8,  intent(in)    :: factor_cap, count_trust
      real*8,  intent(out)   :: count_entry(1:N)
      real*8,  intent(out)   :: f_sp_extrapolated(1:N,n_species)
      logical, intent(out)   :: measured, ratio_defined, applied
      real*8,  intent(out)   :: secant_gamma, secant_lambda
      real*8,  intent(out)   :: secant_alignment, secant_decrease
      real*8,  intent(out)   :: secant_entry_gap, step_ratio, displacement
      real*8,  intent(out)   :: secant_kappa
      character(len=*), intent(out) :: secant_limit, secant_verdict
      ! The largest misalignment of the two residuals still read as one
      ! mode (relative to |r_k|); the fraction of a relaxed population the
      ! step may remove at most; the resolution of <dr, dr>: |dr| below this
      ! many rounding units of the larger residual is not a measured
      ! difference.
      real*8, parameter :: secant_alignment_max = 0.1d0
      real*8, parameter :: secant_keep_fraction = 0.5d0
      real*8, parameter :: secant_dr_resolution = 100.0d0*epsilon(1.0d0)
      ! The fastest growing oscillation extrapolated (gamma <= 0.75).
      real*8, parameter :: secant_growing_lambda_min = -3.0d0
      ! The largest |x_k - g_{k-1}|/|r_{k-1}| still read as a plain handoff
      ! (measured 1e-8 to 3e-8 after plain passes, 0.47 after a step).
      real*8, parameter :: secant_plain_entry_gap = 1.0d-6
      real*8  :: y_relaxed(1-Ng:N+Ng,1+n_melem), y_entry(1-Ng:N+Ng,1+n_melem)
      real*8  :: y_reservoir(1+n_melem)
      real*8  :: f_try(1-Ng:N+Ng,n_species), step_secant(1:N,n_species)
      real*8  :: count_relaxed(1-Ng:N+Ng), count_try(1-Ng:N+Ng)
      real*8, dimension(1-Ng:N+Ng) :: d_hi, d_hii, d_hei, d_heii, d_heiii
      real*8, dimension(1-Ng:N+Ng) :: d_heTR, d_e, d_tot
      real*8  :: d_m(1-Ng:N+Ng,n_mion)
      real*8  :: norm2_r_now, norm2_r_last, dot_r_now_last, norm2_dg
      real*8  :: dot_dg_r_now, norm2_dr, dot_dr_r_now, col_scale
      real*8  :: z_r_now, z_r_last, z_dr, z_dg, s_norm, step_k, s_j
      real*8  :: kappa_cell, move_now, move_rate, sums(7)
      integer :: ic, isp, j, k, n_y, mixed_outcome, j_bad, i_bad
      character(len=24) :: where_text

      measured         = .false.
      ratio_defined    = .false.
      applied          = .false.
      secant_gamma     = 0.0d0
      secant_lambda    = 0.0d0
      secant_alignment = 0.0d0
      secant_decrease  = 0.0d0
      secant_entry_gap = 0.0d0
      step_ratio       = 0.0d0
      displacement     = 1.0d0
      secant_kappa     = 0.0d0
      secant_limit     = 'no step'
      secant_verdict   = ''
      count_entry      = 0.0d0
      f_sp_extrapolated = f_sp(1:N,:)

      ! The element mass fractions of g_k and x_k and their reservoirs.
      n_y = 0
      y_relaxed = 0.0d0;  y_entry = 0.0d0;  y_reservoir = 0.0d0
      if (he_diffusion .and. thereis_He) then
         n_y = 1
         if (he_metal_diffusion .and. thereis_metals) n_y = 1 + n_melem
         call element_mass_fractions(f_sp, y_relaxed)
         call element_mass_fractions(f_sp_entry, y_entry)
         y_reservoir(1) = bsp_mass(isp_HeI)*HeH/                           &
                          (mass_per_H_nucleus_without_He()                 &
                           + bsp_mass(isp_HeI)*HeH)
         do k = 2, n_y
            y_reservoir(k) = y_relaxed(1,k)
         enddo
      endif

      ! THE INNER PRODUCTS, accumulated from scaled components as the
      ! seven sums every quantity of the method is a function of.
      norm2_r_now = 0.0d0;  norm2_r_last = 0.0d0;  dot_r_now_last = 0.0d0
      norm2_dg    = 0.0d0;  dot_dg_r_now = 0.0d0
      norm2_dr    = 0.0d0;  dot_dr_r_now = 0.0d0
      if (pair_last_held) then
         do ic = 1, n_carrier
            if (.not. carrier_solved(ic)) cycle
            isp = carrier_species_index(ic)
            col_scale = maxval(abs(f_sp(1:N,isp)))
            if (.not. (col_scale .gt. 0.0d0 .and.                          &
                       col_scale .le. huge(1.0d0))) cycle
            do j = 1, N
               z_r_now  = (f_sp(j,isp) - f_sp_entry(j,isp))/col_scale
               z_r_last = f_sp_change_last(j,isp)/col_scale
               z_dr     = (f_sp(j,isp) - f_sp_entry(j,isp)                &
                           - f_sp_change_last(j,isp))/col_scale
               z_dg     = (f_sp(j,isp) - f_sp_relaxed_last(j,isp))/col_scale
               norm2_r_now    = norm2_r_now    + z_r_now*z_r_now
               norm2_r_last   = norm2_r_last   + z_r_last*z_r_last
               dot_r_now_last = dot_r_now_last + z_r_now*z_r_last
               norm2_dg       = norm2_dg       + z_dg*z_dg
               dot_dg_r_now   = dot_dg_r_now   + z_dg*z_r_now
               norm2_dr       = norm2_dr       + z_dr*z_dr
               dot_dr_r_now   = dot_dr_r_now   + z_dr*z_r_now
            enddo
         enddo
         do k = 1, n_y
            col_scale = y_reservoir(k)
            if (.not. (col_scale .gt. 0.0d0 .and.                          &
                       col_scale .le. huge(1.0d0))) cycle
            do j = 1, N
               z_r_now  = (y_relaxed(j,k) - y_entry(j,k))/col_scale
               z_r_last = y_elem_change_last(j,k)/col_scale
               z_dr     = (y_relaxed(j,k) - y_entry(j,k)                  &
                           - y_elem_change_last(j,k))/col_scale
               z_dg     = (y_relaxed(j,k) - y_elem_relaxed_last(j,k))     &
                          /col_scale
               norm2_r_now    = norm2_r_now    + z_r_now*z_r_now
               norm2_r_last   = norm2_r_last   + z_r_last*z_r_last
               dot_r_now_last = dot_r_now_last + z_r_now*z_r_last
               norm2_dg       = norm2_dg       + z_dg*z_dg
               dot_dg_r_now   = dot_dg_r_now   + z_dg*z_r_now
               norm2_dr       = norm2_dr       + z_dr*z_dr
               dot_dr_r_now   = dot_dr_r_now   + z_dr*z_r_now
            enddo
         enddo
         ! AN ESTIMATE EXISTS where every sum is finite, both residuals
         ! and the change of the relaxed composition are nonzero, and |dr|
         ! is resolved against the larger residual.
         sums = [norm2_r_now, norm2_r_last, dot_r_now_last, norm2_dg,     &
                 dot_dg_r_now, norm2_dr, dot_dr_r_now]
         if (all(abs(sums) .le. huge(1.0d0)) .and.                        &
             norm2_r_now .gt. 0.0d0 .and. norm2_r_last .gt. 0.0d0 .and.   &
             norm2_dg .gt. 0.0d0 .and.                                    &
             norm2_dr .gt. secant_dr_resolution**2                        &
                            *max(norm2_r_now, norm2_r_last)) then
            secant_gamma = dot_dr_r_now/norm2_dr
            measured = abs(secant_gamma) .le. huge(1.0d0)
         endif
         if (measured) then
            if (secant_gamma .ne. 1.0d0) then
               secant_lambda = secant_gamma/(secant_gamma - 1.0d0)
               ratio_defined = abs(secant_lambda) .le. huge(1.0d0)
            endif
            if (.not. ratio_defined) secant_lambda = 0.0d0
            secant_decrease = sqrt(norm2_r_now/norm2_r_last)
            secant_alignment = sqrt(max(norm2_r_now                        &
                 - dot_r_now_last*dot_r_now_last/norm2_r_last, 0.0d0)      &
                 /norm2_r_now)
            ! |x_k - g_{k-1}| = |dg - r_k|: zero where the solve of this
            ! pass kept the transported composition of the last relaxation.
            secant_entry_gap = sqrt(max(norm2_dg - 2.0d0*dot_dg_r_now      &
                 + norm2_r_now, 0.0d0)/norm2_r_last)
         endif
      endif

      ! THE CONDITIONS, in the order they are reported.
      if (.not. pair_last_held) then
         secant_verdict = 'no stored pair: a history needs two map'//      &
              ' evaluations'
      else if (.not. step_allowed) then
         secant_verdict = 'this pass is not a clean evaluation of the'//   &
              ' map (failed or restored solve, or the carrier update'//    &
              ' ended on its movement bound)'
      else if (.not. measured) then
         secant_verdict = 'no estimate: a sum is not finite, a residual'// &
              ' is zero, or the two residuals do not differ resolvably'
      else if (secant_decrease .ge. 1.0d0 .and. .not. (ratio_defined .and.&
               secant_lambda .lt. 0.0d0 .and.                             &
               secant_lambda .ge. secant_growing_lambda_min .and.         &
               secant_entry_gap .le. secant_plain_entry_gap)) then
         ! A GROWING OSCILLATION (secant_growing_lambda_min <= lambda < -1)
         ! is extrapolated like a decaying one: the secant step lands on the
         ! fixed point of one linear mode for any lambda /= 1. Only where
         ! the ratio is measured on the plain map, i.e. this pass was
         ! entered from the last relaxed composition (x_k = g_{k-1} within
         ! secant_plain_entry_gap): after an extrapolated handoff two
         ! residuals of opposite sign can come from a contracting map
         ! sampled on both sides of its fixed point. A growing residual of a
         ! monotone mode, or of an oscillation faster than the bound, is
         ! not extrapolated. The bound -3 is a numerical policy (the
         ! measured ratios reach -1.06), not a measured stability limit.
         secant_verdict = 'the residual did not fall, |r_k| >= |r_k-1|'
      else if (.not. (secant_gamma .lt. 1.0d0)) then
         secant_verdict = 'lambda >= 1 or undefined: the alternation'//    &
              ' does not contract along this mode'
      else if (secant_alignment .gt. secant_alignment_max) then
         secant_verdict = 'the two residuals are not one mode'//           &
              ' (alignment above 0.1)'
      else
         ! THE BOUNDS ON KAPPA. s = -gamma dg, |s| on the inner product.
         s_norm       = abs(secant_gamma)*sqrt(norm2_dg)
         secant_kappa = 1.0d0
         secant_limit = 'none (kappa = 1)'
         if ((factor_cap - 1.0d0)*sqrt(norm2_r_now) .lt.                   &
             secant_kappa*s_norm) then
            secant_kappa = (factor_cap - 1.0d0)*sqrt(norm2_r_now)/s_norm
            secant_limit = 'the step cap'
         endif
         do isp = 1, n_species
            do j = 1, N
               s_j = -secant_gamma*(f_sp(j,isp) - f_sp_relaxed_last(j,isp))
               if (.not. (s_j .lt. 0.0d0)) cycle
               if (f_sp(j,isp) .gt. 0.0d0) then
                  kappa_cell = secant_keep_fraction*f_sp(j,isp)/(-s_j)
               else
                  kappa_cell = 0.0d0
               endif
               if (kappa_cell .lt. secant_kappa) then
                  secant_kappa = kappa_cell
                  write(where_text,'(A,I0,A,I0)') 'species ', isp,         &
                       ', cell ', j
                  if (f_sp(j,isp) .gt. 0.0d0) then
                     secant_limit = 'positivity (half of the relaxed'//    &
                          ' fraction), '//trim(where_text)
                  else
                     secant_limit = 'positivity (a zero fraction would'//  &
                          ' turn negative), '//trim(where_text)
                  endif
               endif
            enddo
         enddo
         ! THE MOVEMENT BOUND FROM x_k, from one trial evaluation of the
         ! count at the step length the two bounds above leave (n_tot + n_e
         ! is linear in f_sp at fixed rho, and the composition half holds
         ! rho). The caloric maps and the base particle count that
         ! get_species_densities refreshes are put back by evaluating g_k
         ! last.
         d_hei = 0.0d0;  d_heii = 0.0d0;  d_heiii = 0.0d0;  d_heTR = 0.0d0
         call get_species_densities(u_entry(1,:), f_sp_entry, d_hi, d_hii, &
                                    d_hei, d_heii, d_heiii, d_heTR, d_m,   &
                                    d_e, d_tot)
         count_entry = d_tot(1:N) + d_e(1:N)
         ! The step s = -gamma dg of every species column, the one
         ! expression the positivity bound above, this trial and the
         ! candidate below use.
         step_secant = -secant_gamma*(f_sp(1:N,:) - f_sp_relaxed_last)
         if (secant_kappa .gt. 0.0d0) then
            step_k = secant_kappa
            f_try = f_sp
            f_try(1:N,:) = f_sp(1:N,:) + step_k*step_secant
            d_hei = 0.0d0;  d_heii = 0.0d0;  d_heiii = 0.0d0;  d_heTR = 0.0d0
            call get_species_densities(u(1,:), f_try, d_hi, d_hii, d_hei,   &
                                       d_heii, d_heiii, d_heTR, d_m, d_e,   &
                                       d_tot)
            count_try = d_tot + d_e
         endif
         d_hei = 0.0d0;  d_heii = 0.0d0;  d_heiii = 0.0d0;  d_heTR = 0.0d0
         call get_species_densities(u(1,:), f_sp, d_hi, d_hii, d_hei,       &
                                    d_heii, d_heiii, d_heTR, d_m, d_e,      &
                                    d_tot)
         count_relaxed = d_tot + d_e
         do j = 1, N
            if (.not. (count_entry(j) .gt. 0.0d0)) cycle
            move_now = count_relaxed(j)/count_entry(j) - 1.0d0
            if (abs(move_now) .gt. count_trust) then
               secant_kappa = 0.0d0
               write(where_text,'(A,I0)') 'cell ', j
               secant_limit = 'the movement bound: the plain update'//    &
                    ' already moves n_tot + n_e beyond it, '//            &
                    trim(where_text)
               exit
            endif
            if (secant_kappa .le. 0.0d0) cycle
            move_rate = (count_try(j) - count_relaxed(j))                  &
                        /(step_k*count_entry(j))
            if (move_rate .gt. 0.0d0) then
               kappa_cell = (count_trust - move_now)/move_rate
            else if (move_rate .lt. 0.0d0) then
               kappa_cell = (count_trust + move_now)/(-move_rate)
            else
               cycle
            endif
            kappa_cell = max(kappa_cell, 0.0d0)
            if (kappa_cell .lt. secant_kappa) then
               secant_kappa = kappa_cell
               write(where_text,'(A,I0)') 'cell ', j
               secant_limit = 'the movement bound on n_tot + n_e from'//   &
                    ' x_k, '//trim(where_text)
            endif
         enddo
         step_ratio   = secant_kappa*s_norm/sqrt(norm2_r_now)
         ! |r_k + kappa s|/|r_k|, the displacement of the composition handed
         ! on from x_k in units of the plain step.
         displacement = sqrt(max(norm2_r_now                               &
              - 2.0d0*secant_kappa*secant_gamma*dot_dg_r_now               &
              + (secant_kappa*secant_gamma)**2*norm2_dg, 0.0d0)/norm2_r_now)
         ! THE CANDIDATE g_k + kappa s, checked as realized
         ! (mixed_composition_formed, module composition_mixing): an
         ! inadmissible fraction refuses the extra update, and a candidate
         ! equal to g_k is no extra update.
         if (secant_kappa .gt. 0.0d0) then
            call mixed_composition_formed(N, n_species, f_sp(1:N,:),      &
                      step_secant, secant_kappa, secant_keep_fraction,    &
                      f_sp_extrapolated, mixed_outcome, j_bad, i_bad)
            if (mixed_outcome .eq. mixed_formed) then
               applied = .true.
               secant_verdict = 'extrapolated'
            else if (mixed_outcome .eq. mixed_equals_g) then
               f_sp_extrapolated = f_sp(1:N,:)
               secant_verdict = 'the extrapolated composition equals'//   &
                    ' g_k (the step rounds away): no extra update'
            else
               f_sp_extrapolated = f_sp(1:N,:)
               write(where_text,'(A,I0,A,I0)') 'species ', i_bad,         &
                    ', cell ', j_bad
               secant_verdict = 'the extrapolated composition is not'//   &
                    ' admissible as formed (nonfinite, negative or below'//&
                    ' half of g_k), '//trim(where_text)
            endif
         else
            secant_verdict = 'kappa = 0, set by '//trim(secant_limit)
         endif
      endif

      ! THE PAIR OF THIS PASS, stored for the next one.
      if (pair_now_usable) then
         f_sp_relaxed_last = f_sp(1:N,:)
         f_sp_change_last  = f_sp(1:N,:) - f_sp_entry(1:N,:)
         y_elem_relaxed_last = y_relaxed(1:N,:)
         y_elem_change_last  = y_relaxed(1:N,:) - y_entry(1:N,:)
      endif
      end subroutine composition_extrapolated_by_secant


      subroutine composition_mixed_by_anderson(u_entry, f_sp_entry,      &
                     step_allowed, pairs_held, pair_now_usable, mix_slots, &
                     f_sp_relaxed_stored, f_sp_change_stored,              &
                     y_elem_relaxed_stored, y_elem_change_stored,          &
                     factor_cap, count_trust, count_entry,                 &
                     f_sp_extrapolated, measured, applied, mix_columns,    &
                     mix_condition, mix_fit_residual, mix_gamma,           &
                     mix_weights, mix_weight_sum, mix_decrease,            &
                     mix_step_ratio, mix_displacement, mix_kappa,          &
                     mix_limit, mix_verdict)
      ! THE ANDERSON MIXING OF THE COMPOSITION OF THE STATIONARY
      ! ALTERNATION ("Composition extrapolation: anderson <m>", m = 1, 2 or
      ! 3; default none).
      !
      ! WHAT IS ITERATED: the map g = G(x) of composition_extrapolated_by_secant
      ! (x_k = the composition the composition half of pass k is entered
      ! with, g_k = the composition the element and carrier relaxations
      ! return, r_k = g_k - x_k), with the same inner product (carrier
      ! columns each divided by its maximum over the column of g_k, element
      ! mass fractions by their reservoir value; physical cells; every
      ! component scaled before a product is formed; the stored pairs are
      ! kept unscaled and scaled at every pass by the scales of g_k).
      !
      ! WHY DEPTH m: below He/H ~ 8 on the LHS 1140 b sequence (MEASURED,
      ! ew_sequence_lart1_20261126b, trial_0004 and trial_0005 k00, He/H 5)
      ! the error is no longer one mode: the binding cell moves, two
      ! successive residuals are misaligned by 0.1 to 0.6, and the depth-1
      ! ratio jumps between -0.5 and -1.6. A fit to the last m residual
      ! differences describes up to m modes (oscillating, growing, or a
      ! complex pair).
      !
      ! THE METHOD: Anderson mixing of type II and depth m. The history
      ! holds the pairs (g_{k-i}, r_{k-i}), i = 1..p, p <= m, of the last
      ! clean map evaluations, newest first. With the consecutive
      ! differences
      !    dR_i = r_{k-i+1} - r_{k-i},   dG_i = g_{k-i+1} - g_{k-i},
      ! the coefficients solve the least-squares problem
      !    gamma = argmin |r_k - dR gamma|            (p unknowns),
      ! and the step is s = -dG gamma,
      !    x_{k+1} = g_k + kappa s = sum_{j=0..p} w_j g_{k-j},
      !    w_0 = 1 - kappa gamma_1, w_j = kappa (gamma_j - gamma_{j+1}),
      !    w_p = kappa gamma_p,       sum_j w_j = 1,
      ! 0 < kappa <= 1. Depth 1 is the secant step: gamma = <dr, r_k>/
      ! <dr, dr>, s = -gamma dg. The least-squares problem is solved by the
      ! singular value decomposition of the scaled n x p matrix dR (LAPACK
      ! dgesvd), never by the normal equations (which square its condition
      ! number). THE CONDITION GUARD (anderson_coefficients, module
      ! composition_mixing): a column that is not finite, or whose dR is not
      ! resolved against the residuals it is the difference of (|dR_i| <=
      ! 100 eps max(|r_{k-i+1}|, |r_{k-i}|)), ends the columns used there (a
      ! zero dG_i is kept: the guard is on dR); while the condition number
      ! s_1/s_p exceeds mix_condition_max, the OLDEST column is dropped and
      ! the decomposition repeated. No column left: no estimate, the pass
      ! is plain.
      !
      ! THE STEP IS APPLIED TO EVERY SPECIES COLUMN of the physical cells as
      ! the affine combination above, whose weights sum to one, so every
      ! constraint linear in f_sp -- the H and He nucleus totals of a cell,
      ! the mass closure, the stage sums -- is the same combination of the
      ! p + 1 relaxed inventories and holds to rounding. No component is
      ! clipped and the combination is not logarithmic. The closure of the
      ! mixed composition and its refusals are those of the secant
      ! (composition_closed_at_fixed_energy). It is FORMED in the
      ! difference form g_k + kappa s, s = sum_{j>=1} w_j (g_{k-j} - g_k),
      ! the one expression the positivity bound and the trial particle
      ! count also use, and checked as realized (mixed_composition_formed):
      ! a fraction that is not finite, negative, or below half of g_k
      ! refuses the extra update (an expanded weighted sum can lose a trace
      ! fraction to cancellation); a candidate equal to g_k in every
      ! fraction is no extra update: a plain pass, with no re-closure and
      ! nothing a failed solve could be attributed to.
      !
      ! WHEN A PASS IS MIXED (all must hold; otherwise the pass is plain and
      ! hands on g_k, as without the key):
      !  - step_allowed, decided by the caller on the conditions of the
      !    secant (a clean evaluation of the map, extrapolation not off);
      !  - pairs_held >= 1: at least one stored pair, all taken at the
      !    present omega and movement bound (the caller drops all of them
      !    on a change of either, after a failed solve on a mixed
      !    composition, on a pass that is not a clean evaluation, and when
      !    the joint distance rose after a mixed step);
      !  - an estimate exists (finite sums, nonzero residual, at least one
      !    resolved and conditioned column);
      !  - THE FIT RESIDUAL |r_k - dR gamma|/|r_k| <= mix_fit_residual_max:
      !    the linear model of the stored pairs predicts at least that
      !    reduction of the residual at the mixed point. It replaces the
      !    single-mode alignment test and the conditions on the mode ratio
      !    of the secant, which do not apply to p > 1 columns.
      ! No condition is put on the sign or size of a mode ratio, nor on a
      ! residual that rose between passes: growth is answered by the
      ! caller's history drop on a rise of the joint distance after a step
      ! and by the run's own limit on passes without progress.
      !
      ! THE BOUNDS, each by shrinking the one scalar kappa (the smallest
      ! wins and is printed as the bound that set it):
      !  - the step cap: kappa |s| <= (factor_cap - 1) |r_k|, as the
      !    secant's (factor_cap 20 at the start of a call, halved at each
      !    solve that fails on an extrapolated composition);
      !  - the coefficient bound: sum_j |w_j(kappa)| <= mix_weight_sum_max.
      !    The sum is |1 - kappa (1 - w_0)| + kappa sum_{j>=1} |w_j| with the
      !    weights w_j of kappa = 1, convex in kappa and 1 at kappa = 0, so
      !    the largest admissible kappa is found by bisection. It bounds the
      !    amplification of what the inner product does not see: the noise
      !    of the relaxed compositions (relaxations converged to a finite
      !    tolerance) and the species outside it. With an oscillation at
      !    depth 1 (0 < gamma < 1) the sum is 1 and the bound never acts;
      !  - positivity: no species fraction with g_k > 0 falls below half of
      !    g_k, and kappa = 0 if a fraction with g_k = 0 would turn negative
      !    (on the full step of every species column);
      !  - the movement bound: n_tot + n_e of every cell stays within
      !    count_trust of its value at x_k (linear in f_sp at fixed rho, so
      !    kappa is set from one trial evaluation; the closed state is
      !    measured again by the closure).
      ! VALIDITY: the map is close enough to linear over the stored pairs
      ! that a fit of the last m residual differences predicts the residual
      ! at the mixed point. mix_fit_residual_max = 0.5, mix_weight_sum_max
      ! = 20 and mix_condition_max = 1e4 are numerical policy, not measured
      ! limits. "Composition update holds: pressure" and the coupled carrier
      ! solve are refused at input, as for the secant.
      !
      ! WHAT IS STORED: the pair of this pass (g_k and r_k, as fractions and
      ! element mass fractions) whenever pair_now_usable, as the newest of
      ! the history (the oldest of a full history is discarded), whether or
      ! not a step is taken; the caller counts the pairs held.
      real*8,  intent(in)    :: u_entry(3,1-Ng:N+Ng)
      real*8,  intent(in)    :: f_sp_entry(1-Ng:N+Ng,n_species)
      logical, intent(in)    :: step_allowed, pair_now_usable
      integer, intent(in)    :: pairs_held, mix_slots
      real*8,  intent(inout) :: f_sp_relaxed_stored(1:N,n_species,mix_slots)
      real*8,  intent(inout) :: f_sp_change_stored(1:N,n_species,mix_slots)
      real*8,  intent(inout) ::                                            &
                     y_elem_relaxed_stored(1:N,1+n_melem,mix_slots)
      real*8,  intent(inout) ::                                            &
                     y_elem_change_stored(1:N,1+n_melem,mix_slots)
      real*8,  intent(in)    :: factor_cap, count_trust
      real*8,  intent(out)   :: count_entry(1:N)
      real*8,  intent(out)   :: f_sp_extrapolated(1:N,n_species)
      logical, intent(out)   :: measured, applied
      integer, intent(out)   :: mix_columns
      real*8,  intent(out)   :: mix_condition, mix_fit_residual
      real*8,  intent(out)   :: mix_gamma(3), mix_weights(0:3)
      real*8,  intent(out)   :: mix_weight_sum, mix_decrease
      real*8,  intent(out)   :: mix_step_ratio, mix_displacement, mix_kappa
      character(len=*), intent(out) :: mix_limit, mix_verdict
      ! The largest fit residual still taken as a prediction (relative to
      ! |r_k|); the largest sum of the absolute weights; the largest
      ! condition number of the scaled difference matrix; the fraction of a
      ! relaxed population the step may remove at most; the resolution of a
      ! difference column against the residuals it is formed from.
      real*8, parameter :: mix_fit_residual_max = 0.5d0
      real*8, parameter :: mix_weight_sum_max   = 20.0d0
      real*8, parameter :: mix_condition_max    = 1.0d4
      real*8, parameter :: mix_keep_fraction    = 0.5d0
      real*8, parameter :: mix_dr_resolution    = 100.0d0*epsilon(1.0d0)
      real*8  :: y_relaxed(1-Ng:N+Ng,1+n_melem), y_entry(1-Ng:N+Ng,1+n_melem)
      real*8  :: y_reservoir(1+n_melem)
      real*8  :: f_try(1-Ng:N+Ng,n_species), step_full(1:N,n_species)
      real*8  :: count_relaxed(1-Ng:N+Ng), count_try(1-Ng:N+Ng)
      real*8, dimension(1-Ng:N+Ng) :: d_hi, d_hii, d_hei, d_heii, d_heiii
      real*8, dimension(1-Ng:N+Ng) :: d_heTR, d_e, d_tot
      real*8  :: d_m(1-Ng:N+Ng,n_mion)
      ! The scaled vectors: r_k, the difference columns dR and dG, the
      ! scaled step at kappa = 1; the scaled columns (species index, or
      ! minus the element index) and their scales.
      real*8, allocatable :: z_res(:), z_dres(:,:), z_dgen(:,:), z_step(:)
      integer, allocatable :: mix_scaled_kind(:)
      real*8,  allocatable :: mix_scale(:)
      real*8  :: norm2_stored(0:3)
      real*8  :: r_newer, r_older, g_newer, g_older, sc, s_norm
      real*8  :: kappa_cell, move_now, move_rate, kappa_trial
      integer :: ic, isp, j, k, i, l, n_y, n_scaled, mix_rows, iz, p_used
      integer :: j_bound, i_bound, mixed_outcome
      logical :: shortened, from_zero
      character(len=24) :: where_text

      measured         = .false.
      applied          = .false.
      mix_columns      = 0
      mix_condition    = 0.0d0
      mix_fit_residual = 0.0d0
      mix_gamma        = 0.0d0
      mix_weights      = 0.0d0
      mix_weight_sum   = 0.0d0
      mix_decrease     = 0.0d0
      mix_step_ratio   = 0.0d0
      mix_displacement = 1.0d0
      mix_kappa        = 0.0d0
      mix_limit        = 'no step'
      mix_verdict      = ''
      count_entry      = 0.0d0
      f_sp_extrapolated = f_sp(1:N,:)

      ! The element mass fractions of g_k and x_k and their reservoirs.
      n_y = 0
      y_relaxed = 0.0d0;  y_entry = 0.0d0;  y_reservoir = 0.0d0
      if (he_diffusion .and. thereis_He) then
         n_y = 1
         if (he_metal_diffusion .and. thereis_metals) n_y = 1 + n_melem
         call element_mass_fractions(f_sp, y_relaxed)
         call element_mass_fractions(f_sp_entry, y_entry)
         y_reservoir(1) = bsp_mass(isp_HeI)*HeH/                           &
                          (mass_per_H_nucleus_without_He()                 &
                           + bsp_mass(isp_HeI)*HeH)
         do k = 2, n_y
            y_reservoir(k) = y_relaxed(1,k)
         enddo
      endif

      if (pairs_held .ge. 1) then
         ! THE SCALED COLUMNS of the inner product: every solved carrier
         ! (kind = its species index) and every diffusing element (kind =
         ! minus its index), each with a finite positive scale.
         allocate(mix_scaled_kind(n_carrier + n_y), mix_scale(n_carrier + n_y))
         n_scaled = 0
         do ic = 1, n_carrier
            if (.not. carrier_solved(ic)) cycle
            isp = carrier_species_index(ic)
            sc  = maxval(abs(f_sp(1:N,isp)))
            if (.not. (sc .gt. 0.0d0 .and. sc .le. huge(1.0d0))) cycle
            n_scaled = n_scaled + 1
            mix_scaled_kind(n_scaled) = isp
            mix_scale(n_scaled)       = sc
         enddo
         do k = 1, n_y
            sc = y_reservoir(k)
            if (.not. (sc .gt. 0.0d0 .and. sc .le. huge(1.0d0))) cycle
            n_scaled = n_scaled + 1
            mix_scaled_kind(n_scaled) = -k
            mix_scale(n_scaled)       = sc
         enddo
         mix_rows = N*n_scaled
         allocate(z_res(mix_rows), z_step(mix_rows),                      &
                  z_dres(mix_rows,pairs_held), z_dgen(mix_rows,pairs_held))
         ! THE SCALED RESIDUAL r_k AND THE DIFFERENCE COLUMNS, each
         ! component formed from unscaled differences and then scaled.
         ! norm2_stored(i) = |r_{k-i}|^2, i = 0 (this pass) .. p.
         norm2_stored = 0.0d0
         iz = 0
         do l = 1, n_scaled
            sc = mix_scale(l)
            do j = 1, N
               iz = iz + 1
               if (mix_scaled_kind(l) .gt. 0) then
                  isp = mix_scaled_kind(l)
                  r_newer = f_sp(j,isp) - f_sp_entry(j,isp)
                  g_newer = f_sp(j,isp)
               else
                  k = -mix_scaled_kind(l)
                  r_newer = y_relaxed(j,k) - y_entry(j,k)
                  g_newer = y_relaxed(j,k)
               endif
               z_res(iz) = r_newer/sc
               norm2_stored(0) = norm2_stored(0) + z_res(iz)**2
               do i = 1, pairs_held
                  if (mix_scaled_kind(l) .gt. 0) then
                     r_older = f_sp_change_stored(j,isp,i)
                     g_older = f_sp_relaxed_stored(j,isp,i)
                  else
                     r_older = y_elem_change_stored(j,k,i)
                     g_older = y_elem_relaxed_stored(j,k,i)
                  endif
                  z_dres(iz,i) = (r_newer - r_older)/sc
                  z_dgen(iz,i) = (g_newer - g_older)/sc
                  norm2_stored(i) = norm2_stored(i) + (r_older/sc)**2
                  r_newer = r_older
                  g_newer = g_older
               enddo
            enddo
         enddo
         if (norm2_stored(1) .gt. 0.0d0 .and. norm2_stored(0) .gt. 0.0d0) &
            mix_decrease = sqrt(norm2_stored(0)/norm2_stored(1))
         ! THE LEAST-SQUARES PROBLEM (columns used, condition guard, SVD:
         ! anderson_coefficients, module composition_mixing).
         call anderson_coefficients(mix_rows, pairs_held, z_res, z_dres,  &
                   z_dgen, norm2_stored(0:pairs_held), mix_condition_max, &
                   mix_dr_resolution, p_used, mix_gamma, mix_condition,   &
                   mix_fit_residual, z_step)
         if (p_used .ge. 1) then
            mix_columns    = p_used
            mix_weights(0) = 1.0d0 - mix_gamma(1)
            do i = 1, p_used - 1
               mix_weights(i) = mix_gamma(i) - mix_gamma(i+1)
            enddo
            mix_weights(p_used) = mix_gamma(p_used)
            mix_weight_sum = sum(abs(mix_weights(0:p_used)))
            s_norm = sqrt(sum(z_step**2))
            measured = all(abs(mix_gamma(1:p_used)) .le. huge(1.0d0)) .and.&
                       mix_fit_residual .le. huge(1.0d0) .and.            &
                       s_norm .le. huge(1.0d0)
         endif
      endif

      ! THE CONDITIONS, in the order they are reported.
      if (pairs_held .lt. 1) then
         mix_verdict = 'no stored pair: a history needs two map'//         &
              ' evaluations'
      else if (.not. step_allowed) then
         mix_verdict = 'this pass is not a clean evaluation of the'//      &
              ' map (failed or restored solve, or the carrier update'//    &
              ' ended on its movement bound)'
      else if (.not. measured) then
         mix_verdict = 'no estimate: a sum is not finite, the residual'//  &
              ' is zero, or no difference column is resolved and'//        &
              ' conditioned'
      else if (mix_fit_residual .gt. mix_fit_residual_max) then
         mix_verdict = 'the fit of the stored pairs leaves |r_k - dR'//    &
              ' gamma| above 0.5 |r_k|'
      else
         ! THE FULL STEP OF EVERY SPECIES COLUMN at kappa = 1,
         ! s = sum_{j>=1} w_j (g_{k-j} - g_k).
         step_full = 0.0d0
         do i = 1, p_used
            step_full = step_full + mix_weights(i)*                       &
                        (f_sp_relaxed_stored(:,:,i) - f_sp(1:N,:))
         enddo
         mix_kappa = 1.0d0
         mix_limit = 'none (kappa = 1)'
         ! The step cap.
         if ((factor_cap - 1.0d0)*sqrt(norm2_stored(0)) .lt.               &
             mix_kappa*s_norm) then
            mix_kappa = (factor_cap - 1.0d0)*sqrt(norm2_stored(0))/s_norm
            mix_limit = 'the step cap'
         endif
         ! The coefficient bound (bisection on the convex sum).
         call kappa_bound_of_weight_sum(p_used, mix_weights(0:p_used),    &
                                        mix_weight_sum_max, mix_kappa,    &
                                        shortened)
         if (shortened) mix_limit = 'the coefficient bound (sum |w_j|'//  &
                                    ' <= 20)'
         ! Positivity, on the full step of every species column.
         call kappa_bound_of_positivity(N, n_species, f_sp(1:N,:),        &
                   step_full, mix_keep_fraction, mix_kappa, j_bound,      &
                   i_bound, from_zero)
         if (j_bound .gt. 0) then
            write(where_text,'(A,I0,A,I0)') 'species ', i_bound,          &
                 ', cell ', j_bound
            if (from_zero) then
               mix_limit = 'positivity (a zero fraction would turn'//     &
                    ' negative), '//trim(where_text)
            else
               mix_limit = 'positivity (half of the relaxed fraction),'// &
                    ' '//trim(where_text)
            endif
         endif
         ! THE MOVEMENT BOUND FROM x_k, from one trial evaluation of the
         ! count at the step length the bounds above leave, as in the
         ! secant; g_k is evaluated last, which puts back the caloric maps
         ! and the base particle count get_species_densities refreshes.
         d_hei = 0.0d0;  d_heii = 0.0d0;  d_heiii = 0.0d0;  d_heTR = 0.0d0
         call get_species_densities(u_entry(1,:), f_sp_entry, d_hi, d_hii, &
                                    d_hei, d_heii, d_heiii, d_heTR, d_m,   &
                                    d_e, d_tot)
         count_entry = d_tot(1:N) + d_e(1:N)
         if (mix_kappa .gt. 0.0d0) then
            f_try = f_sp
            f_try(1:N,:) = f_sp(1:N,:) + mix_kappa*step_full
            d_hei = 0.0d0;  d_heii = 0.0d0;  d_heiii = 0.0d0;  d_heTR = 0.0d0
            call get_species_densities(u(1,:), f_try, d_hi, d_hii, d_hei,   &
                                       d_heii, d_heiii, d_heTR, d_m, d_e,   &
                                       d_tot)
            count_try = d_tot + d_e
         endif
         d_hei = 0.0d0;  d_heii = 0.0d0;  d_heiii = 0.0d0;  d_heTR = 0.0d0
         call get_species_densities(u(1,:), f_sp, d_hi, d_hii, d_hei,       &
                                    d_heii, d_heiii, d_heTR, d_m, d_e,      &
                                    d_tot)
         count_relaxed = d_tot + d_e
         kappa_trial = mix_kappa
         do j = 1, N
            if (.not. (count_entry(j) .gt. 0.0d0)) cycle
            move_now = count_relaxed(j)/count_entry(j) - 1.0d0
            if (abs(move_now) .gt. count_trust) then
               mix_kappa = 0.0d0
               write(where_text,'(A,I0)') 'cell ', j
               mix_limit = 'the movement bound: the plain update'//        &
                    ' already moves n_tot + n_e beyond it, '//             &
                    trim(where_text)
               exit
            endif
            if (mix_kappa .le. 0.0d0) cycle
            move_rate = (count_try(j) - count_relaxed(j))                  &
                        /(kappa_trial*count_entry(j))
            if (move_rate .gt. 0.0d0) then
               kappa_cell = (count_trust - move_now)/move_rate
            else if (move_rate .lt. 0.0d0) then
               kappa_cell = (count_trust + move_now)/(-move_rate)
            else
               cycle
            endif
            kappa_cell = max(kappa_cell, 0.0d0)
            if (kappa_cell .lt. mix_kappa) then
               mix_kappa = kappa_cell
               write(where_text,'(A,I0)') 'cell ', j
               mix_limit = 'the movement bound on n_tot + n_e from'//      &
                    ' x_k, '//trim(where_text)
            endif
         enddo
         mix_step_ratio   = mix_kappa*s_norm/sqrt(norm2_stored(0))
         ! |r_k + kappa s|/|r_k|, the displacement of the composition
         ! handed on from x_k in units of the plain step.
         mix_displacement = sqrt(sum((z_res + mix_kappa*z_step)**2)       &
                                 /norm2_stored(0))
         ! THE CANDIDATE, g_k + kappa s by the expression the bounds and
         ! the trial count used, checked as realized
         ! (mixed_composition_formed): an inadmissible fraction refuses
         ! the extra update, and a candidate equal to g_k is no extra
         ! update (a plain pass: no re-closure, nothing to attribute a
         ! failed solve to).
         if (mix_kappa .gt. 0.0d0) then
            call mixed_composition_formed(N, n_species, f_sp(1:N,:),      &
                      step_full, mix_kappa, mix_keep_fraction,            &
                      f_sp_extrapolated, mixed_outcome, j_bound, i_bound)
            if (mixed_outcome .eq. mixed_formed) then
               applied = .true.
               mix_verdict = 'extrapolated'
            else if (mixed_outcome .eq. mixed_equals_g) then
               f_sp_extrapolated = f_sp(1:N,:)
               mix_verdict = 'the mixed composition equals g_k (the'//    &
                    ' step rounds away): no extra update'
            else
               f_sp_extrapolated = f_sp(1:N,:)
               write(where_text,'(A,I0,A,I0)') 'species ', i_bound,       &
                    ', cell ', j_bound
               mix_verdict = 'the mixed composition is not admissible'//  &
                    ' as formed (nonfinite, negative or below half of'//  &
                    ' g_k), '//trim(where_text)
            endif
         else
            mix_verdict = 'kappa = 0, set by '//trim(mix_limit)
         endif
      endif

      ! THE PAIR OF THIS PASS, stored as the newest of the history.
      if (pair_now_usable) then
         do i = mix_slots, 2, -1
            f_sp_relaxed_stored(:,:,i)   = f_sp_relaxed_stored(:,:,i-1)
            f_sp_change_stored(:,:,i)    = f_sp_change_stored(:,:,i-1)
            y_elem_relaxed_stored(:,:,i) = y_elem_relaxed_stored(:,:,i-1)
            y_elem_change_stored(:,:,i)  = y_elem_change_stored(:,:,i-1)
         enddo
         f_sp_relaxed_stored(:,:,1)   = f_sp(1:N,:)
         f_sp_change_stored(:,:,1)    = f_sp(1:N,:) - f_sp_entry(1:N,:)
         y_elem_relaxed_stored(:,:,1) = y_relaxed(1:N,:)
         y_elem_change_stored(:,:,1)  = y_relaxed(1:N,:) - y_entry(1:N,:)
      endif
      end subroutine composition_mixed_by_anderson


      subroutine composition_closed_at_fixed_energy(                 &
                     f_sp_trial, count_entry, count_trust,         &
                     carrier_ran, count_carrier_entry, count_move,        &
                     count_move_max, closed, count_move_new_max,          &
                     closure_text)
      ! Close a relaxed or extrapolated trial on the conserved wind.
      ! (a) Extend the physical fractions through the outflow ghosts.
      !     The lower ghosts retain their reservoir composition.
      !     The upper ghosts take cell N, the zero-gradient rule of the
      !     plain path (binary_element_diffusion, carrier_outflow_ghost).
      ! (b) Rebuild the molecular densities imposed by the chemistry.
      !     Stale nmol_eq/nox_eq would re-impose the plain return's molecules.
      ! (c) Solve the chemistry at fixed mass, momentum and energy.
      ! (d) Recompute the primitives, particle counts and diffusivities.
      ! (e) Check the particle-count movement from the update entry.
      !     On success, refresh the carrier movement from its own entry.
      ! A refusal restores the plain return, including the carrier state
      ! and imposed molecular densities, for the next wind solve.
      real*8,  intent(in) :: f_sp_trial(1:N,n_species)
      real*8,  intent(in) :: count_entry(1:N), count_trust
      logical, intent(in) :: carrier_ran
      real*8,  intent(in) :: count_carrier_entry(1:N)
      real*8,  intent(inout) :: count_move(1:N), count_move_max
      logical, intent(out) :: closed
      real*8,  intent(out) :: count_move_new_max
      character(len=*), intent(out) :: closure_text
      type(thermochemical_state) :: state_relaxed
      type(carrier_module_state) :: carriers_relaxed
      real*8  :: u_relaxed(3,1-Ng:N+Ng), move_new(1:N)
      real*8, allocatable :: nmol_relaxed(:,:), nox_relaxed(:,:)
      real*8  :: closure_increment
      integer :: closure_cycles_now, closure_reason, jg
      logical :: chem_closed

      closed             = .false.
      count_move_new_max = 0.0d0
      move_new           = 0.0d0
      closure_text       = ''
      call save_thermochemical_state(state_relaxed, f_sp, p, T, heat,     &
                                     cool, eta)
      call save_carrier_module_state(carriers_relaxed)
      u_relaxed = u
      if (allocated(nmol_eq)) nmol_relaxed = nmol_eq
      if (allocated(nox_eq))  nox_relaxed  = nox_eq

      ! (a)
      f_sp(1:N,:) = f_sp_trial
      do jg = N+1, N+Ng
         f_sp(jg,:) = f_sp(N,:)
      enddo
      ! (b)
      rho = u(1,:)
      call molecular_carrier_densities_from_state(rho, f_sp)
      ! (c)
      closure_cycles_now = 0
      call equilibrate_chemistry_at_fixed_conserved_state(u, f_sp, p, T,   &
                heat, cool, eta, chem_closed, closure_cycles_now,          &
                closure_reason, closure_increment)
      if (.not. chem_closed) closure_text = 'REFUSED: '//                  &
           trim(chem_closure_reason_text(closure_reason))
      ! (d)
      if (chem_closed) then
         rho = u(1,:)
         call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,         &
                                    nheiii,nheiTR,nm,ne,n_tot)
         call U_to_W(u,W)
         rho = W(1,:);  v = W(2,:);  p = W(3,:);  E = u(3,:)
         call comp_T_from_p(p,n_tot,ne,T)
         if (.not. every_species_is_finite(f_sp) .or.                     &
             .not. all(p(1:N) .gt. 0.0d0 .and. p(1:N) .le. huge(1.0d0)) .or.&
             .not. all(T(1:N) .gt. 0.0d0 .and. T(1:N) .le. huge(1.0d0))) then
            chem_closed  = .false.
            closure_text = 'REFUSED: the closed state is not finite'
         endif
      endif
      if (chem_closed) call carrier_diffusivities_of_state(rho, f_sp)
      ! (e)
      if (chem_closed) then
         where (count_entry .gt. 0.0d0)
            move_new = abs((n_tot(1:N) + ne(1:N))/count_entry - 1.0d0)
         end where
         count_move_new_max = maxval(move_new)
         if (count_move_new_max .gt. count_trust) then
            chem_closed  = .false.
            closure_text = 'REFUSED: the move of n_tot + n_e from x_k'//   &
                 ' exceeds the movement bound'
         endif
      endif
      if (chem_closed) then
         closed = .true.
         if (carrier_ran) then
            move_new = 0.0d0
            where (count_carrier_entry .gt. 0.0d0)
               move_new = abs((n_tot(1:N) + ne(1:N))/count_carrier_entry  &
                              - 1.0d0)
            end where
            count_move     = move_new
            count_move_max = maxval(move_new)
         endif
         write(closure_text,'(A,I0,A)') 'closed at the fixed conserved'//  &
              ' state in ', closure_cycles_now, ' cycle(s)'
         return
      endif

      ! THE RELAXED STATE PUT BACK, whole.
      u = u_relaxed
      call restore_thermochemical_state(state_relaxed, u(1,:), f_sp, p, T, &
                                        heat, cool, eta)
      call restore_carrier_module_state(carriers_relaxed)
      if (allocated(nmol_relaxed)) nmol_eq = nmol_relaxed
      if (allocated(nox_relaxed))  nox_eq  = nox_relaxed
      rho = u(1,:)
      call get_species_densities(rho,f_sp,nhi,nhii,nhei,nheii,            &
                                 nheiii,nheiTR,nm,ne,n_tot)
      n_part_cell1 = state_relaxed%n_part_cell1
      call U_to_W(u,W)
      rho = W(1,:);  v = W(2,:);  p = W(3,:);  E = u(3,:)
      call comp_T_from_p(p,n_tot,ne,T)
      end subroutine composition_closed_at_fixed_energy


      subroutine allocate_state_vectors
      ! Allocate the grid-sized state, flux and diagnostic vectors of the
      ! marching loop, now that the number of computational cells N is known.
      ! The bounds 1-Ng:N+Ng (and the leading 3 of the conservative /
      ! primitive vectors) are those of a static declaration at this N, and
      ! the zero start matches static storage.

      allocate(Rres(3,1-Ng:N+Ng))
      allocate(R_plm(3,1-Ng:N+Ng), R_weno(3,1-Ng:N+Ng),                   &
               u_probe(3,1-Ng:N+Ng))
      allocate(f_sp_test(1-Ng:N+Ng,n_species))
      allocate(heat0(1-Ng:N+Ng), cool0(1-Ng:N+Ng), npart0(1-Ng:N+Ng))
      allocate(mom(1-Ng:N+Ng))
      allocate(dt_loc(1-Ng:N+Ng))
      allocate(rho(1-Ng:N+Ng), v(1-Ng:N+Ng), E(1-Ng:N+Ng),                &
               p(1-Ng:N+Ng), T(1-Ng:N+Ng), cs(1-Ng:N+Ng))
      allocate(heat(1-Ng:N+Ng), cool(1-Ng:N+Ng))
      allocate(Frho_elem(1-Ng:N+Ng))
      allocate(J_he_face(0:N), q_id_face(0:N), div_q_id(1-Ng:N+Ng))
      allocate(div_q_car(1-Ng:N+Ng))
      div_q_car = 0.0d0
      allocate(J_metal_face(0:N,n_melem))
      J_he_face    = 0.0d0
      q_id_face    = 0.0d0
      div_q_id     = 0.0d0
      J_metal_face = 0.0d0
      allocate(crc_res(1:N,n_carrier_max), crc_terms(1:N,n_carrier_max))
      crc_res   = 0.0d0
      crc_terms = 0.0d0
      allocate(eta(1-Ng:N+Ng))
      allocate(nhi(1-Ng:N+Ng), nhii(1-Ng:N+Ng))
      allocate(nhei(1-Ng:N+Ng), nheii(1-Ng:N+Ng), nheiii(1-Ng:N+Ng))
      allocate(nheiTR(1-Ng:N+Ng))
      allocate(nm(1-Ng:N+Ng,n_mion))
      allocate(ne(1-Ng:N+Ng), n_tot(1-Ng:N+Ng))
      allocate(f_sp(1-Ng:N+Ng,n_species))
      allocate(u(3,1-Ng:N+Ng), u1(3,1-Ng:N+Ng), u2(3,1-Ng:N+Ng),          &
               u_old(3,1-Ng:N+Ng))
      allocate(W(3,1-Ng:N+Ng), WL(3,1-Ng:N+Ng), WR(3,1-Ng:N+Ng))
      allocate(u_th_old_csm(1-Ng:N+Ng), u_form_csm(1-Ng:N+Ng),            &
               u_form_old_csm(1-Ng:N+Ng), du_form_csm(1-Ng:N+Ng),         &
               T_csm_prev(1-Ng:N+Ng), rho_rec_csm(1-Ng:N+Ng))
      allocate(f_sp_csm(1-Ng:N+Ng,n_species))
      allocate(csm_inner_c(1-Ng:N+Ng), csm_inner_T(1-Ng:N+Ng))
      csm_inner_c = 0.0d0;  csm_inner_T = 0.0d0
      allocate(csm_dT_cell(1-Ng:N+Ng), csm_dc_cell(1-Ng:N+Ng),            &
               csm_at_rest(1-Ng:N+Ng))
      csm_dT_cell = 0.0d0;  csm_dc_cell = 0.0d0;  csm_at_rest = .false.
      ! EXHALE_CSM_DEBUG: Enables composition-map debug output when nonempty. Unset omits it; diagnostic
      ! only.
      call get_environment_variable('EXHALE_CSM_DEBUG', csm_dbg_env)
      csm_debug = (len_trim(csm_dbg_env) .gt. 0)
      ! The geometric decay of the pass sequence: the two increments the
      ! estimate is taken from, and the arrays the extrapolation saves.
      ! Only the cells the stopping test is taken over carry an increment
      ! (1:N); the save arrays hold the same range, because that is what
      ! the candidate moves.
      allocate(csm_geom_eT(1:N), csm_geom_eT_prev(1:N), csm_x_T_save(1:N))
      allocate(csm_geom_ec(1:N,n_species),                                &
               csm_geom_ec_prev(1:N,n_species),                           &
               csm_x_f_save(1:N,n_species))
      csm_geom_eT = 0.0d0;  csm_geom_eT_prev = 0.0d0
      csm_geom_ec = 0.0d0;  csm_geom_ec_prev = 0.0d0
      csm_x_T_save = 0.0d0; csm_x_f_save = 0.0d0
      csm_geom_have_prev  = .false.;  csm_geom_seq_broken = .false.
      csm_geom_theta_T = 0.0d0;  csm_geom_theta_c = 0.0d0
      csm_err_ok = .false.;  csm_err_T = 0.0d0;  csm_err_c = 0.0d0
      csm_x_pending = .false.
      csm_x_blocked = .false.;  csm_x_used    = 0
      csm_x_pred_dT = 0.0d0;  csm_x_pred_dc = 0.0d0
      csm_x_at_dT   = 0.0d0;  csm_x_at_dc   = 0.0d0
      csm_x_damp    = 0.0d0
      ! EXHALE_CSM_GEOM_PASS: Overrides the first pass used by the geometric model. Unset retains the
      ! initialized pass; can change the outer stop.
      call get_environment_variable('EXHALE_CSM_GEOM_PASS', csm_x_env)
      if (len_trim(csm_x_env) .gt. 0) read(csm_x_env,*) csm_geom_first_pass
      ! EXHALE_CSM_GEOM_MODEL: Overrides geometric-model tolerance when set. Unset retains the
      ! initialized tolerance; can change the outer stop.
      call get_environment_variable('EXHALE_CSM_GEOM_MODEL', csm_x_env)
      if (len_trim(csm_x_env) .gt. 0) read(csm_x_env,*) csm_geom_model_tol
      ! EXHALE_CSM_GEOM_THETA: Overrides the geometric-model theta limit. Unset retains the initialized
      ! limit; can change the outer stop.
      call get_environment_variable('EXHALE_CSM_GEOM_THETA', csm_x_env)
      if (len_trim(csm_x_env) .gt. 0) read(csm_x_env,*) csm_geom_theta_max
      ! EXHALE_CSM_GEOM_SAFETY: Overrides the geometric error safety factor. Unset retains the
      ! initialized factor; can change the outer stop.
      call get_environment_variable('EXHALE_CSM_GEOM_SAFETY', csm_x_env)
      if (len_trim(csm_x_env) .gt. 0) read(csm_x_env,*) csm_err_safety
      ! EXHALE_CSM_GEOM_DEBUG: Enables geometric-model debug output when nonempty. Unset omits it;
      ! diagnostic only.
      call get_environment_variable('EXHALE_CSM_GEOM_DEBUG', csm_x_env)
      csm_geom_debug = (len_trim(csm_x_env) .gt. 0)
      ! The probe that MEASURES the accepted state against the fixed
      ! point. Its four arrays hold whole states, ghost cells included,
      ! because the pair it restores is the pair the accepted pass was
      ! taken from and the ghost cells are part of it.
      ! EXHALE_CSM_ERR_PROBE: Enables the composition-map error probe when nonempty. Unset uses the
      ! normal pass cap; probe changes measurement work.
      call get_environment_variable('EXHALE_CSM_ERR_PROBE', csm_x_env)
      csm_err_probe = (len_trim(csm_x_env) .gt. 0)
      csm_pass_cap = csm_max_pass
      if (csm_err_probe) then
         csm_pass_cap = csm_probe_pass_cap
         allocate(csm_probe_T_acc(1-Ng:N+Ng),                             &
                  csm_probe_T_entry(1-Ng:N+Ng))
         allocate(csm_probe_f_acc(1-Ng:N+Ng,n_species),                   &
                  csm_probe_f_entry(1-Ng:N+Ng,n_species))
         csm_probe_T_acc = 0.0d0;  csm_probe_T_entry = 0.0d0
         csm_probe_f_acc = 0.0d0;  csm_probe_f_entry = 0.0d0
      endif
      csm_probe_active = .false.;  csm_probe_replay = .false.
      csm_probe_pass_accepted = 0
      ! EXHALE_CSM_EXTRAP: Selects composition-map extrapolation when stated. Unset retains its
      ! initialized setting; can change the outer update.
      call get_environment_variable('EXHALE_CSM_EXTRAP', csm_x_env)
      if (len_trim(csm_x_env) .gt. 0)                                     &
         csm_extrap_on = (trim(csm_x_env) .ne. '0')
      ! EXHALE_CSM_EXTRAP_MAX: Overrides the maximum composition-map extrapolation when set. Unset
      ! retains the initialized limit; can change updates.
      call get_environment_variable('EXHALE_CSM_EXTRAP_MAX', csm_x_env)
      if (len_trim(csm_x_env) .gt. 0) read(csm_x_env,*) csm_extrap_max
      ! EXHALE_CSM_EXTRAP_REACH: Overrides composition-map extrapolation reach when set. Unset retains
      ! the initialized reach; can change updates.
      call get_environment_variable('EXHALE_CSM_EXTRAP_REACH', csm_x_env)
      if (len_trim(csm_x_env) .gt. 0) read(csm_x_env,*) csm_x_reach
      ! EXHALE_CSM_EXTRAP_STRICT: Enables strict extrapolation checks when nonempty. Unset disables them;
      ! can change accepted updates.
      call get_environment_variable('EXHALE_CSM_EXTRAP_STRICT', csm_x_env)
      csm_extrap_strict = (len_trim(csm_x_env) .gt. 0)
      ! The attempted-step controller's two working arrays: the operator the
      ! Runge-Kutta stages integrated, read back from the first stage, and
      ! the full-step result held aside by the step-doubling estimate.
      allocate(L_hyd(3,1-Ng:N+Ng), u_err_full(3,1-Ng:N+Ng))
      allocate(u_hyd(3,1-Ng:N+Ng));  u_hyd = 0.0d0
      allocate(dtloc_macro(1-Ng:N+Ng))
      allocate(f_sp_err_full(1-Ng:N+Ng,n_species))
      allocate(T_err_full(1-Ng:N+Ng), ne_err_full(1-Ng:N+Ng))
      L_hyd = 0.0d0;  u_err_full = 0.0d0;  dtloc_macro = 0.0d0
      f_sp_err_full = 0.0d0;  T_err_full = 0.0d0;  ne_err_full = 0.0d0
      allocate(dF(3,1-Ng:N+Ng), S(3,1-Ng:N+Ng))
      if (update_map_n .gt. 0) then
         allocate(u_um0(3,1-Ng:N+Ng), u_umA(3,1-Ng:N+Ng),                  &
                  u_umB(3,1-Ng:N+Ng), u_umC(3,1-Ng:N+Ng),                  &
                  u_umD(3,1-Ng:N+Ng), u_umSave(3,1-Ng:N+Ng),               &
                  R_um(3,1-Ng:N+Ng))
         allocate(f_sp_umSave(1-Ng:N+Ng,n_species))
         u_um0 = 0.0d0;  u_umA = 0.0d0;  u_umB = 0.0d0
         u_umC = 0.0d0;  u_umD = 0.0d0;  u_umSave = 0.0d0
         R_um  = 0.0d0;  f_sp_umSave = 0.0d0
      endif

      Rres      = 0.0d0
      f_sp_test = 0.0d0
      heat0     = 0.0d0
      cool0     = 0.0d0
      npart0    = 0.0d0
      mom       = 0.0d0
      dt_loc    = 0.0d0
      rho       = 0.0d0
      v         = 0.0d0
      E         = 0.0d0
      p         = 0.0d0
      T         = 0.0d0
      cs        = 0.0d0
      heat      = 0.0d0
      cool      = 0.0d0
      eta       = 0.0d0
      nhi       = 0.0d0
      nhii      = 0.0d0
      nhei      = 0.0d0
      nheii     = 0.0d0
      nheiii    = 0.0d0
      nheiTR    = 0.0d0
      nm        = 0.0d0
      ne        = 0.0d0
      n_tot     = 0.0d0
      f_sp      = 0.0d0
      u         = 0.0d0
      u1        = 0.0d0
      u2        = 0.0d0
      u_old     = 0.0d0
      W         = 0.0d0
      WL        = 0.0d0
      WR        = 0.0d0
      dF        = 0.0d0
      S         = 0.0d0

      end subroutine allocate_state_vectors

      subroutine face_mass_flux_series_append
      ! DIAGNOSTIC ONLY (env EXHALE_FACE_MASS_FLUX_SERIES).  See the declaration
      ! block for what each column is.  face_flux is RK_integration's cached
      ! Riemann flux; the caller refreshed it with assemble_residual.
      integer :: i, jj
      real*8  :: ff(4), fc(4), sp103, sp110
      if (.not. face_flux_series_open) then
         do i = 1,4
            face_flux_series_face(i) = N
            do jj = 1, N
               if (r_edg(jj) .ge. face_flux_series_r(i)) then
                  face_flux_series_face(i) = jj
                  exit
               endif
            enddo
         enddo
         open(newunit=face_flux_series_unit, file=trim(output_dir)//'face_mass_flux_series.txt', &
              status='replace', action='write')
         write(face_flux_series_unit,'(A)') '# step  F_face(1.005 1.03 1.10 1.20)'// &
              '  F_cell(same cells)  spread_cell(r>=1.03) spread_cell(r>=1.10)'
         face_flux_series_open = .true.
      endif
      do i = 1,4
         jj    = face_flux_series_face(i)
         ff(i) = face_flux(1,jj)*r_edg(jj)*r_edg(jj)
         fc(i) = u(2,jj)*r(jj)*r(jj)
      enddo
      call cell_mass_flux_spread_from(face_flux_series_face(2), sp103)
      call cell_mass_flux_spread_from(face_flux_series_face(3), sp110)
      write(face_flux_series_unit,'(1X,I8,1X,10(ES20.12,1X))') marching_step, &
           ff(1), ff(2), ff(3), ff(4), fc(1), fc(2), fc(3), fc(4),         &
           sp103, sp110
      flush(face_flux_series_unit)
      end subroutine face_mass_flux_series_append

      subroutine cell_mass_flux_spread_from(ja, sp)
      ! Spread of the cell-centered rho v r^2 over [ja:N]:
      ! (max - min)/max(abs(mean), 1e-30).
      integer, intent(in)  :: ja
      real*8,  intent(out) :: sp
      integer :: jj
      real*8  :: f, fmx, fmn, fsum
      sp = 0.0d0
      if (ja .gt. N) return
      fmx = -huge(1.0d0);  fmn = huge(1.0d0);  fsum = 0.0d0
      do jj = ja, N
         f    = u(2,jj)*r(jj)*r(jj)
         fmx  = max(fmx, f);  fmn = min(fmn, f);  fsum = fsum + f
      enddo
      sp = (fmx - fmn)/max(abs(fsum/dble(N - ja + 1)), 1.0d-30)
      end subroutine cell_mass_flux_spread_from

      end program Hydro_ioniz
