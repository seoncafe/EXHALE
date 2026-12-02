      module IC_load
      ! Module to load previous ICs, stored in the following files:
      ! - Hydro_ioniz_IC.txt
      ! - Ion_species_IC.txt
      !
      ! Two file generations are supported:
      !  * schema-2 files (written by write_output with '# ...' header
      !    lines): species columns are identified by the labels on the
      !    "# columns" line, so ALL species present in the file --
      !    including the metal ions -- are restored. Restarts therefore
      !    preserve the metal ionization state.
      !  * legacy headerless files: the original fixed 7-column read
      !    (r + H/He/HeITR); metals are initialized from the abundance.
      !
      ! An element whose stages are not carried by the file -- either no
      ! column at all, or columns that are identically zero because the run
      ! that wrote them had metals off -- is initialized from the abundance
      ! exactly as a cold start does, and the substitution is reported.
      !
      ! An element the file DOES carry, and whose reservoir a lower-atmosphere
      ! handoff states, has its loaded column renormalized onto that reservoir
      ! by one factor common to every ionization stage. A file with the
      ! metadata block arrives already within heh_dev_tol of the handoff, its
      ! "reservoir" field compared first, so that factor bites on a
      ! provenance-unknown file. Everything else is unchanged.

      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use global_parameters
      use species_table, only: isp_HI, isp_HII, isp_HeI, isp_HeII,    &
                               isp_H2, isp_H2p, isp_H3p, isp_HeHp,     &
                               isp_HeIII, isp_HeTR,                    &
                               n_mion, n_melem, mion_fsp, mion_name,   &
                               mion_elem, melem_i0, melem_top,         &
                               melem_name, isp_OH, isp_H2O, isp_CO,     &
                               iel_O, iel_C, melem_A, n_bsp, bsp_fsp,   &
                               bsp_nH, bsp_nHe, bsp_nO, bsp_nC,         &
                               bsp_mass, bsp_is_excited_level
      use utils, only: calc_rho, state_certification_reason
      ! How molecular the base is, the single definition the equation of
      ! state and the inflowing ghost share (composition.f90).
      use composition, only: base_h2_nuclei_fraction,                     &
                             base_h2_composition_imposed
      ! The lower boundary model this build solves, for the provenance line
      ! a state carries and the one a restart is read against.
      use base_boundary, only: base_boundary_model_id,                    &
                               base_ghost_composition_seed_id,            &
                               set_state_file_ghost_rows
      ! WHERE THE RESTART PAIR IS READ FROM, and which option tokens a
      ! molecular seed conversion is allowed to find different. Both are
      ! no-ops for an ordinary restart: the path is '<output_dir>/..._IC.txt' and
      ! no token may differ that the input did not name.
      use molecular_seed, only: molecular_seed_state_file,                &
                                molecular_seed_option_may_differ,         &
                                molecular_seed_on,                        &
                                molecular_seed_statement_from_line
      ! Which build produced a state file: the source revision stamped into
      ! the executable (the run never calls git).
      use build_stamp, only: build_git, build_dirty
      use binary_element_diffusion, only: interdiffusion_enthalpy_scale
      use viscous_conduction, only: conduction_scale
      ! Oxygen-chemistry seed for a restart file written before the option
      ! existed (see the block near the end of load_IC).
      use oxygen_rates, only: co_equilibrium_density,                   &
                              oxygen_chemical_equilibrium_fractions

      implicit none

      ! HOW CLOSE A RESTART'S OWN He/H MUST BE TO THE INPUT'S before the
      ! loader carries the loaded hydrogen and helium onto the input
      ! composition. The input file is the authority on composition, so a
      ! state written at another He/H is rescaled (or, when it carries HeH+
      ! and helium is not diffusing, refused): the threshold separates a
      ! restart at the composition it was written with, whose reconstruction
      ! round trip is a few units in the last place, from a state whose
      ! composition really is another one. It is a round-off allowance and
      ! not a physical tolerance; a state that exceeds it differs in its
      ! element ratio, and the answer is the producing path or an explicit
      ! conservative mapping, not a larger number here.
      real*8, parameter :: heh_dev_tol = 1.0d-6

      ! How far the mass the file's species columns carry may stand from its
      ! own density column and still be the same state (see the density
      ! reconstruction in load_IC). Below it the density is taken from its
      ! column and the composition projected onto it; above it the loader has
      ! itself changed the composition and the density follows.
      !
      ! The two scales it separates are measured, not chosen: the mass-closure
      ! drift a solved state carries is 1e-15 to 6e-13 (growing
      ! about 1e-14 per outer pass), and the smallest deliberate change the
      ! blocks above make -- rebuilding one trace element at its abundance --
      ! moves the mass by 1e-3. Anything between them separates the two, and
      ! 1e-8 sits five decades above the largest drift measured and five
      ! below the smallest deliberate change.
      real*8, parameter :: restart_density_agreement_tol = 1.0d-8
   ! Below this the loader's own rescaling factors are round-off and the
   ! composition it hands on is the file's; above it the loader has put a
   ! different composition in and says which block did
   ! (composition_changed_here).
   real*8, parameter :: restart_composition_move_tol = 1.0d-12
   ! The departure of the two halves that a restart of the SAME equations is
   ! allowed to carry silently. It is the rounding of the writer and of the
   ! projection the sweep applies, measured at 4e-16 on a state this code
   ! writes and at 6e-13 on the longest solve before that projection
   ! existed; anything between this and restart_density_agreement_tol is
   ! reported.
   real*8, parameter :: restart_density_rounding_tol = 1.0d-10

      ! Elements whose density had to be built from the abundance because the
      ! restart file did not carry it (see the metals block below). Allocated
      ! by load_IC, so a run that starts cold leaves it unallocated; the setup
      ! report tests for that.
      logical, allocatable :: melem_from_abundance(:)

   ! What the restart file says it was produced under, parsed from its
   ! '# coupling:' line (write_coupling_state_header, utilities.f90).
   ! ic_coupling_present is .false. for a file written before that line
   ! existed, and then every field below is meaningless and no caller may act
   ! on it -- such a file restarts exactly as it did before.
   logical :: ic_coupling_present   = .false.
   logical :: ic_sec_ion_active     = .false.
   integer :: ic_sec_ion_armed_step = -1
   real*8  :: ic_valve_eps          = -1.0d0
   character(len=8) :: ic_rec_method = ''
   ! Was the state in the restart file produced with the hydrogen ionization
   ! state carried? Absent from the header means no, which is what every
   ! file written before the option existed means as well.
   logical :: ic_ionization_transport = .false.
   ! The same statement of the He 2^3S population (He 2^3S transport).
   logical :: ic_he23s_transport = .false.
   real*8  :: ic_base_flux_const    = -1.0d0
   ! WHICH RUN STATE PRODUCED THE STATE IN THE FILE, and its clock. A file
   ! written before the field existed carries no statement, and the only
   ! thing that can be said about it is that no elapsed time was recorded
   ! with it, which is what run_mode_init means: ic_run_mode therefore
   ! starts at run_mode_init and ic_run_mode_present says whether the file
   ! stated it.
   integer :: ic_run_mode         = run_mode_init
   logical :: ic_run_mode_present = .false.
   real*8  :: ic_t_phys           = 0.0d0
   ! Did the header actually carry a readable, finite t_phys? A file that
   ! states mode=phys is claiming to stand on a trajectory, and a trajectory
   ! without the time it reached is not one a continuation can be started
   ! from; this separates "the field was read" from "the field defaulted".
   logical :: ic_t_phys_present   = .false.
   ! The length a 'cert_reason=' token is held to. Its destination is
   ! state_certification_reason (utilities.f90), which is what the writer
   ! emits from, so the length is that variable's own and is stated once: a
   ! token longer than this cannot be carried and the load is refused rather
   ! than the token silently cut.
   integer, parameter :: cert_reason_len = len(state_certification_reason)

   ! Was the state in the restart file certified as a stationary solution by
   ! the run that wrote it ('certified=' of the same line)?  An evaluation of
   ! that state re-answers exactly that question, so the claim the file makes
   ! is what its re-evaluation is held to.
   logical :: ic_certified          = .false.
   ! WHY the file says what it says: the reason of a refused claim
   ! ('no_stationary_claim' for a run that made none, 'failing_entries' for
   ! one the inventory refused) or the qualification token of a TRUE
   ! certification (species rows judged in the wind alone). It is provenance
   ! text of the IMPORTED state and never a verdict of this run: the Boolean
   ! above comes from 'certified=' alone, so a token this version does not
   ! know cannot promote an uncertified state to a certified one.
   character(len=cert_reason_len) :: ic_cert_reason = ''
   ! THE WIND START RADIUS OF A certified_in_wind CLAIM [R_p], from the
   ! cert_wind_r= token that follows cert_reason on the coupling line. A
   ! certified_in_wind file without it was written under the fixed-radius
   ! rule (before 2026-11-12) and is taken as 1.2, which the load says. 0 for
   ! every other claim.
   real*8 :: ic_cert_wind_r = 0.0d0

   ! THE CERTIFICATION PAIR AS ONE FILE STATES IT. The two halves of a state
   ! are two files, and a claim about the state is a claim about both of
   ! them, so each half's pair is read on its own and the two are compared
   ! before either is adopted. The presence flags separate "the file states
   ! F" from "the file states nothing", which is what makes a legacy header
   ! (no field) distinguishable from a disagreement.
   !
   ! state_id is the generation of the pass state a file belongs to
   ! (publish_pass_state_generation, write_output.f90), stated as the last
   ! field of the coupling line of both halves of a generation and by no
   ! other file. It is an identity, not a claim: two halves that state
   ! different ones, or a half that states one beside a half that does not,
   ! are not one state (adopt_certification_claim).
   type :: file_certification_claim
      logical :: header_present    = .false.
      logical :: certified_present = .false.
      logical :: certified         = .false.
      logical :: reason_present    = .false.
      character(len=cert_reason_len) :: reason = ''
      logical :: state_id_present  = .false.
      character(len=64) :: state_id = ''
      logical :: wind_r_present    = .false.
      real*8  :: wind_r            = 0.0d0
   end type file_certification_claim

   ! THE RESTART METADATA BLOCK
   !
   ! WHAT IT IS FOR. The state files carry the state; what they carried until
   ! now about the RUN that produced it was the coupling line and the
   ! provenance line, neither of which states the composition reservoir, the
   ! physical grid, the constant set or the option set. A state is a solution
   ! OF a configuration: reloaded under another one it is not the same
   ! problem's state, and nothing in the files said so. The block states the
   ! configuration the state solves, one field per line, and the loader
   ! compares every field with the run's own.
   !
   ! WHAT IS COMPARED, AND HOW STRICTLY.
   !   reservoir         the elemental composition the state was solved at.
   !                     Compared within heh_dev_tol, the same round-off
   !                     allowance the He/H check uses: the file's value is
   !                     the printed decimal of the input's.
   !   grid              exact labels, construction, and integer counts;
   !                     positive finite numerical fields within 8 binary64
   !                     epsilons relative. All physical centers are also
   !                     checked independently by verify_restart_radii.
   !   constants         compared EXACTLY as text, including the set name.
   !   options           compared EXACTLY, token by token
   !                     (compare_options_field). The tokens are the
   !                     switches that decide WHICH EQUATIONS the state
   !                     solves, so a difference means the file's state is a
   !                     solution of another system; the one reading that is
   !                     not a text comparison is a legacy F7.5 continuation
   !                     factor, which states an interval of factors.
   !   species_columns   reported, not refused: the loader maps species by
   !                     the label on the '# columns' line, and an element
   !                     the file does not carry is built from the abundance
   !                     and reported (the block above this one).
   !   source            reported. It identifies the executable, and the same
   !                     equations solved by two builds are the same
   !                     equations.
   !
   ! A file with no 'restart_schema' line is a file written before this block
   ! existed: it is loaded exactly as it was before, and the fact that
   ! nothing is known about the configuration it was produced under travels
   ! with the run -- printed on load, and written into the files this run
   ! produces (ic_provenance_unknown).
   integer, parameter :: restart_schema_version = 1
   ! One field per line, in this order, each line's first token being its
   ! name. The writer emits them, the loader stores them by name, so the two
   ! cannot disagree about which line is which field.
   integer, parameter :: n_meta = 8
   integer, parameter :: imeta_schema   = 1
   integer, parameter :: imeta_reservoir = 2
   integer, parameter :: imeta_species  = 3
   integer, parameter :: imeta_grid     = 4
   integer, parameter :: imeta_const    = 5
   integer, parameter :: imeta_options  = 6
   integer, parameter :: imeta_t_phys   = 7
   integer, parameter :: imeta_source   = 8
   character(len=16), parameter :: meta_tag(n_meta) = [ character(len=16) :: &
        'restart_schema', 'reservoir', 'species_columns', 'grid',            &
        'constants', 'options', 't_phys[s]', 'source' ]
   integer, parameter :: meta_len = 1024
   ! The block the restart files carried, one entry per field ('' = the file
   ! did not carry that field).
   character(len=meta_len) :: ic_meta(n_meta) = ''
   ! Did the restart pair carry the block at all? .false. is a file written
   ! before it existed, whose configuration is unknown.
   logical :: ic_restart_schema_present = .false.
   logical :: ic_provenance_unknown     = .false.
   ! The lower boundary model the restart states, as read from its
   ! provenance line; empty where the file states none.
   character(len=meta_len) :: ic_boundary_model = ''
   ! THE HYDROGEN PARTITION OF GHOST 0 AS THE STATE FILE STATES IT: n(H I)/
   ! n(H2) of the second data row (j = 0) of the Ion_species half, read raw
   ! at the schema-2 read boundary, after the pair checks (radii, metadata,
   ! the generation of the certification claim) and before anything this
   ! loader rescales or rebuilds (the He/H carry, the HeH+ deposit into H I,
   ! the reservoir row of the ghosts). It is the face partition the state was
   ! written with, held apart from f_sp(0,:), which later code rebuilds; the
   ! stationary restart compares it with this run's ghost (EXHALE_main, step
   ! 2b). Captured only when "Restart composition: loaded" is requested.
   ! The two raw densities are held, not their quotient (which need not be
   ! representable); ic_ghost_h_partition_found says whether both are
   ! finite and positive, and ic_ghost_h_partition_note says why not
   ! (capture_ghost_h_partition).
   logical :: ic_ghost_h_partition_found = .false.
   real*8  :: ic_ghost_n_hi = 0.0d0, ic_ghost_n_h2 = 0.0d0
   character(len=200) :: ic_ghost_h_partition_note = 'no state file was read'

   ! THE TOKENS OF THE 'options' FIELD, AND WHICH OF THEM A RESTART MAY BE
   ! ALLOWED TO CHANGE.
   !
   ! Comparing the whole field exactly is right for a state that claims to
   ! be stationary and wrong for the way this project reaches its
   ! solutions: converge without an option, restart with it on, converge
   ! again (the option ladder). The input key "Restart option change:" names
   ! the tokens that are ALLOWED to differ; every other difference is still
   ! refused by name, and the change that was allowed is written into the
   ! new state's block, so a rung of a ladder states what it was reached
   ! from instead of the change being silent.
   integer, parameter :: n_opt = 26
   ! THE LENGTH OF ONE TOKEN'S VALUE, the same on every path the value
   ! takes: the writer (opt_value), the reader (opt_field_value), the
   ! comparison (compare_options_field) and the value a token has in a file
   ! written before the token existed (opt_value_when_absent). The longest
   ! value written is a continuation factor, the 23 characters of ES23.16E3
   ! (factor_token_text); a longer value in a file is refused, never cut.
   integer, parameter :: opt_value_len = 32
   character(len=16), parameter :: opt_name(n_opt) = [ character(len=16) :: &
        'He23S', 'metals', 'eos_metals', 'mol', 'molbase', 'oxychem',       &
        'carrier', 'carrier_newton', 'iontrans', 'he_diff',                 &
        'he_metal_diff', 'sec_ion', 'caloric_mono', 'excH', 'base_ir',      &
        'mol_ir', 'mol_heat', 'visc', 'cond', 'jlya', 'wellbal',            &
        'interdiff_enth', 'carrier_enth', 'lowE_partition', 'stage_enth',   &
        'he23strans' ]
   ! WHICH TOKENS MAY NEVER BE NAMED, and why: these four decide WHICH
   ! SPECIES THE STATE FILES CARRY. metals adds the metal ionization
   ! stages, mol the four molecular carriers, oxychem the three oxygen
   ! carriers; carrier gives each transported carrier a continuity equation
   ! and a column of its own. A state whose columns are not this run's
   ! columns is not this run's state, so such a change is a cold start and
   ! not a restart, whatever the input names. The grid is not a token of
   ! this field at all (it is the 'grid' field, N included) and is refused
   ! the same way.
   !
   ! iontrans is NOT one of them. The three ionization stages have a column
   ! in every state file this code writes -- n(H II), n(He II), n(He III)
   ! are species of the atomic mixture -- and what the key changes is
   ! whether those columns are the local root of each cell or a partition
   ! the flow carried. So a state produced without the key is an admissible
   ! STARTING POINT for a run with it, and the other way round, which is
   ! what the two notes beside the option ladder below already say happens
   ! ("the transport starts from it and relaxes over the ionization
   ! time"). It is a change of the equations, so it must still be named on
   ! a "Restart option change:" line and is written into the new state's
   ! block; it is not a change of what the file holds.
   !
   ! he23strans is not one either, for the same reason: n(He 2^3S) has a
   ! column in every state file written with the level tracked, and the
   ! key changes whether that column is the local root of its cell or a
   ! population the flow carried.
   logical, parameter :: opt_changes_layout(n_opt) = [                      &
        .false., .true.,  .false., .true.,  .false., .true.,                &
        .true.,  .false., .false., .false.,                                 &
        .false., .false., .false., .false., .false.,                        &
        .false., .false., .false., .false., .false., .false.,               &
        .false., .false., .false. , .false., .false. ]
   ! A ROUTE TOKEN: the same equations, solved by another algorithm.
   ! carrier_newton says whether the transported balances are unknowns of
   ! the Newton vector, solved together with the wind as one block, or are
   ! relaxed at a held wind in alternation with it. Both routes carry the
   ! same rows in the same state files with the same columns: the balances
   ! whose residual must vanish are the same balances, and a state that is
   ! stationary is stationary under either. Under the metadata contract
   ! the route that produced a
   ! state is metadata OF the state and not a statement of which equations
   ! it solves, so a difference in this token is admissible without being
   ! named: the loaded state is a starting point of the same system. The
   ! difference is still reported, and written into the new state's history
   ! as a route_change line, so a state states which route reached it.
   logical, parameter :: opt_is_route(n_opt) = [                            &
        .false., .false., .false., .false., .false., .false.,               &
        .false., .true.,  .false., .false.,                                 &
        .false., .false., .false., .false., .false.,                        &
        .false., .false., .false., .false., .false., .false.,               &
        .false., .false., .false. , .false., .false. ]
   ! THE VALUE A TOKEN HAS IN A FILE WRITTEN BEFORE THE TOKEN EXISTED. A
   ! token added to the vocabulary is absent from every state written
   ! earlier, and what such a state solved is known: the equations of the
   ! code that wrote it, which had no such term. interdiff_enth (the
   ! interdiffusion enthalpy flux of the energy equation, He_diffusion) did
   ! not exist before, so an older state was solved without it and reads
   ! as F; so does carrier_enth (the enthalpy flux of the transported
   ! molecular carriers), lowE_partition (the Furlanetto & Stoever 2010
   ! partition of the 10.2-30 eV photoelectrons) and stage_enth (the
   ! enthalpy flux of the carried ionization stages relative to their
   ! element) and he23strans (the transported He 2^3S population), which
   ! older states were solved without. An empty entry means
   ! the token has always been written, and its absence from a file of this
   ! schema is refused as before.
   character(len=opt_value_len), parameter ::                               &
        opt_value_when_absent(n_opt) = [ character(len=opt_value_len) ::    &
        '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '',     &
        '', '', '', '', '', 'F', 'F', 'F' , 'F', 'F' ]
   ! THE TOKENS THAT CARRY A CONTINUATION FACTOR. cond and interdiff_enth
   ! state T for the equation, F for no term, and the factor s itself where
   ! 0 <= s < 1 (conduction_scale, interdiffusion_enthalpy_scale; the two
   ! functions refuse a factor outside [0, 1]). The factor is written
   ! ES23.16E3 (factor_token_text): seventeen significant digits, so two
   ! different factors are two different tokens and the text reads back as
   ! the same double. The files written from 2026-09-29 until the factor
   ! was written this way carry it F7.5 ('0.50000'), which maps every
   ! factor of an interval 1e-5 wide onto one token; such a LEGACY token is
   ! recognized for these two tokens only (factor_token_kind) and compared
   ! as the interval it stands for (compare_options_field).
   logical, parameter :: opt_is_continuation_factor(n_opt) = [              &
        .false., .false., .false., .false., .false., .false.,               &
        .false., .false., .false., .false.,                                 &
        .false., .false., .false., .false., .false.,                        &
        .false., .false., .false., .true.,  .false., .false.,               &
        .true.,  .false., .false. , .false., .false. ]
   ! Half the width of the rounding interval of a legacy F7.5 token: F7.5
   ! writes v for every factor s with |s - v| <= 5e-6.
   real*8, parameter :: legacy_factor_half_width = 5.0d-6
   ! What factor_token_kind finds a factor token's value to be.
   integer, parameter :: factor_kind_malformed = 0
   integer, parameter :: factor_kind_switch    = 1
   integer, parameter :: factor_kind_exact     = 2
   integer, parameter :: factor_kind_legacy    = 3
   ! The tokens the input named as allowed to differ, set by input_read
   ! from "Restart option change:" (which is where an unknown token and a
   ! layout token are refused, the input file being what states them).
   logical :: restart_option_change_named(n_opt) = .false.
   logical :: restart_option_change_given = .false.
   ! THE STATE'S OPTION-CHANGE HISTORY, one line per restart at which a
   ! named option was allowed to differ: the line this run adds and the
   ! lines the loaded file already carried, in that order, so the rungs of
   ! a ladder can be read back from the last state it produced. The cap is
   ! a history length and not a physical limit; when it is reached the
   ! oldest line is replaced by one line stating how many were dropped, so
   ! a truncated history says that it is truncated.
   integer, parameter :: max_option_change = 32
   character(len=meta_len) :: ic_option_change(max_option_change) = ''
   integer :: n_ic_option_change      = 0
   integer :: n_option_change_dropped = 0
   ! Did the load actually change a named option, and did it find a named
   ! token that does not differ? Reported by the setup report.
   logical :: ic_option_change_applied = .false.
   logical :: ic_option_change_inert   = .false.
   ! Did the load change the ROUTE, that is the carrier_newton token?
   logical :: ic_route_change_applied  = .false.
   ! Did the load read a legacy factor token as a change of representation
   ! only (the requested factor inside the token's rounding interval)? The
   ! state then loads as a seed and its inherited claim is dropped
   ! (legacy_factor_token).
   logical :: ic_legacy_factor_migrated = .false.
   ! THE ROUTE THAT PRODUCED THE STATE THIS RUN WRITES. True once the
   ! transported balances are unknowns of the Newton vector: from the first
   ! pass under "Coupled carrier solve: True" (carrier_in_newton), or from
   ! the pass at which "On stall" hands the state to the block, which sets
   ! this and leaves carrier_in_newton at what the input said. The written
   ! carrier_newton token states which map the state came out of, so a
   ! state produced by the block after a handover does not record itself as
   ! a state of the alternation.
   logical :: carrier_rows_entered_newton = .false.

      private :: compare_restart_grid, parse_restart_grid
      private :: grid_decimal_token, refuse_restart_grid

      contains

      subroutine load_IC(rho,v,p,T,f_sp,W)

      ! Integer variables
      integer :: j, k, ios, nlab, c, e, i0, im, nrec

      ! Loaded number densities for every f_sp column (zero = not in file)
      real*8, dimension(1-Ng:N+Ng,n_species) :: nsp_l
      ! The composition of the gas the reservoir holds at the base level,
      ! which is what the lower ghost rows of the state carry (see the block
      ! near the end of load_IC).
      real*8, dimension(n_species)        :: f_sp_base_row
      ! Metal and molecular densities assembled for the calc_rho mass policy
      real*8, dimension(1-Ng:N+Ng,n_mion) :: nm_l
      real*8, dimension(1-Ng:N+Ng,4)      :: nmol_l
      ! Oxygen carriers of the loaded state (OH, H2O, CO); zero for a file
      ! written before the oxygen chemistry existed.
      real*8, dimension(1-Ng:N+Ng,3)      :: nox_l
      ! Oxygen-chemistry seeding of a restart file that predates the option.
      logical :: ox_seeded
      logical :: ex_hyd, ex_ion
      integer :: ic0
      real*8  :: T_K_l, nOtot, nCtot, nCO_l, nOfam, nOH_l, nH2O_l
      real*8  :: f_oh_l, f_h2o_l, sO_l, sC_l, dH_l
      real*8, dimension(1-Ng:N+Ng)        :: rho_dim
      ! The mass density column of the state file, and how far the mass the
      ! file's own species columns carry stands from it (see the block that
      ! reconstructs the density below).
      real*8, dimension(1-Ng:N+Ng)        :: rho_file
      real*8  :: mass_dev, mass_dev_j, s_close
      integer :: j_mass
      ! DID THIS LOADER CHANGE THE COMPOSITION ITSELF?  Set at each block
      ! that does, and it is what decides which half of the file states the
      ! density (see the reconstruction below).  `why' names the first such
      ! block for the message.
      logical            :: composition_changed_here
      character(len=120) :: composition_changed_why
      ! Cell centers the restart file carries. The grid is a property of the
      ! run: define_grid builds r, r_edg, dr_j, j_min and j_flux from
      ! "Grid type", "Base grid", "Grid cells" and "Outer radius", and only
      ! r appears in the state file. Assigning the file's column into r would
      ! march centers from one construction against faces, widths and window
      ! indices from another, so the column is read here and compared with r
      ! instead.
      real*8, dimension(1-Ng:N+Ng)        :: r_file
      ! Hydrogen nuclei density of the loaded state (free + bound in molecules)
      real*8, dimension(1-Ng:N+Ng)        :: nH_l
      ! Helium nuclei density of the loaded state, and the two factors that
      ! carry the loaded composition onto the input one
      real*8, dimension(1-Ng:N+Ng)        :: nHe_l, sH_l, sHe_l
      real*8 :: heh_loaded, heh_dev, gotH_l, gotHe_l
      ! The cell whose He/H is farthest from the input's, its ratio
      ! there and that cell's own departure: the check is a maximum
      ! over the physical cells and the messages name the cell it
      ! attained (report_deviating_heh_cell).
      integer :: j_heh
      real*8  :: heh_at_j, heh_dev_j
      logical :: col_present(n_species), elem_ok
      ! Auxiliary temporary variable
      real*8 :: tmp
      ! Loaded El/H at the base cell, and the single factor that carries the
      ! loaded metal column onto a handoff reservoir (metals block below)
      real*8 :: elh_l, r_el
      real*8 :: vals(80)
      ! The two state files this call reads, named once (see the use
      ! statement above).
      character(len=8192) :: f_hyd, f_ion

      character(len=8192) :: line
      ! The restart metadata block of each of the two state files, stored by
      ! field name as it is read (parse_restart_metadata_line) and compared
      ! with this run's own configuration afterwards.
      character(len=meta_len) :: meta_h(n_meta), meta_i(n_meta)
      ! The stationary claim each half of the state states about itself,
      ! read before either is adopted (adopt_certification_claim).
      type(file_certification_claim) :: claim_h, claim_i
      character(len=16)   :: labels(80)
      integer :: col2fsp(80)
      logical :: has_header
      ! The '# mapped:' lines of the Ion_species half, and how many of them
      ! do not state a mapping on unchanged centers (capture_ghost_h_partition).
      integer :: n_mapped, n_mapped_moved

      ! Output variables
      real*8, dimension(1-Ng:N+Ng),   intent(out) :: rho,v,p,T
      real*8, dimension(1-Ng:N+Ng,n_species), intent(out) :: f_sp
      real*8, dimension(3,1-Ng:N+Ng), intent(out) :: W



      ! The IC files carry one record per cell, N + 2*Ng rows. Since N is a
      ! runtime value ("Grid cells:"), a restart file written at a different
      ! N would otherwise die below with a bare end-of-file error; count the
      ! data records first and state the actual mismatch.
      nrec = 0
      ic_coupling_present = .false.
      ic_ghost_h_partition_found = .false.
      ic_ghost_n_hi              = 0.0d0
      ic_ghost_n_h2              = 0.0d0
      ic_ghost_h_partition_note  = 'not captured ("Restart composition:'//&
                                   ' blended")'
      n_mapped       = 0
      n_mapped_moved = 0
      nlab           = 0
      meta_h = ''
      meta_i = ''
      claim_h = file_certification_claim(.false., .false., .false.,        &
                                         .false., '', .false., '')
      claim_i = file_certification_claim(.false., .false., .false.,        &
                                         .false., '', .false., '')
      ! The loaded state's own option-change history starts empty and is
      ! filled from the file, so this run's line is appended after it.
      ic_option_change        = ''
      n_ic_option_change      = 0
      n_option_change_dropped = 0
      f_hyd = molecular_seed_state_file('Hydro_ioniz')
      f_ion = molecular_seed_state_file('Ion_species')
      if (molecular_seed_on()) then
         write(*,'(A)') ' (load_IC) molecular seed: the state being read'//&
              ' is the ATOMIC state in'
         write(*,'(A)') '   '//trim(f_hyd)
         write(*,'(A)') '   '//trim(f_ion)
      endif
      ! A missing pair is reported as missing. An open without status='old'
      ! would create an empty file and the count below would then report
      ! "0 data rows", which names the wrong cause (found 2026-10-26).
      inquire(file = trim(f_hyd), exist = ex_hyd)
      inquire(file = trim(f_ion), exist = ex_ion)
      if (.not. ex_hyd .or. .not. ex_ion) then
         write(*,'(A)') ' (load_IC) ERROR: "Load IC? True" but the IC pair is not there:'
         if (.not. ex_hyd) write(*,'(A)') '   missing '//trim(f_hyd)
         if (.not. ex_ion) write(*,'(A)') '   missing '//trim(f_ion)
         write(*,'(A)') '   Put Hydro_ioniz_IC.txt and Ion_species_IC.txt in the output'//&
              ' directory, or set "Load IC? False".'
         error stop 1
      endif
      open(unit = 1, file = trim(f_hyd), status = 'old')
      do
         read(1,'(A)',iostat=ios) line
         if (ios .ne. 0) exit
         if (is_comment(line)) then
            ! THE LINE'S OWN LABEL, not a substring of it. A mapped seed
            ! carries '# mapped-from-coupling:' beside its own
            ! '# coupling:' line: that one states what the SOURCE state was
            ! produced under, which is provenance of the mapping and not a
            ! statement about the state in this file (map_state_to_grid.py
            ! writes the state's own line as an initialization seed,
            ! mode=init t_phys=0 certified=F). Matched by substring, the
            ! provenance line was read as a second coupling header and its
            ! fields replaced the state's own.
            if (comment_field_is(line, 'coupling:')) then
               call parse_coupling_header(line)
               call parse_certification_claim(line, claim_h, trim(f_hyd))
            endif
            call parse_restart_metadata_line(line, meta_h)
            call parse_boundary_model_line(line)
            ! WHICH CONVERSION PRODUCED THE SEED OF THIS STATE. The run
            ! that solves builds no seed of its own, so the sentence the
            ! state carries is what says which x2 source and which
            ! thermodynamic invariant the molecular state it descends from
            ! came out of; write_output writes it again unchanged.
            call molecular_seed_statement_from_line(line)
            call collect_option_change_line(line)
         else
            nrec = nrec + 1
         endif
      enddo
      close(1)
      ! WHAT THE STATE WAS PRODUCED UNDER, AGAINST WHAT THIS RUN WILL DO TO
      ! IT. The H+ column of a file written with the ionization state
      ! carried is a transported quantity; restarted with the option off,
      ! the first sweep replaces it by the local root of its own cell, which
      ! for the wind this option exists for is a factor of several. That is
      ! a legitimate thing to ask for and it is not refused -- but it is not
      ! something to discover afterwards from the profile.
      if (ic_ionization_transport .and. .not. ionization_transport) then
         write(*,*) ' (load_IC) NOTE: this state was written with'
         write(*,*) '   "Ionization transport: True" and is being restarted'
         write(*,*) '   without it. Its H+ column is a transported'
         write(*,*) '   ionization state and the first sweep will replace'
         write(*,*) '   it by the local equilibrium of each cell.'
      endif
      if (ionization_transport .and. ic_coupling_present .and.               &
          .not. ic_ionization_transport) then
         write(*,*) ' (load_IC) NOTE: "Ionization transport: True", but the'
         write(*,*) '   state being restarted was produced without it, so'
         write(*,*) '   its H+ column is a local equilibrium. The transport'
         write(*,*) '   starts from it and relaxes over the ionization time.'
      endif
      if (ic_he23s_transport .and. .not. he23s_transport) then
         write(*,*) ' (load_IC) NOTE: this state was written with'
         write(*,*) '   "He 2^3S transport: True" and is being restarted'
         write(*,*) '   without it. Its He 2^3S column is a transported'
         write(*,*) '   population and the first sweep will replace it by'
         write(*,*) '   the local root of each cell.'
      endif
      if (he23s_transport .and. ic_coupling_present .and.                   &
          .not. ic_he23s_transport) then
         write(*,*) ' (load_IC) NOTE: "He 2^3S transport: True", but the'
         write(*,*) '   state being restarted was produced without it, so'
         write(*,*) '   its He 2^3S column is the local root of each cell.'
         write(*,*) '   The transport starts from it.'
      endif
      if (nrec .ne. N + 2*Ng) then
         write(*,'(A,I0,A,I0,A)')                                            &
            ' (load_IC) ERROR: '//trim(f_hyd)//' has ', nrec,                &
            ' data rows, but the grid needs N + 2*Ng = ', N + 2*Ng,          &
            ' (the IC was written at a different "Grid cells:" N,'//         &
            ' or the file is truncated).'
         error stop 1
      endif

      ! Load thermodynamic variables (skip any '#' header lines)
      open(unit = 1, file = trim(f_hyd), status = 'old')
         read(1,'(A)') line
         do while (is_comment(line))
            read(1,'(A)') line
         enddo
         read(line,*) r_file(1-Ng), rho_file(1-Ng), v(1-Ng), p(1-Ng),    &
                      T(1-Ng), tmp, tmp
         do j = 2-Ng,N+Ng
            read(1,*) r_file(j), rho_file(j), v(j), p(j), T(j), tmp, tmp
         enddo
      close(1)
      call verify_restart_radii(r_file, trim(f_hyd))

      ! Adimensionalize
      v = v/v0
      p = p/p0
      T = T/T0

      ! Load ionization profiles
      nsp_l       = 0.0d0
      col_present = .false.

      open(unit = 2, file = trim(f_ion), status = 'old')
      read(2,'(A)') line
      has_header = is_comment(line)

      if (has_header) then
         ! ---- schema-2 file: map columns by label ----
         nlab = 0
         do while (is_comment(line))
            ! THE FIELD OF A COMMENT LINE IS ITS FIRST TOKEN, not a
            ! substring of it: 'species_columns' and the NOTE prose of an
            ! advection-corrected file both contain 'columns', and either
            ! read as a label line would replace the species labels with
            ! whatever words followed. (Found while adding the metadata
            ! block, which carries such a field name.)
            if (comment_field_is(line, 'columns'))                        &
               call parse_labels(line, labels, nlab)
            ! The stationary claim is a claim about the STATE, and this file
            ! is half of it: a pair whose halves claim different things is
            ! not one state, so this half is read even though the writer
            ! states the claim on Hydro_ioniz alone.
            if (comment_field_is(line, 'coupling:'))                      &
               call parse_certification_claim(line, claim_i, trim(f_ion))
            call parse_restart_metadata_line(line, meta_i)
            ! A MAPPED SEED'S GHOST-0 ROW IS THE SOURCE'S ONLY WHERE ITS
            ! CENTER IS THE SOURCE'S. map_state_to_grid.py maps every row,
            ! ghosts included, by interpolation in ln r of the ratios to the
            ! hydrogen nuclei; on the source's own center it returns the
            ! source's row (to round-off), anywhere else an interpolation or
            ! extrapolation that need not be the source's ghost, whatever
            ! the physical centers do. Its '# mapped:' line states the
            ! relative shift of the ghost-0 center (exactly 0.00e+00 only for
            ! equal centers); a line without that statement (a mapper that
            ! did not write it) counts as moved. The line is not carried into
            ! the files a run writes. Read only for "Restart composition:
            ! loaded".
            if (restart_composition_loaded .and.                          &
                comment_field_is(line, 'mapped:')) then
               n_mapped = n_mapped + 1
               if (index(line, 'relative shift of the ghost-0 center'//    &
                         ' 0.00e+00;') .eq. 0)                             &
                  n_mapped_moved = n_mapped_moved + 1
            endif
            read(2,'(A)',iostat=ios) line
            if (ios .ne. 0) exit
         enddo
         if (nlab .lt. 2) error stop '(load_IC) header found but no "# columns" line'

         ! Build the label -> f_sp column map (0 = ignore). labels(1) is r.
         col2fsp = 0
         do k = 2, nlab
            col2fsp(k) = species_column(labels(k))
            if (col2fsp(k) .gt. 0) col_present(col2fsp(k)) = .true.
         enddo

         ! First data record is already in 'line'
         read(line,*) (vals(k), k = 1,nlab)
         call scatter_row(1-Ng, vals, col2fsp, nlab, nsp_l, r_file)
         do j = 2-Ng,N+Ng
            read(2,*) (vals(k), k = 1,nlab)
            call scatter_row(j, vals, col2fsp, nlab, nsp_l, r_file)
         enddo

      else
         ! ---- legacy headerless file: fixed 7-column layout ----
         rewind(2)
         do j = 1-Ng,N+Ng
            read(2,*) r_file(j),             &
                      nsp_l(j,isp_HI),       &
                      nsp_l(j,isp_HII),      &
                      nsp_l(j,isp_HeI),      &
                      nsp_l(j,isp_HeII),     &
                      nsp_l(j,isp_HeIII),    &
                      nsp_l(j,isp_HeTR)
         enddo
         col_present(isp_HI:isp_HeTR) = .true.
      endif
      close(2)
      call verify_restart_radii(r_file, trim(f_ion))

      ! THE CONFIGURATION THE STATE IS A STATE OF, before anything is done
      ! with the state itself.
      call verify_restart_metadata(meta_h, meta_i)

      ! WHAT THE STATE CLAIMS ABOUT ITSELF: the one pair the two halves
      ! state, into the imported metadata (see the routine).
      call adopt_certification_claim(claim_h, claim_i)
      ! A claim is about the state UNDER THE EQUATIONS IT WAS WRITTEN WITH.
      ! A restart that changes a physics option ("Restart option change:",
      ! compare_options_field) loads it as a starting point of other
      ! equations, so the claim is not carried into a file this run writes
      ! without measuring (an IC dump), nor held against an evaluation.
      if (ic_option_change_applied .and. ic_certified) then
         ic_certified   = .false.
         ic_cert_reason = 'option_change_seed'
      endif
      ! A legacy factor token names an interval of factors and not the one
      ! the state was solved at, so the state is not known to be a solution
      ! of this run's equations even where the requested factor lies inside
      ! that interval: it loads as a seed, and the claim is not carried.
      if (ic_legacy_factor_migrated .and. ic_certified) then
         ic_certified   = .false.
         ic_cert_reason = 'legacy_factor_token'
      endif

      ! THE GHOST-0 HYDROGEN PARTITION THE FILE STATES, captured here when
      ! "Restart composition: loaded" asks for it: after the pair checks
      ! above and before the composition is rescaled or any ghost row
      ! rebuilt below.
      if (restart_composition_loaded)                                     &
         call capture_ghost_h_partition(has_header, labels, nlab,          &
                                        nsp_l(0,isp_HI), nsp_l(0,isp_H2),  &
                                        n_mapped, n_mapped_moved)

      composition_changed_here = .false.
      composition_changed_why  = ''

      ! Zero the whole f_sp before any assignment so columns not restored
      ! below -- in particular the molecular columns, absent from most IC
      ! files -- are defined.
      f_sp = 0.0d0

      ! ---- carry the loaded H/He onto the input composition ----
      ! The file holds absolute species densities, so a state written by a run
      ! at a different "He/H number ratio" would otherwise be used as it
      ! stands: the restart would run the donor's composition while the setup
      ! report echoes the input one, and nothing downstream would notice --
      ! measured, a He/H = 10 restart seeded from a He/H = 1 solution converged
      ! back to He/H = 1 everywhere. The input file is the authority on
      ! composition, so the loaded hydrogen and helium are rescaled to it,
      ! holding each cell's H + He nuclei count and each element's
      ! ionization-stage split; the trace metals are defined per hydrogen
      ! nucleus and so follow hydrogen. A restart at the composition it was
      ! written with leaves every density untouched.
      !
      ! HeH+ carries one nucleus of each, so a single factor cannot set both
      ! counts; a molecular state whose composition disagrees with the input
      ! is refused rather than approximated.
      if (thereis_He) then
         nH_l  = nsp_l(:,isp_HI)  + nsp_l(:,isp_HII)                      &
               + 2.0d0*(nsp_l(:,isp_H2) + nsp_l(:,isp_H2p))               &
               + 3.0d0*nsp_l(:,isp_H3p) + nsp_l(:,isp_HeHp)               &
               + nsp_l(:,isp_OH) + 2.0d0*nsp_l(:,isp_H2O)
         ! The HeI column of an output file is the TOTAL He I density, He
         ! 2^3S included, so the triplet column is not added again here.
         nHe_l = nsp_l(:,isp_HeI) + nsp_l(:,isp_HeII)                     &
               + nsp_l(:,isp_HeIII) + nsp_l(:,isp_HeHp)
         ! OVER THE PHYSICAL CELLS ONLY.  The ghosts are boundary data: the
         ! lower pair is the inflow reservoir, whose molecular partition the
         ! handoff imposes and the sweep re-pins every step, and the upper
         ! pair mirrors the top cell.  They are rebuilt on the first step of
         ! the restart, and the input's He/H is the authority on the
         ! atmosphere, not on them.  Why (found 2026-09-05): a
         ! carrier-transport snapshot can carry its lower ghost with He/H 2.1e-5
         ! off the input while every physical cell agrees to 1e-6, and that
         ! ghost alone would send the restart into the rescale branch, which the
         ! HeH+ clause below then refuses.  Such a ghost comes from a writer
         ! defect -- the molecular columns came from the sweep's arrays while
         ! the atomic ones were f_sp*rho at the write, and the ghost's rho
         ! had moved in between (docs/Update_EXHALE_stage1.pdf section 169;
         ! files written with that defect still carry such ghosts).
         ! The range stays physical either way: a check on the input's He/H
         ! has nothing to say about boundary data.
         ! THE CELL THE CHECK IS ABOUT IS THE ONE FARTHEST FROM THE INPUT,
         ! and it is the cell the messages below name. The quantity that
         ! decides is heh_dev, the largest relative departure over the
         ! physical cells; a molecular restart whose He/H varies with radius
         ! can agree with the input at the top cell to four digits and
         ! disagree by percent at a front, so a message naming any other cell
         ! states that the file was written at the composition the input asks
         ! for and then refuses it (MEASURED on a coupled-carrier state: top
         ! cell 7.9307E-02 against the input 7.9307E-02, largest departure
         ! 3.96E-02 relative at cell 199, r = 1.0906).
         heh_dev  = 0.0d0
         j_heh    = 0
         heh_at_j = 0.0d0
         do j = 1, N
            if (nH_l(j) .gt. 0.0d0) then
               heh_loaded = nHe_l(j)/nH_l(j)
               heh_dev_j  = abs(heh_loaded - HeH)/max(HeH,1.0d-30)
               if (heh_dev_j .gt. heh_dev) then
                  heh_dev  = heh_dev_j
                  j_heh    = j
                  heh_at_j = heh_loaded
               endif
            endif
         enddo
         if (heh_dev .gt. heh_dev_tol) then
            if (maxval(nHe_l) .le. 0.0d0) then
               write(*,'(A,ES11.4,A)')                                    &
                  ' (load_IC) ERROR: the input asks for He/H =', HeH,     &
                  ' but the restart file carries no helium at all;'//     &
                  ' there is nothing to rescale. Start this composition'//&
                  ' cold, or restart from a helium-bearing state.'
               error stop 1
            endif
            if (maxval(abs(nsp_l(:,isp_HeHp))) .gt. 0.0d0 .and.            &
                .not. he_diffusion) then
               write(*,'(A)')                                             &
                  ' (load_IC) ERROR: the restart file does not carry'//   &
                  ' the He/H the input asks for, and the state carries'
               write(*,'(A)') '   HeH+, whose nucleus of each element'//  &
                  ' cannot be rescaled by one factor. Restart a'//        &
                  ' molecular state at'
               write(*,'(A)') '   its own composition.'
               call report_deviating_heh_cell(j_heh, heh_at_j, heh_dev)
               error stop 1
            endif
            sH_l  = (nH_l + nHe_l)/(1.0d0 + HeH)/max(nH_l, 1.0d-30)
            sHe_l = HeH*(nH_l + nHe_l)/(1.0d0 + HeH)/max(nHe_l, 1.0d-30)
            ! With He_diffusion the cell-by-cell element split IS the state
            ! being restarted: the diffusion operator produced it, and a
            ! separated profile is the physics, not a defect of the file.
            ! Only the base cells are set to the reservoir composition --
            ! that is where the operator itself holds a Dirichlet HeH -- and
            ! every cell above keeps the helium fraction it was written with.
            ! Without the flag the input file remains the authority on the
            ! composition and the whole column is rescaled, as before.
            if (he_diffusion) then
               do j = 2, N+Ng
                  sH_l(j)  = 1.0d0
                  sHe_l(j) = 1.0d0
               enddo
            endif
            ! The factors this branch applies are 1 to round-off for a
            ! state written at the input's He/H; under He_diffusion only the
            ! base cells are touched at all.  What matters below is whether
            ! the composition MOVED, so the flag is set on the factors and
            ! not on the fact that the branch was entered.
            !
            ! OVER THE PHYSICAL CELLS ONLY, for the reason the block above
            ! states: the ghost rows are boundary data and are not read, so
            ! their factors say nothing about the state.  Measured with them
            ! in: scaling the H2 column of the two lower ghost rows of one
            ! restart by 1 + 1e-6 -- rows this loader now replaces -- carried
            ! the ghosts' own factors past this tolerance, turned the flag
            ! on and sent the density branch below the other way, moving the
            ! physical column at 1e-13 and the cell-1 continuity row from
            ! 8.86e-09 to 8.26e-09.
            if (max(maxval(abs(sH_l(1:N)  - 1.0d0)),                      &
                    maxval(abs(sHe_l(1:N) - 1.0d0)))                      &
                .gt. restart_composition_move_tol) then
               composition_changed_here = .true.
               if (len_trim(composition_changed_why) .eq. 0)              &
                  composition_changed_why = 'the loaded H/He was'//       &
                     ' rescaled onto the input He/H'
            endif
            nsp_l(:,isp_HI)    = nsp_l(:,isp_HI)   *sH_l
            nsp_l(:,isp_HII)   = nsp_l(:,isp_HII)  *sH_l
            nsp_l(:,isp_H2)    = nsp_l(:,isp_H2)   *sH_l
            nsp_l(:,isp_H2p)   = nsp_l(:,isp_H2p)  *sH_l
            nsp_l(:,isp_H3p)   = nsp_l(:,isp_H3p)  *sH_l
            ! OH and H2O carry only H among the two elements being rescaled
            ! (their oxygen follows hydrogen through melem_ab, like every
            ! trace metal), so they scale with the hydrogen factor.
            nsp_l(:,isp_OH)    = nsp_l(:,isp_OH)   *sH_l
            nsp_l(:,isp_H2O)   = nsp_l(:,isp_H2O)  *sH_l
            nsp_l(:,isp_CO)    = nsp_l(:,isp_CO)   *sH_l
            nsp_l(:,isp_HeI)   = nsp_l(:,isp_HeI)  *sHe_l
            nsp_l(:,isp_HeII)  = nsp_l(:,isp_HeII) *sHe_l
            nsp_l(:,isp_HeIII) = nsp_l(:,isp_HeIII)*sHe_l
            nsp_l(:,isp_HeTR)  = nsp_l(:,isp_HeTR) *sHe_l
            do im = 1, n_mion
               nsp_l(:,mion_fsp(im)) = nsp_l(:,mion_fsp(im))*sH_l
            enddo
            ! HeH+ carries a nucleus of each element, so no single factor can
            ! rescale it. With He_diffusion the only cells rescaled at all are
            ! the base and its inner ghosts -- the column above keeps the
            ! diffused split -- so those cells are projected onto their two
            ! element totals exactly as binary_element_diffusion writes back:
            ! HeH+ takes the smaller of the two factors and the nuclei that
            ! leaves short are deposited into the neutral ground species.
            if (he_diffusion) then
               do j = 1-Ng, 1
                  if (nsp_l(j,isp_HeHp) .le. 0.0d0) cycle
                  nsp_l(j,isp_HeHp) = nsp_l(j,isp_HeHp)                    &
                                      *min(sH_l(j), sHe_l(j))
                  gotH_l  = nsp_l(j,isp_HI) + nsp_l(j,isp_HII)             &
                          + 2.0d0*(nsp_l(j,isp_H2) + nsp_l(j,isp_H2p))     &
                          + 3.0d0*nsp_l(j,isp_H3p) + nsp_l(j,isp_HeHp)     &
                          + nsp_l(j,isp_OH) + 2.0d0*nsp_l(j,isp_H2O)
                  gotHe_l = nsp_l(j,isp_HeI) + nsp_l(j,isp_HeII)           &
                          + nsp_l(j,isp_HeIII) + nsp_l(j,isp_HeHp)
                  if (nH_l(j)*sH_l(j) .gt. gotH_l)                         &
                     nsp_l(j,isp_HI)  = nsp_l(j,isp_HI)                    &
                                        + (nH_l(j)*sH_l(j) - gotH_l)
                  if (nHe_l(j)*sHe_l(j) .gt. gotHe_l)                      &
                     nsp_l(j,isp_HeI) = nsp_l(j,isp_HeI)                   &
                                        + (nHe_l(j)*sHe_l(j) - gotHe_l)
               enddo
            endif
            if (he_diffusion) then
               write(*,'(A,ES11.4,A,ES11.4,A)')                           &
                  ' (load_IC) He_diffusion: the diffused He/H profile of'//&
                  ' the restart file is kept (top cell He/H =',           &
                  nHe_l(N)/nH_l(N), '); base cells set to the input He/H =',&
                  HeH, '.'
            else
               write(*,'(A,ES13.6,A)')                                    &
                  ' (load_IC) restart file rescaled to the input He/H =', &
                  HeH, '; its own He/H at the cell farthest from that:'
               call report_deviating_heh_cell(j_heh, heh_at_j, heh_dev)
            endif
         endif
      endif

      ! ---- metals the file does not carry: build them from the abundance ----
      ! Two ways a restart file can fail to carry an element: it has no column
      ! for some ionization stage (legacy headerless files, or a file written
      ! by a run with fewer elements), or it has the columns but they are
      ! identically zero because the run that wrote them had metals OFF. The
      ! schema-2 writer emits the metal columns unconditionally, so the column
      ! test alone accepts a metals-off file and the restart then runs with
      ! zero metal density everywhere -- while the base boundary condition
      ! still counts metals in the mass and particle budget (eos_metals),
      ! which leaves an O(1) residual in the first cells.
      !
      ! Such an element is initialized exactly as a cold start does (set_IC):
      ! n_X = melem_ab(e) * n_H with all of it in the neutral stage. It is put
      ! into the loaded density array BEFORE the mass density is reconstructed,
      ! so calc_rho sees it and the restart keeps the mass closure
      ! sum_i f_i A_i = 1 that the cold start has by construction.
      nH_l = nsp_l(:,isp_HI)  + nsp_l(:,isp_HII)                         &
           + 2.0d0*(nsp_l(:,isp_H2) + nsp_l(:,isp_H2p))                  &
           + 3.0d0*nsp_l(:,isp_H3p) + nsp_l(:,isp_HeHp)                  &
           + nsp_l(:,isp_OH) + 2.0d0*nsp_l(:,isp_H2O)
      if (.not. allocated(melem_from_abundance))                         &
         allocate(melem_from_abundance(n_melem))
      melem_from_abundance = .false.
      do e = 1, n_melem
         i0 = melem_i0(e)
         elem_ok = .true.
         do k = 0, melem_top(e)
            if (.not. col_present(mion_fsp(i0+k))) elem_ok = .false.
         enddo
         if (elem_ok) then
            tmp = 0.0d0
            do k = 0, melem_top(e)
               tmp = tmp + sum(abs(nsp_l(1:N,mion_fsp(i0+k))))
            enddo
            ! An oxygen-chemistry state can hold nearly all of its oxygen and
            ! all of its carbon in OH, H2O and CO, with the ion stages at
            ! zero. Counting only the stages would call the element absent
            ! and rebuild it from the abundance, doubling it.
            if (e .eq. iel_O) tmp = tmp                                    &
               + sum(abs(nsp_l(1:N,isp_OH))) + sum(abs(nsp_l(1:N,isp_H2O))) &
               + sum(abs(nsp_l(1:N,isp_CO)))
            if (e .eq. iel_C) tmp = tmp + sum(abs(nsp_l(1:N,isp_CO)))
            if (tmp .le. 0.0d0) elem_ok = .false.
         endif
         if (elem_ok) cycle
         do k = 0, melem_top(e)
            c = mion_fsp(i0+k)
            if (k .eq. 0) then
               nsp_l(:,c) = melem_ab(e)*nH_l
            else
               nsp_l(:,c) = 0.0d0
            endif
         enddo
         if (melem_ab(e) .gt. 0.0d0) then
            melem_from_abundance(e) = .true.
            composition_changed_here = .true.
            if (len_trim(composition_changed_why) .eq. 0)                 &
               composition_changed_why = 'element '//trim(melem_name(e))//&
                  ' was rebuilt at its abundance'
            write(*,'(A)') ' (load_IC) WARNING: the restart file carries no'// &
                 ' density for element '//trim(melem_name(e))//               &
                 '; initializing it as neutral at the input abundance.'
         endif
      enddo

      ! ---- elements the handoff states: carry the loaded column onto that
      ! reservoir --------------------------------------------------------
      ! A restart file carries the metal densities of the state it was written
      ! from. When the reservoir has moved since, the base boundary condition
      ! uses the new El/H while the column above still holds the old one, and
      ! the elemental budget n_El/n_H = (El/H)_resolved cannot close above the
      ! first cell. A file with the metadata block arrives within heh_dev_tol,
      ! its "reservoir" field compared first, so the factor below is 1 for it.
      !
      ! Only an element the handoff itself states is touched: melem_from_handoff
      ! is set by set_element_abundance, the one door the "<El>_H_base" keys of
      ! base.inp and the elemental ratios of a "Lower atmosphere profile:" both
      ! go through. An abundance that came from metals.inp alone, and every
      ! restart with no handoff at all, leaves this loop doing nothing, so such
      ! a restart is bit-for-bit the one the previous code produced.
      !
      ! The whole column of the element is multiplied by the single factor
      !    r_El = (handoff El/H) / (loaded El/H at the base cell),
      ! the same factor for every ionization stage, so the loaded ionization
      ! split and the settling shape of the profile survive untouched and only
      ! the reservoir normalization changes. El/H at the base cell is counted in
      ! nuclei, summing the element over its stages against the hydrogen nuclei
      ! of nH_l (free plus the H bound in H2, H2+, H3+ and HeH+), which is the
      ! convention of element_ratio_HeH and of src/utils/element_budget.py.
      ! Helium keeps its own convention: the base cells are set to the input
      ! He/H, the column above may carry a diffused split. A state bound for
      ! ANOTHER reservoir goes through map_state_to_grid.py --reservoir first.
      ! (the flag is allocated by input_read; the test keeps a state built
      !  without it on the untouched path)
      do e = 1, n_melem
         if (.not. allocated(melem_from_handoff)) exit
         if (.not. melem_from_handoff(e))  cycle
         ! Rebuilt from the abundance just above: it already IS the reservoir.
         if (melem_from_abundance(e))      cycle
         if (melem_ab(e) .le. 0.0d0)       cycle
         if (nH_l(1)     .le. 0.0d0)       cycle
         i0 = melem_i0(e)
         tmp = 0.0d0
         do k = 0, melem_top(e)
            tmp = tmp + nsp_l(1,mion_fsp(i0+k))
         enddo
         if (tmp .le. 0.0d0) cycle
         elh_l = tmp/nH_l(1)
         r_el  = melem_ab(e)/elh_l
         do k = 0, melem_top(e)
            c = mion_fsp(i0+k)
            nsp_l(:,c) = nsp_l(:,c)*r_el
         enddo
         ! Enough digits that the factor can be compared with the reservoir
         ! change it is supposed to equal: a closure iteration moves El/H by
         ! parts in 1e4, which ES10.3 would print as 1.000E+00.
         if (abs(r_el - 1.0d0) .gt. restart_composition_move_tol) then
            composition_changed_here = .true.
            if (len_trim(composition_changed_why) .eq. 0)                 &
               composition_changed_why = 'the '//trim(melem_name(e))//    &
                  ' column was carried onto the handoff reservoir'
         endif
         write(*,'(A,ES13.6,A,ES13.6,A,ES13.6)')                           &
            ' (load_IC) '//trim(melem_name(e))//'/H at the base cell:'//   &
            ' restart file ', elh_l, ', handoff ', melem_ab(e),            &
            '; column rescaled by ', r_el
      enddo

      ! ---- an oxygen-chemistry run restarted from a state without it ----
      ! A file written before oxygen chemistry has no OH / H2O / CO
      ! columns, so the loader initially leaves them at zero. Starting the option from zero is not
      ! neutral: zero is itself a root of the water cycle, and hybrd1 is
      ! already known to be bistable from a zero molecular seed
      ! (ionization_equilibrium), so the run would sit in the empty basin.
      ! The state is therefore seeded with the CHEMICAL EQUILIBRIUM of the
      ! loaded (T, H2/H) and the loaded oxygen and carbon totals -- the same
      ! partition the molecular-basin retry of the cell solve uses -- and the
      ! seeding is printed, never silent.
      !
      ! Both elements stay conserved: what goes into the carriers is taken
      ! out of the ion stages of the SAME element, in proportion, and the H
      ! nuclei the carriers hold are taken out of atomic H (and out of H2 if
      ! atomic H runs short). A file with nonzero carrier densities in any
      ! physical cell is left alone.
      if (thereis_oxychem) then
         ox_seeded = (sum(abs(nsp_l(1:N,isp_OH)))                          &
                    + sum(abs(nsp_l(1:N,isp_H2O)))                         &
                    + sum(abs(nsp_l(1:N,isp_CO)))) .le. 0.0d0
         if (ox_seeded) then
            i0 = melem_i0(iel_O)
            ic0 = melem_i0(iel_C)
            do j = 1-Ng, N+Ng
               T_K_l  = T(j)*T0
               nOtot  = nsp_l(j,mion_fsp(i0))   + nsp_l(j,mion_fsp(i0+1))  &
                      + nsp_l(j,mion_fsp(i0+2))
               nCtot  = nsp_l(j,mion_fsp(ic0))  + nsp_l(j,mion_fsp(ic0+1)) &
                      + nsp_l(j,mion_fsp(ic0+2))
               if (nOtot .le. 0.0d0) cycle
               nCO_l  = co_equilibrium_density(nCtot, nOtot, T_K_l)
               nOfam  = nOtot - nCO_l
               call oxygen_chemical_equilibrium_fractions(T_K_l,           &
                       nsp_l(j,isp_H2), nsp_l(j,isp_HI), f_oh_l, f_h2o_l)
               nOH_l  = f_oh_l *nOfam
               nH2O_l = f_h2o_l*nOfam
               ! Take the carriers out of the ion stages of their element.
               sO_l = max(nOtot - nOH_l - nH2O_l - nCO_l, 0.0d0)/nOtot
               do k = 0, melem_top(iel_O)
                  nsp_l(j,mion_fsp(i0+k)) = nsp_l(j,mion_fsp(i0+k))*sO_l
               enddo
               if (nCtot .gt. 0.0d0) then
                  sC_l = max(nCtot - nCO_l, 0.0d0)/nCtot
                  do k = 0, melem_top(iel_C)
                     nsp_l(j,mion_fsp(ic0+k)) = nsp_l(j,mion_fsp(ic0+k))   &
                                                *sC_l
                  enddo
               endif
               ! Take the H nuclei of the carriers out of atomic H, then out
               ! of H2 if atomic H cannot supply them.
               dH_l = nOH_l + 2.0d0*nH2O_l
               if (nsp_l(j,isp_HI) .ge. dH_l) then
                  nsp_l(j,isp_HI) = nsp_l(j,isp_HI) - dH_l
               else
                  dH_l = dH_l - nsp_l(j,isp_HI)
                  nsp_l(j,isp_HI) = 0.0d0
                  nsp_l(j,isp_H2) = max(nsp_l(j,isp_H2) - 0.5d0*dH_l,      &
                                        0.0d0)
               endif
               nsp_l(j,isp_OH)  = nOH_l
               nsp_l(j,isp_H2O) = nH2O_l
               nsp_l(j,isp_CO)  = nCO_l
            enddo
            composition_changed_here = .true.
            if (len_trim(composition_changed_why) .eq. 0)                 &
               composition_changed_why = 'the oxygen carriers were seeded'
            write(*,'(A)') ' (load_IC) all OH / H2O / CO densities are zero'// &
               ' over the physical cells; seeding them from the chemical'
            write(*,'(A)') '   equilibrium of the loaded (T, H2/H) and'//  &
               ' the loaded oxygen and carbon totals.'
         endif
      endif

      ! Weigh the LOADED densities with the SAME mass policy as the run
      ! (calc_rho): the trace-metal mass under the eos_metals policy and the
      ! molecular mass are included, exactly as calc_rho does in the main
      ! loop. He 2^3S is NOT a separate mass term -- it is an excited level
      ! of He I, whose density (nheiTR) is already inside the He I column
      ! calc_rho sums (bsp_is_excited_level, section 75).
      ! The old H/He-only formula (rho = (nHI+nHII+4*(nHeI+nHeII+nHeIII))/n0)
      ! is gone deliberately: it dropped the metal/molecular mass and left a
      ! mass discontinuity on reload. Columns absent from the file are zero in
      ! nsp_l -- except the metals the block above rebuilt from the abundance
      ! -- so they add nothing (calc_rho honors thereis_He and
      ! eos_include_metals .and. thereis_metals).
      do im = 1, n_mion
         nm_l(:,im) = nsp_l(:,mion_fsp(im))
      enddo
      nmol_l(:,1) = nsp_l(:,isp_H2)
      nmol_l(:,2) = nsp_l(:,isp_H2p)
      nmol_l(:,3) = nsp_l(:,isp_H3p)
      nmol_l(:,4) = nsp_l(:,isp_HeHp)
      nox_l(:,1)  = nsp_l(:,isp_OH)
      nox_l(:,2)  = nsp_l(:,isp_H2O)
      nox_l(:,3)  = nsp_l(:,isp_CO)
      call calc_rho(nsp_l(:,isp_HI),  nsp_l(:,isp_HII),   nsp_l(:,isp_HeI),   &
                    nsp_l(:,isp_HeII), nsp_l(:,isp_HeIII),                    &
                    rho_dim, nm_l, nmol_l, nox_l)

      ! Hydro_ioniz rho and sum_i m_i*n_i from Ion_species describe the same
      ! gas only when the species close its mass. For a same-equation restart,
      ! the conserved rho column is authoritative and the species are projected
      ! onto it without changing element ratios or ionization splits.
      ! If this loader deliberately changed the composition, rho instead
      ! follows that composition. A pair without restart metadata and with a
      ! larger mismatch also follows the species under its unknown mass policy.
      ! Other mismatches above restart_density_agreement_tol are refused;
      ! those above restart_density_rounding_tol are reported.
      ! The measured drift, restart tests, and decision history are in
      ! ../EXHALE_v1.00/md/lhs1140b_stationary_L18_20260915.md section 11.
      mass_dev = 0.0d0
      j_mass   = 0
      do j = 1, N
         if (rho_file(j) .le. 0.0d0) cycle
         mass_dev_j = abs(rho_dim(j) - rho_file(j))/rho_file(j)
         if (mass_dev_j .gt. mass_dev) then
            mass_dev   = mass_dev_j
            j_mass     = j
         endif
      enddo
      if (composition_changed_here) then
         write(*,'(A,ES10.3,A,I0,A)') ' (load_IC) the species columns'//   &
              ' weigh the density column of the restart to ', mass_dev,   &
              ' (worst at cell ', j_mass, ');'
         write(*,'(A)') '   this run holds a composition this loader'//   &
              ' changed -- '//trim(composition_changed_why)//' -- so'//   &
              ' the density follows the composition.'
      else if (mass_dev .gt. restart_density_agreement_tol .and.          &
               .not. ic_restart_schema_present) then
         write(*,'(A,ES10.3,A,I0,A)') ' (load_IC) the species columns'//  &
              ' weigh the density column of this restart to ', mass_dev,  &
              ' (worst at cell ', j_mass, '), and the pair carries no'//  &
              ' restart metadata block:'
         write(*,'(A)') '   it was written under a mass policy this'//    &
              ' loader cannot check, so its density column is not the'//  &
              ' authority and the density'
         write(*,'(A)') '   follows the composition, as it did before'//  &
              ' the block existed.  Everything this run writes is'//      &
              ' marked provenance_unknown.'
      else
         if (mass_dev .gt. restart_density_agreement_tol) then
            write(*,'(A)') ' (load_IC) ERROR: the two halves of this'//   &
                 ' restart describe two different gases.'
            write(*,'(A,ES10.3,A,I0,A,ES10.3)') '   The species columns'//&
                 ' weigh the density column to ', mass_dev,               &
                 ' (worst at cell ', j_mass, '), above ',                 &
                 restart_density_agreement_tol
            write(*,'(A)') '   and no block of this loader changed the'// &
                 ' composition, so the pair is damaged or mismatched:'//  &
                 ' one file is not'
            write(*,'(A)') '   the other''s.  Loading it would choose'//  &
                 ' silently between the two.  Restart from a matching'//  &
                 ' pair.  Aborting.'
            error stop 1
         endif
         do j = 1-Ng, N+Ng
            if (rho_dim(j) .le. 0.0d0 .or. rho_file(j) .le. 0.0d0) cycle
            s_close    = rho_file(j)/rho_dim(j)
            nsp_l(j,:) = nsp_l(j,:)*s_close
            rho_dim(j) = rho_file(j)
         enddo
         write(*,'(A,ES10.3,A,I0,A)') ' (load_IC) the species columns'//  &
              ' weigh the density column of the restart to ', mass_dev,   &
              ' (worst at cell ', j_mass, '); the conserved density is'// &
              ' taken from its own column'
         write(*,'(A)') '   and the composition is projected onto it.'
         if (mass_dev .gt. restart_density_rounding_tol)                  &
            write(*,'(A,ES10.3,A)') '   NOTE: that is above the'//        &
                 ' rounding this loader expects of a restart of the'//    &
                 ' same equations (', restart_density_rounding_tol,       &
                 '); the state was written by a run whose composition'//  &
                 ' drifted from its density.'
      endif
      rho = rho_dim/n0

      ! H/He(+HeITR) and molecular fractions (f = n/(rho*n0)).
      f_sp(:,isp_HI)    = nsp_l(:,isp_HI)/(rho*n0)
      f_sp(:,isp_HII)   = nsp_l(:,isp_HII)/(rho*n0)
      f_sp(:,isp_HeI)   = nsp_l(:,isp_HeI)/(rho*n0)
      f_sp(:,isp_HeII)  = nsp_l(:,isp_HeII)/(rho*n0)
      f_sp(:,isp_HeIII) = nsp_l(:,isp_HeIII)/(rho*n0)
      f_sp(:,isp_HeTR)  = nsp_l(:,isp_HeTR)/(rho*n0)
      f_sp(:,isp_H2)    = nsp_l(:,isp_H2)/(rho*n0)
      f_sp(:,isp_H2p)   = nsp_l(:,isp_H2p)/(rho*n0)
      f_sp(:,isp_H3p)   = nsp_l(:,isp_H3p)/(rho*n0)
      f_sp(:,isp_HeHp)  = nsp_l(:,isp_HeHp)/(rho*n0)
      f_sp(:,isp_OH)    = nsp_l(:,isp_OH)/(rho*n0)
      f_sp(:,isp_H2O)   = nsp_l(:,isp_H2O)/(rho*n0)
      f_sp(:,isp_CO)    = nsp_l(:,isp_CO)/(rho*n0)

      ! Metal fractions. One rule for every element: the density array holds
      ! either the loaded state or the abundance-built one from the block
      ! above, and the fraction is n/(rho*n0) in both cases. For an element
      ! built from the abundance this is f_X = melem_ab/mass_per_H whenever the
      ! loaded H/He respects the input He/H ratio, i.e. the cold-start value.
      do e = 1, n_melem
         i0 = melem_i0(e)
         do k = 0, melem_top(e)
            c = mion_fsp(i0+k)
            f_sp(:,c) = nsp_l(:,c)/(rho*n0)
         enddo
      enddo

      ! Ignore the two lower ghost rows in the state files: they are
      ! boundary data, recomputed from the physical column and prescribed
      ! reservoir. Seed their composition from base_reservoir_composition_row
      ! and their thermodynamic state from cell 1 until Apply_BC replaces it.
      ! Read the upper free-outflow ghosts for the composition sweep.
      ! Preserve the file's lower ghosts only for the optional diagnostic
      ! EXHALE_GHOST_COMPOSITION_SEED; no ordinary load uses them.
      ! Ghost-sensitivity measurements: ../EXHALE_v1.00/md/lhs1140b_stationary_D5a_20260918.md section 4.
      call set_state_file_ghost_rows(f_sp(1-Ng:0,:))

      call base_reservoir_composition_row(f_sp(1,:), f_sp_base_row)
      do j = 1-Ng, 0
         f_sp(j,:) = f_sp_base_row
         rho(j)    = rho(1)
         v(j)      = v(1)
         p(j)      = p(1)
         T(j)      = T(1)
      enddo
      write(*,'(A)') ' (load_IC) the lower ghost rows of the restart'//   &
           ' pair are boundary data and are not read: the boundary is'
      write(*,'(A)') '   derived from the physical column and the'//      &
           ' prescribed reservoir. WHICH composition the ghost solve'
      write(*,'(A)') '   starts from is the boundary model''s own'//      &
           ' statement, '//base_ghost_composition_seed_id//', and the'
      write(*,'(A)') '   composition it returns is held to a fixed'//     &
           ' point of that solve, so the rows dropped here select'//      &
           ' nothing.'

      ! Construct matrix of primitive profiles
      W(1,:) = rho
      W(2,:) = v
      W(3,:) = p

      end subroutine load_IC



      subroutine parse_boundary_model_line(line)
      ! WHICH LOWER BOUNDARY MODEL THE STATE WAS PRODUCED UNDER, from the
      ! provenance line write_output writes. Informational: the boundary is
      ! rebuilt from the physical column and this run's own reservoir
      ! whatever the file says, and a state written before the line existed
      ! carries none. It is read so that a state produced under another
      ! boundary model can be recognized as such instead of being taken for
      ! one of this model's.
      character(len=*), intent(in) :: line
      character(len=len(line)) :: t
      integer :: pos
      t = adjustl(line)
      if (t(1:1) .eq. '#') t = adjustl(t(2:))
      pos = index(trim(t), ' ')
      if (pos .le. 1) return
      if (t(1:pos-1) .ne. 'boundary_model') return
      ic_boundary_model = adjustl(t(pos+1:))
      end subroutine parse_boundary_model_line


      subroutine report_boundary_model_of_the_restart
      ! One line on what the state says about its lower boundary.
      integer :: pos
      character(len=meta_len) :: idf
      if (len_trim(ic_boundary_model) .eq. 0) then
         write(*,'(A)') ' (load_IC) the restart states no boundary'//     &
              ' model: it was written before the identity was recorded.'
         return
      endif
      idf = ic_boundary_model
      pos = index(trim(idf), ' ')
      if (pos .gt. 1) idf = idf(1:pos-1)
      if (trim(idf) .eq. base_boundary_model_id()) then
         write(*,'(A)') ' (load_IC) boundary model of the restart: '//    &
              trim(idf)//' (this run''s).'
      else
         write(*,'(A)') ' (load_IC) NOTE: the restart was produced'//     &
              ' under boundary model '//trim(idf)
         write(*,'(A)') '   and this run solves '//                       &
              base_boundary_model_id()//'. The boundary is rebuilt from'//  &
              ' the physical column'
         write(*,'(A)') '   and this run''s reservoir, and its ghost'//   &
              ' composition is solved to this model''s own seed and'//    &
              ' fixed point,'
         write(*,'(A)') '   so the state is loaded; its residual is'//    &
              ' not the residual it was written with.'
      endif
      end subroutine report_boundary_model_of_the_restart


      subroutine base_reservoir_composition_row(f_cell1, f_row)
      ! THE COMPOSITION OF THE GAS THE RESERVOIR HOLDS AT THE BASE LEVEL,
      ! per unit mass, in the layout of f_sp: what the lower ghost cells of a
      ! restart carry instead of the rows the file wrote there.
      !
      ! TWO STATEMENTS MAKE IT, and both are declared inputs of the boundary.
      !
      !   THE ELEMENTAL ABUNDANCES ARE THE RESERVOIR'S: He/H and each trace
      !   element's El/H, the numbers the input states and the restart
      !   metadata block carries as its reservoir field. That is the rule
      !   this loader already applies to the base cells of a diffused state,
      !   where the column keeps its own separation and cells 1-Ng to 1 are
      !   carried onto the input's He/H (the He_diffusion branch above): the
      !   gas below the base is the inflow, and the lower atmosphere states
      !   what it is made of.
      !
      !   THE PARTITION WITHIN EACH ELEMENT IS THE FIRST PHYSICAL CELL'S:
      !   the ionization stages, the molecular ions and the oxygen carriers,
      !   as fractions of their own element's nuclei. The lower-atmosphere
      !   model never saw the wind's field, so it states no ionization; the
      !   ghost's own balance does, and the sweep solves it. What is needed
      !   here is a starting point in the right basin, and the cell half a
      !   grid spacing above the ghost is one. MEASURED without it, with the
      !   gas seeded neutral instead: on the hot WASP-121b base (T = 2358 K
      !   at the ghost) the ghost's ionization solve returned a non-root
      !   above the amnesty cap at both lower cells and the cells kept the
      !   neutral seed, which is not a state of the network.
      !
      !   The one partition the first cell does NOT state is the molecular
      !   one: the handoff states x2 for the inflowing gas
      !   (base_h2_nuclei_fraction, the single definition the equation of
      !   state shares), and the sweep closes it against the ghost's own
      !   ionization. Without a handoff the first cell's own H2 share is the
      !   seed, since there is then nothing upstream to impose.
      !
      ! MASS. Every species below is a density per unit mass whose nuclei are
      ! counted exactly once, and each element's neutral ground species takes
      ! the remainder of that element's nuclei, so the row weighs
      ! (1 + m_He He/H + sum El/H m_El)/mass_per_H = 1 exactly, under either
      ! metal policy, as the cold start's own base row does (set_IC builds the
      ! same composition for a whole column).
      !
      ! HeH+ carries one nucleus of each element, so no single factor
      ! rescales it: it takes the smaller of the two element factors and the
      ! nuclei that leaves short stay in the neutral ground species, which is
      ! how the He/H rescale of this loader treats it too.
      real*8, intent(in)  :: f_cell1(n_species)
      real*8, intent(out) :: f_row(n_species)
      real*8  :: nH_1, nHe_1, nH_r, nHe_r, s_he, x2
      real*8  :: n_hehp, n_h2, n_h2p, n_h3p, n_hii, n_oh, n_h2o, n_co
      real*8  :: nE_1, s_E, sO, sC
      real*8  :: n_h_available, n_h_molecular, n_h_oxygen, oxygen_scale
      integer :: e, k, c, i0

      f_row = 0.0d0

      ! Element nuclei of the first physical cell, over every species that
      ! carries them, and the reservoir's own counts per unit mass.
      nH_1 = f_cell1(isp_HI) + f_cell1(isp_HII)                           &
           + 2.0d0*(f_cell1(isp_H2) + f_cell1(isp_H2p))                   &
           + 3.0d0*f_cell1(isp_H3p) + f_cell1(isp_HeHp)                   &
           + f_cell1(isp_OH) + 2.0d0*f_cell1(isp_H2O)
      nHe_1 = f_cell1(isp_HeI) + f_cell1(isp_HeII)                        &
            + f_cell1(isp_HeIII) + f_cell1(isp_HeHp)
      nH_r  = 1.0d0/mass_per_H
      nHe_r = HeH/mass_per_H

      ! A first cell with no hydrogen states no partition; the reservoir is
      ! then neutral and the sweep starts from that.
      if (.not. (nH_1 .gt. 0.0d0)) then
         f_row(isp_HI) = nH_r
         if (thereis_He) f_row(isp_HeI) = nHe_r
         do e = 1, n_melem
            f_row(mion_fsp(melem_i0(e))) = melem_ab(e)/mass_per_H
         enddo
         call verify_reservoir_nuclei(f_row)
         return
      endif

      s_he = 0.0d0
      if (thereis_He .and. nHe_1 .gt. 0.0d0) s_he = nHe_r/nHe_1

      ! ---- helium, and the molecule that carries a nucleus of each -------
      n_hehp = 0.0d0
      if (thereis_mol .and. f_cell1(isp_HeHp) .gt. 0.0d0)                 &
         n_hehp = min(f_cell1(isp_HeHp)*nH_r/nH_1,                        &
                      f_cell1(isp_HeHp)*s_he)
      if (thereis_He) then
         f_row(isp_HeII)  = f_cell1(isp_HeII) *s_he
         f_row(isp_HeIII) = f_cell1(isp_HeIII)*s_he
         f_row(isp_HeTR)  = f_cell1(isp_HeTR) *s_he
         ! He I is the TOTAL neutral helium, the 2^3S level included, so the
         ! triplet is a share of it and not a further nucleus.
         f_row(isp_HeI)   = max(nHe_r - f_row(isp_HeII)                   &
                                - f_row(isp_HeIII) - n_hehp, 0.0d0)
      endif
      if (thereis_mol) f_row(isp_HeHp) = n_hehp

      ! ---- the trace elements, stage by stage ----------------------------
      do e = 1, n_melem
         i0   = melem_i0(e)
         nE_1 = 0.0d0
         do k = 0, melem_top(e)
            nE_1 = nE_1 + f_cell1(mion_fsp(i0+k))
         enddo
         if (thereis_oxychem .and. e .eq. iel_O)                          &
            nE_1 = nE_1 + f_cell1(isp_OH) + f_cell1(isp_H2O)              &
                 + f_cell1(isp_CO)
         if (thereis_oxychem .and. e .eq. iel_C)                          &
            nE_1 = nE_1 + f_cell1(isp_CO)
         if (nE_1 .gt. 0.0d0) then
            s_E = (melem_ab(e)/mass_per_H)/nE_1
            do k = 1, melem_top(e)
               f_row(mion_fsp(i0+k)) = f_cell1(mion_fsp(i0+k))*s_E
            enddo
         else
            s_E = 0.0d0
         endif
         ! The neutral stage takes the remainder of this element's nuclei;
         ! the oxygen and carbon carriers are removed from it below.
         f_row(mion_fsp(i0)) = melem_ab(e)/mass_per_H
         do k = 1, melem_top(e)
            f_row(mion_fsp(i0)) = f_row(mion_fsp(i0))                     &
                                - f_row(mion_fsp(i0+k))
         enddo
         f_row(mion_fsp(i0)) = max(f_row(mion_fsp(i0)), 0.0d0)
      enddo

      ! ---- the oxygen carriers, on the same rule --------------------------
      n_oh = 0.0d0;  n_h2o = 0.0d0;  n_co = 0.0d0
      if (thereis_oxychem) then
         sO = 0.0d0;  sC = 0.0d0
         nE_1 = f_cell1(isp_OH) + f_cell1(isp_H2O) + f_cell1(isp_CO)
         do k = 0, melem_top(iel_O)
            nE_1 = nE_1 + f_cell1(mion_fsp(melem_i0(iel_O)+k))
         enddo
         if (nE_1 .gt. 0.0d0) sO = (melem_ab(iel_O)/mass_per_H)/nE_1
         nE_1 = f_cell1(isp_CO)
         do k = 0, melem_top(iel_C)
            nE_1 = nE_1 + f_cell1(mion_fsp(melem_i0(iel_C)+k))
         enddo
         if (nE_1 .gt. 0.0d0) sC = (melem_ab(iel_C)/mass_per_H)/nE_1
         n_oh  = f_cell1(isp_OH) *sO
         n_h2o = f_cell1(isp_H2O)*sO
         ! CO holds a nucleus of each, and takes the smaller share.
         n_co  = f_cell1(isp_CO)*min(sO, sC)
         f_row(isp_OH)  = n_oh
         f_row(isp_H2O) = n_h2o
         f_row(isp_CO)  = n_co
         f_row(mion_fsp(melem_i0(iel_O))) =                               &
              max(f_row(mion_fsp(melem_i0(iel_O)))                        &
                  - n_oh - n_h2o - n_co, 0.0d0)
         f_row(mion_fsp(melem_i0(iel_C))) =                               &
              max(f_row(mion_fsp(melem_i0(iel_C))) - n_co, 0.0d0)
      endif

      ! ---- hydrogen: the handoff's molecular partition, the first cell's
      !      ionization, and the neutral remainder -------------------------
      !
      ! WHAT THE HANDOFF STATES IS THE PARTITION OF THE NON-IONIZED
      ! HYDROGEN: x2 is its non-atomic share (base_h2_nuclei_fraction), and
      ! that share includes the hydrogen bound in OH and H2O. Those carriers
      ! therefore take their hydrogen from x2 of the non-ionized budget
      ! before H2 is assigned, and the (1 - x2) share stays atomic. Taking
      ! x2 of EVERY nucleus instead over-subscribes the budget wherever the
      ! base is fully molecular, and adding the OH/H2O hydrogen on top of
      ! x2 counts those nuclei twice.
      n_hii = f_cell1(isp_HII)*nH_r/nH_1
      n_h2  = 0.0d0;  n_h2p = 0.0d0;  n_h3p = 0.0d0
      if (thereis_mol) then
         n_h2p = f_cell1(isp_H2p)*nH_r/nH_1
         n_h3p = f_cell1(isp_H3p)*nH_r/nH_1
      endif
      n_h_available = max(nH_r - n_hii - 2.0d0*n_h2p - 3.0d0*n_h3p        &
                          - n_hehp, 0.0d0)
      x2 = 1.0d0
      if (thereis_mol) then
         if (base_h2_composition_imposed()) then
            x2 = base_h2_nuclei_fraction()
         else
            ! No handoff fixes x2: the first cell's H2 and oxygen carriers
            ! state its non-atomic share of the NON-IONIZED hydrogen.
            x2 = (2.0d0*f_cell1(isp_H2) + f_cell1(isp_OH)                &
                  + 2.0d0*f_cell1(isp_H2O))                              &
                 /max(nH_1 - f_cell1(isp_HII) - 2.0d0*f_cell1(isp_H2p)   &
                      - 3.0d0*f_cell1(isp_H3p) - f_cell1(isp_HeHp),      &
                      tiny(1.0d0))
         endif
      endif
      n_h_molecular = x2*n_h_available
      n_h_oxygen = n_oh + 2.0d0*n_h2o
      if (n_h_oxygen .gt. n_h_molecular) then
         ! The oxygen carriers draw from the molecular share of the
         ! non-ionized hydrogen budget; the excess oxygen returns to its
         ! neutral stage, keeping the atomic H share.
         oxygen_scale = n_h_molecular/n_h_oxygen
         f_row(mion_fsp(melem_i0(iel_O))) =                               &
              f_row(mion_fsp(melem_i0(iel_O)))                            &
              + (1.0d0 - oxygen_scale)*(n_oh + n_h2o)
         n_oh  = n_oh*oxygen_scale
         n_h2o = n_h2o*oxygen_scale
         f_row(isp_OH)  = n_oh
         f_row(isp_H2O) = n_h2o
         n_h_oxygen = n_oh + 2.0d0*n_h2o
      endif
      ! H2 takes the part of the non-atomic budget OH and H2O do not hold.
      if (thereis_mol) n_h2 = 0.5d0*max(n_h_molecular - n_h_oxygen, 0.0d0)
      f_row(isp_HII) = n_hii
      f_row(isp_H2)  = n_h2
      f_row(isp_H2p) = n_h2p
      f_row(isp_H3p) = n_h3p
      f_row(isp_HI)  = max(nH_r - n_hii - 2.0d0*(n_h2 + n_h2p)            &
                           - 3.0d0*n_h3p - n_hehp - n_oh - 2.0d0*n_h2o,   &
                           0.0d0)

      ! Where H I or a neutral stage was clipped at zero the row no longer
      ! holds the reservoir's nuclei; that is refused, not written.
      call verify_reservoir_nuclei(f_row)

      end subroutine base_reservoir_composition_row


      subroutine verify_reservoir_nuclei(f_row)
      ! THE RESERVOIR ROW HOLDS THE RESERVOIR'S NUCLEI AND WEIGHS ONE, checked
      ! on this one row from the species table, the same stoichiometric
      ! source the element census reads. A violation beyond 256 eps stops
      ! the run.
      real*8, intent(in) :: f_row(n_species)
      real*8  :: nuclei(2+n_melem), expected(2+n_melem), rho_comp, tol
      integer :: ib, im, e, k
      nuclei   = 0.0d0
      rho_comp = 0.0d0
      do ib = 1, n_bsp
         if (bsp_is_excited_level(ib)) cycle
         k = bsp_fsp(ib)
         nuclei(1)       = nuclei(1)       + dble(bsp_nH(ib))*f_row(k)
         nuclei(2)       = nuclei(2)       + dble(bsp_nHe(ib))*f_row(k)
         nuclei(2+iel_O) = nuclei(2+iel_O) + dble(bsp_nO(ib))*f_row(k)
         nuclei(2+iel_C) = nuclei(2+iel_C) + dble(bsp_nC(ib))*f_row(k)
         rho_comp        = rho_comp + bsp_mass(ib)*f_row(k)
      enddo
      do im = 1, n_mion
         nuclei(2+mion_elem(im)) = nuclei(2+mion_elem(im))                &
                                 + f_row(mion_fsp(im))
         if (eos_include_metals .and. thereis_metals)                     &
            rho_comp = rho_comp + melem_A(mion_elem(im))*f_row(mion_fsp(im))
      enddo
      expected(1) = 1.0d0/mass_per_H
      expected(2) = 0.0d0
      if (thereis_He) expected(2) = HeH/mass_per_H
      do e = 1, n_melem
         expected(2+e) = melem_ab(e)/mass_per_H
      enddo
      tol = 256.0d0*epsilon(1.0d0)
      if (.not. all(ieee_is_finite(f_row)) .or. any(f_row .lt. 0.0d0) .or. &
          any(abs(nuclei - expected) .gt. tol*max(expected, 1.0d-30)) .or. &
          abs(rho_comp - 1.0d0) .gt. tol) then
         write(*,'(A)') ' ERROR: reservoir composition violates the'//    &
              ' reservoir nuclei or the mass normalization'
         stop 1
      endif
      end subroutine verify_reservoir_nuclei


      subroutine build_restart_metadata(blk)
      ! THE CONFIGURATION THIS RUN'S STATE IS A STATE OF, one field per
      ! entry, in the order of meta_tag. Every number is written with
      ! ES23.16, which round trips a double exactly, so a field compared as
      ! text is compared as the number it stands for.
      character(len=meta_len), intent(out) :: blk(n_meta)
      character(len=meta_len) :: s
      character(len=opt_value_len) :: val
      integer :: e, i, ncol
      blk = ''

      write(blk(imeta_schema),'(A,I0)') trim(meta_tag(imeta_schema))//' ', &
           restart_schema_version

      ! The elemental reservoir the state was solved at: He/H always, and
      ! every trace element the run carries a reservoir for. An element with
      ! zero abundance is absent from the line, so a metals-off state and a
      ! metals-on one do not carry the same reservoir field.
      s = trim(meta_tag(imeta_reservoir))//' He/H '//trim(meta_num(HeH))
      if (thereis_metals .and. allocated(melem_ab)) then
         do e = 1, n_melem
            if (melem_ab(e) .le. 0.0d0) cycle
            s = trim(s)//' '//trim(melem_name(e))//'/H '//                 &
                trim(meta_num(melem_ab(e)))
         enddo
      endif
      blk(imeta_reservoir) = s

      ! The species the state carries, BUILT FROM THE SPECIES TABLE in the
      ! order write_output puts them on the '# columns' line: one table, so a
      ! species added to it appears in both lines or in neither. Reported by
      ! the loader and never a refusal -- the loader maps species by label,
      ! and an element the file does not carry is built from the abundance.
      s = 'r'
      ncol = 1
      s = trim(s)//' HI HII HeI HeII HeIII HeITR'
      ncol = ncol + 6
      do i = 1, n_mion
         s = trim(s)//' '//trim(mion_name(i))
         ncol = ncol + 1
      enddo
      if (thereis_mol) then
         s = trim(s)//' H2 H2p H3p HeHp'
         ncol = ncol + 4
      endif
      if (thereis_oxychem) then
         s = trim(s)//' OH H2O CO'
         ncol = ncol + 3
      endif
      write(blk(imeta_species),'(A,I0,A)')                                 &
           trim(meta_tag(imeta_species))//' ', ncol, ' '//trim(s)

      ! The physical grid: the cell count, the length scale the radii are in
      ! units of, the first and last physical cell center, and the
      ! construction. Semantic comparison allows only numerical rounding;
      ! centers, faces, widths, and window indices must describe one grid.
      write(blk(imeta_grid),'(A,I0,A)') trim(meta_tag(imeta_grid))//' N ', &
           N, ' R0[cm] '//trim(meta_num(R0))//                                   &
           ' r_min[Rp] '//trim(meta_num(r(1)))//                                 &
           ' r_max[Rp] '//trim(meta_num(r(N)))//                                 &
           ' mode '//trim(grid_type)
      ! Shells appended beyond the constructed grid ("Outer shells") make
      ! another discretization of the same interior: the field states their
      ! number and the radius of their outer face, so a state written with
      ! shells loads only into a run with the same shells, and the field of
      ! a run without them is the line above alone.
      if (n_outer_shells .gt. 0) then
         write(s,'(A,I0,A)') ' outer_shells ', n_outer_shells,              &
              ' r_face[Rp] '//trim(meta_num(r_outer_shells_face))
         blk(imeta_grid) = trim(blk(imeta_grid))//trim(s)
      endif

      ! The constants the state was solved with. The set is named so that
      ! one token identifies a revision of parameters.f90's constants, and
      ! the two that scale the problem (the radius unit through R0 and the
      ! Boltzmann constant through every temperature) are written out.
      blk(imeta_const) = trim(meta_tag(imeta_const))//                     &
           ' set IAU2015+CODATA2018 RJ[cm] '//trim(meta_num(RJ))//               &
           ' kB[erg/K] '//trim(meta_num(kb_erg))

      ! OPTIONS OF THE WRITING RUN. Most tokens select equations, unknowns,
      ! or source terms and require a named option change when they differ.
      ! carrier_newton records the solve route and may differ without a
      ! named option change (opt_is_route; decision 21). The numeric inputs (fluxes, tolerances, abundance-independent
      ! rates) are NOT here: they change the coefficients of the same
      ! system, and a state carried across such a change is a legitimate
      ! starting point whose residual simply is not zero.
      ! The names come from opt_name and the values from opt_value, so the
      ! vocabulary the comparison and the input key use is the vocabulary
      ! the field is written with.
      ! The field is held to meta_len characters, and a token that would not
      ! fit stops the run instead of being cut off the end of the field.
      blk(imeta_options) = trim(meta_tag(imeta_options))
      do i = 1, n_opt
         val = opt_value(opt_name(i))
         if (len_trim(blk(imeta_options)) + len_trim(opt_name(i)) +        &
             len_trim(val) + 2 .gt. meta_len) then
            write(*,'(A,I0,A)') ' (load_IC) ERROR: the options field'//    &
                 ' does not hold its token "'//trim(opt_name(i))//         &
                 '" within ', meta_len, ' characters.'
            error stop 1
         endif
         blk(imeta_options) = trim(blk(imeta_options))//' '//              &
              trim(opt_name(i))//'='//trim(val)
      enddo

      ! The clock of the state. Zero, and meaningless, for a state written
      ! by an initialization or continuation run: the '# coupling:' line's
      ! mode field says which of the two this is.
      blk(imeta_t_phys) = trim(meta_tag(imeta_t_phys))//' '//              &
           trim(meta_num(merge(t_phys, 0.0d0, run_mode .eq. run_mode_phys)))

      ! What produced the file. Informational: two builds of one source
      ! solve the same equations. The last token is written only when this
      ! run's own initial state came from a restart file that carried no
      ! metadata block at all, so that a state descended from an unknown
      ! configuration says so in every file it appears in.
      blk(imeta_source) = trim(meta_tag(imeta_source))//' git='//          &
           trim(build_git)//' tree='//trim(build_dirty)
      if (ic_provenance_unknown) blk(imeta_source) =                       &
           trim(blk(imeta_source))//' restart_input=provenance_unknown'
      end subroutine build_restart_metadata


      subroutine write_restart_metadata_header(unit)
      ! The block, as '#' comment lines. Every reader of these files skips
      ! '#' lines (the regression comparator drops them with grep -v), so no
      ! numeric parse and no golden verdict changes.
      integer, intent(in) :: unit
      character(len=meta_len) :: blk(n_meta)
      integer :: i
      call build_restart_metadata(blk)
      do i = 1, n_meta
         if (len_trim(blk(i)) .eq. 0) cycle
         write(unit,'(A)') '# '//trim(blk(i))
      enddo
      ! The state's option-change history: one line per
      ! restart at which a named physics option was allowed to differ,
      ! oldest first. Informational and not compared, like the source
      ! field: it says what the state was reached from.
      do i = 1, n_ic_option_change
         write(unit,'(A)') '# '//trim(ic_option_change(i))
      enddo
      end subroutine write_restart_metadata_header


      character(len=24) function meta_num(x)
      ! ES23.16 carries seventeen significant digits, so the decimal written
      ! here reads back as the same double.
      real*8, intent(in) :: x
      write(meta_num,'(ES23.16)') x
      meta_num = adjustl(meta_num)
      end function meta_num


      character(len=1) function tf(flag)
      logical, intent(in) :: flag
      tf = 'F'
      if (flag) tf = 'T'
      end function tf


      character(len=opt_value_len) function opt_value(name)
      ! THE VALUE OF ONE OPTION TOKEN, one statement per token. The names
      ! live in opt_name and the values here, so a token that has a name
      ! and no value stops the run the first time a state file is written,
      ! which is every run: the two cannot drift apart unnoticed.
      character(len=*), intent(in) :: name
      opt_value = ''
      select case (trim(name))
      case ('He23S');          opt_value = tf(thereis_HeITR)
      case ('metals');         opt_value = tf(thereis_metals)
      case ('eos_metals');     opt_value = tf(eos_include_metals)
      case ('mol');            opt_value = tf(thereis_mol)
      case ('molbase');        opt_value = tf(molecular_base)
      case ('oxychem');        opt_value = tf(thereis_oxychem)
      case ('carrier');        opt_value = tf(carrier_transport)
      case ('carrier_newton'); opt_value = tf(carrier_in_newton .or.       &
                                              carrier_rows_entered_newton)
      case ('iontrans');       opt_value = tf(ionization_transport)
      case ('he_diff');        opt_value = tf(he_diffusion)
      case ('he_metal_diff');  opt_value = tf(he_metal_diffusion)
      case ('sec_ion');        opt_value = tf(use_sec_ion)
      ! The partition of the 10.2-30 eV photoelectrons is a term only where
      ! the secondary ionization it belongs to is on, so the token states
      ! the term and not the key, as interdiff_enth does.
      case ('lowE_partition'); opt_value = tf(use_low_energy_partition     &
                                              .and. use_sec_ion)
      case ('caloric_mono');   opt_value = tf(caloric_eos_monatomic)
      case ('excH');           opt_value = tf(use_excited_H)
      case ('base_ir');        opt_value = tf(base_ir_field)
      case ('mol_ir');         opt_value = tf(mol_ir_bands)
      case ('mol_heat');       opt_value = tf(mol_reaction_heat)
      case ('visc');           opt_value = tf(visc_on)
      ! A continuation factor s /= 1 on the conductivity
      ! (EXHALE_CONDUCTION_SCALE, conduction_scale) is another energy
      ! equation: the token then carries s itself (factor_token_text) in
      ! place of T.
      case ('cond')
         opt_value = tf(cond_on)
         if (cond_on .and. conduction_scale() .ne. 1.0d0)                  &
            opt_value = factor_token_text(conduction_scale())
      case ('jlya');           write(opt_value,'(I0)') jlya_mode
      case ('wellbal');        opt_value = tf(well_balanced)
      ! The interdiffusion enthalpy flux enters the equations only where the
      ! elements move (binary_element_diffusion,
      ! interdiffusion_enthalpy_active), so the token states the term and not
      ! the key: a run without He_diffusion writes F whatever the key says.
      ! A continuation factor s /= 1 on the term (EXHALE_INTERDIFF_ENTH_SCALE,
      ! interdiffusion_enthalpy_scale) is another energy equation, so the
      ! token then carries s itself (factor_token_text) in place of T: a
      ! state of a continuation step can never be read as one of the model.
      case ('interdiff_enth')
         opt_value = tf(he_diffusion .and. thereis_He                      &
                        .and. interdiffusion_enthalpy_flux)
         if (opt_value .eq. 'T' .and.                                       &
             interdiffusion_enthalpy_scale() .ne. 1.0d0)                    &
            opt_value = factor_token_text(interdiffusion_enthalpy_scale())
      ! The enthalpy flux of the molecular carriers enters where they are
      ! transported (diffusive_photochemistry, carrier_enthalpy_active: the
      ! molecular carriers are solved exactly when the network exists and
      ! its transport is selected), with the same key.
      case ('carrier_enth');   opt_value = tf(interdiffusion_enthalpy_flux  &
                                       .and. thereis_mol .and. carrier_transport)
      ! The enthalpy flux of the ionization stages moving relative to their
      ! own element enters where "Ionization transport" carries them
      ! (diffusive_photochemistry, ionization_stage_enthalpy_active), with
      ! the same key.
      case ('stage_enth');     opt_value = tf(interdiffusion_enthalpy_flux  &
                                       .and. ionization_transport)
      ! The He 2^3S population carried by the flow (He 2^3S transport)
      ! instead of the local root of its balance.
      case ('he23strans');     opt_value = tf(he23s_transport)
      case default
         write(*,'(A)') ' (load_IC) ERROR: the option token "'//           &
              trim(name)//'" is named in opt_name and has no value in'//   &
              ' opt_value.'
         error stop 1
      end select
      end function opt_value


      character(len=opt_value_len) function opt_field_value(s, name)
      ! The value of '<name>=' in an options field, or '<absent>' when the
      ! field does not carry that token at all, or '<overlong>' when its
      ! value is longer than opt_value_len (which compare_options_field
      ! refuses: a value cut to the length of the variable could equal
      ! another value). Every token of the field is preceded by a blank (the
      ! field begins with its own tag), so the search is for ' <name>=' and
      ! 'mol=' cannot be found inside 'mol_ir=' or 'carrier=' inside
      ! 'carrier_newton='.
      character(len=*), intent(in) :: s, name
      integer :: p, q, e
      opt_field_value = '<absent>'
      p = index(s, ' '//trim(name)//'=')
      if (p .le. 0) return
      p = p + len_trim(name) + 2
      if (p .gt. len_trim(s)) return
      q = index(trim(s(p:)), ' ')
      if (q .le. 0) then
         e = len_trim(s)
      else
         e = p + q - 2
      endif
      if (e - p + 1 .gt. opt_value_len) then
         opt_field_value = '<overlong>'
      else
         opt_field_value = adjustl(s(p:e))
      endif
      end function opt_field_value


      character(len=opt_value_len) function factor_token_text(s)
      ! The text of a continuation factor 0 <= s < 1 in the options field.
      ! ES23.16E3 carries seventeen significant digits, so two different
      ! doubles give two different texts and the text reads back as the
      ! same double; the field is exactly wide enough for s >= 0, and
      ! adjustl keeps the token free of blanks whatever the processor pads.
      real*8, intent(in) :: s
      write(factor_token_text,'(ES23.16E3)') s
      factor_token_text = adjustl(factor_token_text)
      end function factor_token_text


      integer function factor_token_kind(text, s)
      ! WHAT THE VALUE OF A FACTOR TOKEN (cond, interdiff_enth) IS, and the
      ! factor it states:
      !   factor_kind_switch    T (the equation, s = 1) or F (no term, s
      !                         not defined and returned as 0);
      !   factor_kind_exact     the text factor_token_text writes for a
      !                         factor 0 <= s < 1, and only that text: it is
      !                         read and written again, and must come back
      !                         character for character;
      !   factor_kind_legacy    the F7.5 text of the files written before
      !                         (one digit, a point, five digits, no
      !                         exponent) of a value 0 <= v <= 1. s is v,
      !                         the center of the token's rounding interval
      !                         and NOT the factor the state was solved at,
      !                         which the token does not carry;
      !   factor_kind_malformed anything else.
      character(len=*), intent(in)  :: text
      real*8,           intent(out) :: s
      real*8  :: x
      integer :: ios, k
      logical :: digits
      s = 0.0d0
      factor_token_kind = factor_kind_malformed
      if (trim(text) .eq. 'T') then
         s = 1.0d0
         factor_token_kind = factor_kind_switch
         return
      endif
      if (trim(text) .eq. 'F') then
         factor_token_kind = factor_kind_switch
         return
      endif
      if (len_trim(text) .eq. 7) then
         digits = (text(2:2) .eq. '.')
         do k = 1, 7
            if (k .eq. 2) cycle
            if (index('0123456789', text(k:k)) .eq. 0) digits = .false.
         enddo
         if (digits) then
            read(text(1:7), *, iostat=ios) x
            if (ios .eq. 0 .and. x .ge. 0.0d0 .and. x .le. 1.0d0) then
               s = x
               factor_token_kind = factor_kind_legacy
            endif
            return
         endif
      endif
      read(text, *, iostat=ios) x
      if (ios .ne. 0) return
      if (.not. (x .ge. 0.0d0 .and. x .lt. 1.0d0)) return
      if (trim(factor_token_text(x)) .ne. trim(text)) return
      s = x
      factor_token_kind = factor_kind_exact
      end function factor_token_kind


      subroutine append_option_change(text)
      ! One line onto the state's option-change history. A full history
      ! loses its oldest line and says how many it has lost, so a history
      ! read back from a file is either complete or states that it is not.
      character(len=*), intent(in) :: text
      integer :: k
      if (n_ic_option_change .lt. max_option_change) then
         n_ic_option_change = n_ic_option_change + 1
         ic_option_change(n_ic_option_change) = text
         return
      endif
      n_option_change_dropped = n_option_change_dropped + 1
      do k = 2, max_option_change - 1
         ic_option_change(k) = ic_option_change(k+1)
      enddo
      ic_option_change(max_option_change) = text
      write(ic_option_change(1),'(A,I0,A)') 'option_change ',              &
           n_option_change_dropped,                                        &
           ' earlier changes are not recorded (history length reached)'
      end subroutine append_option_change


      subroutine collect_option_change_line(line)
      ! An 'option_change' or 'route_change' line the loaded state already
      ! carried: the changes ITS restarts were allowed and the routes they
      ! were reached by, kept in the order the file carries them and ahead
      ! of the line this restart adds, so the history travels with the
      ! state.
      character(len=*), intent(in) :: line
      character(len=len(line)+1) :: t
      t = adjustl(line)
      if (t(1:1) .eq. '#') t = adjustl(t(2:))
      if (index(t, 'option_change ') .ne. 1 .and.                         &
          index(t, 'route_change ')  .ne. 1 .and.                         &
          index(t, 'legacy_factor_token ') .ne. 1) return
      call append_option_change(trim(t))
      end subroutine collect_option_change_line


      subroutine parse_restart_metadata_line(line, blk)
      ! Store one '# <field> ...' line under its field name. A line whose
      ! first token names no field is not part of the block and is ignored,
      ! which is what keeps the coupling, provenance and row-layout lines
      ! out of it; a field name this version does not know is ignored the
      ! same way, so a file written by a later version is still readable.
      character(len=*), intent(in)    :: line
      character(len=meta_len), intent(inout) :: blk(n_meta)
      character(len=len(line)) :: t
      character(len=32) :: tok
      integer :: i, pos
      t = adjustl(line)
      if (len_trim(t) .eq. 0) return
      if (t(1:1) .eq. '#') t = adjustl(t(2:))
      pos = scan(trim(t), ' '//achar(9))
      if (pos .le. 1) then
         tok = trim(t)
      else
         tok = t(1:pos-1)
      endif
      do i = 1, n_meta
         if (trim(tok) .eq. trim(meta_tag(i))) then
            ! A field longer than the variable that holds it would be
            ! compared cut, so it is refused and never shortened.
            if (len_trim(t) .gt. meta_len) then
               write(*,'(A,I0,A,I0,A)') ' (load_IC) ERROR: the metadata'// &
                    ' field "'//trim(meta_tag(i))//'" of the restart'//    &
                    ' files is ', len_trim(t), ' characters long; ',       &
                    meta_len, ' are compared.'
               error stop 1
            endif
            if (i .eq. imeta_grid .and. len_trim(blk(i)) .gt. 0) &
                call refuse_restart_grid('duplicate field', trim(t))
            blk(i) = trim(t)
            return
         endif
      enddo
      end subroutine parse_restart_metadata_line


      subroutine verify_restart_metadata(meta_h, meta_i)
      ! THE CONFIGURATION THE RESTART FILES STATE, AGAINST THE ONE THIS RUN
      ! RESOLVED.
      !
      ! Three outcomes, and no fourth: the pair carries no block and is
      ! loaded as a state of an unknown configuration; the pair carries a
      ! block that agrees with this run and the load proceeds; a field
      ! disagrees and the run stops naming that field. Nothing is repaired
      ! and nothing is inferred.
      character(len=meta_len), intent(in) :: meta_h(n_meta), meta_i(n_meta)
      character(len=meta_len) :: blk(n_meta)
      integer :: i, iv, ios
      real*8  :: t_file

      ic_restart_schema_present = (len_trim(meta_h(imeta_schema)) .gt. 0)
      ic_provenance_unknown     = .not. ic_restart_schema_present

      call report_boundary_model_of_the_restart

      ! The two files are two halves of ONE state, so a pair whose halves
      ! state different configurations is not a state at all.
      if (ic_restart_schema_present .neqv.                                 &
          (len_trim(meta_i(imeta_schema)) .gt. 0)) then
         write(*,'(A)') ' (load_IC) ERROR: one of the two restart files'// &
              ' carries a restart metadata block and the other does not,'
         write(*,'(A)') '   so the pair was not written by one run.'//     &
              ' Restart from a matching pair of state files.'
         error stop 1
      endif

      if (.not. ic_restart_schema_present) then
         write(*,'(A)') ' (load_IC) provenance unknown: the restart'//     &
              ' files carry no restart metadata block (written before'
         write(*,'(A)') '   the block existed), so the composition'//      &
              ' reservoir, the grid, the constants and the physics'
         write(*,'(A)') '   options the state was produced under cannot'// &
              ' be compared with this run''s. The state is loaded as it'
         write(*,'(A)') '   was before, and every file this run writes'//  &
              ' carries restart_input=provenance_unknown.'
         return
      endif

      do i = 1, n_meta
         if (i .eq. imeta_grid) then
            call compare_restart_grid(meta_h(i), meta_i(i),               &
                 'Hydro_ioniz_IC.txt', 'Ion_species_IC.txt')
            cycle
         endif
         if (trim(meta_h(i)) .ne. trim(meta_i(i))) then
            write(*,'(A)') ' (load_IC) ERROR: the two restart files'//     &
                 ' disagree in the metadata field "'//trim(meta_tag(i))//  &
                 '":'
            write(*,'(A)') '   Hydro_ioniz_IC.txt: '//trim(meta_h(i))
            write(*,'(A)') '   Ion_species_IC.txt: '//trim(meta_i(i))
            error stop 1
         endif
      enddo

      call build_restart_metadata(blk)

      ! The schema version. A file of a later version may carry fields this
      ! version cannot compare, and a silent partial comparison is the one
      ! thing the block exists to prevent.
      read(meta_h(imeta_schema)(len_trim(meta_tag(imeta_schema))+1:),      &
           *, iostat=ios) iv
      if (ios .ne. 0 .or. iv .ne. restart_schema_version) then
         write(*,'(A)') ' (load_IC) ERROR: metadata field'//               &
              ' "restart_schema": the restart files state'
         write(*,'(A)') '   '//trim(meta_h(imeta_schema))//', this'//      &
              ' version writes and compares version'
         write(*,'(A,I0,A)') '   ', restart_schema_version, '.'
         error stop 1
      endif

      call compare_reservoir_field(meta_h(imeta_reservoir),                &
                                   blk(imeta_reservoir))
      call compare_restart_grid(meta_h(imeta_grid), blk(imeta_grid),      &
                                'restart files', 'this run')
      call refuse_unequal_field(imeta_const,   meta_h, blk)
      ! The options field is compared TOKEN BY TOKEN, so that the tokens
      ! the input named as allowed to differ can differ and every other
      ! difference is still refused by its own name.
      call compare_options_field(meta_h(imeta_options), blk(imeta_options), &
                                 meta_h(imeta_source))

      ! Reported, not refused (see the block's header): the label map is
      ! what restores the species, and a missing element is built from the
      ! abundance and reported by the metals block of load_IC.
      if (trim(meta_h(imeta_species)) .ne. trim(blk(imeta_species))) then
         write(*,'(A)') ' (load_IC) NOTE: the restart files and this run'//&
              ' carry different species columns.'
         write(*,'(A)') '   file: '//trim(meta_h(imeta_species))
         write(*,'(A)') '   run:  '//trim(blk(imeta_species))
         write(*,'(A)') '   Species are restored by the label on the'//    &
              ' "# columns" line; an element the file does not carry is'
         write(*,'(A)') '   built from the abundance and reported above.'
      endif
      ! A STATE DESCENDED FROM AN UNKNOWN CONFIGURATION STAYS MARKED. The
      ! mark is a property of the state, not of one reload: if the file this
      ! run starts from was itself produced by a run that read a
      ! block-less state, nothing more is known about the configuration
      ! that state was reached under here than there, and dropping the mark
      ! at the second reload would lose it for good.
      if (index(meta_h(imeta_source), 'restart_input=provenance_unknown')  &
          .gt. 0) ic_provenance_unknown = .true.
      if (index(meta_h(imeta_source), 'git='//trim(build_git)) .le. 0)     &
         write(*,'(A)') ' (load_IC) the state was produced by another'//   &
              ' build: '//trim(meta_h(imeta_source))

      ! The clock, if the coupling line did not already carry it. ONE
      ! authority: write_coupling_state_header states t_phys for a physical
      ! state and is parsed first, so this line is read only for a file
      ! whose coupling line predates that field.
      if (.not. ic_t_phys_present) then
         read(meta_h(imeta_t_phys)(len_trim(meta_tag(imeta_t_phys))+1:),   &
              *, iostat=ios) t_file
         if (ios .eq. 0 .and. t_file .eq. t_file .and.                     &
             t_file .ge. 0.0d0 .and. abs(t_file) .le. huge(t_file)) then
            ic_t_phys         = t_file
            ic_t_phys_present = .true.
         endif
      endif
      end subroutine verify_restart_metadata


      subroutine compare_restart_grid(file_grid, run_grid, file_label, run_label)
      ! Only numerical representation is relaxed. Eight binary64 epsilons
      ! allow decimal round trips and a few rounding operations in the grid
      ! construction (including compiler reassociation). This is not a grid
      ! remapping allowance. The complete cell-center checks remain required.
      character(len=*), intent(in) :: file_grid, run_grid
      character(len=*), intent(in) :: file_label, run_label
      character(len=meta_len) :: ft(15), rt(15)
      real*8 :: fv(4), rv(4)
      integer :: fi(2), ri(2), fn, rn, k
      call parse_restart_grid(file_grid, ft, fn, fi, fv)
      call parse_restart_grid(run_grid, rt, rn, ri, rv)
      if (fn .ne. rn) call refuse_restart_grid('outer-shell presence differs', &
             file_grid, file_label, run_grid, run_label)
      if (any(fi .ne. ri)) call refuse_restart_grid('cell or shell count differs', &
             file_grid, file_label, run_grid, run_label)
      if (ft(11) .ne. rt(11)) call refuse_restart_grid('construction differs', &
             file_grid, file_label, run_grid, run_label)
      do k = 1, 3
         if (abs(fv(k)-rv(k)) .gt. 8.0d0*epsilon(1.0d0)* &
             max(abs(fv(k)),abs(rv(k)))) &
             call refuse_restart_grid('scale or cell-center metadata differs', &
             file_grid, file_label, run_grid, run_label)
      enddo
      if (fn .eq. 15) then
         if (abs(fv(4)-rv(4)) .gt. 8.0d0*epsilon(1.0d0)* &
             max(abs(fv(4)),abs(rv(4)))) &
             call refuse_restart_grid('outer-shell face differs', &
             file_grid, file_label, run_grid, run_label)
      endif
      end subroutine compare_restart_grid

      subroutine parse_restart_grid(line, tokens, nt, counts, values)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      character(len=*), intent(in) :: line
      character(len=meta_len), intent(out) :: tokens(15)
      integer, intent(out) :: nt, counts(2)
      real*8, intent(out) :: values(4)
      integer :: p, q, last, k, ios, nv
      integer, parameter :: vp(4) = [5,7,9,15]
      tokens = ''
      counts = 0
      values = 0.0d0
      nt = 0
      p = 1
      last = len_trim(line)
      do while (p .le. last)
         if (line(p:p) .eq. ' ' .or. line(p:p) .eq. achar(9)) then
            p = p+1
            cycle
         endif
         q = p
         do while (q .le. last)
            if (line(q:q) .eq. ' ' .or. line(q:q) .eq. achar(9)) exit
            q = q+1
         enddo
         nt = nt+1
         if (nt .gt. 15) call refuse_restart_grid('extra tokens', line)
         tokens(nt) = line(p:q-1)
         p = q
      enddo
      if (nt .ne. 11 .and. nt .ne. 15) &
          call refuse_restart_grid('missing or extra tokens', line)
      if (tokens(1) .ne. 'grid' .or. tokens(2) .ne. 'N' .or. &
          tokens(4) .ne. 'R0[cm]' .or. tokens(6) .ne. 'r_min[Rp]' .or. &
          tokens(8) .ne. 'r_max[Rp]' .or. tokens(10) .ne. 'mode') &
          call refuse_restart_grid('invalid labels or order', line)
      ! Read only lexically complete decimal tokens: list-directed READ
      ! alone would accept commas, repetition counts, or a slash terminator.
      if (.not. grid_decimal_token(trim(tokens(3)), .true.)) &
          call refuse_restart_grid('invalid cell count', line)
      read(tokens(3),*,iostat=ios) counts(1)
      if (ios .ne. 0) call refuse_restart_grid('cell count overflow', line)
      if (counts(1) .le. 0) call refuse_restart_grid('nonpositive cell count', line)
      nv = 3
      if (nt .eq. 15) then
         if (tokens(12) .ne. 'outer_shells' .or. tokens(14) .ne. 'r_face[Rp]') &
             call refuse_restart_grid('invalid outer-shell labels', line)
         if (.not. grid_decimal_token(trim(tokens(13)), .true.)) &
             call refuse_restart_grid('invalid shell count', line)
         read(tokens(13),*,iostat=ios) counts(2)
         if (ios .ne. 0) call refuse_restart_grid('shell count overflow', line)
         if (counts(2) .le. 0 .or. counts(2) .ge. counts(1)) &
             call refuse_restart_grid('invalid shell count range', line)
         nv = 4
      endif
      do k = 1, nv
         if (.not. grid_decimal_token(trim(tokens(vp(k))), .false.)) &
             call refuse_restart_grid('invalid real token', line)
         read(tokens(vp(k)),*,iostat=ios) values(k)
         if (ios .ne. 0) call refuse_restart_grid('real conversion failed', line)
         if (.not. ieee_is_finite(values(k))) &
             call refuse_restart_grid('nonfinite value', line)
         if (values(k) .le. 0.0d0) call refuse_restart_grid('nonpositive value', line)
      enddo
      if (values(2) .gt. values(3)) &
          call refuse_restart_grid('reversed cell centers', line)
      if (nt .eq. 15) then
         if (values(4) .le. values(3)) &
             call refuse_restart_grid('outer face is inside the last center', line)
      endif
      end subroutine parse_restart_grid

      logical function grid_decimal_token(token, integer_only) result(valid)
      character(len=*), intent(in) :: token
      logical, intent(in) :: integer_only
      integer :: p, n, digits, exponent_digits
      valid = .false.
      n = len_trim(token)
      if (n .eq. 0) return
      p = 1
      if (token(p:p) .eq. '+' .or. token(p:p) .eq. '-') p = p+1
      digits = 0
      do while (p .le. n)
         if (token(p:p) .lt. '0' .or. token(p:p) .gt. '9') exit
         digits = digits+1
         p = p+1
      enddo
      if (.not. integer_only .and. p .le. n) then
         if (token(p:p) .eq. '.') then
            p = p+1
            do while (p .le. n)
               if (token(p:p) .lt. '0' .or. token(p:p) .gt. '9') exit
               digits = digits+1
               p = p+1
            enddo
         endif
      endif
      if (digits .eq. 0) return
      if (.not. integer_only .and. p .le. n) then
         if (index('eEdD',token(p:p)) .gt. 0) then
            p = p+1
            if (p .le. n) then
               if (token(p:p) .eq. '+' .or. token(p:p) .eq. '-') p = p+1
            endif
            exponent_digits = 0
            do while (p .le. n)
               if (token(p:p) .lt. '0' .or. token(p:p) .gt. '9') exit
               exponent_digits = exponent_digits+1
               p = p+1
            enddo
            if (exponent_digits .eq. 0) return
         endif
      endif
      valid = (p .eq. n+1)
      end function grid_decimal_token

      subroutine refuse_restart_grid(reason, line_a, label_a, line_b,    &
                                     label_b)
      ! A parse refusal names the offending field text (line_a alone); a
      ! comparison refusal prints both compared fields with their sources.
      character(len=*), intent(in) :: reason
      character(len=*), intent(in), optional :: line_a, label_a
      character(len=*), intent(in), optional :: line_b, label_b
      write(*,'(A)') ' (load_IC) ERROR: metadata field "grid": '//trim(reason)
      if (present(line_a)) then
         if (present(label_a)) then
            write(*,'(A)') '   '//trim(label_a)//': '//trim(line_a)
         else
            write(*,'(A)') '   field: '//trim(line_a)
         endif
      endif
      if (present(line_b) .and. present(label_b))                         &
           write(*,'(A)') '   '//trim(label_b)//': '//trim(line_b)
      error stop 1
      end subroutine refuse_restart_grid

      subroutine refuse_unequal_field(ifield, meta_file, meta_run)
      ! A field whose comparison is EXACT: the text of the field is the
      ! statement, and two different statements are two different problems.
      ! The constant set is compared this way; the options
      ! field has its own token-by-token comparison, because a named token
      ! may differ there.
      integer, intent(in) :: ifield
      character(len=meta_len), intent(in) :: meta_file(n_meta)
      character(len=meta_len), intent(in) :: meta_run(n_meta)
      if (trim(meta_file(ifield)) .eq. trim(meta_run(ifield))) return
      write(*,'(A)') ' (load_IC) ERROR: metadata field "'//                &
           trim(meta_tag(ifield))//'" differs between the restart files'// &
           ' and this run.'
      write(*,'(A)') '   file: '//trim(meta_file(ifield))
      write(*,'(A)') '   run:  '//trim(meta_run(ifield))
      write(*,'(A)') '   The state in the file was built on another'//     &
           ' discretization or another constant set. A state is not'
      write(*,'(A)') '   carried across such a change without a'//         &
           ' conservative remap, which is a separate workflow.'
      error stop 1
      end subroutine refuse_unequal_field


      subroutine compare_options_field(s_file, s_run, s_source)
      ! THE OPTIONS FIELD, TOKEN BY TOKEN.
      !
      ! Three things happen to a token, and nothing else can:
      !   it differs and the input did not name it  -> the load is refused
      !                                                and the token named;
      !   it differs and the input named it         -> the change is allowed
      !                                                and written into the
      !                                                new state's block;
      !   it was named and does not differ          -> said so, and nothing.
      ! A file carrying a token this version has no name for is refused as a
      ! whole: a comparison that silently skips part of the field is the one
      ! thing the block exists to prevent.
      !
      ! A CONTINUATION FACTOR TOKEN (cond, interdiff_enth;
      ! opt_is_continuation_factor) is compared as the factor it states. Its
      ! value in the file must be one this code writes or wrote
      ! (factor_token_kind); any other value is refused whatever the input
      ! names. A LEGACY value (F7.5) states an interval of factors
      ! [v - 5e-6, v + 5e-6] and not one factor. Where the factor this run
      ! requests lies inside it, the difference is one of representation
      ! and not of physics: the load proceeds, the state loads as a seed
      ! with its inherited claim dropped (ic_legacy_factor_migrated, load_IC)
      ! and the file's token is recorded as a 'legacy_factor_token' line;
      ! the factor the state was solved at is never inferred from it. Where
      ! the requested factor lies outside, it is a physics change and the
      ! rule of every other token applies: allowed if named, else refused.
      character(len=*), intent(in) :: s_file, s_run, s_source
      character(len=opt_value_len) :: vf, vr
      character(len=meta_len) :: chg_from, chg_to, refused, seeded
      character(len=meta_len) :: rte_from, rte_to, malformed
      character(len=meta_len) :: leg_from, leg_to
      integer :: i, nch, nref, nsame, nef, ner, nseed, nrte, nbad, nleg
      integer :: kf, kr
      real*8  :: sf, sr
      ic_option_change_applied  = .false.
      ic_option_change_inert    = .false.
      ic_route_change_applied   = .false.
      ic_legacy_factor_migrated = .false.
      nch   = 0
      nref  = 0
      nsame = 0
      nseed = 0
      nrte  = 0
      nbad  = 0
      nleg  = 0
      seeded    = ''
      chg_from  = ''
      chg_to    = ''
      refused   = ''
      rte_from  = ''
      rte_to    = ''
      malformed = ''
      leg_from  = ''
      leg_to    = ''
      ! One token carries one '=' sign, so the count of them is the count of
      ! tokens: two fields of the same schema version with different counts
      ! do not carry the same vocabulary.
      nef = count_char(s_file, '=')
      ner = count_char(s_run,  '=')
      ! A token added after the file was written is absent from it and
      ! reads as the value it had then (opt_value_when_absent), so it is
      ! counted as present.
      do i = 1, n_opt
         if (len_trim(opt_value_when_absent(i)) .eq. 0) cycle
         if (trim(opt_field_value(s_file, opt_name(i))) .eq. '<absent>')    &
            nef = nef + 1
      enddo
      if (nef .ne. ner) then
         write(*,'(A)') ' (load_IC) ERROR: metadata field "options":'//    &
              ' the restart files carry a different set of option'
         write(*,'(A,I0,A,I0,A)') '   tokens than this version knows (',   &
              nef, ' tokens in the file, ', ner, ' here), so the'
         write(*,'(A)') '   comparison would silently skip part of the'//  &
              ' field.'
         write(*,'(A)') '   file: '//trim(s_file)
         write(*,'(A)') '   run:  '//trim(s_run)
         error stop 1
      endif
      do i = 1, n_opt
         vf = opt_field_value(s_file, opt_name(i))
         if (trim(vf) .eq. '<absent>' .and.                                 &
             len_trim(opt_value_when_absent(i)) .gt. 0)                     &
            vf = opt_value_when_absent(i)
         vr = opt_field_value(s_run,  opt_name(i))
         if (trim(vf) .eq. '<overlong>') then
            nbad = nbad + 1
            malformed = trim(malformed)//' '//trim(opt_name(i))//          &
                 ': a value longer than the compared length;'
            cycle
         endif
         if (trim(vf) .eq. trim(vr)) then
            if (restart_option_change_named(i)) nsame = nsame + 1
            cycle
         endif
         if (opt_is_continuation_factor(i)) then
            kf = factor_token_kind(vf, sf)
            if (kf .eq. factor_kind_malformed) then
               nbad = nbad + 1
               malformed = trim(malformed)//' '//trim(opt_name(i))//'='//  &
                    trim(vf)//';'
               cycle
            endif
            kr = factor_token_kind(vr, sr)
            ! The factor this run requests: s itself, or 1 for T. A run
            ! without the term (F) requests no factor, and its difference
            ! from any factor is a physics change.
            if (kf .eq. factor_kind_legacy .and.                           &
                (kr .eq. factor_kind_exact .or. trim(vr) .eq. 'T')) then
               if (abs(sr - sf) .le. legacy_factor_half_width) then
                  nleg = nleg + 1
                  leg_from = trim(leg_from)//' '//trim(opt_name(i))//'='// &
                       trim(vf)
                  leg_to   = trim(leg_to)//' '//trim(opt_name(i))//'='//   &
                       trim(vr)
                  if (restart_option_change_named(i)) nsame = nsame + 1
                  cycle
               endif
            endif
         endif
         if (molecular_seed_option_may_differ(opt_name(i))) then
            ! A seed conversion ADDS the molecular rows; it writes an
            ! uncertified initialization file and stops, so no state is
            ! ever integrated under an equation set its file does not
            ! carry (molecular_seed_option_may_differ states the whole
            ! argument). Every other token is compared as it always is.
            nseed = nseed + 1
            seeded = trim(seeded)//' '//trim(opt_name(i))//': '//          &
                 trim(vf)//' -> '//trim(vr)//';'
         else if (opt_is_route(i)) then
            ! Same equations, another algorithm (opt_is_route above). The
            ! state is a starting point of this run's own system, so the
            ! load is admissible with nothing named.
            nrte = nrte + 1
            rte_from = trim(rte_from)//' '//trim(opt_name(i))//'='//trim(vf)
            rte_to   = trim(rte_to)//' '//trim(opt_name(i))//'='//trim(vr)
         else if (restart_option_change_named(i)) then
            nch = nch + 1
            chg_from = trim(chg_from)//' '//trim(opt_name(i))//'='//trim(vf)
            chg_to   = trim(chg_to)//' '//trim(opt_name(i))//'='//trim(vr)
         else
            nref = nref + 1
            refused = trim(refused)//' '//trim(opt_name(i))//': '//        &
                 trim(vf)//' -> '//trim(vr)//';'
         endif
      enddo

      if (nbad .gt. 0) then
         write(*,'(A)') ' (load_IC) ERROR: metadata field "options":'//    &
              ' the restart files carry a value this code does not'//      &
              ' write and never wrote:'
         write(*,'(A)') '  '//trim(malformed)
         write(*,'(A)') '   A continuation factor token (cond,'//          &
              ' interdiff_enth) is T, F, the ES23.16E3 text of a factor'
         write(*,'(A)') '   0 <= s < 1, or the F7.5 text of the files'//   &
              ' written before (one digit, a point and five digits,'
         write(*,'(A)') '   0 to 1). The state is not loaded, whatever'//  &
              ' "Restart option change:" names.'
         error stop 1
      endif

      if (nref .gt. 0) then
         write(*,'(A)') ' (load_IC) ERROR: metadata field "options"'//     &
              ' differs between the restart files and this run in'
         write(*,'(A,I0,A)') '   ', nref, ' token(s) the input did not'//  &
              ' name as allowed to change:'
         write(*,'(A)') '  '//trim(refused)
         write(*,'(A)') '   The state in the file is a state of another'// &
              ' equation set. Restart it under the options it was'
         write(*,'(A)') '   produced with, start this configuration'//     &
              ' cold, or name the tokens on a'
         write(*,'(A)') '   "Restart option change:" line, which allows'// &
              ' exactly the tokens it names to differ.'
         error stop 1
      endif

      if (nseed .gt. 0) then
         write(*,'(A,I0,A)') ' (load_IC) molecular seed: ', nseed,        &
              ' option token(s) differ between the atomic state and this'
         write(*,'(A)') '   run, which is what the conversion exists'//   &
              ' to repair:'
         write(*,'(A)') '  '//trim(seeded)
         write(*,'(A)') '   The state read here is NOT loaded as a'//     &
              ' solution of this run''s equations. It is converted and'
         write(*,'(A)') '   written out as an uncertified'//              &
              ' initialization file, and the run stops there.'
      endif

      if (nrte .gt. 0) then
         ic_route_change_applied = .true.
         write(*,'(A)') ' (load_IC) the restart changes the ROUTE and'//   &
              ' not the equations:'
         write(*,'(A)') '  '//trim(adjustl(rte_from))//' ->'//trim(rte_to)
         write(*,'(A)') '   The transported balances move between the'//   &
              ' Newton unknown vector and the relaxation at a held'
         write(*,'(A)') '   wind. The rows, the columns and the'//         &
              ' tolerances are the same, so the loaded state is a'
         write(*,'(A)') '   starting point of this run''s own system'//    &
              ' and not a state of another equation set. A state that'
         write(*,'(A)') '   is stationary stays stationary; one that'//    &
              ' is not is approached by the other algorithm.'
         call append_option_change('route_change '//                       &
              trim(adjustl(rte_from))//' ->'//trim(rte_to)//              &
              ' at restart of '//trim(source_body(s_source)))
      endif

      if (nleg .gt. 0) then
         ic_legacy_factor_migrated = .true.
         write(*,'(A)') ' (load_IC) legacy factor token: '//               &
              trim(adjustl(leg_from))//' ->'//trim(leg_to)//               &
              ': the requested factor lies inside the rounding interval'// &
              ' [v-5e-6, v+5e-6] of the F7.5 token, a change of'//         &
              ' representation; the factor the state was solved at is'//   &
              ' not inferred, and the state loads as a seed with its'//    &
              ' inherited claim dropped (legacy_factor_token).'
         call append_option_change('legacy_factor_token '//                &
              trim(adjustl(leg_from))//' ->'//trim(leg_to)//              &
              ' at restart of '//trim(source_body(s_source)))
      endif

      if (nsame .gt. 0) then
         ic_option_change_inert = .true.
         write(*,'(A,I0,A)') ' (load_IC) NOTE: "Restart option change"'//  &
              ' names ', nsame, ' token(s) that do not differ between'
         write(*,'(A)') '   the state and this run. Nothing was allowed'// &
              ' that was needed; the key is harmless here.'
      endif

      if (nch .gt. 0) then
         ic_option_change_applied = .true.
         write(*,'(A)') ' (load_IC) the restart CHANGES the physics'//     &
              ' options it was allowed to change:'
         write(*,'(A)') '  '//trim(adjustl(chg_from))//' ->'//trim(chg_to)
         write(*,'(A)') '   The loaded state is a solution of the'//       &
              ' former and is not stationary under the latter; it is a'
         write(*,'(A)') '   starting point, and the change is recorded'//  &
              ' in every file this run writes.'
         call append_option_change('option_change '//                      &
              trim(adjustl(chg_from))//' ->'//trim(chg_to)//              &
              ' at restart of '//trim(source_body(s_source)))
      endif
      end subroutine compare_options_field


      integer function count_char(s, c)
      character(len=*), intent(in) :: s
      character(len=1), intent(in) :: c
      integer :: k
      count_char = 0
      do k = 1, len_trim(s)
         if (s(k:k) .eq. c) count_char = count_char + 1
      enddo
      end function count_char


      character(len=meta_len) function source_body(s_source)
      ! What the loaded file says produced it, without the field's own tag:
      ! the state an option change was made at is identified by the build
      ! that wrote it.
      character(len=*), intent(in) :: s_source
      integer :: p
      p = len_trim(meta_tag(imeta_source)) + 1
      source_body = 'an unstated source'
      if (len_trim(s_source) .le. p) return
      source_body = adjustl(s_source(p+1:))
      end function source_body


      subroutine compare_reservoir_field(s_file, s_run)
      ! The elemental reservoir, element by element. The file carries the
      ! decimal the writing run's input stated, so the comparison is the
      ! same round-off allowance the He/H check uses (heh_dev_tol) and not
      ! an exact one; an element present in one reservoir and absent from
      ! the other is a different composition whatever the tolerance.
      character(len=*), intent(in) :: s_file, s_run
      character(len=32) :: nm_f(n_melem+1), nm_r(n_melem+1)
      real*8            :: v_f(n_melem+1), v_r(n_melem+1)
      integer :: nf, nr, i, k
      real*8  :: dev
      call parse_reservoir_field(s_file, nm_f, v_f, nf)
      call parse_reservoir_field(s_run,  nm_r, v_r, nr)
      do i = 1, nf
         do k = 1, nr
            if (trim(nm_f(i)) .eq. trim(nm_r(k))) exit
         enddo
         if (k .gt. nr) call refuse_reservoir_element(nm_f(i), v_f(i),     &
                             'the restart files carry',                    &
                             'this run does not')
         dev = abs(v_f(i) - v_r(k))/max(abs(v_r(k)), 1.0d-30)
         if (dev .gt. heh_dev_tol) then
            write(*,'(A)') ' (load_IC) ERROR: metadata field'//            &
                 ' "reservoir": the elemental ratio '//trim(nm_f(i))//     &
                 ' of the'
            write(*,'(A,ES16.9)') '   restart files is', v_f(i)
            write(*,'(A,ES16.9)') '   this run asks for', v_r(k)
            write(*,'(A,ES11.4,A,ES11.4)') '   relative departure',        &
                 dev, ', threshold', heh_dev_tol
            write(*,'(A)') '   The state is a solution at its own'//       &
                 ' composition. Restart it there, or start this'
            write(*,'(A)') '   composition cold.'
            error stop 1
         endif
      enddo
      do k = 1, nr
         do i = 1, nf
            if (trim(nm_r(k)) .eq. trim(nm_f(i))) exit
         enddo
         if (i .gt. nf) call refuse_reservoir_element(nm_r(k), v_r(k),     &
                             'this run carries',                           &
                             'the restart files do not')
      enddo
      end subroutine compare_reservoir_field


      subroutine refuse_reservoir_element(name, value, has, lacks)
      character(len=*), intent(in) :: name, has, lacks
      real*8,           intent(in) :: value
      write(*,'(A)') ' (load_IC) ERROR: metadata field "reservoir": '//    &
           trim(has)//' a reservoir for '//trim(name)
      write(*,'(A,ES16.9,A)') '   (', value, ') and '//trim(lacks)//       &
           '. The two are different compositions, and the'
      write(*,'(A)') '   state in the file is a solution at its own.'//    &
           ' Restart it there, or start this composition cold.'
      error stop 1
      end subroutine refuse_reservoir_element


      subroutine parse_reservoir_field(s, names, values, n_out)
      ! 'reservoir He/H <v> [<El>/H <v> ...]' -> the pairs it carries.
      character(len=*),  intent(in)  :: s
      character(len=32), intent(out) :: names(:)
      real*8,            intent(out) :: values(:)
      integer,           intent(out) :: n_out
      character(len=len(s)) :: rest
      character(len=64) :: tok
      integer :: pos, l, ios
      n_out = 0
      rest  = adjustl(s)
      ! Drop the field name.
      pos = index(trim(rest), ' ')
      if (pos .le. 0) return
      rest = adjustl(rest(pos:))
      do
         l = len_trim(rest)
         if (l .eq. 0) exit
         pos = index(trim(rest), ' ')
         if (pos .le. 1) then
            tok = trim(rest);  rest = ''
         else
            tok = rest(1:pos-1);  rest = adjustl(rest(pos:))
         endif
         if (index(tok, '/H') .le. 0) cycle
         ! The value is the next token.
         l = len_trim(rest)
         if (l .eq. 0) exit
         if (n_out .ge. size(names)) exit
         n_out = n_out + 1
         names(n_out) = trim(tok)
         pos = index(trim(rest), ' ')
         if (pos .le. 1) then
            read(rest,*,iostat=ios) values(n_out);  rest = ''
         else
            read(rest(1:pos-1),*,iostat=ios) values(n_out)
            rest = adjustl(rest(pos:))
         endif
         if (ios .ne. 0) values(n_out) = -1.0d0
      enddo
      end subroutine parse_reservoir_field


      subroutine report_deviating_heh_cell(j_dev, heh_dev_cell, dev)
      ! The cell that decided the He/H comparison: its index, its radius,
      ! the He/H the file carries there, the He/H the input asks for and
      ! the relative departure against the threshold. Printed with enough
      ! digits to separate a round-off difference from a composition
      ! difference -- ES11.4 renders 0.0793 and 0.079307 identically, and
      ! two numbers that print the same cannot explain a refusal.
      integer, intent(in) :: j_dev
      real*8,  intent(in) :: heh_dev_cell, dev
      if (j_dev .le. 0) then
         write(*,'(A)') '   no physical cell carries hydrogen, so'//    &
            ' no cell states an He/H at all.'
         return
      endif
      write(*,'(A,I0,A,ES13.6,A)') '   farthest cell ', j_dev,          &
         ' at r =', r(j_dev), ' Rp:'
      write(*,'(A,ES16.9)') '     He/H in the file  ', heh_dev_cell
      write(*,'(A,ES16.9)') '     He/H in the input ', HeH
      write(*,'(A,ES11.4,A,ES11.4)') '     relative departure',         &
         dev, ', threshold', heh_dev_tol
      end subroutine report_deviating_heh_cell


      subroutine next_coupling_field(rest, key, val, got)
      ! Take the next 'key=value' field off what is left of a '# coupling:'
      ! line. A token without an '=' (the 'coupling:' label itself) is not a
      ! field and is stepped over; got is .false. when the line is spent.
      character(len=*), intent(inout) :: rest
      character(len=64), intent(out)  :: key, val
      logical, intent(out)            :: got
      character(len=64) :: tok
      integer :: pos, l, ieq
      got = .false.
      do
         l = len_trim(rest)
         if (l .eq. 0) return
         pos = index(rest, ' ')
         if (pos .le. 1) then
            tok = rest(1:min(l,len(tok)));  rest = ''
         else
            tok = rest(1:min(pos-1,len(tok)));  rest = adjustl(rest(pos:))
         endif
         ieq = index(tok, '=')
         if (ieq .le. 1) cycle
         key = tok(1:ieq-1)
         val = tok(ieq+1:)
         got = .true.
         return
      enddo
      end subroutine next_coupling_field


      subroutine parse_certification_claim(line, claim, fname)
      ! THE STATIONARY CLAIM ONE STATE FILE MAKES ABOUT THE STATE IT CARRIES,
      ! read as a pair: the Boolean of 'certified=' and the reason or
      ! qualification token of 'cert_reason='. Nothing is adopted here and no
      ! state variable is set; the pair is recorded as the file states it, so
      ! that the two halves of a state can be compared first.
      !
      ! Three ways a header is refused rather than read. A key stated twice
      ! is a header that says two things about one state. A reason longer
      ! than the destination is a token from another writer, and it is
      ! measured BEFORE it is copied, so what is refused is the token the
      ! file carries and not a cut version of it. Both print the line.
      ! An unrecognized token is neither: it is provenance text and is kept.
      character(len=*), intent(in) :: line, fname
      type(file_certification_claim), intent(inout) :: claim
      character(len=len(line)) :: rest
      character(len=64) :: key, val
      logical :: got
      integer :: ios_wr
      claim%header_present = .true.
      rest = adjustl(line)
      do
         call next_coupling_field(rest, key, val, got)
         if (.not. got) exit
         select case (trim(key))
         case ('certified')
            ! The stationary claim the writing run made ABOUT THIS STATE. A
            ! re-evaluation of the state answers the same question, so this
            ! is what the answer is held to: a state written as certified
            ! and re-evaluated as uncertified is a refused claim.
            if (claim%certified_present)                                  &
               call refuse_coupling_header(fname, line,                   &
                    'the key "certified" is stated twice')
            claim%certified_present = .true.
            claim%certified         = (trim(val) .eq. 'T')
         case ('cert_reason')
            if (claim%reason_present)                                     &
               call refuse_coupling_header(fname, line,                   &
                    'the key "cert_reason" is stated twice')
            if (len_trim(val) .gt. cert_reason_len)                       &
               call refuse_coupling_header(fname, line,                   &
                    'the "cert_reason" token is longer than the field')
            claim%reason_present = .true.
            claim%reason         = trim(val)
         case ('cert_wind_r')
            ! The wind start radius a certified_in_wind claim was made at.
            if (claim%wind_r_present)                                     &
               call refuse_coupling_header(fname, line,                   &
                    'the key "cert_wind_r" is stated twice')
            read(val,*,iostat=ios_wr) claim%wind_r
            ! A radius that is not a finite positive number is refused, in
            ! either half (NaN fails the comparisons; an infinity exceeds huge).
            if (ios_wr .ne. 0 .or. .not. (claim%wind_r .gt. 0.0d0) .or.      &
                .not. (claim%wind_r .le. huge(1.0d0)))                     &
               call refuse_coupling_header(fname, line,                   &
                    'the "cert_wind_r" value is not a finite positive number')
            claim%wind_r_present = .true.
         case ('state_id')
            if (claim%state_id_present)                                   &
               call refuse_coupling_header(fname, line,                   &
                    'the key "state_id" is stated twice')
            claim%state_id_present = .true.
            claim%state_id         = trim(val)
         end select
      enddo
      end subroutine parse_certification_claim


      subroutine refuse_coupling_header(fname, line, why)
      ! A '# coupling:' header that cannot be read as one statement about one
      ! state. The offending line is printed with it, because the reader of
      ! the message has the file and not this source.
      character(len=*), intent(in) :: fname, line, why
      write(*,'(A)') ' (load_IC) ERROR: '//trim(fname)//': '//trim(why)//'.'
      write(*,'(A)') '   '//trim(adjustl(line))
      error stop 1
      end subroutine refuse_coupling_header


      subroutine adopt_certification_claim(claim_h, claim_i)
      ! THE ONE PAIR THE TWO HALVES OF THE STATE STATE, into the imported
      ! metadata the reload carries (ic_certified, ic_cert_reason). It is
      ! NOT this run's verdict: a run that evaluates the state overwrites
      ! both fields with what it measured (certification_evaluate), and a run
      ! that writes the state back without evaluating it carries these
      ! through, which is what makes the restart round trip the identity.
      !
      ! A field one half states and the other omits is a legacy header and
      ! not a disagreement: the stated value is taken and the asymmetry is
      ! printed. A field both halves state differently is two claims about
      ! one state and is refused, never merged.
      !
      ! THE IDENTITY OF THE STATE IS NOT SUCH A FIELD. state_id is written
      ! on both halves of a generation of the pass state and on no other
      ! file, so a half that states it beside a half that does not is a
      ! generation file paired with a file from elsewhere, and two different
      ! ones are halves of two generations: both are refused. A pair in
      ! which neither half states one (every solved state, every file
      ! written before the field existed) is read as it always was.
      type(file_certification_claim), intent(in) :: claim_h, claim_i
      character(len=64) :: sid_stated_h, sid_stated_i
      ic_certified   = .false.
      ic_cert_reason = ''
      ic_cert_wind_r = 0.0d0
      if (claim_h%state_id_present .neqv. claim_i%state_id_present) then
         sid_stated_h = '(none)'
         sid_stated_i = '(none)'
         if (claim_h%state_id_present) sid_stated_h = claim_h%state_id
         if (claim_i%state_id_present) sid_stated_i = claim_i%state_id
         write(*,'(A)') ' (load_IC) ERROR: only one of the two restart'//  &
              ' files states a pass state identity, so they are not two'// &
              ' halves of one state:'
         write(*,'(A)') '   Hydro_ioniz_IC.txt: state_id='//trim(sid_stated_h)
         write(*,'(A)') '   Ion_species_IC.txt: state_id='//trim(sid_stated_i)
         write(*,'(A)') '   take both files from one directory'//          &
              ' '//trim(output_dir)//'pass_state/<state_id>/'
         error stop 1
      endif
      if (claim_h%state_id_present .and.                                   &
          trim(claim_h%state_id) .ne. trim(claim_i%state_id)) then
         write(*,'(A)') ' (load_IC) ERROR: the two restart files are'//    &
              ' halves of two different pass state generations:'
         write(*,'(A)') '   Hydro_ioniz_IC.txt: state_id='//               &
              trim(claim_h%state_id)
         write(*,'(A)') '   Ion_species_IC.txt: state_id='//               &
              trim(claim_i%state_id)
         error stop 1
      endif
      if (claim_h%state_id_present)                                        &
         write(*,'(A)') ' (load_IC) the state is the pass state'//         &
              ' generation '//trim(claim_h%state_id)
      if (claim_h%certified_present .and. claim_i%certified_present .and.  &
          (claim_h%certified .neqv. claim_i%certified)) then
         write(*,'(A)') ' (load_IC) ERROR: the two restart files state'//  &
              ' different stationary claims about one state:'
         write(*,'(A,L1)') '   Hydro_ioniz_IC.txt: certified=',            &
              claim_h%certified
         write(*,'(A,L1)') '   Ion_species_IC.txt: certified=',            &
              claim_i%certified
         error stop 1
      endif
      if (claim_h%reason_present .and. claim_i%reason_present .and.        &
          (trim(claim_h%reason) .ne. trim(claim_i%reason))) then
         write(*,'(A)') ' (load_IC) ERROR: the two restart files state'//  &
              ' different certification reasons about one state:'
         write(*,'(A)') '   Hydro_ioniz_IC.txt: cert_reason='//            &
              trim(claim_h%reason)
         write(*,'(A)') '   Ion_species_IC.txt: cert_reason='//            &
              trim(claim_i%reason)
         error stop 1
      endif
      ! The writer states the claim on Hydro_ioniz alone, so a pair whose
      ! Ion_species half carries no '# coupling:' line at all is the ordinary
      ! layout and is silent. Within two headers that both exist, a field one
      ! states and the other omits is an older writer on one side, and that
      ! is said out loud.
      if (claim_h%header_present .and. claim_i%header_present) then
         if (claim_h%certified_present .neqv. claim_i%certified_present)   &
            write(*,'(A)') ' (load_IC) NOTE: only one of the two restart'//&
                 ' files states "certified"; the stated value is taken.'
         if (claim_h%reason_present .neqv. claim_i%reason_present)         &
            write(*,'(A)') ' (load_IC) NOTE: only one of the two restart'//&
                 ' files states "cert_reason"; the stated value is taken.'
      endif
      if (claim_h%certified_present) then
         ic_certified = claim_h%certified
      else if (claim_i%certified_present) then
         ic_certified = claim_i%certified
      endif
      if (claim_h%reason_present) then
         ic_cert_reason = claim_h%reason
      else if (claim_i%reason_present) then
         ic_cert_reason = claim_i%reason
      endif
      ! THE RADIUS OF A WIND CLAIM. Two halves that state different radii
      ! are two claims and are refused; a certified_in_wind claim that
      ! states none was written under the fixed-radius rule.
      if (claim_h%wind_r_present .and. claim_i%wind_r_present) then
         if (abs(claim_h%wind_r - claim_i%wind_r) .gt.                     &
             1.0d-12*abs(claim_h%wind_r)) then
            write(*,'(A,ES23.16,A,ES23.16)') ' (load_IC) ERROR: the two'// &
                 ' restart files state different cert_wind_r: ',          &
                 claim_h%wind_r, ' and ', claim_i%wind_r
            error stop 1
         endif
      endif
      if (ic_certified .and. trim(ic_cert_reason) .eq. 'certified_in_wind') &
      then
         if (claim_h%wind_r_present) then
            ic_cert_wind_r = claim_h%wind_r
         else if (claim_i%wind_r_present) then
            ic_cert_wind_r = claim_i%wind_r
         else
            ic_cert_wind_r = 1.2d0
            write(*,'(A)') ' (load_IC) the file claims certified_in_wind'// &
                 ' and states no cert_wind_r: it was written under the'//  &
                 ' fixed-radius rule, and the claim is taken for r >= 1.2'//&
                 ' R_p.'
         endif
      endif
      end subroutine adopt_certification_claim


      subroutine parse_coupling_header(line)
      ! Read the '# coupling: key=value ...' line of a restart file. Unknown
      ! keys are skipped, so a file written by a later version that carries
      ! more of them is still readable; a key this version knows but the file
      ! omits keeps its "not stated" default. The certification pair of the
      ! same line is read by parse_certification_claim, which holds it as a
      ! statement of ONE file until both halves have been read.
      character(len=*), intent(in) :: line
      character(len=len(line)) :: rest
      character(len=64) :: key, val
      logical :: got
      integer :: pos
      rest = adjustl(line)
      do
         call next_coupling_field(rest, key, val, got)
         if (.not. got) exit
         select case (trim(key))
         case ('sec_ion')
            ic_sec_ion_active   = (trim(val) .eq. 'T')
            ic_coupling_present = .true.
         case ('sec_ion_step')
            read(val,*,iostat=pos) ic_sec_ion_armed_step
         case ('valve')
            read(val,*,iostat=pos) ic_valve_eps
         case ('recon')
            ic_rec_method = trim(val)
         case ('iontrans')
            ic_ionization_transport = (trim(val) .eq. 'T')
         case ('he23strans')
            ic_he23s_transport = (trim(val) .eq. 'T')
         case ('mode')
            ic_run_mode_present = .true.
            if (trim(val) .eq. 'phys') then
               ic_run_mode = run_mode_phys
            else
               ic_run_mode = run_mode_init
            endif
         case ('t_phys')
            read(val,*,iostat=pos) ic_t_phys
            ic_t_phys_present = (pos .eq. 0) .and. (ic_t_phys .eq. ic_t_phys) &
                                .and. (abs(ic_t_phys) .le. huge(ic_t_phys))   &
                                .and. (ic_t_phys .ge. 0.0d0)
            if (.not. ic_t_phys_present) ic_t_phys = 0.0d0
         case ('fluxconst')
            read(val,*,iostat=pos) ic_base_flux_const
         end select
      enddo
      end subroutine parse_coupling_header


      logical function comment_field_is(line, name)
      ! Is this comment line's FIRST token the field 'name'? The header
      ! lines of a state file are 'name value ...' records behind a '#', so
      ! the field is the first token and nothing else.
      character(len=*), intent(in) :: line, name
      character(len=len(line)) :: t
      integer :: pos
      comment_field_is = .false.
      t = adjustl(line)
      if (len_trim(t) .eq. 0) return
      if (t(1:1) .eq. '#') t = adjustl(t(2:))
      pos = index(trim(t), ' ')
      if (pos .le. 1) then
         comment_field_is = (trim(t) .eq. trim(name))
      else
         comment_field_is = (t(1:pos-1) .eq. trim(name))
      endif
      end function comment_field_is


      logical function is_comment(line)
      ! True if the (left-adjusted) line starts with '#'
      character(len=*), intent(in) :: line
      character(len=len(line)) :: t
      t = adjustl(line)
      is_comment = (len_trim(t) .gt. 0 .and. t(1:1) .eq. '#')
      end function is_comment


      subroutine parse_labels(line, labels, nlab)
      ! Split a "# columns r[Rp] HI HII ..." line into its column labels
      ! ('#' and 'columns' tokens are dropped; labels(1) is the r column).
      character(len=*), intent(in)  :: line
      character(len=16), intent(out) :: labels(:)
      integer, intent(out) :: nlab
      integer :: pos, l, start
      character(len=len(line)) :: rest
      character(len=64) :: tok

      rest = adjustl(line)
      nlab = 0
      do
         l = len_trim(rest)
         if (l .eq. 0) exit
         pos = index(rest, ' ')
         if (pos .le. 1) then
            tok = rest(1:l); rest = ''
         else
            tok = rest(1:pos-1); rest = adjustl(rest(pos:))
         endif
         if (trim(tok) .eq. '#')        cycle
         if (trim(tok) .eq. 'columns')  cycle
         ! The caller's labels array and its vals row are the same length, so
         ! a header longer than that has no place to be stored and the read
         ! of the data row below would write past the row buffer.
         if (nlab .ge. size(labels)) then
            write(*,'(A,I0,A)') ' (load_IC) ERROR: the "# columns" header'// &
               ' carries more than ', size(labels), ' labels, which is'//    &
               ' more columns than the reader holds.'
            error stop 1
         endif
         nlab = nlab + 1
         labels(nlab) = trim(tok)
      enddo
      end subroutine parse_labels


      integer function species_column(label)
      ! f_sp column for a species label (0 = unknown/ignored, e.g. r[Rp])
      character(len=*), intent(in) :: label
      integer :: i
      select case (trim(label))
         case ('HI');    species_column = isp_HI
         case ('HII');   species_column = isp_HII
         case ('HeI');   species_column = isp_HeI
         case ('HeII');  species_column = isp_HeII
         case ('HeIII'); species_column = isp_HeIII
         case ('HeITR'); species_column = isp_HeTR
         ! molecular columns
         case ('H2');    species_column = isp_H2
         case ('H2p');   species_column = isp_H2p
         case ('H3p');   species_column = isp_H3p
         case ('HeHp');  species_column = isp_HeHp
         ! oxygen-chemistry columns
         case ('OH');    species_column = isp_OH
         case ('H2O');   species_column = isp_H2O
         case ('CO');    species_column = isp_CO
         case default
            species_column = 0
            do i = 1, n_mion
               if (trim(label) .eq. trim(mion_name(i))) then
                  species_column = mion_fsp(i)
                  return
               endif
            enddo
      end select
      end function species_column


      subroutine verify_restart_radii(r_file, fname)
      ! THE GRID BELONGS TO THE RUN, NOT TO THE STATE FILE.
      ! define_grid builds the cell centers r together with the faces r_edg,
      ! the widths dr_j and the window indices j_min and j_flux; a state file
      ! carries only the centers. A file written under a different
      ! "Grid type", "Base grid" or "Outer radius" passes the row-count
      ! guard above whenever it has the same "Grid cells", so the centers are
      ! compared here and a mismatch is refused.
      !
      ! Compared over the physical cells 1..N only. The ghost rows are
      ! boundary data, rebuilt on the first step of the restart, and the
      ! writer's ghost convention changed (docs/Update_EXHALE_stage1.pdf
      ! section 169), so files written before it carry ghosts of their own.
      !
      ! Tolerance 1e-10 relative: the current writer emits ES25.17E3
      ! reals, so a restart on the grid the state was written
      ! on reproduces every center to round-off, while any other grid moves a
      ! center by many orders of magnitude more (MEASURED 2026-09-05: the
      ! smallest real grid difference in the tree, 3.3e-4). The coarsest
      ! writer of a state file is the Wind-AE initial condition
      ! (wae_ic_writer.f90, ES17.10 = 11 significant digits), whose worst
      ! relative round-off is 5.0e-11, half of this tolerance. This reader
      ! does not interpolate; a state on another grid is mapped onto this one
      ! before it is handed back.
      real*8,  intent(in) :: r_file(1-Ng:N+Ng)
      character(len=*), intent(in) :: fname
      integer :: j, j_worst
      real*8  :: d, d_max
      d_max   = 0.0d0
      j_worst = 1
      do j = 1, N
         d = abs(r_file(j) - r(j))/max(abs(r(j)), 1.0d-30)
         ! A non-finite center (NaN or Inf read from the file) is a grid
         ! mismatch, not a match: a NaN compares false against every bound,
         ! so without this it would leave d_max at zero and pass the guard.
         if (.not. (d .le. huge(d))) d = huge(d)
         if (d .gt. d_max) then
            d_max   = d
            j_worst = j
         endif
      enddo
      if (d_max .gt. 1.0d-10) then
         write(*,'(A)') ' (load_IC) ERROR: '//trim(fname)//' holds cell'//   &
            ' centers of a different grid from the one this run built.'
         write(*,'(A,A,A,I0,A)') '   this run: "Grid type: ',                &
            trim(grid_type), '" with ', N, ' cells;'
         ! On the Mixed grid the base cell width is the value that moves
         ! the centers, and a difference of 2.5e-8 in it (the width of an
         ! input written before 2026-09-19 without the key, against the
         ! present default) exceeds the tolerance; so the width is stated
         ! at round-trip precision with where it came from.
         if (grid_type .eq. 'Mixed') then
            if (dr_base_from_key) then
               write(*,'(A,ES26.17E3,A,I0,A)') '   base grid: width',         &
                  dr_base, ' R_p x ', N_low_cells,                           &
                  ' uniform cells, from the "Base grid [dr,cells]:" key;'
            else
               write(*,'(A,ES26.17E3,A,I0,A)') '   base grid: width',         &
                  dr_base, ' R_p x ', N_low_cells,                           &
                  ' uniform cells, the default (no "Base grid" key);'
            endif
            write(*,'(A)') '   a state written before 2026-09-19 on an'//     &
               ' input without that key needs'
            write(*,'(A)') '   "Base grid [dr,cells]:'//                     &
               ' 1.9999999494757503e-4 50" (src/utils/pin_base_grid.py).'
         endif
         ! Every grid built since 2026-09-27 has its first face on the base
         ! level (define_grid); a state written before that has its centers
         ! half a cell higher at the base and differs from every present grid.
         write(*,'(A)') '   A state written before 2026-09-27 lies on a'//     &
            ' grid whose base level was a ghost center, not the'
         write(*,'(A)') '   first face; it loads only as a seed mapped by'//   &
            ' src/utils/map_state_to_grid.py --ic.'
         write(*,'(A,I0,A,ES23.16)') '   cell ', j_worst,                    &
            ': the run has r = ', r(j_worst)
         write(*,'(A,ES23.16)') '                    the file has r = ',     &
            r_file(j_worst)
         write(*,'(A,ES9.2,A)') '   worst relative difference ', d_max,      &
            ', tolerance 1.0e-10.'
         write(*,'(A)') '   The faces, widths and window indices are this'// &
            ' run''s and are not re-read, so the state cannot be marched'
         write(*,'(A)') '   on the file''s centers. Restart on the grid the'//&
            ' state was written on, or map the state onto this grid first.'
         error stop 1
      endif
      end subroutine verify_restart_radii


      subroutine capture_ghost_h_partition(has_header, labels, nlab,       &
                                           n_hi_0, n_h2_0, n_mapped,       &
                                           n_mapped_moved)
      ! n(H I)/n(H2) OF GHOST 0 AS THE FILE STATES IT, or no value with the
      ! reason. A ratio is used only from a file whose ghost row is known to
      ! be the face partition of the state it was written with:
      !  - a schema-2 file with the restart metadata block (a headerless
      !    file, or one written before the block, follows an older ghost
      !    convention, docs/Update_EXHALE_stage1.pdf section 169);
      !  - not the atomic state of a molecular seed conversion;
      !  - exactly one H I and one H2 column on the '# columns' line;
      !  - a mapped seed only if every mapping kept the ghost-0 center
      !    (the '# mapped:' lines);
      !  - both densities finite and strictly positive, each tested on its
      !    own (no arithmetic on them here).
      logical, intent(in)           :: has_header
      character(len=16), intent(in) :: labels(:)
      integer, intent(in)           :: nlab, n_mapped, n_mapped_moved
      real*8, intent(in)            :: n_hi_0, n_h2_0
      integer :: k, n_hi_columns, n_h2_columns
      ic_ghost_h_partition_found = .false.
      if (.not. has_header) then
         ic_ghost_h_partition_note = 'a headerless legacy state file'
         return
      endif
      if (.not. ic_restart_schema_present) then
         ic_ghost_h_partition_note = 'a state file without the restart'//   &
              ' metadata block'
         return
      endif
      if (molecular_seed_on()) then
         ic_ghost_h_partition_note = 'the atomic state of a molecular'//    &
              ' seed conversion'
         return
      endif
      n_hi_columns = 0
      n_h2_columns = 0
      do k = 2, nlab
         if (trim(labels(k)) .eq. 'HI') n_hi_columns = n_hi_columns + 1
         if (trim(labels(k)) .eq. 'H2') n_h2_columns = n_h2_columns + 1
      enddo
      if (n_hi_columns .ne. 1 .or. n_h2_columns .ne. 1) then
         ic_ghost_h_partition_note = 'the Ion_species file has no single'// &
              ' HI and H2 column'
         return
      endif
      if (n_mapped_moved .gt. 0) then
         ic_ghost_h_partition_note = 'a mapped seed whose ghost-0 row is'// &
              ' not the source''s (its center moved, or not stated)'
         return
      endif
      if (.not. (n_hi_0 .gt. 0.0d0)) then
         ic_ghost_h_partition_note = 'the ghost-0 n(H I) of the file is'//  &
              ' not positive'
         return
      endif
      if (.not. (n_hi_0 .le. huge(n_hi_0))) then
         ic_ghost_h_partition_note = 'the ghost-0 n(H I) of the file is'//  &
              ' not finite'
         return
      endif
      if (.not. (n_h2_0 .gt. 0.0d0)) then
         ic_ghost_h_partition_note = 'the ghost-0 n(H2) of the file is'//   &
              ' not positive'
         return
      endif
      if (.not. (n_h2_0 .le. huge(n_h2_0))) then
         ic_ghost_h_partition_note = 'the ghost-0 n(H2) of the file is'//   &
              ' not finite'
         return
      endif
      ic_ghost_n_hi = n_hi_0
      ic_ghost_n_h2 = n_h2_0
      ic_ghost_h_partition_found = .true.
      if (n_mapped .gt. 0) then
         ic_ghost_h_partition_note = 'the Ion_species ghost-0 row of a'//   &
              ' seed mapped on unchanged centers'
      else
         ic_ghost_h_partition_note = 'the Ion_species ghost-0 row'
      endif
      end subroutine capture_ghost_h_partition


      subroutine scatter_row(j, vals, col2fsp, nlab, nsp_l, r_file)
      ! Store one data record: vals(1) is the cell center the file states,
      ! kept apart from the run's own r for the comparison in
      ! verify_restart_radii; vals(k>=2) go to their mapped f_sp columns.
      integer, intent(in) :: j, nlab
      real*8,  intent(in) :: vals(:)
      integer, intent(in) :: col2fsp(:)
      real*8,  intent(inout) :: nsp_l(1-Ng:N+Ng, n_species)
      real*8,  intent(inout) :: r_file(1-Ng:N+Ng)
      integer :: k
      r_file(j) = vals(1)
      do k = 2, nlab
         if (col2fsp(k) .gt. 0) nsp_l(j,col2fsp(k)) = vals(k)
      enddo
      end subroutine scatter_row

      end module IC_load
