      module mol_rates
      ! molecular (H2 / H2+ / H3+ / HeH+) reaction-rate coefficients, on
      ! the reaction list of Koskinen et al. (2022), ApJ 929:52, Table 1
      ! (page 19; verified against the PDF in references/).  All rates in
      ! cgs (cm^3 s^-1; the three-body rates R13/R15 are returned as
      ! two-body equivalents, the cm^6 s^-1 coefficient times the third-body
      ! density, as in the table's "n" factor).
      ! T = heavy-particle temperature [K]; Te = electron temperature [K]
      ! (EXHALE uses a common T).
      !
      ! R1-R11, R13, R14, R16, R18 and R23 are the Table-1 expressions
      ! as printed.  The entries that are NOT, each argued at its own
      ! function:
      !   R12  the thermal dissociation of H2, built by detailed balance
      !        from R15 instead of from the Table-1 fit, because the two
      !        Table-1 entries are the same channel in opposite directions
      !        and their source measurements do not overlap in temperature;
      !   R15  the Cohen & Westberg (1983) recommended coefficient with the
      !        third bodies resolved, in place of the Ham et al. (1970)
      !        room-temperature value Table 1 prints;
      !   R17  the measured two-body total of Boehringer & Arnold (1986)
      !        less the radiative branch R23, taken as the rate of H2(v = 0)
      !        and weighted by the v = 0 fraction, plus the reaction of
      !        thermally populated H2(v = 1) (De Fazio et al. 2019), in
      !        place of the Table-1 Arrhenius estimate;
      !   R19  the thermal rate of Esposito, Coppola & De Fazio (2015) in
      !        place of the room-temperature constant Table 1 prints;
      !   R20  not carried: its cited source bounds the channel far below
      !        the Table-1 value (the retired-R20 block below);
      !   R21, R22  not in this module: the He <-> H charge-exchange pair
      !        is charge_exchange::he_h_cx_rates, applied in every system
      !        that carries He.
      ! One reaction is not in Table 1 at all: H2+ + He -> HeH+ + H (Black
      ! 1978; rk_H2p_He_HeHp), the HeH+ source Table 1 omits.
      !
      ! Photo-rates P1-P5 (H, He, H2 photoionization; H2 dissociative and
      ! double photoionization) are "SC" in the paper -- computed from cross
      ! sections x stellar flux x column densities.  In EXHALE they are the
      ! photoionization rates util_ion_eq builds from the cross sections of
      ! cross_sec.f90 (P_H2, P_H2_di, P_H2_dd; the double-ionization part
      ! is zero unless a model for it is selected); they are NOT part of
      ! this module.
      !
      ! THIRD BODY M (R12, R13, R15).  Koskinen et al. (2022) write the
      ! three-body rates as a two-body coefficient times "n" and do not say
      ! which particles that n counts; their models are H2/H-dominated
      ! Jovian and Neptunian envelopes, where M is H2 and H.
      !
      ! THE COLLIDERS OF R12/R15 ARE RESOLVED, and the two reactions take
      ! the H2-EQUIVALENT third-body density of
      ! h2_association_collider_density below, not the total heavy-particle
      ! density.  Cohen & Westberg (1983), J. Phys. Chem. Ref. Data 12, 531,
      ! p. 559, recommend a separate coefficient for each third body on
      ! their own data sheets (READ): k1(H2) = 2.8e-31 T^-0.6 over
      ! 50-5000 K, k1(H) = 8.8e-33 temperature independent over 50-5000 K,
      ! k1(Ar) = 1.9e-30 T^-1 over 77-5000 K, all cm^6 molecule^-2 s^-1.  At
      ! 1000 K atomic hydrogen is 2.0 times as efficient a third body as H2
      ! and a monatomic inert gas 0.43 times as efficient, so one
      ! coefficient applied to the total density overstates the monatomic
      ! colliders by about a factor 2 and understates the atomic-hydrogen
      ! one by about the same factor.
      !
      ! R13 is NOT collider-resolved: its source (Miller et al. 1968) is a
      ! single coefficient and no evaluation in hand splits it by third
      ! body, so it keeps the total density.
      !
      ! Helium has no coefficient of its own anywhere in hand.  The only
      ! published helium third-body calculation, Paolini, Ohlinger & Forrey
      ! (2011), Phys. Rev. A 83, 042713, resolves the product states but
      ! tabulates no rate: its total is shown in figures over 0-350 K only
      ! (READ, their Figs. 6 and 7), which neither reaches this layer's
      ! 200-1600 K nor gives a temperature dependence.  Helium is therefore
      ! given Cohen & Westberg's argon coefficient, the nearest tabulated
      ! monatomic inert third body of the same evaluation.  That is an
      ! ARGON-BASED ESTIMATE FOR HELIUM and not a bound on the helium
      ! efficiency; its range (77-5000 K), its stated uncertainty (+/-0.3 in
      ! log) and the reason the two atoms are not ordered by mass and
      ! polarizability are at the coefficient.  The substitution is stated
      ! there and is not a fit.
      !
      ! HE-DOMINATED LIMIT.  Two further limits of this network are noted
      ! rather than patched here, because both would replace a
      ! Koskinen Table-1 entry with a rate from another compilation:
      !   * HeH+ formation.  REPAIRED 2026-09-15, and the
      !     paragraph is kept because the repair is the point.  Table 1
      !     forms HeH+ only through R20, He+ + H2 -> HeH+ + H at 4.2e-13,
      !     citing Schauer et al. (1989) -- a measurement that neither made
      !     that channel nor supports that number (see the retired-R20 block
      !     below).  R20 is therefore GONE from this module, and the HeH+
      !     source the network now carries is the one Table 1 omitted,
      !     H2+ + He -> HeH+ + H, from the primary source (Black 1978;
      !     rk_H2p_He_HeHp).  It needs no He+ and is therefore the route
      !     that grows with the helium fraction.  The ~10% associative
      !     branch of He(2^3S) + H / + H2 (Garcia Munoz 2025, Appendix) is
      !     the other HeH+ source and the molecular system carries it
      !     (row 7 of mol_heh_rows).
      !   * HeH+ destruction. Against the Garcia Munoz (2025) Table A.6
      !     values, R16 is 3.4-8.6x smaller and R18 1.2x larger.  Both
      !     compilations are published and the differences are of order
      !     unity to ten; neither entry is overruled.  R19 now agrees with
      !     that table within 3% at 500-5000 K and is 18% below it at
      !     10000 K, where the table's 2.33e-9 exceeds the Langevin value
      !     (rk_R19_HeHp_H).
      !   * He+ + H2: R17 is the v = 0 fraction of H2 times the measured
      !     Boehringer & Arnold (1986) two-body total less the R23
      !     radiative branch, plus the H2(v = 1) term of De Fazio et al.
      !     (2019) at a thermal v = 1 population; the Koskinen Table-1
      !     Arrhenius estimate is not used. See R17 below.
      !
      ! NOTE (Koskinen 2022 baseline): neutral H2 photodissociation through
      ! the Lyman-Werner bands is NOT part of their Table 1; their
      ! sensitivity test with a Backx et al. (1976) cross section and
      ! dissociation probability 0.125 changed Mdot by <= 1.4x.  EXHALE adds
      ! it separately and opt-in, in
      ! src/modules/lower_atmosphere/lyman_werner.f90 (the dissociation
      ! cross section of the line-by-line self-shielding table
      ! h2_self_shielding_table.f90; key "Stellar LW flux"), so it is
      ! deliberately absent here.

      ! Physical constants and the hydrogen-atom mass, from the one place
      ! that owns them.  Nothing else of global_parameters is in scope here,
      ! so the local names of this module are checked against these six and
      ! against the module's own declarations only.
      use global_parameters, only: kb_erg, kb_eV, hp_erg, c_light, mu, pi
      ! The internal partition function of H2 and the level ladder behind it
      ! live with the caloric equation of state, which is the other consumer
      ! of the same Boltzmann sum.  See the H2 THERMOCHEMISTRY block below.
      use caloric_eos, only: h2_partition_function
      ! The vibrational heat fraction is built from the same H2 level ladder
      ! as the equilibrium constant, and its all-level radiative rate is
      ! reduced from the line list by an initializer this module's own
      ! serial prologue calls.  Nothing else of that module is used here.
      use h2_vibrational_relaxation, only: h2_vibrational_relaxation_init
      ! The collider density is written once and instantiated on real*8 and
      ! on dual densities (h2_association_collider_density below).
      use dual_number_arithmetic

      implicit none
      private
      public :: rk_R1_Hp_rec,   rk_R2_Hep_rec,                           &
                rk_R5_H2p_dr,   rk_R6_H3p_dr_H2,                         &
                rk_R7_H3p_dr_3H, rk_R8_H2p_H2,  rk_R9_H2p_H,             &
                rk_R10_Hp_H2v4, rk_R11_H3p_H,   rk_R12_H2_thdis,         &
                rk_R13_Hp_H2_M, rk_R14_H2_edis, rk_R15_3body_H2,         &
                rk_R16_HeHp_dr, rk_R17_Hep_H2_diss, rk_R18_HeHp_H2,      &
                rk_R19_HeHp_H,  rk_H2p_He_HeHp,    rk_R23_H2_Hep_cx
      ! The photon R23 emits, read by the reaction-heat ledger so that a
      ! radiative channel does not deposit its own photon as heat.
      public :: rct_photon_energy_eV
      ! H2 thermochemistry: the three-body recombination coefficient that R15
      ! and R12 share, the H + H <-> H2 equilibrium constant that turns one
      ! into the other, and the table builder.  The internal partition
      ! function the equilibrium constant is built from is not owned here:
      ! it is h2_partition_function of caloric_eos, the one Boltzmann sum
      ! over the one H2 level ladder.  See the H2 THERMOCHEMISTRY block
      ! below.
      public :: k3b_H_H_to_H2, keq_H_H_to_H2, h2_thermochemistry_ready,                             &
                h2_thermochemistry_init, h2_dissociation_energy_eV
      ! The third-body efficiencies of H + H + M -> H2 + M, and the
      ! H2-equivalent collider density they build (see THIRD BODY M above).
      public :: k3b_H_H_to_H2_atomic_H, k3b_H_H_to_H2_monatomic,         &
                h2_association_collider_density

      ! H2 THERMOCHEMISTRY
      !
      ! The H2 equilibrium constant uses caloric_eos::h2_partition_function:
      ! the Boltzmann sum over the observed bound rovibrational
      ! ladder of H2 X^1 Sigma_g^+, 302 levels to 36118 cm^-1, of Roueff et
      ! al. (2019), A&A 630, A58, table 2.  It is the same sum whose first
      ! moment is the rovibrational internal energy the caloric equation of
      ! state carries, and its zero is the v = 0, J = 0 level, which is the
      ! level D0 below is measured from and the level the H2 entry of the
      ! formation reservoir uses.  One potential therefore generates the
      ! chemistry and the energy equation, and the reverse rate R12, the
      ! recombination R15 and the reaction enthalpy cannot disagree about how
      ! much energy a bound H2 molecule holds.
      !
      ! THE NUCLEAR SPIN CONVENTION MATCHES ON BOTH SIDES.  The ladder's
      ! weights are g_I (2J+1) with g_I = 3 for odd J and 1 for even J, so
      ! the molecular sum counts nuclear spin; the free H atom is given
      ! 2 (electronic doublet) x 2 (nuclear spin I = 1/2) = 4 in K_eq below,
      ! which is the matching count, and the spin factors cancel out of the
      ! equilibrium.
      !
      ! THE DISSOCIATION ENERGY FROM v = 0, J = 0, in cm^-1.  It is the one
      ! bond energy of this code.
      !
      ! D0 IS CHECKED AGAINST THE THERMOCHEMISTRY OF THE SAME REACTION.
      ! 36118.11 cm^-1 = 432.05 kJ/mol; adding the 298.15 K enthalpy
      ! functions of two H atoms (2 x 5/2 RT) and removing that of H2
      ! (7/2 RT) gives dH(298.15 K) = 435.8 kJ/mol, against the 436 kJ/mol
      ! tabulated on the H2 (+M) <-> H + H (+M) data sheet of Baulch et al.
      ! (1992) J. Phys. Chem. Ref. Data 21, 411, p. 550.  It also agrees with
      ! the top of the Roueff ladder, whose highest bound level stands at
      ! 51965.8 K = 36118.04 cm^-1: the ladder and D0 share their zero AND
      ! their limit, to 0.07 cm^-1.
      real*8, parameter :: D0_H2_cm    = 36118.11d0   ! D0(v=0,J=0)

      ! Tabulation of ln K_eq on a log-spaced temperature grid.  The level
      ! sum costs 302 exponentials, far too many to evaluate at every cell
      ! inside the Newton solve of the molecular system (~1e9 over a run), so
      ! it is evaluated once here and interpolated linearly in
      ! (ln T, ln K_eq).
      !
      ! GRID.  100-20000 K, 2001 points, i.e. 2.65e-3 in ln T.  ln K_eq is
      ! dominated by D0 hc / kT, whose curvature in ln T is D0 hc / kT and
      ! largest at the cold end; the linear-interpolation error is therefore
      ! bounded by (1/8) (D0 hc/kT) (dlnT)^2 = 4.6e-4 in ln K_eq at 100 K,
      ! i.e. 0.046 % in K_eq, and falls as 1/T from there.  Measured against
      ! the direct sum at the midpoint of every interval, the largest error
      ! is 4.55e-4 (0.046 %) in the first interval and 1.42e-6 (1.4e-4 %) in
      ! the last.
      !
      ! ENDS.  T is clamped into [100, 20000] K before the lookup.  Below
      ! 100 K the clamp overestimates K_eq's fall and so overestimates the
      ! dissociation rate, but K_eq(100 K) = 1.2e202 cm^3 already makes that
      ! rate 1e-234 cm^3 s^-1 -- and 100 K is also as cold as K_eq may be
      ! evaluated at all before exp(D0 hc/kT) overflows double precision.
      ! Above 20000 K the clamp underestimates the dissociation rate, at a
      ! temperature where it is already ~1e-10 cm^3 s^-1 times the total
      ! density and H2 cannot survive a single time step either way.
      !
      ! The table is written once, by h2_thermochemistry_init, and only read
      ! afterwards, so it is NOT threadprivate: every thread of the parallel
      ! cell sweep shares one copy.  EXHALE_main calls the initializer before
      ! any parallel region opens, exactly as it does for the infrared band
      ! tables; the guard inside keq_H_H_to_H2 is a safety net for any other
      ! entry point and never fires in the cell sweep.
      ! ---- the He+ + H2 two-body-only domain guard (see R17) ----------
      ! The ratio above which the omitted three-body channel stops being a
      ! rounding error: k3 n / k2 = 0.1 is a ten percent rate error, which
      ! is the size of the two-body measurement's own scatter.
      real*8,  parameter :: three_body_warn_ratio = 0.1d0
      logical, save :: hep_h2_warned        = .false.
      integer, parameter :: n_keq    = 2001
      real*8,  parameter :: T_keq_lo = 1.0d2
      real*8,  parameter :: T_keq_hi = 2.0d4
      real*8,  save      :: keq_lnT(n_keq), keq_lnK(n_keq)
      logical, save      :: keq_table_ready = .false.

      ! ONE SOURCE TEXT, TWO ARITHMETICS: the H2-equivalent collider density
      ! on real*8 densities and on dual densities (value and first
      ! derivatives, for the carrier Jacobian).
      interface h2_association_collider_density
         module procedure h2_association_collider_density_real,           &
                          h2_association_collider_density_dual
      end interface

      contains

      logical function h2_thermochemistry_ready()
      ! Whether h2_thermochemistry_init has been called; the ionization
      ! sweep's serial prologue calls the initializer when it has not, so
      ! that no parallel region ever builds the table.
      h2_thermochemistry_ready = keq_table_ready
      end function h2_thermochemistry_ready


      ! D0(H2) in eV.  The bond energy has ONE definition in this code, the
      ! spectroscopic D0_H2_cm above; anything that needs it as an energy
      ! reads it through here rather than writing 4.478 of its own.
      double precision function h2_dissociation_energy_eV() result(e)
      e = D0_H2_cm*1.239841984d-4
      end function

      ! R1-R4 are the atomic H/He reactions of Table 1.  They are also the
      ! set the input key "Atomic rate set: Koskinen2022" puts in front of
      ! EXHALE's own atomic rates.  R1 and R2 are defined here and Cool_coeff
      ! calls them in that mode, so the published coefficients have one
      ! definition whether the run is molecular or atomic.  They are
      ! elemental for that caller, whose accessors are elemental themselves.
      !
      ! R3 (H + e -> H+ + 2e) and R4 (He + e -> He+ + 2e) are the Voronov
      ! (1997) fits with Voronov's own Table I rows (13.6 eV, 2.91e-8,
      ! 0.232, 0.39 and 24.6 eV, 1.75e-8, 0.180, 0.35), which are the
      ! collisional ionization rates the code evaluates in every mode.  Their
      ! one definition is Cool_coeff's voronov_ci with those rows
      ! (ci_HI_new, ci_HeI_new), which ci_rate_HI and ci_rate_HeI return in
      ! the Koskinen2022 mode as well.

      ! R1: H+ + e -> H + hv                    (Storey & Hummer 1995)
      elemental double precision function rk_R1_Hp_rec(Te) result(k)
      real*8, intent(in) :: Te
      k = 4.0d-12*(300.0d0/Te)**0.64d0
      end function

      ! R2: He+ + e -> He + hv                  (Storey & Hummer 1995)
      elemental double precision function rk_R2_Hep_rec(Te) result(k)
      real*8, intent(in) :: Te
      k = 4.6d-12*(300.0d0/Te)**0.64d0
      end function

      ! R5: H2+ + e -> H + H                    (Auerbach et al. 1977)
      double precision function rk_R5_H2p_dr(Te) result(k)
      real*8, intent(in) :: Te
      k = 2.3d-8*(300.0d0/Te)**0.4d0
      end function

      ! R6 and R7: the two product channels of H3+ dissociative
      ! recombination, H3+ + e -> H2 + H and H3+ + e -> H + H + H.
      !
      ! HOW THE TWO CONSTANTS ARE BUILT, since neither is printed anywhere
      ! as it stands here.  Larsson, McCall & Orel (2008), Chem. Phys.
      ! Lett. 462, 145, give one total and one branching, both on p. 149:
      ! the thermal rate constant alpha(300 K) = (7.2 +- 1.1)e-8 cm^3 s^-1
      ! of the Kokoouline and Greene calculation, "in good agreement with
      ! the new storage ring results", and the three-body branching ratio
      ! 0.70 +- 0.07, "in very good agreement with the CRYRING storage ring
      ! results".  The two constants below are that total split by that
      ! branching: 7.2e-8 * 0.30 = 2.16e-8 into H2 + H, 7.2e-8 * 0.70 =
      ! 5.04e-8 into three atoms.
      !
      ! THE EXPONENT IS NOT LARSSON'S.  0.65 is the temperature index of
      ! the earlier storage-ring fits of Sundstrom et al. (1994) and Datz
      ! et al. (1995) as Yelle (2004) Table 1 prints them (his R16a, R16b).
      ! Larsson quotes a single 300 K number and no fitted temperature
      ! dependence, so the shape is inherited and only the 300 K value and
      ! the branching are his.  Above about 1000 K the (300/T)^0.65
      ! extrapolation is doing the work, and nothing in either source
      ! measures it there.
      !
      ! WHY NOT THE OLDER PAIR.  Yelle's 2.9e-8 and 8.6e-8, total 1.15e-7,
      ! are 1.60x this total at every temperature, and the excess is
      ! accounted for in the source: Larsson's p. 149 states that "the
      ! early results obtained at CRYRING [23,24] and ASTRID [27], which
      ! gave results just above or at 1e-7 cm^3 s^-1, were slightly too
      ! high because of rotational excitations", and his Ref. 24 is
      ! Sundstrom et al.  The rotationally cold storage-ring measurements
      ! and the calculation that reproduces them supersede that pair, so
      ! the later value is carried.
      double precision function rk_R6_H3p_dr_H2(Te) result(k)
      real*8, intent(in) :: Te
      k = 2.16d-8*(300.0d0/Te)**0.65d0
      end function

      double precision function rk_R7_H3p_dr_3H(Te) result(k)
      real*8, intent(in) :: Te
      k = 5.04d-8*(300.0d0/Te)**0.65d0
      end function

      ! R8: H2+ + H2 -> H3+ + H                 (Theard & Huntress 1974)
      double precision function rk_R8_H2p_H2() result(k)
      k = 2.0d-9
      end function

      ! R9: H2+ + H -> H+ + H2                  (Karpas et al. 1979)
      double precision function rk_R9_H2p_H() result(k)
      k = 6.4d-10
      end function

      ! R10: H+ + H2(v>=4) -> H2+ + H           (Yelle 2004)
      double precision function rk_R10_Hp_H2v4(T) result(k)
      real*8, intent(in) :: T
      k = 1.0d-9*exp(-21900.0d0/T)
      end function

      ! R11: H3+ + H -> H2+ + H2                (Harada et al. 2010)
      double precision function rk_R11_H3p_H(T) result(k)
      real*8, intent(in) :: T
      k = 2.1d-9*exp(-20000.0d0/T)
      end function

      ! R12: H2 + M -> H + H + M   (detailed balance of R15; see below)
      ! Two-body-equivalent: multiply by the H2-EQUIVALENT third-body
      ! density h2_association_collider_density(T, n_H2, n_HI, n_He) (see
      ! the THIRD BODY M note in the module header).
      !
      ! WHAT THIS RATE IS.  Not an independent fit.  R12 and R15 are the same
      ! channel run in opposite directions, so detailed balance genuinely
      ! applies to the pair:
      !     k_diss(T) = k_rec(T) / K_eq(T),   K_eq(T) = n_H2 / n_H^2  [cm^3]
      ! with k_rec = k3b_H_H_to_H2 (cm^6 s^-1, the coefficient of R15 WITHOUT
      ! its third-body density factor) and K_eq = keq_H_H_to_H2.  cm^6 s^-1
      ! divided by cm^3 leaves the cm^3 s^-1 this function returns.
      !
      ! (2) WHY DETAILED BALANCE RATHER THAN THE PUBLISHED DISSOCIATION FIT.
      ! The primary measurement behind the Table-1 dissociation fit was
      ! itself interpreted through detailed balance.  Breshears & Bird (1973)
      ! analyze their shock-tube data with the rate law
      !     -d(A2)/dt = k_d (M) [ (A2) - (A)^2 / K_eq ]
      ! (their Eq. 2) under the relation k_d / k_r = K_eq (their Eq. 3),
      ! introduced with the words "is assumed".  Deriving one direction of
      ! this channel from the other through K_eq is therefore not an
      ! assumption added here; it is the relation the measured coefficient
      ! already carries.
      !
      ! What that leaves is which direction to anchor on, and the Koskinen
      ! Table-1 pair does not overlap in temperature:
      !   * recombination -- Ham, Trainor & Kaufman (1970) J. Chem. Phys. 53,
      !     4395: (8.3 +/- 0.4)e-33 cm^6 s^-1 at 298 K following T^-0.6,
      !     measured over 77-300 K;
      !   * dissociation -- Baulch et al. (1992) J. Phys. Chem. Ref. Data 21,
      !     411, Table 2 and the data sheet on p. 550: 1.5e-9 exp(-48350/T)
      !     cm^3 s^-1 recommended over 2500-8000 K.
      ! The molecular layer modelled here sits at ~1000-2000 K, BETWEEN the
      ! two ranges, and nothing makes the pair thermodynamically consistent
      ! where neither was measured: taken at face value they imply K_eq
      ! values differing from the thermochemical one by up to a factor 10 at
      ! 1000 K.
      !
      ! The recombination is the direction anchored on, because a
      ! recombination coefficient exists whose published range covers the
      ! layer while no dissociation fit does.  R15 therefore carries Cohen &
      ! Westberg's (1983) recommended k1(H2) = 2.8e-31 T^-0.6 over
      ! 50-5000 K rather than Ham's 77-300 K measurement, which it
      ! reproduces in shape and exceeds by 14 % in amplitude (see R15 for the
      ! full argument), and R12 is its thermodynamic reverse.  Reversing the
      ! recombination is also what both reference networks in the workspace
      ! do with the near-identical Baulch p. 495 coefficient (VULCAN reaction
      ! 531, Photochem zahnle_earth "H + H (+ M) <=> H2 (+ M)", both
      ! 2.70e-31 T^-0.6).
      !
      ! WHICH VIBRATIONAL STATE THE COEFFICIENTS REFER TO is answered by the
      ! source rather than inferred.  Breshears & Bird read their initial
      ! rate off the minimum of the postshock density-gradient "dip", i.e.
      ! "the rate corresponding to conditions of vibrational equilibrium in
      ! the thermal sense but with negligible extent of dissociation".  So
      ! the dissociation coefficient is a vibrationally equilibrated rate,
      ! which is the state K_eq assumes on both sides; and at Ham's 77-300 K
      ! H2 is in v = 0 in any case.  The same paper bounds where its rate law
      ! applies: the "observation of induction periods for diatomic
      ! dissociation clearly indicates that the assumptions implicit in Eqs.
      ! (2)-(4) are not valid during the very early course of the reaction;
      ! nevertheless, they may be applicable during the 'steady state' which
      ! follows the induction period."  A hydrodynamic model that resolves
      ! nothing faster than a vibrational relaxation time is in that steady
      ! state throughout.
      !
      ! (1) THE THIRD BODY IS H2.  The anchored coefficient is Cohen &
      ! Westberg's k1(H2), labelled M = H2 on their data sheet and separate
      ! from their k1(H); the studies behind it are H2-as-third-body flow
      ! tubes, Ham et al.'s among them.  Every fit compared against here is
      ! the M = H2 one too: Baulch's "H2 + H2 -> 2H + H2" row, not the
      ! "H2 + Ar" row printed next to it, and Breshears & Bird's k_d^H2.
      ! (Breshears & Bird did not shock pure H2: they measured 5, 10 and
      ! 20 % H2 in Ar and in Xe and extracted k(M = H2) through the linear
      ! composition rule k_d = sum_M X_M k_d^M of their Eq. 4, whose validity
      ! is one of the things their precision was meant to test.)  What is
      ! derived here is therefore k(M = H2), and what the caller multiplies
      ! it by is the H2-EQUIVALENT collider density of
      ! h2_association_collider_density, in which atomic hydrogen counts
      ! k1(H)/k1(H2) and helium k1(Ar)/k1(H2) (see the THIRD BODY M note in
      ! the module header).  Dividing one k1(M) by K_eq and multiplying the
      ! same k1(M) by the density leaves the ratio of the two directions
      ! equal to K_eq for every collider separately, so the pair stays an
      ! exact detailed balance whatever the mixture is.
      !
      ! (3) VERIFICATION.  Measured with this implementation:
      !   k_diss(detailed balance) / k_diss(Baulch 1992 fit) =
      !     0.90 at 8000 K, 1.07 at 5000 K, 0.92 at 3000 K, 0.79 at 2500 K,
      !     0.59 at 2000 K, 0.35 at 1500 K, 0.11 at 1000 K.
      !   The agreement INSIDE Baulch's stated 2500-8000 K range, and the
      !   departure only below it, is the evidence that the construction is
      !   right: where the fit was measured the two agree, where it is an
      !   extrapolation they part company.  Against the PRIMARY measurement
      !   rather than the evaluation -- Breshears & Bird's own M = H2
      !   coefficient 5.48e-9 exp(-52989/T), their abstract's 3.30e15
      !   exp(-105300/RT) cc/mole/s converted -- the same ratio is 1.04 at
      !   3500 K, the bottom of their measured 3500-8000 K range, 0.92 at
      !   4000 K, 0.74 at 5000 K and 0.44 at 8000 K.  Evaluation and
      !   measurement are not the same curve: BB73 divided by Baulch is 0.035
      !   at 1000 K, 0.36 at 2000 K, 0.78 at 3000 K, 1.15-1.45 over
      !   4000-5000 K and 2.05 at 8000 K, matching in the middle and parting
      !   at both ends as a synthesis of several data sets does.
      ! K_eq itself has three independent confirmations:
      !   * the chemical-equilibrium H2 fit this code already carries,
      !     q_h2_equilibrium (lower_column.f90, Koskinen et al. 2022 Eq. 11
      !     quoting Visscher et al. 2006), evaluated in its DILUTE limit
      !     where n_H2 << n_H and q -> 0.831856 / 10^u, with the He/H = 0.0793
      !     the fit is for turning its mixture mixing ratio into n_H2/n_H^2:
      !     that K_eq divided by this one is 0.958 at 2000 K, 0.983 at
      !     2500 K, 1.024 at 3000 K.
      !   * the NIST-JANAF Shomate enthalpies and entropies of H and H2 that
      !     oxygen_rates.f90 already carries: K_eq from dG(T) divided by this
      !     one is 0.9997 at 600 K, 0.9998 at 1000 K, 1.0000 at 2000 K,
      !     1.0001 at 3000 K, 1.0008 at 5000 K.  Two independent routes to
      !     the free energy of H2 -- an observed level ladder summed here, a
      !     calorimetric evaluation there -- agree to better than 0.1 %
      !     wherever the Shomate table is valid.  This check rules out a
      !     model level ladder: one deviates
      !     the same way, 1.010 at 600 K rising to 1.101 at 5000 K, which is
      !     the ratio of the two partition functions and nothing else.  An
      !     assertion holds this agreement.
      !   * Cohen & Westberg (1983) recommend BOTH directions on the same
      !     data sheet, so their ratio k1(H2)/k-1(H2) is an equilibrium
      !     constant from an evaluation that used none of the above:
      !     1.958e-25 T^0.1 exp(52530/T) cm^3 over 600-5000 K, which divided
      !     by this K_eq is 1.009 at 600 K, 0.949 at 1000 K, 1.026 at
      !     2000 K, 1.059 at 3000 K and 1.007 at 5000 K.  (It is also the
      !     reason the k_diss above is not simply k-1(H2): the two agree to
      !     those same 12 %, and taking K_eq from the physics instead of from
      !     a two-parameter fit is what keeps R12 and R15 exactly reversible
      !     inside the solver.)
      !
      ! (4) A COMPARISON AGAINST ANOTHER NETWORK IS MEANINGLESS UNLESS THE
      ! THIRD BODY MATCHES.  Breshears & Bird measured all three colliders in
      ! one experiment with one analysis, so their DISSOCIATION coefficients
      ! are the clean statement of how much the third body matters:
      !     M = Ar  1.55e-10 exp(-44736/T)
      !     M = H2  5.48e-9  exp(-52989/T)
      !     M = H   3.52e-9  exp(-43881/T)   [cm^3 s^-1]
      ! Inside their measured 3500-8000 K range k(M = H)/k(M = H2) is 8.7 at
      ! 3500 K and 4.0 at 5000 K, and Cohen & Westberg's independent
      ! RECOMBINATION pair -- k1(H) = 8.8e-33, temperature-independent over
      ! 50-5000 K, against k1(H2) = 2.8e-31 T^-0.6 -- gives 4.2 and 5.2 at
      ! the same two temperatures.  Detailed balance forces the two ratios to
      ! be equal, and where both sources are inside their ranges they are.
      ! They are NOT equal where the sources are extrapolated: at 1000 K the
      ! Breshears ratio reaches 5.8e3 (its two colliders have activation
      ! temperatures 52989 and 43881 K, so the ratio runs away below the
      ! measured range) while Cohen & Westberg give 2.0.  Take 2 to 5 as the
      ! collider spread where H2 exists, and read the 5.8e3 as what
      ! extrapolating an Arrhenius fit costs.  Note also that C&W's M = H
      ! recommendation is itself uncertain by +/-0.5 in log throughout.
      ! A second axis has to match as well: rates quoted as the n -> 0
      ! collisional-dissociation limit, with H2 held in v = 0 (Glover &
      ! Jappsen 2007, ApJ 666, 1, R9 and R10), are ~4e9 below this rate at
      ! 1000 K for the SAME third body, because this one is the vibrationally
      ! equilibrated regime of item (2).
      !
      ! (5) SOURCES, all read from the published papers in references/:
      !   Ham, D. O., Trainor, D. W. & Kaufman, F. 1970, J. Chem. Phys. 53,
      !     4395 (Ham_1970JCP.pdf)
      !   Baulch, D. L. et al. 1992, J. Phys. Chem. Ref. Data 21, 411,
      !     p. 550 and p. 495 (Baulch_1992JPCRD.pdf)
      !   Breshears, W. D. & Bird, P. F. 1973, 14th Symposium (International)
      !     on Combustion, 211 (Breshears_1973.pdf) -- the shock-tube
      !     measurement behind the Baulch dissociation recommendation
      !   Cohen, N. & Westberg, K. R. 1983, J. Phys. Chem. Ref. Data 12, 531,
      !     p. 559 (Cohen_1983JPCRD_12_531.pdf) -- the recombination
      !     coefficient R15 carries, and both directions of the pair
      double precision function rk_R12_H2_thdis(T) result(k)
      real*8, intent(in) :: T
      k = k3b_H_H_to_H2(T)/keq_H_H_to_H2(T)
      end function

      ! R13: H+ + H2 + M -> H3+ + M             (Miller et al. 1968)
      ! Returns the 2-body-equivalent rate: 3.2e-29 * n  [cm^3 s^-1], with n
      ! the third-body density (see the THIRD BODY M note in the header).
      double precision function rk_R13_Hp_H2_M(n) result(k)
      real*8, intent(in) :: n
      k = 3.2d-29*n
      end function

      ! R14: H2 + e -> H + H + e                (Stibbe & Tennyson 1999)
      double precision function rk_R14_H2_edis(Te) result(k)
      real*8, intent(in) :: Te
      k = 1.33d-6*(300.0d0/Te)**0.91d0*exp(-55800.0d0/Te)
      end function

      ! Three-body recombination coefficient of H + H + H2 -> H2 + H2
      ! [cm^6 s^-1], Cohen & Westberg (1983) J. Phys. Chem. Ref. Data 12,
      ! 531, p. 559, recommended k1(H2) over 50-5000 K.  Defined here once
      ! because BOTH directions of this channel read it: R15 multiplies it by
      ! the third-body density, R12 divides it by the equilibrium constant.
      ! Provenance and validity are on R15 below; the reason R12 is built
      ! from it is on R12 above.
      double precision function k3b_H_H_to_H2(T) result(k)
      real*8, intent(in) :: T
      k = 2.8d-31*T**(-0.6d0)
      end function

      ! Three-body recombination coefficient of H + H + H -> H2 + H
      ! [cm^6 s^-1], Cohen & Westberg (1983) J. Phys. Chem. Ref. Data 12,
      ! 531, p. 559, recommended k1(H) over 50-5000 K: 8.8e-33, temperature
      ! independent, k(298) = 8.8e-33 (READ from their recommended-rate
      ! sheet, the same sheet k1(H2) is printed on).  Their stated
      ! uncertainty is +/-0.5 in log k1(H) throughout the range, five times
      ! the +/-0.2 to +/-0.4 of k1(H2).
      !
      ! Atomic hydrogen is 2.0 times as efficient as H2 at 1000 K and 1.5
      ! times at 200 K on these two recommendations; this is the same
      ! evaluation and the same experiments for both, so the ratio is what
      ! the source itself supports and is not built from two sources.
      double precision function k3b_H_H_to_H2_atomic_H() result(k)
      k = 8.8d-33
      end function

      ! Three-body recombination coefficient of H + H + M -> H2 + M for a
      ! MONATOMIC INERT third body [cm^6 s^-1], Cohen & Westberg (1983),
      ! p. 559, recommended k1(Ar) over 77-5000 K: 1.9e-30 T^-1,
      ! k(298) = 6.4e-33, uncertainty +/-0.3 in log throughout (READ, the
      ! argon data sheet, printed there in cm^6 molecule^-2 s^-1).
      !
      ! WHAT IT IS USED FOR HERE: AN ARGON-BASED ESTIMATE FOR HELIUM.
      ! Helium is the dominant third body of a helium-rich base and no
      ! evaluation in hand gives a helium coefficient: the only published
      ! helium calculation, Paolini, Ohlinger & Forrey (2011), Phys. Rev.
      ! A 83, 042713, plots its total over 0-350 K and tabulates nothing
      ! (READ).  Argon is the nearest tabulated monatomic inert third body
      ! of the same evaluation, and its coefficient is used for helium.
      !
      ! IT IS AN ESTIMATE AND NOT A BOUND.  Mass and polarizability order
      ! the two atoms, but they do not order thermally averaged quantum
      ! three-body recombination rates over 77-5000 K: Paolini et al. treat
      ! He and Ar with different interaction potentials and different
      ! resonance and continuum contributions, discuss the sensitivity to
      ! the potential energy surface, distinguish equilibrium from
      ! steady-state populations of the intermediate complex, and find an
      ! additional exchange contribution that matters for Ar at low
      ! temperature and not for He (READ).  No claim k1(He) <= k1(Ar) is
      ! made here.
      !
      ! RANGE AND UNCERTAINTY OF THE NUMBER ITSELF: 77-5000 K, +/-0.3 in
      ! log k1(Ar) throughout, which is Cohen & Westberg's own statement for
      ! argon and is the only uncertainty this coefficient carries; the
      ! distance from argon to helium is not inside it.  Against the H2
      ! coefficient this is 0.43 at 1000 K and 0.86 at 200 K, i.e. it
      ! removes the factor ~2 by which applying k1(H2) to helium overstated
      ! the monatomic colliders.
      !
      ! THE SAME CHOICE IS MADE IN BOTH DIRECTIONS.  R15 and R12 multiply
      ! one collider sum built from this coefficient
      ! (h2_association_collider_density), so whatever the helium estimate
      ! is, the pair stays an exact detailed balance collider by collider
      ! and the estimate cannot displace the equilibrium constant.
      !
      ! IT IS NOT CLAMPED to its stated 77-5000 K range, and neither is
      ! k1(H2), because the grid reaches both ends of the wind and clamping
      ! one direction of the R12/R15 pair without the other would break that
      ! detailed balance.  WHAT THE OUT-OF-RANGE EXTRAPOLATION COSTS IS
      ! MEASURED AND NOT ARGUED FROM THE H2 ABUNDANCE: R15 forms H2 out of
      ! ATOMIC hydrogen at n(H)^2 sum_M k1(M) n_M, so the disappearance of
      ! H2 above the front does not make it vanish.  Measured on the
      ! certified molecular base of LHS 1140 b and on the hottest atomic
      ! wind of the catalog, the association source at every cell with T
      ! outside 77-5000 K stands far below the other H2 formation channels
      ! there.
      double precision function k3b_H_H_to_H2_monatomic(T) result(k)
      real*8, intent(in) :: T
      k = 1.9d-30/max(T, 1.0d0)
      end function

      ! The H2-EQUIVALENT third-body density of H + H + M -> H2 + M and of
      ! its reverse [cm^-3]: the collider sum divided by the H2
      ! coefficient, so that
      !
      !   sum_M k1(M) n_M  =  k3b_H_H_to_H2(T) * h2_association_collider_density
      !
      ! exactly, and R12 and R15 remain an exact detailed-balance pair
      ! collider by collider when both are multiplied by this one density:
      ! the pair is k_rec = k1(M) and k_diss = k1(M)/K_eq with the SAME
      ! k1(M), so the ratio is K_eq whatever the collider mix is.
      !
      ! Three colliders are carried, the three Cohen & Westberg (1983)
      ! recommend a coefficient for on the sheets of this reaction: H2, H
      ! and a monatomic inert atom standing for helium (see THIRD BODY M in
      ! the module header for the substitution and its uncertainty).  Every
      ! other heavy particle is left out rather than counted at the H2
      ! efficiency: no evaluation in hand gives a coefficient for H+, for
      ! the molecular ions or for a metal atom, and in the molecular layer
      ! they are together below 1e-4 of this sum.  Above the H2 front the
      ! ionized colliders are not a small share of the heavy particles, and
      ! leaving them out then understates the R15 association rate there;
      ! what that association rate is worth against the other H2 sources
      ! above the front is measured, not argued from the H2 abundance,
      ! because R15 runs on atomic hydrogen.
      double precision function h2_association_collider_density_real      &
                                  (T, n_H2, n_HI, n_He) result(n_eff)
      real*8, intent(in) :: T, n_H2, n_HI, n_He
      real*8 :: k_h2
      include 'h2_association_collider_density_body.inc'
      end function h2_association_collider_density_real

      ! The same density on dual collider densities (the max(n, 0) of each
      ! collider differentiates as the branch its value is taken from,
      ! dual_number_arithmetic).
      function h2_association_collider_density_dual(T, n_H2, n_HI, n_He)  &
               result(n_eff)
      real*8,            intent(in) :: T
      type(dual_number), intent(in) :: n_H2, n_HI, n_He
      type(dual_number) :: n_eff
      real*8 :: k_h2
      include 'h2_association_collider_density_body.inc'
      end function h2_association_collider_density_dual

      ! R15: H + H + M -> H2 + M           (Cohen & Westberg 1983)
      ! Returns the 2-body-equivalent rate: 2.8e-31 T^-0.6 * n, with n the
      ! H2-EQUIVALENT third-body density h2_association_collider_density(T,
      ! n_H2, n_HI, n_He), so that the product is the collider sum
      ! k1(H2) n(H2) + k1(H) n(H) + k1(Ar) n(He) (see the THIRD BODY M note
      ! in the header).
      ! Table 1 prints the temperature of this fit as Te; the reaction is a
      ! neutral three-body recombination with no electron in it, so the
      ! heavy-particle T is used.  EXHALE carries a single T, so the two
      ! readings coincide numerically.
      !
      ! WHICH COEFFICIENT, AND WHY NOT KOSKINEN'S.  Koskinen et al. (2022)
      ! Table 1 gives this rate as 8e-33 (300/T)^0.6, the room-temperature
      ! measurement of Ham, Trainor & Kaufman (1970) J. Chem. Phys. 53, 4395:
      ! k_R = (8.3 +/- 0.4)e-33 cm^6 s^-1 at 298 K, following T^-0.6 "fairly
      ! closely", over 77-300 K.  Written as A T^-0.6 that is 2.45e-31, and
      ! the molecular layer here (~1000-2000 K) sits three to seven times
      ! ABOVE the measured range.  What is used instead is the recommended
      ! k1(H2) of Cohen & Westberg (1983) J. Phys. Chem. Ref. Data 12, 531,
      ! p. 559: 2.8e-31 T^-0.6 cm^6 s^-1 over 50-5000 K, k(298) = 9.0e-33.
      ! Its range covers the layer outright, and its exponent is Ham's own
      ! regime carried across that range -- "the low temperature (77-300 K)
      ! data for M = H2 are in reasonable agreement and suggest a temperature
      ! dependence of T^-0.6 for k1(H2)" -- with Ham et al. one of the four
      ! studies the recommendation rests on.  The change of source is 14 % in
      ! amplitude and nothing in shape.  A third, independent evaluation
      ! agrees: Baulch et al. (1992) J. Phys. Chem. Ref. Data 21, 411,
      ! Table 3 and p. 495 recommend ko = 2.7e-31 T^-0.6 over 100-5000 K,
      ! 3.6 % below this one, and it is the coefficient both reference
      ! networks in the workspace carry (VULCAN reaction 531, Photochem
      ! zahnle_earth, both 2.70e-31 T^-0.6).
      !
      ! Stated uncertainty on the value used: +/-0.2 in log k1(H2) at 300 K,
      ! rising to +/-0.4 at 5000 K.
      !
      ! WHY NO HIGH-PRESSURE LIMIT IS CARRIED.  A falloff term would be
      ! needed where k_0 n approaches the high-pressure limit k_inf. The two
      ! reference networks in the workspace disagree about k_inf by three and
      ! a half orders (VULCAN 3.31e-6 T^-1, Photochem 1.0e-12 cm^3 s^-1), so
      ! the onset density n_crit = k_inf/k_0 was evaluated with BOTH.
      ! Measured on the five molecular regression cases and both diagnostic
      ! runs, the largest molecular-layer particle density is 5.4e13 cm^-3
      ! (matrix) and 7.2e14 cm^-3 (He/H = 10 run), against n_crit >=
      ! 4.4e19 cm^-3 from the STRICTER of the two at this k_0. Every
      ! configuration is therefore at least four and a half orders below the
      ! onset, and the two references' disagreement never enters. The
      ! low-pressure form is exact here; no k_inf is carried.
      double precision function rk_R15_3body_H2(T, n) result(k)
      real*8, intent(in) :: T, n
      k = k3b_H_H_to_H2(T)*n
      end function

      ! H + H <-> H2 equilibrium constant and its rovibrational partition
      ! function. See the H2 THERMOCHEMISTRY block above the contains
      ! statement for the constants, the table and its error, and R12 for
      ! what the equilibrium constant is used for.

      ! The internal partition function of H2 is NOT defined here.  It is
      ! h2_partition_function of caloric_eos, the Boltzmann sum over the
      ! observed Roueff et al. (2019) ladder, and this module reads it: one
      ! level set generates both the equilibrium constant below and the
      ! rovibrational internal energy of the equation of state.
      !
      ! The observed Roueff et al. (2019) ladder replaces the Huber and
      ! Herzberg (1979) rigid-rotor approximation; it supplies the partition
      ! function used in K_eq and hence the detailed-balance R12 rate.
      !
      ! Build the ln K_eq table. Called from EXHALE_main before any parallel
      ! region opens; idempotent, so a second call costs nothing.
      !
      !     K_eq(T) = Lam(2 m_H) q_int(T) exp(D0/kT) / [ Lam(m_H) x 4 ]^2
      !     Lam(m)  = (2 pi m kB T / h^2)^(3/2)                    [cm^-3]
      !
      ! q_int is h2_partition_function, measured from v = 0, J = 0, which is
      ! the level the D0 in the exponent is measured from: the zero of the
      ! ladder and the zero of the bond energy are the same level, so the
      ! exponential and the sum do not double count.  The 4 on the H atom is
      ! 2 (electronic doublet) x 2 (nuclear spin I = 1/2); the g_I weights
      ! inside the molecular sum are the matching nuclear-spin counting, so
      ! both sides of the equilibrium are on the same convention and the spin
      ! factors cancel.
      subroutine h2_thermochemistry_init
      integer :: i
      real*8  :: ln_lo, d_ln, t_k, lam_h, lam_h2, hc_k
      ! The largest total spontaneous decay rate over the H2 bound ladder,
      ! which the vibrational heat fraction of the SAME level set needs and
      ! which is reduced from the line list rather than written down.  It
      ! is set here because this is the serial prologue every molecular
      ! configuration already passes through before a parallel region opens
      ! and because both quantities are properties of one level ladder.
      ! Idempotent, like the table below.
      call h2_vibrational_relaxation_init
      if (keq_table_ready) return
      hc_k  = hp_erg*c_light/kb_erg
      ln_lo = log(T_keq_lo)
      d_ln  = (log(T_keq_hi) - ln_lo)/dble(n_keq - 1)
      do i = 1, n_keq
         keq_lnT(i) = ln_lo + d_ln*dble(i - 1)
         t_k        = exp(keq_lnT(i))
         lam_h      = (2.0d0*pi*mu*kb_erg*t_k/hp_erg**2)**1.5d0
         lam_h2     = (2.0d0*pi*2.0d0*mu*kb_erg*t_k/hp_erg**2)**1.5d0
         keq_lnK(i) = log(lam_h2) + log(h2_partition_function(t_k))       &
                    + D0_H2_cm*hc_k/t_k - 2.0d0*log(4.0d0*lam_h)
      enddo
      keq_table_ready = .true.
      end subroutine h2_thermochemistry_init

      ! K_eq(T) = n_H2 / n_H^2 [cm^3] at chemical equilibrium, interpolated
      ! from the table. T is clamped into [100, 20000] K (see the ENDS note
      ! above the contains statement).
      double precision function keq_H_H_to_H2(T) result(keq)
      real*8, intent(in) :: T
      real*8  :: ln_t, frac
      integer :: i
      ! The table is built ONCE, serially, by h2_thermochemistry_init (the
      ! main program calls it before any parallel sweep; a test driver that
      ! uses this function calls it first). There is no lazy build here:
      ! its readiness flag would be read outside the
      ! critical region that builds the table, which is a data race for any
      ! caller that reaches this function concurrently before the build.
      if (.not. keq_table_ready) then
         write(*,*) '(mol_rates) ERROR: keq_H_H_to_H2 called before'//   &
                    ' h2_thermochemistry_init. Call the initializer'//    &
                    ' serially first. Aborting.'
         error stop 1
      endif
      ln_t = log(min(max(T, T_keq_lo), T_keq_hi))
      i    = int((ln_t - keq_lnT(1))/(keq_lnT(2) - keq_lnT(1))) + 1
      i    = min(max(i, 1), n_keq - 1)
      frac = (ln_t - keq_lnT(i))/(keq_lnT(i+1) - keq_lnT(i))
      keq  = exp(keq_lnK(i) + frac*(keq_lnK(i+1) - keq_lnK(i)))
      end function keq_H_H_to_H2

      ! R16: HeH+ + e -> He + H                 (Yousif & Mitchell 1989)
      ! 3.4x below the Florescu-Mitchell & Mitchell (2006) values tabulated
      ! by Garcia Munoz (2025) Table A.6 at 500 K and 8.6x below at 10^4 K:
      ! both fall with T, this one faster.  See the HE-DOMINATED LIMIT note
      ! in the header.
      double precision function rk_R16_HeHp_dr(Te) result(k)
      real*8, intent(in) :: Te
      k = 1.0d-8*(300.0d0/Te)**0.6d0
      end function

      ! R17: He+ + H2 -> H+ + H + He
      !      k(R17) = (1 - x) [ k2(T) - k(R23) ]  +  x (1 - x) k_v1(T)
      !      k2: measured two-body total, H2 at thermal rotation and v = 0
      !          (Boehringer & Arnold 1986); k_v1: H2(v = 1, j = 0)
      !          (De Fazio, Aguado & Petrongolo 2019); x = exp(-theta_1/T):
      !          1 - x and f_v1 = x (1 - x) are the fractions of H2 in
      !          v = 0 and v = 1.  v >= 2 is omitted (validity (c)).
      !
      ! THE DISSOCIATIVE CHARGE TRANSFER.  At thermal energy the reaction
      ! of ground-state H2 is slow: the reactants and products do not
      ! correlate adiabatically (Mahan 1971), and what carries it is
      ! tunnelling through a small barrier out of a long-lived He+-H2
      ! complex (Preston et al. 1978; Boehringer & Arnold 1986,
      ! Discussion), with a weak, slightly NEGATIVE temperature dependence.
      ! The barrier sits at the conical intersection between the reactant
      ! surface and the repulsive He + H2+(A 2Sigma_u+) surface; De Fazio
      ! et al. (2019) relate the vibrational enhancement to "the HeH2+
      ! (A 2A') early potential barrier of 1.34 eV and the v0 = 1 density
      ! maximum at 1.73 a0 (Figure 2), close to the NACME maximum".  One
      ! quantum of H2 vibration raises the rate by two orders of magnitude,
      ! so the thermal coefficient is a sum over the H2 vibrational
      ! population.  The two terms carried here are v = 0 (measured) and
      ! v = 1 (computed).
      !
      ! v = 0, WHAT IS MEASURED, read from the published papers in
      ! references/:
      !
      !   Boehringer, H. & Arnold, F. 1986, J. Chem. Phys. 84, 1459
      !     (Bohringer_1986JCP_84_1459.pdf), selected-ion drift tube,
      !     18 <= T <= 408 K, He+ in pure H2, two-body and three-body
      !     separated by the pressure dependence:
      !         k2 = 1.1e-13 (300/T)^0.24(+/-0.04)  cm^3 s^-1
      !         k3 = 1.6e-30 (100/T)^1.27(+/-0.4)   cm^6 s^-1
      !     with "At temperatures below 80 K the rate coefficient is no
      !     longer increasing and an upper limit of k2 < 2e-13 cm^3 s^-1 can
      !     be given for the studied temperature range."
      !
      !   Johnsen, R., Chen, A. & Biondi, M. A. 1980, J. Chem. Phys. 72,
      !     3085 (Johnsen_1980JCP_72_3085.pdf), drift tube, 78 to 330 K,
      !     their Table I:
      !         330 K   k = (1.1 +/- 0.1)e-13,  K = (4.4 +/- 2.0)e-31
      !          78 K   k = (1.5 +/- 0.15)e-13, K = (1.8 +/- 0.4)e-30
      !     Their Fig. 3 carries the curve above 330 K as an EFFECTIVE
      !     temperature, "our earlier measurements at higher ion energies
      !     (converted to an effective temperature T_eff)": READ from it,
      !     ~1.45e-13 at 100 K, a minimum ~1.05e-13 at 300 K, ~1.35e-13 at
      !     400 K, ~2.0e-13 at 500 K, ~2.5e-13 at 600 K and ~3.0e-13 at
      !     700 K.  Those points raise the ion kinetic energy in a drift
      !     field with the H2 at room temperature, so they measure the
      !     collision-energy dependence of the v = 0 channel and not a
      !     vibrational population.
      !
      !   Schauer et al. 1989 (see the retired-R20 block) extend the same
      !     reaction to 15-40 K, 3.0e-14 to 4.9e-14, and their Fig. 3 is
      !     where the two papers above were first seen together.
      !
      ! The first bracket is the measured two-body TOTAL of He+ + H2 less
      ! the radiative branch this network carries separately as R23, so the
      ! coded channels sum to the measured total instead of each being
      ! quoted independently; the branching is then stated once, here, and
      ! cannot drift from R23.  (Johnsen et al. attribute at least 80
      ! percent of the total to this dissociative channel, and Boehringer &
      ! Arnold decline to fix the branching more tightly than that, so
      ! "total less the radiative branch" is the assignment the measurements
      ! support.)  The measurements end at 408 K, where f_v1 = 4.2e-7: the
      ! cold experiment averages over rotation with a negligible excited
      ! vibrational population, so the bracket is the rate of H2(v = 0),
      ! and it is applied to the v = 0 molecules only, through the weight
      ! 1 - x (0.78 at 3900 K).  The v = 1 term then counts nothing twice.
      !
      ! v = 1, COMPUTED.  De Fazio, D., Aguado, A. & Petrongolo, C. 2019,
      ! Frontiers in Chemistry 7, 249 (doi:10.3389/fchem.2019.00249):
      ! non-adiabatic time-dependent wavepacket dynamics on the two coupled
      ! diabatic surfaces of Aguado et al. (1993), the reaction flux taken
      ! on the dissociative (2) 2B2 state, i.e. the products He + H + H+ of
      ! this reaction, for H2(v0 = 0, 1; j0 = 0) up to 3 eV.  Their Table 4,
      ! "Rate constants k0 and k1 /cm3 s-1", columns k0/1e-14 and k1/1e-12:
      !     T [K]      50    100   200   300   500   1000  2000
      !     k1/1e-12  1.12  1.71  1.99  1.98  1.81  1.53  1.39
      ! "Their accuracy is ~2%": the numerical convergence of the
      ! calculation, not a physical uncertainty of the rate.  Only the
      ! dissociative flux is computed, so the whole of k1 is this channel;
      ! the non-dissociative He + H2+(X) and the HeH+ channels are not on
      ! these two surfaces.  No rotational average is published: k1 is for
      ! j0 = 0 only.  "Test calculations for H2 at j0 = 1 show that the
      ! probabilities can be enhanced by a factor of ~1/3" (abstract) is a
      ! comparison of probabilities and does not give a thermally averaged
      ! v = 1 rate, so the rotational dependence of k_v1 is an uncertainty
      ! of unknown size.  k_v1 is the table interpolated linearly in ln T
      ! and held at its end values outside 50-2000 K.
      !
      ! 1 - x and f_v1 = x (1 - x), x = exp(-theta_1/T), are the v = 0 and
      ! v = 1 fractions of a harmonic vibrational ladder whose spacing is
      ! the observed v = 1 term energy, theta_1 = e_vib_v1_eV/k_B =
      ! 5987.0 K (4161.17 cm^-1; Roueff et al. 2019, the ladder of
      ! h2_vibrational_relaxation).  The anharmonic v = 2 (11635 K, not
      ! 2 theta_1) and the smaller rotational constant of v = 1 change them
      ! by a few percent; neither is carried.
      !
      ! THE ARRHENIUS FORM 1e-9 exp(-5700/T) OF KOSKINEN et al. (2022)
      ! TABLE 1 R17 IS NOT USED.  Its source, Moses & Bass (2000, J.
      ! Geophys. Res. 105, 7013; references/Moses_2000JGR_105_7013.pdf),
      ! Table A2 R596, prints it with the credit "Estimate, see text"; the
      ! paper gives no derivation for it, no temperature range and no H2
      ! vibrational state (the only 5700 K in its text is one trial fit,
      ! 2e-9 exp(-5700/T), of a different reaction, H+ + H2(v >= 4) ->
      ! H2+ + H, their Fig. 7).  At 2800-3900 K it gives 1.3-2.3e-10, 670
      ! to 840 times this form and above every published value
      ! for the reaction: the 3e-14 of Garcia Munoz (2025, Table A.7), the
      ! 8.8e-14 of Yelle (2004, Table 1 R10b), the measured 1.1e-13 at 300 K,
      ! and the computed state-specific k1 ~ 1.4e-12 of H2(v = 1) itself.
      !
      ! VALIDITY RANGE, and what is approximation or extrapolation:
      !  (a) v = 0.  The power law is fitted over ~80-408 K within the
      !      18-408 K experiment of Boehringer & Arnold (it no longer rises
      !      below 80 K), and Johnsen et al. measure 78-330 K; above 408 K
      !      it is carried with its own exponent (a factor 6^-0.24 = 0.65
      !      from 300 K to 1800 K).  The effective-temperature points of
      !      Johnsen et al. Fig. 3 rise above the v = 0 term, by 1.4 at
      !      400 K, 2.2 at 500 K and 3.6 at 700 K: the collision-energy
      !      dependence above ~0.05 eV that they show is not in the bracket,
      !      which may understate the v = 0 rate there.
      !  (b) The vibrational populations are those of LTE at the gas
      !      temperature, an ASSUMPTION whose error can have either sign.
      !      In the low-density wind the v = 1 population can fall below
      !      thermal (radiative decay faster than collisional excitation,
      !      see h2_vibrational_relaxation) or rise above it (radiative
      !      and Lyman-Werner pumping, H2 formed into excited levels,
      !      transport of excited molecules from hotter gas).  Non-LTE
      !      vibrational populations are not treated.
      !  (c) v >= 2 not included: 4.6 percent of the H2 at 3900 K on this
      !      ladder (x^2), and no published state-specific rate for v >= 2.
      !      Because f_v1 = x (1 - x) peaks at x = 1/2 (8637 K), the
      !      coefficient rises monotonically from its minimum near 990 K to
      !      a maximum near 8120 K and falls above it; H2 does not survive
      !      at those temperatures.
      !  (d) k_v1 held at its 2000 K value above 2000 K, an extrapolation.
      !  (e) 3e-14 to 1e-12 cm^3 s^-1 is a sensitivity range for the
      !      2800-3900 K layer inferred from unlike data (a 15-40 K value
      !      carried flat, Garcia Munoz 2025 Table A.7, up to the order of
      !      the computed H2(v = 1) state-specific rate), not a measured
      !      bound; this form gives 1.9e-13 at 2800 K and 2.8e-13 at
      !      3900 K, inside it, and a result depending on He+ + H2 above
      !      ~700 K inherits that range as a model uncertainty.
      !  (f) Below 80 K the measured rate stops rising and k2 < 2e-13 is an
      !      upper limit; this form gives 2.1e-13 at 18 K, i.e. it sits at
      !      that limit, and no molecular layer of this code is that cold.
      !
      ! THE THREE-BODY CHANNEL IS NOT CARRIED, AND THE OMISSION IS GUARDED
      ! CELL BY CELL RATHER THAN ARGUED FROM A REPRESENTATIVE DENSITY.  Both
      ! papers measure one, He+ + 2H2 -> products, with
      ! k3 = 1.6e-30 (100/T)^1.27 cm^6 s^-1 (Boehringer & Arnold 1986); at
      ! the 1e16-1e17 cm^-3 of their drift tubes it is what the pressure
      ! dependence they report IS.  Whether it may be dropped is a statement
      ! about k3 n / k2 in the cell being integrated and nowhere else, so
      ! that ratio is formed here whenever the caller supplies the density,
      ! and the first cell above THREE_BODY_WARN_RATIO is reported with a
      ! warning rather than passing silently.
      double precision function rk_R17_Hep_H2_diss(T, n_M) result(k)
      ! The observed H2 v = 1 term energy, from the module that owns the
      ! ladder.  Used here and not at module scope so that this module does
      ! not export it.
      use h2_vibrational_relaxation, only: e_vib_v1_eV
      real*8, intent(in) :: T
      ! Third-body density of the cell [cm^-3], supplied by the callers that
      ! have it.  It changes no rate: it is read only by the domain guard
      ! below, which is why it is optional and why a diagnostic caller that
      ! has no density may leave it out.
      real*8, intent(in), optional :: n_M
      ! De Fazio et al. (2019) Table 4: temperature [K] and k1 [cm^3 s^-1]
      ! of H2(v = 1, j = 0).
      integer, parameter :: n_k1 = 7
      real*8, parameter :: t_k1(n_k1) = (/ 50.0d0, 100.0d0, 200.0d0,      &
           300.0d0, 500.0d0, 1000.0d0, 2000.0d0 /)
      real*8, parameter :: k1_h2v1(n_k1) = (/ 1.12d-12, 1.71d-12,         &
           1.99d-12, 1.98d-12, 1.81d-12, 1.53d-12, 1.39d-12 /)
      real*8 :: k_two_body_total, k_tunnelling, ratio
      real*8 :: x_v1, f_v1, k_v1, ln_t_k1, w_k1
      integer :: i_k1
      ! The measured two-body total of He+ + H2 (Boehringer & Arnold 1986).
      k_two_body_total = 1.1d-13*(300.0d0/T)**0.24d0
      ! Less the radiative branch the network carries as R23, so that the
      ! coded channels sum to that total.  The subtraction cannot go
      ! negative for any temperature this code reaches (the total is
      ! 3.1e-14 even at 1e5 K against R23's 7.2e-15), and the guard is
      ! there so that a future change of R23 fails loudly in the comparison
      ! above rather than quietly as a negative rate.
      k_tunnelling = max(k_two_body_total - rk_R23_H2_Hep_cx(), 0.0d0)
      ! The H2(v = 1) term: Boltzmann fraction times the state-specific
      ! rate, interpolated linearly in ln T and held outside the table.
      ! The v = 0 term is the bracket above times the v = 0 fraction 1 - x.
      x_v1 = exp(-e_vib_v1_eV/(kb_eV*T))
      f_v1 = x_v1*(1.0d0 - x_v1)
      ln_t_k1 = log(min(max(T, t_k1(1)), t_k1(n_k1)))
      i_k1 = 1
      do while (i_k1 .lt. n_k1 - 1 .and. ln_t_k1 .gt. log(t_k1(i_k1+1)))
         i_k1 = i_k1 + 1
      enddo
      w_k1 = (ln_t_k1 - log(t_k1(i_k1)))                                  &
           /(log(t_k1(i_k1+1)) - log(t_k1(i_k1)))
      k_v1 = k1_h2v1(i_k1) + w_k1*(k1_h2v1(i_k1+1) - k1_h2v1(i_k1))
      k = (1.0d0 - x_v1)*k_tunnelling + f_v1*k_v1
      ! THE DOMAIN GUARD, in this cell's own n and T.
      if (present(n_M)) then
         ratio = 1.6d-30*(100.0d0/T)**1.27d0*n_M/max(k, 1.0d-300)
         !$omp critical (hep_h2_three_body_guard)
         if (ratio .gt. three_body_warn_ratio) then
            if (.not. hep_h2_warned) then
               hep_h2_warned = .true.
               write(*,'(A,ES10.3,A,F8.1,A,ES10.3)')                      &
                  ' (mol_rates) WARNING: the He+ + H2 three-body channel'//&
                  ' is not negligible here: k3 n / k2 =', ratio,          &
                  ' at T =', T, ' K, n =', n_M
               write(*,'(A)') '   R17 carries the two-body rate only'//   &
                  ' (Boehringer & Arnold 1986 measure both); above a'//   &
                  ' ratio of 0.1 the omission is a modelling error and'// &
                  ' not a rounding one.'
            endif
         endif
         !$omp end critical (hep_h2_three_body_guard)
      endif
      end function

      ! R18: HeH+ + H2 -> H3+ + He              (Bohme et al. 1980)
      double precision function rk_R18_HeHp_H2() result(k)
      k = 1.5d-9
      end function

      ! R19: HeH+ + H -> H2+ + He     (Esposito, Coppola & De Fazio 2015)
      !   THE THERMAL RATE OF THE REACTION, not the room-temperature
      !   constant 9.1e-10 cm^3 s^-1 of Koskinen et al. (2022) Table 1
      !   (Karpas et al. 1979, measured near 300 K), which held at every
      !   temperature of the wind was an extrapolation and not a
      !   measurement: the rate rises to near the Langevin value
      !   2.09e-9 at a few thousand kelvin, so the constant was 1.7 to 2.2
      !   times too small above 1000 K.
      !
      !   Esposito, Coppola & De Fazio (2015, J. Phys. Chem. A 119, 12615;
      !   read in the accepted manuscript, the published version not
      !   obtained) average over a Boltzmann population of all 178 bound
      !   and quasi-bound rovibrational states of HeH+ (their eq 3), with
      !   quantum close-coupling cross sections for v = 0, j = 0-5 and
      !   quasi-classical trajectories for the other states, 10-15000 K.
      !   Their fit (eq 4), k = sum_{i=0}^{6} a_i (log10 T)^i, max error
      !   2.5%; their eq 4 prints the upper limit as 7 with seven
      !   coefficients, and these seven reproduce their Fig. 6.  It gives
      !   1.09e-9 at 300 K, 1.52e-9 at 1000 K, 1.75e-9 at 2000 K and a
      !   maximum 2.00e-9 near 6000 K, and lies within 1-6% of the exact
      !   quantum reactive rate of De Fazio (2014, PCCP 16, 11662, Table 2,
      !   all internal states) from 100 to 2000 K.  The Arrhenius form of
      !   Sil et al. (2025, A&A 695, A244, Table A.1 R4), 1.82e-9
      !   exp(-121/T), fitted to the same rate, misses the maximum (9-11%
      !   below it at 4000-8000 K, 12% above it at 300 K) and is not used.
      !
      !   VALIDITY.  (i) The thermal average assumes HeH+ internal states in
      !   equilibrium at the gas temperature; HeH+ formed hot by a
      !   reaction and destroyed before it relaxes is outside it.  (ii) The
      !   authors call the rate questionable above about 10000 K
      !   (non-adiabatic channels, non-equilibrium internal populations
      !   under thermal dissociation).  (iii) The polynomial is negative
      !   below about 6 K and above about 3e4 K, so T is held to the
      !   authors' 10-15000 K: outside it the rate is the value at the
      !   nearer end, not a calculation.
      double precision function rk_R19_HeHp_H(T) result(k)
      double precision, intent(in) :: T
      double precision, parameter :: a(0:6) = (/ -4.45164d-9,             &
           1.49207d-8, -1.97946d-8, 1.32296d-8, -4.60313d-9, 8.08319d-10,   &
           -5.67934d-11 /)
      double precision, parameter :: T_lo = 10.0d0, T_hi = 1.5d4
      double precision :: x
      integer :: i
      x = log10(min(max(T, T_lo), T_hi))
      k = a(6)
      do i = 5, 0, -1
         k = k*x + a(i)
      enddo
      end function

      ! R20 OF KOSKINEN TABLE 1 IS NOT IN THIS MODULE, and the reason is the
      ! paper it cites.  Table 1 gives He+ + H2 -> HeH+ + H as 4.2e-13,
      ! T-independent, citing Schauer, Jefferts, Barlow & Dunn (1989),
      ! J. Chem. Phys. 91, 4593 (references/Schauer_1989JCP_91_4593.pdf,
      ! READ).  That paper measures the RADIATIVE (He+ + H2 -> He + H2+ + hv,
      ! this network's R23) and the DISSOCIATIVE (He+ + H2 -> He + H+ + H,
      ! R17) charge transfer over 15 < T < 40 K.  It does not measure an
      ! HeH+ channel, and it rules that channel out at thermal energies:
      !
      !   "Reaction (3) apparently does not become allowed until the
      !   collision energy approaches 9 eV."   (Sec. I, reaction (3) being
      !   He+ + H2 -> H + HeH+; the reference given is Jones, Wu, Hughes &
      !   Hopper 1980, J. Chem. Phys. 73, 5631.)
      !
      !   "Both H2+ and HeH+ react rapidly with H2 to form H3+, so
      !   observation of this product serves to monitor the sum of
      !   reactions (2) and (3). Because reaction (3) is apparently ruled
      !   out, as just discussed, we nominally attribute observation of H3+
      !   to reaction (2), and refer to it as radiative charge transfer
      !   (RCT)."
      !
      ! The paper's H3+ signal is therefore the SUM of the radiative charge
      ! transfer and the HeH+ channel, and its Fig. 4 gives that sum as
      ! 7.5e-15 to 1.1e-14 over 15-40 K, with an upper limit of 1.0e-14 from
      ! 70 to 320 K (Johnsen et al. 1980, drawn in the same figure).  The
      ! measurement therefore BOUNDS the HeH+ channel at <= 1.0e-14, i.e. 42
      ! times below the 4.2e-13 Table 1 assigns to it, and the reason the
      ! paper gives for the bound is structural: the reactants and products
      ! of He+ + H2 -> HeH+ + H do not correlate (their Fig. 1, adapted from
      ! Hopper 1980) and the channel opens near 9 eV of collision energy,
      ! which is 1e5 K in relative kinetic energy -- decades above anything
      ! this code integrates.  The channel is closed here, so it is not
      ! carried; a coefficient that is identically zero over the whole
      ! domain is not a rate.
      !
      ! The re-solved ionization and H2-loss comparison after removing R20
      ! is in ../EXHALE_v1.00/md/lhs1140b_stationary_L7f_20260915.md
      ! section 3.2. The channel is excluded because its cited measurement
      ! does not support the Table-1 coefficient.

      ! H2+ + He -> HeH+ + H                             (Black 1978)
      !
      ! THE HeH+ SOURCE THE NETWORK NEEDS, and the one Koskinen Table 1 does
      ! not carry.  With the unsupported R20 gone, Table 1 has no HeH+
      ! formation channel left at all, and a species with destruction
      ! channels and no formation is not a model.  This is the published
      ! route that needs no He+ and is therefore the one that matters in a
      ! helium-rich gas.  It is ON by default for that reason: the
      ! alternative is a network whose HeH+ row has no source term.
      !
      ! SOURCE, read from the published paper: Black, J. H. 1978, ApJ 222,
      ! 125, "Molecules in planetary nebulae" (references/
      ! Black_1978ApJ_222_125.pdf), his reaction (12) and the rate table of
      ! that paper, his reference 13 being the Chupka, Berkowitz & Russell
      ! (1969) cross sections.  The same coefficient is carried by Garcia
      ! Munoz (2025), A&A 698, A199, Table A.6 and network row 197, which is
      ! where the omission was noticed.
      !
      ! VALIDITY. Black's rate k = 3e-10 exp(-6717/T) cm^3 s^-1
      ! assumes a thermal H2+ vibrational distribution. His source quote
      ! and caution about nonthermal populations are in
      ! ../EXHALE_v1.00/md/lhs1140b_stationary_L7f_20260915.md
      ! section 3.4.
      !
      ! The coefficient is used outside its thermal-population
      ! assumption in this layer. At the molecular base,
      ! the H2+ lifetime in the LHS 1140 b case
      ! against R5, R8 and R9 is 1/(k5 n_e + k8 n(H2) + k9 n(H I)), of order
      ! 1e-3 s, while the radiative vibrational relaxation of H2+ is of
      ! order 1 s and the collisional one is carried by the same collisions
      ! that destroy the ion.  The ion therefore reacts long before its
      ! vibrational population is set by T, and that population is whatever
      ! the process that made it left behind.  The coefficient is used
      ! OUTSIDE the assumption it was derived under; the error may run
      ! either way and its size is not known without a v-resolved H2+,
      ! which this code does not carry.
      ! Values: 4.4e-16 at 500 K, 1.0e-11 at 2000 K, 7.8e-11 at 5000 K,
      ! 1.5e-10 at 10^4 K.
      !
      ! Black's reaction (13), He* + H2 -> HeH+ + H + e, is carried
      ! through the associative branch of He(2^3S) + H2 ionization in
      ! mol_heh_rows, with Garcia Munoz (2025) branching. His proposed
      ! reaction (14), H+ + He -> HeH+ + hv, is not carried: the stated
      ! 1e-18 cm^3 s^-1 was an estimate from a level count, not a
      ! measurement. The effect of carrying it on a profile is in the same record,
      ! section 3.4; that experiment does not bound the physical channel.
      !
      ! A computed rate exists and is not used here: Courtney et al.
      !        (2021), ApJ 919, 70, Sect. 2.1, compute the radiative
      !        association He + H+ -> HeH+ + hv (their reaction 5; rate
      !        coefficients in Fig. 1, LTE fit in Table 2), in the LTE and
      !        the zero-density non-LTE limits of the quasi-bound entrance
      !        states (the two converge at high temperature, their Sect. 2.1).
      !        Their LTE fit (eq. 17, Table 2) gives 7.2e-20 at 1000 K and
      !        3.0e-20 at 3000 K (DERIVED from the fit), 14 and 33 times below
      !        Black's 1e-18, so the numbers above overstate the channel.  It
      !        is not inserted here, and the effect of its omission on the
      !        present profiles has not been measured.  The other radiative
      !        association of the same paper, He+ + H -> HeH+ + hv (their
      !        reaction 7), is a different reaction, as is reaction R1 of
      !        Sil et al. (2025), A&A 695, A244, Table A.1 (He+ + H,
      !        2.32e-16 exp(-122/T)).
      double precision function rk_H2p_He_HeHp(T) result(k)
      real*8, intent(in) :: T
      k = 3.0d-10*exp(-6717.0d0/T)
      end function

      ! R23: H2 + He+ -> H2+ + He + hv          (Barlow 1984)
      !
      ! THE PRODUCTS INCLUDE A PHOTON, and the name of the channel says so:
      ! this is RADIATIVE charge transfer.  It agrees with the direct
      ! measurement: Schauer, Jefferts, Barlow & Dunn (1989), J. Chem. Phys.
      ! 91, 4593, Fig. 4 (READ) gives 7.5e-15 to 1.1e-14 over 15-40 K with
      ! no temperature dependence, and an upper limit of 1.0e-14 over
      ! 70-320 K from Johnsen et al. (1980) drawn in the same figure.  The
      ! coded 7.2e-15 is that measurement's own group (Barlow's thesis is
      ! reference 1 of the 1989 paper) and sits inside it.  NOTE what the
      ! measurement actually bounds: the 1989 experiment detects H3+, which
      ! both H2+ and HeH+ make, so its number is the sum of this channel and
      ! the HeH+ channel of the retired R20 -- which is why that channel
      ! cannot be 4.2e-13 (see the retired-R20 block above).
      !
      ! WHERE THE 9.16 eV GOES, and why the heat ledger may not have it all.
      ! Boehringer & Arnold (1986), J. Chem. Phys. 84, 1459, p. 1461,
      ! describing Hopper's mechanism for this channel (READ, verbatim):
      !
      !   "Hopper reconsidered the reaction dynamics in more detail and
      !   suggested that also a reaction channel leading to H2+ should be
      !   possible. This process involves a radiative transition from the
      !   first formed excited state of the collision complex (He+.H2) to
      !   the ground state (He.H2+) which then decays into the products
      !   (1a). The wavelength of the emitted photon should be about 153 nm
      !   and H2+ should preferentially be produced in a vibrationally
      !   excited state (v = 2)."
      !
      ! 153 nm is 8.103 eV of the reaction's 9.161 eV, and it LEAVES: at
      ! 1530 A it is longward of the Lyman-Werner bands (912-1201 A) and of
      ! the Lyman continuum, so neither H2 nor H I absorbs it where it is
      ! made.  What stays with the gas is the remaining 1.058 eV, and the
      ! paper says most of that is INTERNAL -- the H2+ is born in v = 2,
      ! about 0.55 eV on the H2+ ladder -- so only what is collisionally
      ! relaxed before the ion reacts becomes heat.
      !
      ! THE APPROXIMATION MADE, with its range: the heat ledger deposits
      ! q(R23) - E_photon and nothing is re-absorbed, because this code
      ! carries no transfer for a 1530 A line and no v-resolved H2+ to relax.
      ! That OVERSTATES the deposit by at most the 0.55 eV of vibration
      ! (half of what is left), and it understates nothing.  A model that
      ! followed the H2+ vibration would place that 0.55 eV in whichever
      ! reaction destroys the ion instead.
      double precision function rct_photon_energy_eV() result(e)
      ! The photon R23 emits, from the wavelength Boehringer & Arnold quote
      ! for Hopper's mechanism.  Read by the reaction-heat ledger, which is
      ! the only consumer, so the 153 nm is written down once.
      e = 1.239841984d3/153.0d0
      end function
      double precision function rk_R23_H2_Hep_cx() result(k)
      k = 7.2d-15
      end function

      end module mol_rates
