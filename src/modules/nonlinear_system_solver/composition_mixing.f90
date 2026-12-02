      module composition_mixing
      ! THE ARITHMETIC OF THE EXTRAPOLATED COMPOSITION OF THE STATIONARY
      ! ALTERNATION, for composition_extrapolated_by_secant and
      ! composition_mixed_by_anderson (EXHALE_main.f90), which state the
      ! methods. Kept apart from the model state, so that every branch can
      ! be driven with synthetic arrays. No module state.
      !
      !  anderson_coefficients      the least-squares coefficients of
      !                             Anderson mixing of type II, by the SVD,
      !                             with the condition guard;
      !  kappa_bound_of_weight_sum  the largest step length whose affine
      !                             weights stay within a bound on the sum
      !                             of their absolute values;
      !  kappa_bound_of_positivity  the largest step length that keeps
      !                             every fraction at least a given part of
      !                             its relaxed value;
      !  mixed_composition_formed   the composition g + kappa s, formed by
      !                             the same expression the two bounds
      !                             above and the trial particle count use,
      !                             and checked as it was realized.
      implicit none
      private
      public :: anderson_coefficients, kappa_bound_of_weight_sum
      public :: kappa_bound_of_positivity, mixed_composition_formed
      ! Outcomes of mixed_composition_formed.
      integer, parameter, public :: mixed_formed       = 0
      integer, parameter, public :: mixed_equals_g     = 1
      integer, parameter, public :: mixed_inadmissible = 2

      contains

      subroutine anderson_coefficients(n_rows, p_avail, z_res, z_dres,    &
                     z_dgen, norm2_stored, condition_max, dr_resolution,   &
                     p_used, gamma_mix, condition, fit_residual, z_step)
      ! THE COEFFICIENTS gamma = argmin |r_k - dR gamma| of Anderson mixing
      ! of type II, from the scaled residual z_res = r_k, the scaled
      ! consecutive differences z_dres(:,i) = r_{k-i+1} - r_{k-i} and
      ! z_dgen(:,i) = g_{k-i+1} - g_{k-i} (i = 1 newest), and the squared
      ! norms norm2_stored(i) = |r_{k-i}|^2, i = 0..p_avail.
      ! THE COLUMNS USED: the newest ones, up to the first whose dR or dG is
      ! not finite or whose dR is not resolved against the two residuals it
      ! is the difference of (|dR_i|^2 <= dr_resolution^2 max(|r_{k-i+1}|^2,
      ! |r_{k-i}|^2)). A dG column that is zero is kept: the condition guard
      ! is on dR, and a zero dG only means that pair adds nothing to the
      ! step. THE CONDITION GUARD: while s_1/s_p of the SVD of dR exceeds
      ! condition_max (or the SVD fails, or s_p = 0) the OLDEST column is
      ! dropped. p_used = 0: no coefficients. Otherwise gamma =
      ! V diag(1/s) U^T r_k, fit_residual = |r_k - dR gamma|/|r_k| and
      ! z_step = -dG gamma, the scaled step at kappa = 1.
      integer, intent(in)  :: n_rows, p_avail
      real*8,  intent(in)  :: z_res(n_rows)
      real*8,  intent(in)  :: z_dres(n_rows,p_avail), z_dgen(n_rows,p_avail)
      real*8,  intent(in)  :: norm2_stored(0:p_avail)
      real*8,  intent(in)  :: condition_max, dr_resolution
      integer, intent(out) :: p_used
      real*8,  intent(out) :: gamma_mix(3), condition, fit_residual
      real*8,  intent(out) :: z_step(n_rows)
      real*8, allocatable  :: a_svd(:,:), u_svd(:,:), svd_work(:)
      real*8  :: s_svd(3), vt_svd(3,3), c_svd(3), norm2_dres, norm2_dgen
      real*8  :: residual_row, norm2_fit
      integer :: i, l, iz, lwork, svd_info

      p_used       = 0
      gamma_mix    = 0.0d0
      condition    = 0.0d0
      fit_residual = 0.0d0
      z_step       = 0.0d0
      if (n_rows .lt. 1 .or. p_avail .lt. 1 .or. p_avail .gt. 3) return
      if (.not. (norm2_stored(0) .gt. 0.0d0 .and.                         &
                 norm2_stored(0) .le. huge(1.0d0))) return
      if (.not. all(abs(z_res) .le. huge(1.0d0))) return
      do i = 1, p_avail
         norm2_dres = sum(z_dres(:,i)**2)
         norm2_dgen = sum(z_dgen(:,i)**2)
         if (.not. (norm2_dres .le. huge(1.0d0) .and.                     &
                    norm2_dgen .le. huge(1.0d0) .and.                     &
                    norm2_stored(i) .le. huge(1.0d0))) exit
         if (.not. (norm2_dres .gt. dr_resolution**2*                     &
                    max(norm2_stored(i-1), norm2_stored(i)))) exit
         p_used = i
      enddo
      if (p_used .lt. 1) return
      ! At most n_rows columns can be independent, and dgesvd returns only
      ! min(n_rows, p_used) singular values: with fewer rows than columns the
      ! test of s_svd(p_used) below would read an undefined value.
      p_used = min(p_used, n_rows)
      lwork = 5*3 + 2*n_rows + 64
      allocate(a_svd(n_rows,p_used), u_svd(n_rows,p_used), svd_work(lwork))
      do while (p_used .ge. 1)
         a_svd(:,1:p_used) = z_dres(:,1:p_used)
         call dgesvd('S', 'S', n_rows, p_used, a_svd, n_rows, s_svd,      &
                     u_svd, n_rows, vt_svd, 3, svd_work, lwork, svd_info)
         if (svd_info .eq. 0 .and. s_svd(p_used) .gt. 0.0d0 .and.         &
             s_svd(1) .le. condition_max*s_svd(p_used)) exit
         p_used = p_used - 1
      enddo
      if (p_used .lt. 1) return
      condition = s_svd(1)/s_svd(p_used)
      do i = 1, p_used
         c_svd(i) = dot_product(u_svd(:,i), z_res)/s_svd(i)
      enddo
      do l = 1, p_used
         gamma_mix(l) = 0.0d0
         do i = 1, p_used
            gamma_mix(l) = gamma_mix(l) + vt_svd(i,l)*c_svd(i)
         enddo
      enddo
      norm2_fit = 0.0d0
      do iz = 1, n_rows
         residual_row = z_res(iz)
         do i = 1, p_used
            residual_row = residual_row - z_dres(iz,i)*gamma_mix(i)
            z_step(iz)   = z_step(iz)   - z_dgen(iz,i)*gamma_mix(i)
         enddo
         norm2_fit = norm2_fit + residual_row**2
      enddo
      fit_residual = sqrt(norm2_fit/norm2_stored(0))
      end subroutine anderson_coefficients


      subroutine kappa_bound_of_weight_sum(p, weights, weight_sum_max,    &
                                           kappa, shortened)
      ! The largest kappa (not above the kappa given) with
      !    |1 - kappa (1 - w_0)| + kappa sum_{j=1..p} |w_j| <= weight_sum_max,
      ! the sum of the absolute weights of g_k + kappa s, s = sum_{j>=1}
      ! w_j (g_{k-j} - g_k), for the weights w_j of kappa = 1. The sum is
      ! convex in kappa and 1 at kappa = 0 (weight_sum_max >= 1 assumed), so
      ! the admissible kappa form an interval [0, kappa*], found by
      ! bisection to 2^-60 of the kappa given.
      integer, intent(in)    :: p
      real*8,  intent(in)    :: weights(0:p), weight_sum_max
      real*8,  intent(inout) :: kappa
      logical, intent(out)   :: shortened
      real*8  :: rest, kappa_lo, kappa_hi, kappa_mid
      integer :: l

      shortened = .false.
      rest = sum(abs(weights(1:p)))
      if (abs(1.0d0 - kappa*(1.0d0 - weights(0))) + kappa*rest .le.       &
          weight_sum_max) return
      kappa_lo = 0.0d0
      kappa_hi = kappa
      do l = 1, 60
         kappa_mid = 0.5d0*(kappa_lo + kappa_hi)
         if (abs(1.0d0 - kappa_mid*(1.0d0 - weights(0)))                  &
             + kappa_mid*rest .le. weight_sum_max) then
            kappa_lo = kappa_mid
         else
            kappa_hi = kappa_mid
         endif
      enddo
      kappa     = kappa_lo
      shortened = .true.
      end subroutine kappa_bound_of_weight_sum


      subroutine kappa_bound_of_positivity(n_cells, n_columns, g, step,   &
                     keep_fraction, kappa, j_bound, i_bound, from_zero)
      ! The largest kappa (not above the kappa given) with
      ! g + kappa step >= keep_fraction g for every fraction with g > 0,
      ! and kappa = 0 where a fraction with g = 0 has a negative step.
      ! j_bound, i_bound: the cell and column that set it (0 if none);
      ! from_zero: it was set by a zero fraction.
      integer, intent(in)    :: n_cells, n_columns
      real*8,  intent(in)    :: g(n_cells,n_columns), step(n_cells,n_columns)
      real*8,  intent(in)    :: keep_fraction
      real*8,  intent(inout) :: kappa
      integer, intent(out)   :: j_bound, i_bound
      logical, intent(out)   :: from_zero
      real*8  :: kappa_cell
      integer :: i, j

      j_bound = 0;  i_bound = 0;  from_zero = .false.
      do i = 1, n_columns
         do j = 1, n_cells
            if (.not. (step(j,i) .lt. 0.0d0)) cycle
            if (g(j,i) .gt. 0.0d0) then
               kappa_cell = (1.0d0 - keep_fraction)*g(j,i)/(-step(j,i))
            else
               kappa_cell = 0.0d0
            endif
            if (kappa_cell .lt. kappa) then
               kappa     = kappa_cell
               j_bound   = j
               i_bound   = i
               from_zero = .not. (g(j,i) .gt. 0.0d0)
            endif
         enddo
      enddo
      end subroutine kappa_bound_of_positivity


      subroutine mixed_composition_formed(n_cells, n_columns, g, step,    &
                     kappa, keep_fraction, f_mixed, outcome, j_bad, i_bad)
      ! THE CANDIDATE f = g + kappa step, by the expression the bounds and
      ! the trial particle count used, CHECKED AS REALIZED:
      !  - mixed_inadmissible where a fraction is not finite, is negative,
      !    or (where g > 0) fell below keep_fraction g by more than
      !    rounding (16 units of g); j_bad, i_bad name the first one;
      !  - mixed_equals_g where every fraction equals g (the step rounded
      !    away: no extra update to make);
      !  - mixed_formed otherwise.
      integer, intent(in)  :: n_cells, n_columns
      real*8,  intent(in)  :: g(n_cells,n_columns), step(n_cells,n_columns)
      real*8,  intent(in)  :: kappa, keep_fraction
      real*8,  intent(out) :: f_mixed(n_cells,n_columns)
      integer, intent(out) :: outcome, j_bad, i_bad
      real*8, parameter :: floor_rounding = 16.0d0*epsilon(1.0d0)
      logical :: changed
      integer :: i, j

      f_mixed = g + kappa*step
      outcome = mixed_formed
      j_bad   = 0;  i_bad = 0
      changed = .false.
      do i = 1, n_columns
         do j = 1, n_cells
            if (.not. (abs(f_mixed(j,i)) .le. huge(1.0d0)) .or.           &
                f_mixed(j,i) .lt. 0.0d0 .or.                              &
                (g(j,i) .gt. 0.0d0 .and. f_mixed(j,i) .lt.               &
                 keep_fraction*g(j,i)*(1.0d0 - floor_rounding))) then
               outcome = mixed_inadmissible
               j_bad   = j
               i_bad   = i
               return
            endif
            if (f_mixed(j,i) .ne. g(j,i)) changed = .true.
         enddo
      enddo
      if (.not. changed) outcome = mixed_equals_g
      end subroutine mixed_composition_formed

      end module composition_mixing
