      module wind_face_optical_depth
      ! THE RADIAL OPTICAL DEPTH OF THE WIND ABOVE THE MATCHING FACE, for the
      ! lower-atmosphere column that receives the stellar spectrum through
      ! the wind (src/utils/photochem_to_lower_profile.py,
      ! read_wind_face_optical_depth, format "EXHALE wind_face_optical_depth
      ! 1").
      !
      ! WHAT IS WRITTEN. <output_dir>/wind_face_optical_depth.txt, beside the
      ! Hydro_ioniz.txt / Ion_species.txt pair it is computed from.  Each
      ! data row is one wavelength bin [lambda_lo, lambda_hi) in nm and the
      ! radial continuum optical depth from the outer face r_edg(N) of the
      ! domain down to the base face r_edg(0), at the bin center:
      !     tau(lambda) = sum_s N_s sigma_s(E) + N_e sigma_T ,
      !     N_s = sum_{j=1..N} n_s(j) dr_j(j) R0 opa_pf(j) ,
      ! with E = h c / lambda.  The column rule is the wind's own
      ! (calc_column_dens, calc_column_dens_one, calc_column_dens_metals in
      ! utilities.f90): the cell-centred density of each physical cell times
      ! the full width of that cell between its two faces, the sum started
      ! at the outer face (the outer ghosts carry no column), opa_pf the
      ! opacity-model factor the wind's own columns carry (1 unless
      ! "Opacity model" is 'P').  N_s at the face is the wind's own N_s(1).
      !
      ! ABSORBERS AND CROSS SECTIONS, the wind's own:
      !   H I, He I 1^1S, He II, He 2^3S   photoion_sigma (opacity_models.f90,
      !                                    the run's opacity model; 'A' is
      !                                    cross_sec.f90 sigma, sigma_HeI,
      !                                    sigma_HeI23S);
      !   H2                               sigma_H2 (cross_sec.f90), the
      !                                    photoabsorption continuum above
      !                                    e_th_H2 only (zero longward of
      !                                    80.4 nm); the Lyman and Werner
      !                                    lines are NOT in the bins, they
      !                                    are stated as temperature layers
      !                                    (lyman_werner_lines) that the
      !                                    reader evaluates line by line;
      !   every photoionized metal stage   metal_photoion_sigma (cross_sec.f90,
      !   the run carries                  outer shell plus open subshells);
      !   free electrons                   Thomson, sigma_T below.
      ! The He I ground-singlet density is n(He I) - n(2^3S), as the wind
      ! forms it (he_ground_singlet_density).  Not included: the molecular
      ! ions H2+, H3+, HeH+ and the oxygen-chemistry carriers OH, H2O, CO,
      ! for which the wind carries no continuum cross section over these
      ! bins; the H I Lyman-series lines (Lyman alpha at 121.6 nm lies
      ! above the last bin; Lyman beta and higher lie inside the bins) and
      ! the He I resonance lines 1s2 - 1snp (58.4 nm and higher members):
      ! the bins carry the continua only, and these lines are absent.
      ! cross_sec.f90 and opacity_models.f90 return 1e-18 cm^2; that factor
      ! is applied here explicitly.
      !
      ! WAVELENGTH BINS.  1192 bins of 0.1 nm from 0.85 nm to 120.05 nm,
      ! centred on 0.9, 1.0, ..., 120.0 nm (the 0.1 nm samples of the
      ! campaign spectrum), and a last bin [120.05, 120.10] nm centred on
      ! 120.075 nm, so the bins end at 120.1 nm, the end of the band the
      ! format covers.  tau is the value at the bin centre, not a bin mean:
      ! a threshold inside a bin (H I at 91.18 nm in [91.15, 91.25)) is
      ! represented by the side of it the centre lies on, which is the side
      ! the spectrum sample at that centre lies on.
      !
      ! PUBLICATION.  The rows are written to <name>.part and renamed to the
      ! final name only when complete (rename(3)).  Any face file of an
      ! earlier state, and any partial file, is removed first, and the
      ! removal is checked.  Nothing is published, and the reason is printed
      ! on standard output (run.log) in a line beginning "NO VALID FACE FILE
      ! FOR THIS STATE", when: the earlier face or partial file cannot be
      ! removed (then a second line states that the EARLIER face REMAINS);
      ! an optical depth is non-finite or negative; the face radius is
      ! non-finite or non-positive; an H2 density is non-finite or
      ! negative, a cell carrying H2 has a non-finite or non-positive
      ! temperature, or an H2 layer a non-finite or non-positive column or
      ! temperature; a pair file cannot be read for its checksum; any open,
      ! write, close or rename fails (the partial file is then deleted and
      ! its removal checked).  The run continues in every case.
      ! BINDING.  The header names the pair by the rolling checksums of the
      ! two files AS WRITTEN (file_rolling_checksum, utilities.f90; the
      ! PAIR_CHECKSUM of conserved_state.txt), read back from disk here.  A
      ! consumer recomputes the checksums of the pair it uses and refuses a
      ! face that is absent, has a partial file beside it, or names another
      ! pair; that check, not the presence of a file, makes a face valid.
      use global_parameters
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
      use species_table, only: n_mion, mion_name, mion_isphot,         &
           mion_iphot, mion_stage
      use Cross_sections, only: sigma_H2, metal_photoion_sigma
      use opacity_models, only: photoion_sigma
      use composition, only: he_ground_singlet_density
      use utils, only: file_rolling_checksum
      use lower_atmosphere_profile, only: lap_in_use, lap_solution_id
      use build_stamp, only: build_git, build_dirty
      implicit none
      private
      public :: write_radial_optical_depth_above_face

      ! Thomson cross section [cm^2], CODATA 2018 (6.6524587321e-29 m^2).
      real*8, parameter :: sigma_thomson_cm2 = 6.6524587321d-25
      ! The unit of cross_sec.f90 and opacity_models.f90 [cm^2].
      real*8, parameter :: sigma_unit_cm2 = 1.0d-18
      ! Bin edges in units of 0.01 nm: the regular bins [85 + 10 k,
      ! 95 + 10 k], k = 0 .. 1191, then [12005, 12010].
      integer, parameter :: n_regular_bin = 1192
      integer, parameter :: n_face_bin = n_regular_bin + 1
      integer, parameter :: first_edge_cnm = 85
      integer, parameter :: last_edge_cnm = 12010
      ! Temperature layers of the H2 column for the Lyman-Werner lines:
      ! cells grouped by floor(ln T / ln 1.5), the column-weighted T of each
      ! group (the layer rule the reader's h2_lyman_werner_line_depth was
      ! built for).
      real*8, parameter :: h2_layer_temperature_ratio = 1.5d0

      interface
         function rename_c(old_path, new_path) bind(C, name='rename')    &
                  result(rc)
            import :: c_char, c_int
            character(kind=c_char), dimension(*), intent(in) :: old_path
            character(kind=c_char), dimension(*), intent(in) :: new_path
            integer(c_int) :: rc
         end function rename_c
      end interface

      contains

      subroutine write_radial_optical_depth_above_face(hydro_path,       &
                     ion_path, temp, nhi, nhii, nhei, nheii, nheiii,      &
                     nheiTR, nm, nmol)
      ! temp and the densities are the arrays of the pair just written, in
      ! code units (T0, n0); nmol (H2 H2+ H3+ HeH+) in cm^-3, present only
      ! for a molecular run.
      character(len=*), intent(in) :: hydro_path, ion_path
      real*8, dimension(1-Ng:N+Ng), intent(in) :: temp
      real*8, dimension(1-Ng:N+Ng), intent(in) :: nhi, nhii
      real*8, dimension(1-Ng:N+Ng), intent(in) :: nhei, nheii, nheiii
      real*8, dimension(1-Ng:N+Ng), intent(in) :: nheiTR
      real*8, dimension(1-Ng:N+Ng,n_mion), intent(in) :: nm
      real*8, dimension(1-Ng:N+Ng,4), intent(in), optional :: nmol

      character(len=8192) :: face_path, part_path
      character(len=1024) :: text
      real*8, dimension(1-Ng:N+Ng) :: he_singlet, free_e
      real*8 :: col_hi, col_hei, col_heii, col_hetr, col_h2, col_e
      real*8 :: col_metal(n_mion)
      real*8 :: wpath, lam_lo, lam_hi, lam_c, e_ph, s_metal, t_kelvin
      real*8 :: tau_hi, tau_hei, tau_heii, tau_hetr, tau_h2, tau_metal
      real*8 :: tau_e, tau_total, face_radius
      real*8 :: bin_tau(8,n_face_bin)
      real*8, allocatable :: layer_col(:), layer_tcol(:), layer_t(:)
      integer, allocatable :: layer_key(:)
      integer :: jc, k, im, iu, ios, n_layer, key, il
      integer(c_int) :: rc
      integer(8) :: ck_hydro, ck_ion
      logical :: there, molecular, face_gone, part_gone

      face_path = trim(output_dir)//'wind_face_optical_depth.txt'
      part_path = trim(face_path)//'.part'
      molecular = present(nmol) .and. thereis_mol

      ! ---- invalidate the face of an earlier state ----
      ! It must not survive beside this pair.  If it cannot be removed,
      ! nothing is written and the failure is stated (report_no_valid_face).
      call remove_file(trim(part_path), part_gone)
      call remove_file(trim(face_path), face_gone)
      if (.not. face_gone) then
         call report_no_valid_face('the face file of an earlier state'//   &
              ' could not be removed', trim(face_path), .true.)
         return
      endif
      if (.not. part_gone) then
         call report_no_valid_face('a partial face file '//              &
              trim(part_path)//' could not be removed', trim(face_path),   &
              .false.)
         return
      endif

      ! ---- the densities of the absorbers [cm^-3] ----
      he_singlet = 0.0d0
      if (thereis_He) then
         if (thereis_HeITR) then
            he_singlet = he_ground_singlet_density(nhei, nheiTR)*n0
         else
            he_singlet = nhei*n0
         endif
      endif
      ! Every free electron of the state: the electrons of H II, He II,
      ! He III, of every metal stage and of the molecular ions.
      free_e = nhii*n0
      if (thereis_He) free_e = free_e + (nheii + 2.0d0*nheiii)*n0
      if (thereis_metals) then
         do im = 1,n_mion
            if (mion_stage(im) .gt. 0)                                    &
               free_e = free_e + dble(mion_stage(im))*nm(:,im)*n0
         enddo
      endif
      if (molecular) free_e = free_e + nmol(:,2) + nmol(:,3) + nmol(:,4)

      ! ---- radial columns above the base face, the wind's rule ----
      col_hi = 0.0d0;  col_hei = 0.0d0;  col_heii = 0.0d0
      col_hetr = 0.0d0;  col_h2 = 0.0d0;  col_e = 0.0d0
      col_metal = 0.0d0
      do jc = N,1,-1
         wpath = dr_j(jc)*R0*opa_pf(jc)
         col_hi = col_hi + nhi(jc)*n0*wpath
         if (thereis_He) then
            col_hei  = col_hei  + he_singlet(jc)*wpath
            col_heii = col_heii + nheii(jc)*n0*wpath
            if (thereis_HeITR) col_hetr = col_hetr + nheiTR(jc)*n0*wpath
         endif
         if (molecular) col_h2 = col_h2 + nmol(jc,1)*wpath
         if (thereis_metals) then
            do im = 1,n_mion
               if (.not. mion_isphot(im)) cycle
               col_metal(im) = col_metal(im) + nm(jc,im)*n0*wpath
            enddo
         endif
         ! Scattering by free electrons is not a photoionization cross
         ! section and carries no opacity-model factor.
         col_e = col_e + free_e(jc)*dr_j(jc)*R0
      enddo

      ! ---- the bins ----
      do k = 1,n_face_bin
         call face_bin_edges_nm(k, lam_lo, lam_hi)
         lam_c = 0.5d0*(lam_lo + lam_hi)
         e_ph = hp_eV*c_light/(lam_c*1.0d-7)
         tau_hi = col_hi*photoion_sigma('HI', e_ph)*sigma_unit_cm2
         tau_hei = 0.0d0;  tau_heii = 0.0d0;  tau_hetr = 0.0d0
         if (thereis_He) then
            tau_hei  = col_hei *photoion_sigma('HeI',  e_ph)*sigma_unit_cm2
            tau_heii = col_heii*photoion_sigma('HeII', e_ph)*sigma_unit_cm2
            if (thereis_HeITR) tau_hetr =                                 &
               col_hetr*photoion_sigma('HeITR', e_ph)*sigma_unit_cm2
         endif
         tau_h2 = 0.0d0
         if (molecular) tau_h2 = col_h2*sigma_H2(e_ph)*sigma_unit_cm2
         tau_metal = 0.0d0
         if (thereis_metals) then
            do im = 1,n_mion
               if (.not. mion_isphot(im)) cycle
               s_metal = metal_photoion_sigma(mion_iphot(im), e_ph)
               tau_metal = tau_metal + col_metal(im)*s_metal*sigma_unit_cm2
            enddo
         endif
         tau_e = col_e*sigma_thomson_cm2
         tau_total = tau_hi + tau_hei + tau_heii + tau_hetr + tau_h2      &
                   + tau_metal + tau_e
         bin_tau(:,k) = [tau_total, tau_hi, tau_hei, tau_heii, tau_hetr,  &
                         tau_h2, tau_metal, tau_e]
      enddo
      if (.not. all(ieee_is_finite(bin_tau)) .or. any(bin_tau .lt. 0.0d0)) then
         call report_no_valid_face('a non-finite or negative optical'//    &
              ' depth', trim(face_path), .false.)
         return
      endif
      face_radius = r_edg(0)*R0
      if (.not. (ieee_is_finite(face_radius) .and. face_radius .gt. 0.0d0)) then
         call report_no_valid_face('a non-finite or non-positive face'//   &
              ' radius', trim(face_path), .false.)
         return
      endif

      ! ---- the H2 temperature layers ----
      ! Every physical cell must carry a finite, non-negative H2 density,
      ! and every cell that carries H2 a finite, positive temperature,
      ! BEFORE the temperature group floor(ln T / ln 1.5) is formed; every
      ! layer must then have a finite, positive column and temperature.
      n_layer = 0
      if (molecular) then
         do jc = 1,N
            if (.not. (ieee_is_finite(nmol(jc,1)) .and.                   &
                       nmol(jc,1) .ge. 0.0d0)) then
               call report_no_valid_face('a non-finite or negative H2'//   &
                    ' density', trim(face_path), .false.)
               return
            endif
            if (nmol(jc,1) .eq. 0.0d0) cycle
            t_kelvin = temp(jc)*T0
            if (.not. (ieee_is_finite(t_kelvin) .and. t_kelvin .gt. 0.0d0)) then
               call report_no_valid_face('a non-finite or non-positive'//  &
                    ' temperature in a cell carrying H2', trim(face_path), &
                    .false.)
               return
            endif
         enddo
         allocate(layer_key(N), layer_col(N), layer_tcol(N), layer_t(N))
         do jc = 1,N
            if (.not. (nmol(jc,1) .gt. 0.0d0)) cycle
            ! A cell whose H2 column underflows to zero (a subnormal
            ! density) adds nothing to any layer and forms none.
            wpath = nmol(jc,1)*dr_j(jc)*R0*opa_pf(jc)
            if (.not. (wpath .gt. 0.0d0)) cycle
            key = floor(log(temp(jc)*T0)/log(h2_layer_temperature_ratio))
            il = findloc(layer_key(1:n_layer), key, dim=1)
            if (il .eq. 0) then
               n_layer = n_layer + 1
               il = n_layer
               layer_key(il) = key
               layer_col(il) = 0.0d0
               layer_tcol(il) = 0.0d0
            endif
            layer_col(il)  = layer_col(il)  + wpath
            layer_tcol(il) = layer_tcol(il) + wpath*temp(jc)*T0
         enddo
         call order_layers_by_key(n_layer, layer_key, layer_col, layer_tcol)
         do il = 1,n_layer
            ! The column is checked before it divides.
            if (.not. (ieee_is_finite(layer_col(il)) .and.                &
                       layer_col(il) .gt. 0.0d0 .and.                     &
                       ieee_is_finite(layer_tcol(il)) .and.               &
                       layer_tcol(il) .gt. 0.0d0)) then
               call report_no_valid_face('an H2 Lyman-Werner layer with'// &
                    ' a non-finite or non-positive column or temperature', &
                    trim(face_path), .false.)
               return
            endif
            layer_t(il) = layer_tcol(il)/layer_col(il)
            if (.not. (ieee_is_finite(layer_t(il)) .and.                  &
                       layer_t(il) .gt. 0.0d0)) then
               call report_no_valid_face('an H2 Lyman-Werner layer with'// &
                    ' a non-finite or non-positive column or temperature', &
                    trim(face_path), .false.)
               return
            endif
         enddo
      endif

      ! ---- the pair as written ----
      ! file_rolling_checksum returns -1 for a file it cannot read; a face
      ! that cannot name its pair is not published.
      ck_hydro = file_rolling_checksum(hydro_path)
      ck_ion   = file_rolling_checksum(ion_path)
      if (ck_hydro .lt. 0 .or. ck_ion .lt. 0) then
         call report_no_valid_face('the Hydro_ioniz/Ion_species pair '//   &
              trim(hydro_path)//' '//trim(ion_path)//' cannot be read'//   &
              ' for its checksum', trim(face_path), .false.)
         return
      endif

      ! ---- write the partial file ----
      ! Every record goes through put_line, which stops at the first I/O
      ! failure (ios /= 0) and leaves ios set; the partial file is then
      ! deleted (discard_partial_file).
      open(newunit=iu, file=trim(part_path), status='replace',           &
           action='write', iostat=ios)
      if (ios .ne. 0) then
         call discard_partial_file(iu, .false., trim(part_path), text)
         call report_no_valid_face('the partial file '//trim(part_path)//  &
              ' cannot be opened'//trim(text), trim(face_path), .false.)
         return
      endif
      call put_line(iu, '# EXHALE wind_face_optical_depth 1', ios)
      call put_line(iu, '# producer EXHALE write_radial_optical_depth'//  &
           '_above_face build '//trim(build_git)//' '//trim(build_dirty),  &
           ios)
      call put_line(iu, '# state_pair '//trim(basename(hydro_path))//' '//&
           trim(basename(ion_path)), ios)
      write(text,'(A,2(1X,I0),A)') '# state_pair_checksum', ck_hydro,     &
           ck_ion, ' (file_rolling_checksum of the two files as written)'
      call put_line(iu, trim(text), ios)
      write(text,'(A,ES24.16E3)') '# face_radius_cm ', face_radius
      call put_line(iu, trim(text), ios)
      write(text,'(A,I0)') '# grid_cells ', N
      call put_line(iu, trim(text), ios)
      call put_line(iu, '# path radial, from the outer face r_edg(N) to'// &
           ' the base face r_edg(0)', ios)
      call put_line(iu, '# column_rule N_s = sum over physical cells'//   &
           ' j=1..N of n_s(j) dr_j(j) R0 opa_pf(j) (cell-centred'//       &
           ' density, full cell width; electrons without opa_pf)', ios)
      write(text,'(A,F8.6)') '# dayside_dilution ', dayside_dilution()
      call put_line(iu, trim(text), ios)
      ! The lower profile the wind consumed, or none.
      if (lap_in_use .and. len_trim(lap_solution_id) .gt. 0) then
         call put_line(iu, '# lower_profile_solution_id '//               &
              trim(lap_solution_id), ios)
      else
         call put_line(iu, '# lower_profile_solution_id none', ios)
      endif
      call put_line(iu, '# opacity_model '//opacity_model, ios)
      call put_line(iu, '# sigma_unit cross_sec.f90 and opacity_models'//  &
           '.f90 return 1e-18 cm^2, multiplied by 1e-18 here; Thomson'//   &
           ' 6.6524587321e-25 cm^2', ios)
      call put_line(iu, '# bins 0.1 nm from 0.85 to 120.05 nm and'//      &
           ' [120.05, 120.10] nm; tau at the bin centre', ios)
      call put_line(iu, '# not_included H I Lyman-series lines (Lyman'//  &
           ' alpha, Lyman beta and higher); He I resonance lines 1s2 -'//  &
           ' 1snp (58.4 nm and higher members); H2 Lyman-Werner lines'//   &
           ' (layers below); H2+ H3+ HeH+ OH H2O CO', ios)
      call put_column(iu, 'HI', col_hi, ios)
      call put_column(iu, 'HeI_singlet', col_hei, ios)
      call put_column(iu, 'HeII', col_heii, ios)
      call put_column(iu, 'HeTR', col_hetr, ios)
      call put_column(iu, 'H2', col_h2, ios)
      call put_column(iu, 'e', col_e, ios)
      if (thereis_metals) then
         do im = 1,n_mion
            if (.not. mion_isphot(im)) cycle
            call put_column(iu, trim(mion_name(im)), col_metal(im), ios)
         enddo
      endif
      do il = 1,n_layer
         write(text,'(A,ES24.16E3,A,ES24.16E3)')                          &
              '# lyman_werner_lines H2 N_H2_cm2 ', layer_col(il),          &
              ' T_H2_K ', layer_t(il)
         call put_line(iu, trim(text), ios)
      enddo
      call put_line(iu, '# columns lambda_lo[nm] lambda_hi[nm] tau_total'//&
           ' tau_HI tau_HeI tau_HeII tau_HeTR tau_H2 tau_metals tau_e', ios)
      do k = 1,n_face_bin
         call face_bin_edges_nm(k, lam_lo, lam_hi)
         write(text,'(F8.2,1X,F8.2,8(1X,ES24.16E3))') lam_lo, lam_hi,      &
              bin_tau(:,k)
         call put_line(iu, trim(text), ios)
      enddo
      if (ios .eq. 0) close(iu, iostat=ios)
      if (ios .ne. 0) then
         call discard_partial_file(iu, .true., trim(part_path), text)
         call report_no_valid_face('writing or closing the partial file'//&
              ' failed'//trim(text), trim(face_path), .false.)
         return
      endif

      ! ---- publish ----
      rc = rename_c(trim(part_path)//c_null_char,                         &
                    trim(face_path)//c_null_char)
      if (rc .ne. 0) then
         call discard_partial_file(iu, .false., trim(part_path), text)
         call report_no_valid_face('the rename of the partial file'//      &
              ' failed'//trim(text), trim(face_path), .false.)
         return
      endif
      inquire(file=trim(face_path), exist=there)
      if (.not. there) then
         call report_no_valid_face('the face file is absent after the'//   &
              ' rename', trim(face_path), .false.)
         return
      endif
      write(*,'(A,I0,A)') ' (wind_face_optical_depth) wrote '//            &
           trim(face_path)//' (', n_face_bin, ' bins)'

      end subroutine write_radial_optical_depth_above_face


      subroutine put_line(iu, line, ios)
      ! One record, written only while no earlier record has failed.
      integer, intent(in) :: iu
      character(len=*), intent(in) :: line
      integer, intent(inout) :: ios
      if (ios .ne. 0) return
      write(iu,'(A)', iostat=ios) line
      end subroutine put_line


      subroutine put_column(iu, absorber, column, ios)
      integer, intent(in) :: iu
      character(len=*), intent(in) :: absorber
      real*8, intent(in) :: column
      integer, intent(inout) :: ios
      character(len=128) :: line
      write(line,'(A,ES24.16E3)') '# column_'//absorber//'_cm2 ', column
      call put_line(iu, trim(line), ios)
      end subroutine put_column


      subroutine discard_partial_file(iu, unit_may_be_open, path, note)
      ! Delete the partial file after a failure: when the unit may still be
      ! connected (unit_may_be_open; the caller opened it and it was not
      ! closed successfully), ask INQUIRE whether it is and close it with
      ! status 'delete'; then remove the file by name if it is still there.
      ! The unit number is never tested by its sign: OPEN(NEWUNIT=) returns
      ! negative numbers.  note returns '' when the partial file is gone
      ! and its unit closed, or a clause stating what remains.
      integer, intent(in) :: iu
      logical, intent(in) :: unit_may_be_open
      character(len=*), intent(in) :: path
      character(len=*), intent(out) :: note
      integer :: ios_c
      logical :: gone, connected
      connected = .false.
      if (unit_may_be_open) then
         inquire(unit=iu, opened=connected, iostat=ios_c)
         if (ios_c .ne. 0) connected = .false.
         if (connected) then
            close(iu, status='delete', iostat=ios_c)
            inquire(unit=iu, opened=connected, iostat=ios_c)
            if (ios_c .ne. 0) connected = .false.
         endif
      endif
      call remove_file(path, gone)
      note = ''
      if (.not. gone) note = '; THE PARTIAL FILE '//path//                &
                             ' COULD NOT BE REMOVED'
      if (connected) note = trim(note)//'; ITS UNIT COULD NOT BE CLOSED'
      end subroutine discard_partial_file


      subroutine report_no_valid_face(reason, face_path, earlier_remains)
      ! The statement, on standard output (run.log), that this state has no
      ! valid face file.  The run continues: the face is a product for the
      ! lower column, not a part of the wind solution.  A consumer binds a
      ! face to its Hydro_ioniz/Ion_species pair by state_pair_checksum and
      ! must refuse a face that is absent or names another pair.
      character(len=*), intent(in) :: reason, face_path
      logical, intent(in) :: earlier_remains
      write(*,'(A)') ' (wind_face_optical_depth) NO VALID FACE FILE FOR'// &
           ' THIS STATE: '//reason//'.'
      if (earlier_remains) then
         write(*,'(A)') ' (wind_face_optical_depth) THE FACE FILE OF AN'// &
              ' EARLIER STATE REMAINS at '//face_path//'; its'//           &
              ' state_pair_checksum names another Hydro_ioniz/Ion_species'//&
              ' pair and it must be refused.'
      else
         write(*,'(A)') ' (wind_face_optical_depth) no face file exists'//&
              ' at '//face_path//'.'
      endif
      end subroutine report_no_valid_face


      subroutine face_bin_edges_nm(k, lam_lo, lam_hi)
      ! Edges [nm] of bin k, from integer hundredths of a nanometre so that
      ! adjacent bins share their edge exactly.
      integer, intent(in) :: k
      real*8, intent(out) :: lam_lo, lam_hi
      integer :: lo_cnm, hi_cnm
      lo_cnm = first_edge_cnm + 10*(k - 1)
      hi_cnm = min(lo_cnm + 10, last_edge_cnm)
      lam_lo = dble(lo_cnm)*1.0d-2
      lam_hi = dble(hi_cnm)*1.0d-2
      end subroutine face_bin_edges_nm


      subroutine order_layers_by_key(n_layer, layer_key, layer_col,      &
                                     layer_tcol)
      ! Insertion sort of the H2 layers into ascending temperature group.
      integer, intent(in) :: n_layer
      integer, intent(inout) :: layer_key(:)
      real*8, intent(inout) :: layer_col(:), layer_tcol(:)
      integer :: a, b, kk
      real*8 :: c1, c2
      do a = 2,n_layer
         kk = layer_key(a);  c1 = layer_col(a);  c2 = layer_tcol(a)
         b = a - 1
         do while (b .ge. 1)
            if (layer_key(b) .le. kk) exit
            layer_key(b+1) = layer_key(b)
            layer_col(b+1) = layer_col(b)
            layer_tcol(b+1) = layer_tcol(b)
            b = b - 1
         enddo
         layer_key(b+1) = kk;  layer_col(b+1) = c1;  layer_tcol(b+1) = c2
      enddo
      end subroutine order_layers_by_key


      subroutine remove_file(path, gone)
      ! Remove a file by name; gone states whether no file of that name
      ! exists afterwards (checked, not assumed: a read-only directory or a
      ! directory of that name leaves it in place).
      character(len=*), intent(in) :: path
      logical, intent(out) :: gone
      integer :: iu, ios
      logical :: there, connected
      inquire(file=path, exist=there)
      if (there) then
         open(newunit=iu, file=path, status='old', iostat=ios)
         if (ios .eq. 0) then
            close(iu, status='delete', iostat=ios)
            ! A delete that fails may leave the unit connected; it is
            ! closed (kept) so that no descriptor remains.
            inquire(unit=iu, opened=connected, iostat=ios)
            if (ios .eq. 0 .and. connected) close(iu, iostat=ios)
         endif
         inquire(file=path, exist=there)
      endif
      gone = .not. there
      end subroutine remove_file


      function basename(path) result(name)
      character(len=*), intent(in) :: path
      character(len=len(path)) :: name
      integer :: slash
      slash = index(path, '/', back=.true.)
      name = path(slash+1:)
      end function basename

      end module wind_face_optical_depth
