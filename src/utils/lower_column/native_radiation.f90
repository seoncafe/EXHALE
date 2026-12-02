! Private diagnostic: optical assembly copied from native photorates.
subroutine radiation_sizes(ptr,nabs,nw) bind(C)
 use iso_c_binding
 use photochem_evoatmosphere, only: EvoAtmosphere
 implicit none
 type(c_ptr), value :: ptr
 integer(c_int),intent(out)::nabs,nw
 type(EvoAtmosphere),pointer::pc
 call c_f_pointer(ptr,pc)
 nabs=size(pc%dat%absorp_xs)
 nw=pc%dat%nw
end subroutine
subroutine native_radiation(ptr,nz,nw,nabs,gas_tau,sigma,indices,tau_in,w0_in,gt_in, &
 fup,fdn,actinic,absorption_components,status) bind(C)
 use iso_c_binding
 use photochem_evoatmosphere, only: EvoAtmosphere
 use photochem_data, only: PhotochemData
 use photochem_vars, only: PhotochemVars
 use photochem_const, only: dp,pi
 use native_radtran_faces, only: two_stream
 implicit none
 type(c_ptr),value::ptr
 integer(c_int),value::nz,nw,nabs
 real(c_double),intent(out)::gas_tau(nz,nw,nabs),sigma(nabs,nw)
 integer(c_int),intent(out)::indices(nabs),status
 real(c_double),intent(out)::tau_in(nz,nw),w0_in(nz,nw),gt_in(nz,nw)
 real(c_double),intent(out)::fup(nz+1,nw),fdn(nz+1,nw),actinic(nz+1,nw)
 real(c_double),intent(out)::absorption_components(nz,nw,3)
 type(EvoAtmosphere),pointer::pc
 type(PhotochemData),pointer::dat
 type(PhotochemVars),pointer::var
 real(dp),pointer::densities(:,:),tauc(:,:),w0c(:,:),g0c(:,:)
 real(dp)::tausg(nz),taua(nz),tau(nz),w0(nz),gt(nz)
 real(dp)::taup(nz),tausp(nz),tau_custom(nz),tausc(nz)
 real(dp),allocatable::tausp_1(:,:)
 real(dp)::amean(nz+1),surf_rad,taup_1,gt_1,u0
 integer::l,i,j,k,n,ie,ierr,ierrs
 call c_f_pointer(ptr,pc)
 dat=>pc%dat
 var=>pc%var
 densities=>pc%wrk%densities
 tauc=>pc%wrk%tauc
 w0c=>pc%wrk%w0c
 g0c=>pc%wrk%g0c
 allocate(tausp_1(dat%np,nz))
 status=0
 do i=1,nabs
  sigma(i,:)=dat%absorp_xs(i)%xs
  indices(i)=dat%absorp_xs(i)%sp_ind
 enddo
    u0 = cos(var%solar_zenith*pi/180.0_dp)

    ierrs = 0

    ierr = 0

    do l = 1,dat%nw
      
      ! rayleigh scattering
      tausg = 0.0_dp
      do i = 1,dat%nray
        j = dat%raynums(i)
        do k = 1,var%nz
          n = var%nz+1-k
          tausg(n) = tausg(n) + dat%sigray(i,l)*densities(j,k)*var%dz(k)
        enddo
      enddo
      
      ! Photoabsorption
      taua = 0.0_dp
      do i = 1,size(dat%absorp_xs)
        j = dat%absorp_xs(i)%sp_ind
        do k = 1,var%nz
          n = var%nz+1-k
          gas_tau(k,l,i)=dat%absorp_xs(i)%xs(l)*densities(j,k)*var%dz(k)
          taua(n) = taua(n) + gas_tau(k,l,i)
        enddo
      enddo

      ! Custom absorption
      do k = 1,var%nz
        n = var%nz+1-k
        tau_custom(n) = tauc(k,l)
        tausc(n) = w0c(k,l)*tauc(k,l)
      enddo
      
      ! particles
      taup = 0.0_dp
      tausp = 0.0_dp
      tausp_1 = 0.0_dp
      do k = 1,var%nz
        n = var%nz+1-k
        do i = 1,dat%np
          if (var%particle_xs(i)%ThereIsData) then
            taup_1 = var%particle_xs(i)%qext(k,l)*pi*var%particle_radius(i,k)**2 &
                     *densities(i,k)*var%dz(k)
            taup(n) = taup(n) + taup_1
            tausp_1(i,n) = var%particle_xs(i)%w0(k,l)*taup_1
            tausp(n) = tausp(n) + tausp_1(i,n)
          endif
        enddo
      enddo
      gt = 0.0_dp
      do k = 1,var%nz
        n = var%nz+1-k
        gt_1 = 0.0_dp
        if (tausp(n) + tausg(n) + tausc(n) > 0.0_dp) then
          do i = 1,dat%np
            if (var%particle_xs(i)%ThereIsData) then
              gt_1 = gt_1 + var%particle_xs(i)%gt(k,l)*tausp_1(i,n) &
                      /(tausp(n) + tausg(n) + tausc(n))
            endif
          enddo
          gt_1 = gt_1 + g0c(k,l)*tausc(n)/(tausp(n) + tausg(n) + tausc(n)) ! Custom opacity
        endif
        gt(n) = min(gt_1,0.999999e0_dp)
      enddo
      
      ! sum of all contributions
      tau = tausg + taua + taup + tau_custom

      do i = 1,var%nz
        if (tau(i) > 0.0_dp) then
          w0(i) = min(0.99999e0_dp,(tausg(i) + tausp(i) + tausc(i))/tau(i))
        else
          ! A completely transparent layer has no scattering contribution.
          w0(i) = 0.0_dp
        endif
      enddo
      
      absorption_components(:,l,1)=taua
      absorption_components(:,l,2)=taup-tausp+tau_custom-tausc
      absorption_components(:,l,3)=tau*(1-w0)-sum(absorption_components(:,l,1:2),dim=2)
      tau_in(:,l)=tau
      w0_in(:,l)=w0
      gt_in(:,l)=gt
      call two_stream(var%nz,tau,w0,gt,u0,var%surface_albedo,amean,surf_rad,ie,fup(:,l),fdn(:,l))
      actinic(:,l)=amean
      status=status+ie
    enddo
end subroutine
