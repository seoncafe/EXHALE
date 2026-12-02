! Read the actual prepared native coefficients. No duplicated transport physics.
subroutine copy_transport(ptr,nq,nz,npq,coef,u,wfall,bounds,bc,status) bind(C)
  use iso_c_binding
  use photochem_evoatmosphere, only: EvoAtmosphere
  implicit none
  type(c_ptr), value :: ptr
  integer(c_int), value :: nq,nz,npq
  real(c_double), intent(out) :: coef(nq,nz,6),u(nq,nz),wfall(npq,nz),bounds(nq,5)
  integer(c_int), intent(out) :: bc(nq,2),status
  type(EvoAtmosphere), pointer :: pc
  call c_f_pointer(ptr,pc)
  status=1
  if (pc%dat%nq/=nq.or.pc%var%nz/=nz.or.pc%dat%npq/=npq) return
  coef(:,:,1)=pc%wrk%DU
  coef(:,:,2)=pc%wrk%DD
  coef(:,:,3)=pc%wrk%DL
  coef(:,:,4)=pc%wrk%ADU
  coef(:,:,5)=pc%wrk%ADD
  coef(:,:,6)=pc%wrk%ADL
  u=pc%wrk%usol
  wfall=pc%wrk%wfall
  bounds(:,1)=pc%wrk%lower_vdep_copy
  bounds(:,2)=pc%wrk%upper_veff_copy
  bounds(:,3)=pc%var%lower_flux
  bounds(:,4)=pc%var%upper_flux
  bounds(:,5)=pc%var%lower_fix_press
  bc(:,1)=pc%var%lowerboundcond
  bc(:,2)=pc%var%upperboundcond
  status=0
end subroutine
