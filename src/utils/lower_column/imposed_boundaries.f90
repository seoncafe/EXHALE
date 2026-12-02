! Read the configured boundary values without preparing or stepping the model.
subroutine imposed_boundaries(ptr,nq,kinds,values,status) bind(C)
  use iso_c_binding
  use photochem_evoatmosphere, only: EvoAtmosphere
  use photochem_enum, only: DensityBC, PressureBC, FluxBC, VelocityBC, VelocityDistributedFluxBC
  implicit none
  type(c_ptr), value :: ptr
  integer(c_int), value :: nq
  integer(c_int), intent(out) :: kinds(nq,2),status
  real(c_double), intent(out) :: values(nq,7)
  type(EvoAtmosphere), pointer :: pc
  integer :: i
  status=1
  if (.not.c_associated(ptr)) return
  call c_f_pointer(ptr,pc)
  if (pc%dat%nq /= nq) return
  values=0
  kinds(:,1)=pc%var%lowerboundcond
  kinds(:,2)=pc%var%upperboundcond
  do i=1,nq
    select case(kinds(i,1))
    case(DensityBC)
      values(i,1)=pc%var%lower_fix_den(i)
    case(PressureBC)
      values(i,2)=pc%var%lower_fix_press(i)
    case(VelocityBC,VelocityDistributedFluxBC)
      values(i,3)=pc%var%lower_vdep(i)
    end select
    if (kinds(i,1)==FluxBC .or. kinds(i,1)==VelocityDistributedFluxBC) values(i,4)=pc%var%lower_flux(i)
    if (kinds(i,1)==VelocityDistributedFluxBC) values(i,5)=pc%var%lower_dist_height(i)
    select case(kinds(i,2))
    case(VelocityBC)
      values(i,6)=pc%var%upper_veff(i)
    case(FluxBC)
      values(i,7)=pc%var%upper_flux(i)
    end select
  enddo
  status=0
end subroutine
