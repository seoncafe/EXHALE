! Reproduce photochem_data:get_photolysis_xs_for_reaction using the
! interpolation library linked into the reviewed Photochem build.
subroutine action_spectrum(n, nx, ny, edge, x, sigma, y, yield, action, status) bind(C)
  use iso_c_binding
  use futils, only: interp, interp_discrete_to_bins
  implicit none
  integer(c_int), value :: n, nx, ny
  real(c_double), intent(in) :: edge(n+1), x(nx), sigma(nx), y(ny), yield(ny)
  real(c_double), intent(out) :: action(n)
  integer(c_int), intent(out) :: status
  real(c_double) :: center(n), branch(n)
  character(:), allocatable :: err
  call interp_discrete_to_bins(edge,x,sigma,action,'FillValue',tiny(1.d0),err)
  status = 1
  if (allocated(err)) return
  center = (edge(1:n)+edge(2:n+1))/2.d0
  call interp(center,y,yield,branch,ierr=status)
  if (status /= 0) return
  action = abs(action*branch) + sqrt(tiny(1.d0))
end subroutine
