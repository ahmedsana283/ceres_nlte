subroutine data_init_wrapper(in1)
  use mod_interface
  implicit none
  real(kind = 8), intent(in) :: in1
  call data_init(in1)
end subroutine data_init_wrapper



subroutine data_calc_wrapper(in1, in2, in3, in4, in5, in6, nin1, out1)
  use mod_interface
  implicit none
  integer(kind = 4), intent(in) :: nin1
  real(kind = 8), intent(in) :: in1, in2, in3, in4, in5, in6
  real(kind = 8), intent(out) :: out1(nin1)
  call data_calc(in1, in2, in3, in4, in5, in6, nin1, out1)
end subroutine data_calc_wrapper
