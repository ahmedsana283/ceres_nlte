module mod_interface
  use mod_params_user
  use mod_disk
  use mod_rad
  use mod_nlte_cal
  use mod_lines
  implicit none
  contains
  
  
  subroutine data_init(in1)
    implicit none
    integer(kind = 4) :: i, in2, in3
    real (kind = 8) :: in1
    !real(kind = 8), dimension(in3) :: in4, in5, in6

    open(unit=filestar, file='in_radfield_star.d')
    open(unit=filedust, file='in_radfield_dust.d')
    open(unit=filedustRad, file='in_radial_sed_dust.d')
  
    open(unit=filelamda(4), file='in_lamda_CO.d')

    d_earth = in1*pctoau
    call set_rad_field()
    
    ! setup for cooling
    call set_nlte_subarrays()
    do i=1, ncoolsp
      call read_lamdafile(i)
    enddo  
    call set_collevE()

    call interp_radfield()
    call lev_indx()
    call set_radlevs()

    !call beta_levs()
    !write(*,*) 'Initialization done'
    !do i = 1,radtot
    !  write(10,*) freqtran(i), Bcmb(i), Jstar(i), Jdust(i), Jisrf(i)!/(4.d0*pi)
    !enddo

  end subroutine data_init

  
  
  subroutine data_calc(in1, in2, in3, in4, in5, in6, nin1, out1)
    implicit none
    integer(kind = 4) :: nin1, i, j, iter=60
    real(kind = 8) :: in1, in2, in3, in4, in5, in6, out1(nin1)
    real(kind = 8) :: levprev(levtot), rtol, atol

    d_star = in1
    Tgas = in2
    nelec = in3
    Ncol_r = in4
    Ncol_v = in5
    linewidth = in6
    rtol = 1.d-4
    atol = 1.d-10

    taupump = 0.d0
    taupumpprev = 0.d0
    beta_esc = 1.d0
    beta_pmp = 1.d0
    levpop = 0.d0

    do i = 1, iter
      levprev = levpop
      call set_nlte_radfield()
      call set_beta()
      call set_radmatrix()
      call set_colrates()
      call set_colmatrix(nelec)
      call cal_fracpop()
      
      if (all(abs(levpop - levprev) .le. rtol*abs(levpop) + atol)) exit
    end do
    out1(1:reqlevtot) = [(levpop(reqlev(j)), j = 1, reqlevtot)]
    if(i>iter) write(*,*) 'For given tolerance, could not converge after', iter, 'iterations'

  end subroutine
  
  
end module mod_interface 
