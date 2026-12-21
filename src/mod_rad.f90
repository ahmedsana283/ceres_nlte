module mod_rad
  use mod_params_user
  use mod_disk
  use mod_routines
  implicit none  
  integer(kind = 4) :: nstar, ndust, ndustR
  real(kind = 8), allocatable :: wavstar(:), fluxstar(:), freqstar(:)
  real(kind = 8), allocatable :: wavdust(:), fluxdust(:), freqdust(:)
  real(kind = 8), allocatable :: dustR0(:), dustRfac0(:)
  real(kind = 8) :: dustRfac
  
  contains  
  
  
  subroutine rad_star()
    implicit none
    integer(kind = 4) :: i, ios

    nstar = -1
    do
      read(filestar, *, iostat=ios)
      if (ios /= 0) exit
      nstar = nstar + 1
    end do
    rewind(filestar)
    
    if (nstar > -1) then
      read(filestar,*)
    else
      nstar = 0
    endif

    allocate(wavstar(nstar), fluxstar(nstar), freqstar(nstar))
    
    do i = 1,nstar
      read(filestar,*) wavstar(i), fluxstar(i) ! wavelength is in um and flux is in Jy
    enddo
    fluxstar = fluxstar*(d_earth**2.d0) ! flux in Jy at 1 au
    wavstar = wavstar/nmtoum ! wavelength in nm     

    wavstar = wavstar*nmtocm ! wavelength in cm
    fluxstar = fluxstar*Jytocgs ! flux in erg s-1 cm-2 Hz-1
    freqstar = c_cgs/wavstar
 
    freqstar = freqstar(nstar:1:-1) ! arranged in ascending order of frequency
    fluxstar = fluxstar(nstar:1:-1)
  end subroutine rad_star
  


  subroutine rad_isrf_fn(freqisrf_fn, Jisrf, nisrf_fn)
    implicit none
    integer(kind = 4) :: i, nisrf_fn
    real(kind = 8), dimension(nisrf_fn) :: freqisrf_fn, Jisrf, wavisrf_fn, nphotisrf_fn

    wavisrf_fn = (c_cgs/freqisrf_fn)/nmtocm  ! wavelength in nm

    do i = 1, nisrf_fn
      if(wavisrf_fn(i).lt.91.2d0) then
        nphotisrf_fn(i) = 0.d0
      else if(wavisrf_fn(i).le.200.d0) then
        nphotisrf_fn(i) = 3.2028d13*(wavisrf_fn(i)**(-3.d0))-5.1542d15*(wavisrf_fn(i)**(-4.d0)) &
                          +2.0546d17*(wavisrf_fn(i)**(-5.d0))
      else if(wavisrf_fn(i).gt.200.d0) then
        nphotisrf_fn(i) = 3.67d4*(wavisrf_fn(i)**(0.7d0))
      endif
    end do
    Jisrf = (nphotisrf_fn/Jytophot*wavisrf_fn)*Jytocgs ! flux in erg s-1 cm-2 Hz-1
    
  end subroutine
  
  
  
  subroutine rad_dust()
    implicit none
    integer(kind = 4) :: i, ios

    ndust = -1
    do 
      read(filedust, *, iostat=ios)
      if(ios /= 0) exit
      ndust = ndust+1
    end do
    rewind(filedust)

    if (ndust > -1) then
      read(filedust,*)
    else
      ndust = 0
    endif
    
    allocate(wavdust(ndust), fluxdust(ndust), freqdust(ndust))
    
    do i = 1,ndust
      read(filedust,*) wavdust(i), fluxdust(i) ! wavelength is in um and flux is in Jy
    end do
    
    wavdust = wavdust*umtocm ! wavelength in cm
    fluxdust = fluxdust*Jytocgs
    freqdust = c_cgs/wavdust    
    freqdust = freqdust(ndust:1:-1)
    fluxdust = fluxdust(ndust:1:-1)

    ! Radial dependence of dust SED:
    ndustR = -1
    ios = 0
    do 
      read(filedustRad, *, iostat=ios)
      if(ios /= 0) exit
      ndustR = ndustR+1
    end do
    rewind(filedustRad)
    allocate(dustR0(ndustR), dustRfac0(ndustR))

    read(filedustRad,*)
    do i = 1,ndustR
      read(filedustRad,*) dustR0(i), dustRfac0(i)
    enddo
  end subroutine rad_dust
  
  
  
  subroutine rad_cmb(freqcmb, Bcmb, ncmb)
    implicit none
    integer(kind = 4) :: ncmb, i
    real(kind = 8), dimension(ncmb) :: freqcmb, Bcmb
    
    do i = 1,ncmb
      Bcmb(i) = 2.d0*h_cgs*(freqcmb(i)**3.d0)/((c_cgs**2.d0)*(dexp(h_cgs*freqcmb(i)/(k_cgs*T_cmb))-1.d0))
    enddo
  end subroutine
  
  
  
  subroutine set_rad_field()
    implicit none
    
    call rad_star()
    call rad_dust()
  end subroutine
end module mod_rad


