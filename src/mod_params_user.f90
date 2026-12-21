module mod_params_user
  implicit none
  
  !Constants
  real(kind = 8), parameter :: c_cgs = 2.99792458d10 ! cm s-1
  real(kind = 8), parameter :: c_SI = 2.99792458d8 ! m s-1
  real(kind = 8), parameter :: h_cgs = 6.62607015d-27 ! erg s
  real(kind = 8), parameter :: h_SI = 6.62607015d-34 ! J s
  real(kind = 8), parameter :: k_cgs = 1.380649d-16 ! erg K^-1
  real(kind = 8), parameter :: pi = 4.d0*datan(1.d0)
  real(kind = 8), parameter :: T_cmb = 2.72548d0 ! K
  
  !Mass
  real(kind = 8), parameter :: amutog = 1.66053906892d-24 ! amu to g

  !Energy
  real(kind = 8), parameter :: eVtoerg = 1.602176634d-12 ! eV to erg
  real(kind = 8), parameter :: eVtoJ = 1.602176634d-19 ! eV to J
  real(kind = 8), parameter :: eVtocminv = 8065.543937349211d0 ! eV to cm-1
  real(kind = 8), parameter :: eVtominv = 806554.3937349211d0 ! eV to m-1
  
  !Length
  real(kind = 8), parameter :: Atonm = 1.d-1 ! A to nm
  real(kind = 8), parameter :: nmtocm = 1.d-7 ! nm to cm
  real(kind = 8), parameter :: nmtoum = 1.d-3 ! nm to um
  real(kind = 8), parameter :: umtocm = 1.d-4 ! um to cm
  real(kind = 8), parameter :: pctoau = 206264.8d0 ! pc to au
  real(kind = 8), parameter :: autocm = 1.4959787069100d13 ! au to cm
  
  !Radiation
  real(kind = 8), parameter :: Jytophot = 1.50918896d3 ! Jy/wavelength(in nm) to phot s-1 cm-2 nm-1 (or A-1 if wavelength is in A)
  real(kind = 8), parameter :: Jytocgs = 1.d-23 ! Jy to erg s-1 cm-2 Hz-1
  
  !Electron
  real(kind = 8), parameter :: me = 9.1093837139d-28, se = 5.d-1
  
  
  !Parameters for mod_rad
  integer(kind = 4), parameter :: filestar=101
  integer(kind = 4), parameter :: filedust=102
  integer(kind = 4), parameter :: filedustRad=103
  
  !Parameters for mod_nlte_cal 
  integer(kind = 4), parameter :: ncoolsp = 4
  character(len = 10), dimension(ncoolsp) :: coolant = (/'CI  ', 'CII ', 'OI  ', 'CO  '/)
  integer(kind = 4), parameter, dimension(ncoolsp) :: filelamda = (/111, 112, 113, 114/)
  
  integer(kind = 4), parameter, dimension(ncoolsp) :: nlev=(/306, 300, 186, 540/)
  integer(kind = 4), parameter :: levtot = sum(nlev)
  integer(kind = 4), parameter, dimension(ncoolsp) :: nrad=(/1616, 1433, 851, 7665/)
  integer(kind = 4), parameter :: radtot = sum(nrad)
  integer(kind = 4), parameter, dimension(ncoolsp) :: nprtnr=(/1, 1, 1, 1/)
  integer(kind = 4), parameter :: prtnrtot=sum(nprtnr)
  integer(kind = 4), parameter, dimension(prtnrtot) :: ncol=(/3, 7, 3, 2349/)
  integer(kind = 4), parameter :: coltot = sum(ncol)
  integer(kind = 4), parameter, dimension(prtnrtot) :: ntemp=(/9, 9, 5, 40/)
  integer(kind = 4), parameter :: tempmax = maxval(ntemp)
  
  ! Parameters for photorates
  integer(kind = 4), parameter :: npisp = 3
  character(len = 10), dimension(npisp) :: photsp = (/'CI', 'OI', 'CO'/)
  integer(kind = 4), parameter, dimension(npisp) :: filepi = (/201, 202, 203/)
  integer(kind = 4), parameter, dimension(npisp) :: npi = (/40, 651, 37/)

  ! Parameters for gas density
  integer(kind = 4), parameter :: nsp = 4
  character(len = 10), dimension(nsp) :: sp = (/'CI ', 'CII', 'OI ', 'CO '/)
  
  integer(kind = 4), parameter, dimension(ncoolsp) :: cool_indx = (/-1, -1, -1, 4/)
  integer(kind = 4), parameter, dimension(npisp) :: phot_indx = (/1, 3, 4/)
  integer(kind = 4), parameter, dimension(nsp) :: sp_indx = (/1, 2, 3, 4/)
  
end module mod_params_user
