module mod_lines
  use mod_params_user
  use mod_nlte_cal
  implicit none
  ! Require for level populations transfer to python
  integer(kind = 4), parameter :: nreqlev(nsp) = (/0, 0, 0, 540/)
  integer(kind = 4), parameter :: reqlevbeg(nsp) = (/0, 0, 0, 1/)
  integer(kind = 4), parameter :: reqlevend(nsp) = (/0, 0, 0, 540/)
  integer(kind = 4), parameter :: reqlevtot = sum(nreqlev)
  integer(kind = 4) :: reqlev(reqlevtot)

  ! Required for line optical depth calculations
  integer(kind = 4), parameter :: splines(nsp) = (/1,1,1,2/)
  integer(kind = 4), parameter :: lineobs = sum(splines)
  real(kind = 8), parameter :: freqobs(lineobs) = (/492.160674d9, 1900.5370d9, 4744.67d9, 230.53800d9, 345.79600d9/)
  real(kind = 8), parameter :: sp_mass(nsp) = (/12.d0, 12.d0, 16.d0, 28.d0/)*amutog !g 
  integer(kind = 4), dimension(lineobs) :: reqradid, linelevl, linelevu
  real(kind = 8), dimension(lineobs) :: Aul, Bul, Blu, gu, gl, xu, xl, delnu, tau, flux
  real(kind = 8), dimension(radtot) :: xlrad, xurad, delnurad, tauconst, taurad, betarad, taupump, betapump, taupumpprev
  real(kind = 8) :: linewidth
  
  integer(kind = 4), parameter :: nblevs(nsp) = (/2, 2, 2, 3/)
  integer(kind = 4), parameter :: blevbeg(nsp) =  (/1, 1, 1, 2/)
  integer(kind = 4), parameter :: blevend(nsp) = (/2, 2, 2, 4/)
  integer(kind = 4), parameter :: blevtot = sum(nblevs)
  integer(kind = 4) :: blev(blevtot)
  integer(kind = 4) :: linesbeta(nsp), linetotbeta
  real(kind = 8), dimension(radtot) :: freqbeta
  integer(kind = 4), allocatable :: betaradid(:)
  contains
  
  
  
  subroutine set_reqlev(nl, lstart, lstop, nltot, ltot, ldesc)
    implicit none
    integer(kind = 4), dimension(nsp) :: nl, lstart, lstop, i1, i2
    integer(kind = 4) :: nltot, ltot(nltot), i, j, ct
    character(len = 10) :: ldesc
    
    i1 = 0
    i2 = 0
    ct = 1
    do i = 1, nsp
      do j = lstart(i), lstop(i)
        if(j.eq.0) exit
        ltot(ct) = j
        ct = ct+1
      enddo
    enddo
    !write(*,*) 'Number of levels for ', ldesc, nltot
    
    i1(1) = lstart(1)
    i2(1) = lstop(1)
    do i = 2,nsp
      i1(i) = i2(i-1) + 1
      i2(i) = i1(i) + nl(i)-1
    enddo
    
    !write(*,*) 'Lamda levels'
    !do i = 1,nsp
    !  if((i1(i).gt.i2(i)).or.(i1(i).eq.0)) cycle
    !  write(*,1) sp(i), ltot(i1(i):i2(i))
    !enddo
1   format(a3, 10000(i4))     

    ct = nl(1)
    do i = 2,nsp
      do j = 1, nl(i)
        ct = ct+1
        ltot(ct) = ltot(ct) + sum(nlev(1:i-1))
      enddo
    enddo
    
    !write(*,*) 'Corresponding level indexes'
    !do i = 1,nsp
    !  if((i1(i).gt.i2(i)).or.(i1(i).eq.0)) cycle
    !  write(*,1) sp(i), ltot(i1(i):i2(i))
    !enddo
  end subroutine
  
  
  
  subroutine lev_indx()
    implicit none
    character(len = 10) :: ldesc
    
    ldesc = 'levpop'
    call set_reqlev(nreqlev, reqlevbeg, reqlevend, reqlevtot, reqlev, ldesc)
  end subroutine 
  
  
  
  subroutine set_lineparams()
    implicit none
    integer(kind = 4) :: i, j, k, ct, lower(lineobs), upper(lineobs)
    
    reqradid = 0
    ct = 1
    do i = 1,nsp
      do j = 1,splines(i)
        do k = rbeg(i), rend(i)
          if(dabs(freqtran(k)-freqobs(ct)).le.1.d0) then
            reqradid(ct) = k
            !write(*,*) radid(k), k
            ct = ct+1
            exit
          endif
        enddo
      enddo
    enddo  

    do i = 1, lineobs
      Aul(i) = einst(reqradid(i))
      lower(i) = rad_l(reqradid(i))
      upper(i) = rad_u(reqradid(i))
    enddo
    
    ct = 1
    do i = 1, nsp
      do j = 1, splines(i)
        do k = lbeg(i), lend(i)
          if (levid(k).eq.lower(ct)) then
            linelevl(ct) = k
            exit
          endif
        enddo

        do k = lbeg(i), lend(i)
          if (levid(k).eq.upper(ct)) then
            linelevu(ct) = k
            exit
          endif
        enddo
        
        !linelevl(ct) = findloc(levid(lbeg(i):lend(i)), lower(ct), dim=1) + (lbeg(i)-1)
        !linelevu(ct) = findloc(levid(lbeg(i):lend(i)), upper(ct), dim=1) + (lbeg(i)-1)
        ct = ct+1
      enddo
    enddo
    gl = levwt(linelevl)
    gu = levwt(linelevu)
    Bul = Aul * ((c_cgs*c_cgs)/(2.d0*h_cgs*(freqobs**3.d0))) ! cm2 erg-1 s-1
    Blu = Bul * (gu/gl)
  end subroutine
  
  
  
  subroutine beta_levs()
    implicit none
    integer(kind = 4) :: i, j, k1, k2, f1, f2, lct, lcum, jarray(radtot)
    character(len = 10) :: ldesc
    
    ldesc = 'beta'
    !call set_reqlev(nblevs, blevbeg, blevend, blevtot, blev, ldesc)
    linesbeta = 0
    
    lcum = 0
    do i = 1,nsp
      lct = 0
      do j = rbeg(i), rend(i)
        f1 = 0
        f2 = 0
        
        do k1 = blevbeg(i), blevend(i)
          if(rad_u(j).eq.levid(k1)) then
            f1 = 1
          endif
          do k2 = blevbeg(i), blevend(i)
            if((rad_l(j).eq.levid(k2)).and.(f1.eq.1)) then
              f2 = 1
            endif
          enddo
        enddo
        
        if((f1.eq.1).and.(f2.eq.1)) then
          lct = lct + 1
          lcum = lcum+1
          freqbeta(lcum) = freqtran(j)
          jarray(lcum) = j
        endif
      enddo
      linesbeta(i) = lct
    enddo
    linetotbeta = sum(linesbeta)
    
    lct = 0
    do i = 1,nsp
      !write(*,*) sp(i)
      do j = 1, linesbeta(i)
        lct = lct+1
        !write(*,*) freqbeta(lct)/1.d9
      enddo
    enddo
    
    allocate(betaradid(linetotbeta))
    betaradid(:) = jarray(1:linetotbeta)
  end subroutine



  subroutine set_beta()
    implicit none
    integer(kind = 4) :: i, j, ct
    
    xlrad = levpop(levrad_l)
    xurad = levpop(levrad_u)
    
    do i = 1,nsp
      if(cool_indx(i).eq.-1) goto 10
      do j = rbeg(i), rend(i)
        delnurad(j) = (freqtran(j)/c_cgs) * dsqrt(4.d0*dlog(2.d0)) * linewidth
        !delnurad(j) = (freqtran(j)/c_cgs) * dsqrt(2.d0*k_cgs*Tgas/sp_mass(i))  ! Hz (units of frequency)
        tauconst(j) = (h_cgs*freqtran(j))/(4.d0*pi*delnurad(j)) * (xlrad(j)*Blurad(j)-xurad(j)*Bulrad(j))
        
        taurad(j) = tauconst(j) * Ncol_v
        
        if(taurad(j).le.0.d0) then
          betarad(j) = 1.d0
        elseif((taurad(j).gt.0.d0).and.(taurad(j).le.6.d-1)) then
          betarad(j) = 2.d0*(5.d-1 + (1.995d-1*dlog(taurad(j))-2.484d-1)*taurad(j) - 4.594d-2*(taurad(j)**2.d0))
        elseif((taurad(j).gt.6.d-1).and.(taurad(j).le.9.d0)) then
          betarad(j) = 2.d0*((1.d0-dexp(-1.422d0*taurad(j))) / (3.324d0*taurad(j)+2.852d-1*(taurad(j)**2.d0)))
        else
          betarad(j) = 2.d0*(1.999d-1/taurad(j) *((dlog(4.799d-1*taurad(j)))**(-4.195d-1)))
        endif
        
        taupump(j) = tauconst(j) * Ncol_r
        
        if(taupump(j).le.0.d0) then
          betapump(j) = 1.d0        
        elseif((taupump(j).gt.0.d0).and.(taupump(j).le.9.d-1)) then
          betapump(j) = 1.d0 - 3.989d-1*taupump(j) + 9.189d-2*(taupump(j)**2.d0) - 1.497d-2*(taupump(j)**3.d0)
        elseif((taupump(j).gt.9.d-1).and.(taupump(j).le.9.d0)) then
          betapump(j) = (1.d0-dexp(-6.437d-1*taupump(j))) / (6.295d-1*taupump(j)+7.008d-2*(taupump(j)**2.d0))
        else
          betapump(j) = 8.204d-1/taupump(j) *((dlog(3.367d-1*taupump(j)))**(-4.306d-1))
        endif
      enddo
10  enddo

    beta_esc = betarad
    beta_pmp = betapump
  end subroutine

end module

