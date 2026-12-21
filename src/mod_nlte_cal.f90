module mod_nlte_cal
  use mod_params_user
  use mod_disk
  use mod_routines
  use mod_rad
  implicit none
  
  integer(kind = 4), dimension(ncoolsp) :: lbeg, lend, rbeg, rend, ibeg, iend
  integer(kind = 4), dimension(prtnrtot) :: cbeg, cend
  integer(kind = 4), dimension(levtot) :: levid
  integer(kind = 4), dimension(radtot) :: radid, rad_u, rad_l, levrad_u, levrad_l
  integer(kind = 4), dimension(coltot) :: colid, col_u, col_l, col_usup, col_lsup
  
  real(kind = 8), dimension(levtot) :: levE, levwt, levpop
  real(kind = 8), dimension(radtot) :: einst, freqtran, beta_esc, grad_u, grad_l, Bulrad, Blurad, beta_pmp
  real(kind = 8), dimension(radtot) :: Bcmb, Jstar, Jisrf, Jdust, Jnlte, Jrest
  real(kind = 8), dimension(prtnrtot, tempmax) :: coltemp
  real(kind = 8), dimension(coltot, tempmax) :: colrate
  real(kind = 8), dimension(coltot) :: coldexrate, colexrate, Ecol_u, Ecol_l, cool_rate
  
  real(kind = 8), dimension(levtot, levtot) :: Anlte, Bulnlte, Blunlte, Cnlte
  real(kind = 8) :: cool_col(prtnrtot), cool_sp(ncoolsp)
  
  ! parameters for CO collision rates
  integer(kind = 4), parameter :: rotmaxCO = 30
  real(kind = 8), parameter :: B0CO=5.7635968d10*3.34d-11 ! cm-1
  real(kind = 8), parameter :: muCO = 0.11011d0 ! debye
  
  contains
  
  
  
  subroutine set_nlte_subarrays()
    implicit none
    integer(kind = 4) :: i, j
    
    do i=1,ncoolsp
      if(i.eq.1) then
        lbeg(i)=1
        lend(i)=nlev(i)
        rbeg(i)=1
        rend(i)=nrad(i)        
        ibeg(i)=1
        iend(i)=nprtnr(i)
      else
        lbeg(i)=lend(i-1)+1
        lend(i)=lbeg(i)+nlev(i)-1
        rbeg(i)=rend(i-1)+1
        rend(i)=rbeg(i)+nrad(i)-1
        ibeg(i)=iend(i-1)+1
        iend(i)=ibeg(i)+nprtnr(i)-1
      endif
    enddo
    
    do i = 1,prtnrtot
      if(i.eq.1) then
        cbeg(i)=1
        cend(i)=ncol(i)
      else
        cbeg(i)=cbeg(i-1)+ncol(i-1)
        cend(i)=cend(i-1)+ncol(i)
      endif
    enddo    

  end subroutine
  
  

  subroutine read_lamdafile(fn)
    implicit none
    integer(kind = 4) :: i, j, fn
    
    if(cool_indx(fn).eq.-1) goto 19
    ! read levels
    do i=1,7
      read(filelamda(fn),*) 
    enddo
    do i = lbeg(fn), lend(fn)
      read(filelamda(fn),*) levid(i), levE(i), levwt(i)
      levE(i) = levE(i)/eVtocminv*eVtoerg
    enddo
    
    ! read radiative transitions
    do i=1,3
      read(filelamda(fn),*) 
    enddo
    do i = rbeg(fn), rend(fn)
      read(filelamda(fn),*) radid(i), rad_u(i), rad_l(i), einst(i), freqtran(i)
      freqtran(i) = freqtran(i)*1.d9
    enddo
    
    ! read collisional transitions
    do i=1,2
      read(filelamda(fn),*) 
    enddo
    
    ! collisional transitions for all partners
    do i = ibeg(fn), iend(fn)
      do j=1,7
        read(filelamda(fn),*)
      enddo
      read(filelamda(fn),*) coltemp(i,1:ntemp(i))
      read(filelamda(fn),*)
      do j = cbeg(i), cend(i)
        read(filelamda(fn),*) colid(j), col_u(j), col_l(j), colrate(j,1:ntemp(i))
      enddo
    enddo
19 end subroutine  



  subroutine set_radlevs()
    implicit none
    integer(kind = 4) :: i, j, k
    
    do i = 1, ncoolsp
      if(cool_indx(i).eq.-1) goto 20
      do j = rbeg(i), rend(i)
        do k = lbeg(i), lend(i)
          if (levid(k).eq.rad_u(j)) then
            levrad_u(j) = k
            exit
          endif
        enddo

        do k = lbeg(i), lend(i)
          if (levid(k).eq.rad_l(j)) then
            levrad_l(j) = k
            exit
          endif
        enddo
        !levrad_u(j) = findloc(levid(lbeg(i):lend(i)), rad_u(j), dim=1) + lbeg(i)-1
        !levrad_l(j) = findloc(levid(lbeg(i):lend(i)), rad_l(j), dim=1) + lbeg(i)-1
      enddo
20  enddo
    grad_u = levwt(levrad_u)
    grad_l = levwt(levrad_l)
    Bulrad = einst * ((c_cgs*c_cgs)/(2.d0*h_cgs*(freqtran**3.d0))) ! cm2 erg-1 s-1
    Blurad = Bulrad * (grad_u/grad_l)
  end subroutine
  
  
  
  subroutine set_collevE()
    implicit none
    integer(kind = 4) :: i, j, k, kk
    
    do i = 1,ncoolsp
      if(cool_indx(i).eq.-1) goto 18
      do j = ibeg(i), iend(i)
        do k = cbeg(j), cend(j)
          do kk = lbeg(i), lend(i)
            if(col_u(k).eq.levid(kk)) then
              col_usup(k) = kk
              Ecol_u(k) = levE(kk)
              exit
            endif
          enddo
          
          do kk = lbeg(i), lend(i)
            if(col_l(k).eq.levid(kk)) then
              col_lsup(k) = kk
              Ecol_l(k) = levE(kk)
              exit
            endif
          enddo
        enddo
      enddo
18  enddo
  end subroutine



  subroutine interp_radfield()
    implicit none
    integer(kind = 4) :: i
    
    do i = 1, ncoolsp
      if(cool_indx(i).eq.-1) goto 17
      call rad_cmb(freqtran(rbeg(i):rend(i)), Bcmb(rbeg(i):rend(i)), nrad(i))
      call rad_isrf_fn(freqtran(rbeg(i):rend(i)), Jisrf(rbeg(i):rend(i)), nrad(i))
      call interp_lin_pc(freqstar, fluxstar, nstar, freqtran(rbeg(i):rend(i)), Jstar(rbeg(i):rend(i)), nrad(i), expol=0)
      call interp_lin_pc(freqdust, fluxdust, ndust, freqtran(rbeg(i):rend(i)), Jdust(rbeg(i):rend(i)), nrad(i), expol=0)
17  enddo
  end subroutine


  
  subroutine set_nlte_radfield()
    implicit none
    real(kind = 8) :: tmp(1)
    call interp_lin_pc(dustR0, dustRfac0, ndustR, [d_star], tmp, 1, expol=2)
    dustRfac = tmp(1)
    
    Jnlte = Jstar/((4.d0*pi)*(d_star**2.d0))
    Jrest = Bcmb + Jdust*dustRfac/(4.d0*pi) + Jisrf/(4.d0*pi) 
  end subroutine
  
  
  
  subroutine set_colrates()
    implicit none
    integer(kind = 4) :: i, j, k, kk
    real(kind = 8) :: tgasarr(1)
    tgasarr = Tgas
    
    do i = 1,ncoolsp
      if(cool_indx(i).eq.-1) goto 16
      do j = ibeg(i), iend(i)
        do k = cbeg(j), cend(j)
          if(trim(coolant(i)).eq.'CO') then
            if((col_u(k)-col_l(k)).eq.1) then
              if(col_u(k).le.rotmaxCO) then
                call CO_colrates(tgas, col_u(k)-1, col_l(k)-1, k)
              elseif(mod(col_u(k),rotmaxCO).eq.0) then
                call CO_colrates(Tgas, mod(col_l(k),rotmaxCO), mod(col_l(k),rotmaxCO)-1, k)
              else
                call CO_colrates(Tgas, mod(col_u(k),rotmaxCO)-1, mod(col_l(k),rotmaxCO)-1, k)
              endif
            else
              call interp_lin_pc(coltemp(j,1:ntemp(j)), colrate(k,1:ntemp(j)), ntemp(j), tgasarr, coldexrate(k), 1, expol=1)
            endif

          else      
            call interp_lin_pc(coltemp(j,1:ntemp(j)), colrate(k,1:ntemp(j)), ntemp(j), tgasarr, coldexrate(k), 1, expol=1)
          endif
          
          colexrate(k) = coldexrate(k) * levwt(col_usup(k))/levwt(col_lsup(k)) &
          * dexp(-(Ecol_u(k)-Ecol_l(k))/(Tgas*k_cgs))
        enddo
      enddo
16  enddo
  end subroutine
  
  
  
  subroutine CO_colrates(tgas, Jlow, Jup, k)
    implicit none
    integer(kind = 4) :: i, Jl, Ju, Jlow, Jup, k
    real(kind = 8) :: tgas, deltaE, beta, A, C, alpha, Eu, El
    
    Jl = min(Jlow,Jup)
    Ju = max(Jlow,Jup)
    deltaE = 2.48d-4*B0CO*Ju ! eV
    beta = 11600.d0/tgas
    A = 2.470d0*(muCO**2.d0)*Ju/(2.d0*Jl+1.d0)
    C = 9.08d3/(B0CO*Ju)
    Eu=Ju*(Ju+1)*B0CO/eVtocminv*eVtoerg!/1.38e-23			
	El=Jl*(Jl+1)*B0CO/eVtocminv*eVtoerg!/1.38e-23	
    alpha = (1.44d-6/dsqrt(tgas))*A*dexp(-beta*deltaE)*dlog(C*deltaE+(C/beta)*dexp(-0.577d0/(1.d0+2.d0*beta*deltaE)))
    
    if (Jlow.le.Jup) then
      coldexrate(k) = alpha
	elseif (Jlow.ge.Jup) then
	  coldexrate(k) = alpha*(2.d0*Jl+1.d0)/(2.d0*Ju+1.d0)*dexp((Eu-El)/(tgas*k_cgs))
	endif
  end subroutine
  
  
    
  subroutine set_radmatrix()
    implicit none
    integer(kind = 4) :: i, j, jj, row, col
    
    Anlte=0.d0
    Bulnlte=0.d0
    Blunlte=0.d0
    
    do i = 1, ncoolsp
      if(cool_indx(i).eq.-1) goto 15
      do j = rbeg(i), rend(i)
        row = 0
        col = 0
        do jj = lbeg(i), lend(i)
          if(rad_l(j).eq.levid(jj)) then
            row = jj
            exit
          endif
        enddo
        do jj = lbeg(i), lend(i)
          if(rad_u(j).eq.levid(jj)) then
            col = jj
            exit
          endif
        enddo

        Anlte(row,col) = einst(j)*beta_esc(j) ! spontaneous emission
        Bulnlte(row,col) = einst(j)*beta_pmp(j)*(c_cgs**2.d0)/(2.d0*h_cgs*(freqtran(j)**3.d0))*Jnlte(j) + &
                           einst(j)*beta_esc(j)*(c_cgs**2.d0)/(2.d0*h_cgs*(freqtran(j)**3.d0))*Jrest(j)! stimulated emission
        Blunlte(col,row) = levwt(col)/levwt(row)*einst(j)*beta_pmp(j)*(c_cgs**2.d0)/(2.d0*h_cgs*(freqtran(j)**3.d0))*Jnlte(j)+&
                           levwt(col)/levwt(row)*einst(j)*beta_esc(j)*(c_cgs**2.d0)/(2.d0*h_cgs*(freqtran(j)**3.d0))*Jrest(j)! absorption
        !Bulnlte(row,col) = einst(j)*beta_esc(j)*(c_cgs**2.d0)/(2.d0*h_cgs*(freqtran(j)**3.d0))*Jrest(j)! stimulated emission
        !Blunlte(col,row) = levwt(col)/levwt(row)*einst(j)*beta_esc(j)*(c_cgs**2.d0)/(2.d0*h_cgs*(freqtran(j)**3.d0))*Jrest(j)! absorption
      enddo
15  enddo
    do i = 1, ncoolsp
      if(cool_indx(i).eq.-1) goto 14
      do j = lbeg(i), lend(i)
        if(j.ne.lbeg(i)) then
          Anlte(j,j) = -sum(Anlte(lbeg(i):lend(i),j))
          Bulnlte(j,j) = -sum(Bulnlte(lbeg(i):lend(i),j))
        endif
        if(j.ne.lend(i)) Blunlte(j,j) = -sum(Blunlte(lbeg(i):lend(i),j))
      enddo
14  enddo

  end subroutine 
  
  
  
  subroutine set_colmatrix(den_col)
    implicit none
    integer(kind = 4) :: i, j, k, row, col
    real(kind = 8) :: den_col
    
    Cnlte = 0.d0
    
    do i = 1, ncoolsp
      if(cool_indx(i).eq.-1) goto 13
      do j = ibeg(i), iend(i)
        do k = cbeg(j), cend(j)
          row = col_lsup(k)
          col = col_usup(k)
          Cnlte(row,col) = Cnlte(row,col) + coldexrate(k)*den_col
          Cnlte(col,row) = Cnlte(col,row) + colexrate(k)*den_col
        enddo
      enddo
13  enddo
    
    do i = 1, ncoolsp
      if(cool_indx(i).eq.-1) goto 12
      do j = lbeg(i), lend(i)
        Cnlte(j,j) = -sum(Cnlte(lbeg(i):lend(i),j))
      enddo
12  enddo
  end subroutine



  subroutine cal_fracpop()
    implicit none
    integer(kind = 4) :: i, j, l1, l2
    real(kind = 8) :: nlte_rhs(levtot), Snlte(levtot,levtot)
    integer :: IPVT(levtot), INFO, JOB

    nlte_rhs = 0.d0
    Snlte = 0.d0
    levpop = 0.d0
    
    do i = 1, ncoolsp
      if(cool_indx(i).eq.-1) goto 11
      l1 = lbeg(i)
      l2 = lend(i)
      nlte_rhs(l1) = 1.d0

      do j = l1, l2
        Snlte(j,1:l2) = Anlte(j,1:l2) + Bulnlte(j,1:l2) + Blunlte(j,1:l2) + Cnlte(j,1:l2)
      enddo      
      
      Snlte(l1,l1:l2) = 1.d0
      call DGEFA (Snlte(l1:l2,l1:l2), nlev(i), nlev(i), IPVT(l1:l2), INFO)
      JOB = 0
      call DGESL (Snlte(l1:l2,l1:l2), nlev(i), nlev(i), IPVT(l1:l2), nlte_rhs(l1:l2), JOB)
      
      levpop(l1:l2) = nlte_rhs(l1:l2)
11  enddo
  end subroutine

end module
