module mod_routines
  implicit none
  
  contains
  
  
  
  subroutine interp_lin_pc(x,y,n,xval,yval,nval,expol)
    ! x and y are the full matrices, xval is the x value within this matrix for which interpolated value yval is required
    ! x to be in ascending order
    ! nval = 1 if interpolation is required only for a single point
    ! expol = 0 points outside range are set to 0
    ! expol = 1 points outside range are set to the value of nearest point within range
    ! expol = 2 points outside range are extrapolated
    
    implicit none
    integer(kind = 4) :: i, k, n, nval, expol
    real(kind = 8) :: x(n), y(n), xval(nval), yval(nval)
    
    yval = 0.d0
    
    do k = 1,nval
      if(xval(k).lt.x(1)) then
        if(expol.eq.1) yval(k) = y(1)
      elseif(xval(k).gt.x(n)) then
        if(expol.eq.1) yval(k) = y(n)

      else
        do i = 1,n-1
          if((xval(k).ge.x(i)).and.(xval(k).le.x(i+1))) then
            yval(k) = y(i) + (xval(k)-x(i))*(y(i+1)-y(i))/(x(i+1)-x(i))
            exit
          endif
        enddo
      endif
    enddo
  end subroutine interp_lin_pc



  subroutine trapezoid_int(x,y,n,res)
    implicit none
    integer(kind = 4) :: n, i
    real(kind = 8) :: x(n), y(n), res
    
    res = 0.d0
    do i = 1, n-1
      res = res + (x(i+1)-x(i))*(y(i+1)+y(i))/2.d0
    enddo
  end subroutine
  
  
  
  subroutine root_brent(zbrent,func,x1,x2,tol)
    integer(kind = 4) ITMAX
    real(kind = 8) zbrent,tol,x1,x2,func,EPS
    !external func
    parameter(ITMAX=100,EPS=3.d-8)
    integer(kind = 4) iter, iterm, para
    real(kind = 8) a,b,c,d,e,fa,fb,fc,p,q,r,s,tol1,xm
    a=x1
    b=x2
    fa=func(a)
    fb=func(b)
    !if((fa.gt.0..and.fb.gt.0.).or.(fa.lt.0..and.fb.lt.0.)) write(*,*) 'root must be bracketed for zbrent',a,b
    c=b
    fc=fb
    do 11 iter=1,ITMAX
      if((fb.gt.0..and.fc.gt.0.).or.(fb.lt.0..and.fc.lt.0.))then
        c=a
        fc=fa
        d=b-a
        e=d
      endif
      if(dabs(fc).lt.dabs(fb)) then
        a=b
        b=c
        c=a
        fa=fb
        fb=fc
        fc=fa
      endif
      tol1=2.d0*EPS*dabs(b)+0.5d0*tol
      xm=.5d0*(c-b)
      if(dabs(xm).le.tol1 .or. fb.eq.0.)then
        zbrent=b
        iterm = iter
        return
      endif
      if(dabs(e).ge.tol1 .and. dabs(fa).gt.dabs(fb)) then
        s=fb/fa
        if(a.eq.c) then
          p=2.d0*xm*s
          q=1.d0-s
        else
          q=fa/fc
          r=fb/fc
          p=s*(2.d0*xm*q*(q-r)-(b-a)*(r-1.d0))
          q=(q-1.d0)*(r-1.d0)*(s-1.d0)
        endif
        if(p.gt.0.) q=-q
        p=dabs(p)
        if(2.d0*p .lt. min(3.d0*xm*q-dabs(tol1*q),dabs(e*q))) then
          e=d
          d=p/q
        else
          d=xm
          e=d
        endif
      else
        d=xm
        e=d
      endif
      a=b
      fa=fb
      if(dabs(d) .gt. tol1) then
        b=b+d
      else
        b=b+sign(tol1,xm)
      endif
      fb=func(b)
11  continue
    pause 'zbrent exceeding maximum iterations'
    zbrent=b
  end
  
  
  
  subroutine root_bis(rtbis,func,x1,x2,xacc)
    integer(kind = 4) :: JMAX
    real(kind = 8) :: rtbis,x1,x2,xacc,func
    !EXTERNAL func
    parameter (JMAX=40)
    integer(kind = 4) :: j
    real(kind = 8) :: dx,f,fmid,xmid
    fmid=func(x2)
    f=func(x1)
    if(f*fmid.ge.0.d0) pause 'root must be bracketed in rtbis'
    if(f.lt.0.d0)then
      rtbis=x1
      dx=x2-x1
    else
      rtbis=x2
      dx=x1-x2
    endif
    do j=1,JMAX
      dx=dx*.5d0
      xmid=rtbis+dx
      fmid=func(xmid)
      if(fmid.le.0.d0)rtbis=xmid
      if(abs(dx).lt.xacc .or. fmid.eq.0.d0) return
    enddo
    pause 'too many bisections in rtbis'
  end
  
  
  
  subroutine root_newt(rtnewt,funcd,x1,x2,xacc)
    integer(kind = 4) :: JMAX
    real(kind = 8) :: rtnewt,x1,x2,xacc
    !EXTERNAL funcd
    PARAMETER (JMAX=40)
    integer(kind = 4) :: j
    real(kind = 8) :: df,dx,f
    rtnewt=.5d0*(x1+x2)
    do j=1,JMAX
      call funcd(rtnewt,f,df)
      dx=f/df
      rtnewt=rtnewt-dx
      if((x1-rtnewt)*(rtnewt-x2).lt.0.d0) write(*,*) rtnewt, x1, x2, 'rtnewt jumped out of brackets'
      if(dabs(dx).lt.xacc) return
    enddo
    write(*,*) 'rtnewt exceeded maximum iterations'
  end
end module mod_routines
