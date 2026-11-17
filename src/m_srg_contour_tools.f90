!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This file contains
! the numerical tools for the SRG self-energy evaluated by contour deformation:
! least-squares imaginary-axis quadrature, continued-fraction continuation, contour nodes
! The least-squares quadrature follows I. Duchemin and X. Blase, JCTC 16, 1742 (2020)
! The continued-fraction continuation follows I. Duchemin (beDeft, GPLv3)
!
!=========================================================================
#include "molgw.h"
module m_srg_contour_tools
  use m_definitions
  use m_warning, only: die
  use m_numerical_tools, only: coeffs_gausslegint

  implicit none

  ! Tuning of the continued-fraction fit (development knobs set from the driver)
  real(dp), public    :: srg_ac_rel = 1.0e-12_dp
  integer, public     :: srg_ac_stack = 2
  real(dp), public    :: srg_node_thn = 1.0_dp
  integer, public     :: srg_node_ordn = 8
  logical, public     :: srg_full_nodes = .FALSE.   ! once the full node count is used, never go back to the coarse one
  real(dp), public    :: srg_prev_rms = 1.0e10_dp   ! density criterion of the previous SCF cycle

contains

  pure function cabs2(zz) result(rr)
    complex(dp), intent(in) :: zz
    real(dp)                :: rr
    rr = REAL(zz, dp)**2 + AIMAG(zz)**2
  end function cabs2


!=========================================================================
function srg_kernel_cmplx(aa, bb, flow) result(kernel)

  complex(dp), intent(in) :: aa, bb
  real(dp), intent(in)    :: flow
  complex(dp)             :: kernel
  !=====
  complex(dp) :: xx, phi
  !=====

  ! Entire SRG kernel K_s(a, b) = (a + b) s phi(x), x = (a^2 + b^2) s, phi(x) = (1 - exp(-x)) / x
  xx = (aa**2 + bb**2) * flow
  if( ABS(xx) < 1.0e-6_dp ) then
    phi = 1.0_dp - 0.5_dp * xx + xx**2 / 6.0_dp
  else
    phi = (1.0_dp - EXP(-xx)) / xx
  end if
  kernel = (aa + bb) * flow * phi

end function srg_kernel_cmplx


!=========================================================================
subroutine srg_read_grid(filename, nfreq, wk)

  character(len=*), intent(in)      :: filename
  integer, intent(inout)            :: nfreq
  real(dp), allocatable, intent(out) :: wk(:)
  !=====
  integer  :: unit_grid, ifreq, nfreq_file, ios
  !=====

  if( LEN_TRIM(filename) > 0 ) then
    open(newunit=unit_grid, file=TRIM(filename), status='old', action='read', iostat=ios)
    if( ios /= 0 ) call die('srg_read_grid: cannot open the frequency grid file '//TRIM(filename))
    read(unit_grid, *) nfreq_file
    nfreq = nfreq_file
    allocate(wk(nfreq))
    do ifreq=1, nfreq
      read(unit_grid, *) wk(ifreq)
    end do
    close(unit_grid)
  else
    ! Default: geometric grid
    allocate(wk(nfreq))
    do ifreq=1, nfreq
      wk(ifreq) = 0.005_dp * ( 300.0_dp / 0.005_dp )**( REAL(ifreq-1, dp) / REAL(nfreq-1, dp) )
    end do
  end if

end subroutine srg_read_grid


!=========================================================================
subroutine srg_lsq_setup(wcoord, omin, omax, omtest, pinv)

  real(dp), intent(in)               :: wcoord(:)
  real(dp), intent(in)               :: omin, omax
  real(dp), intent(out)              :: omtest(:)
  real(dp), intent(out)              :: pinv(:, :)
  !=====
  real(dp), parameter    :: RCOND=1.0e-12_dp
  integer                :: nfreq, ntest
  integer                :: jtest, kfreq, mm, info, lwork
  real(dp), allocatable  :: bmat(:, :), umat(:, :), vtmat(:, :), sval(:), work(:)
  !=====

  nfreq = SIZE(wcoord)
  ntest = SIZE(omtest)

  ! Pseudo-inverse of B(j,k) = -2 Om_j / (w_k^2 + Om_j^2), so that the weights are z = pinv * t(a)
  do jtest=1, ntest
    omtest(jtest) = omin * (omax / omin)**( REAL(jtest-1, dp) / REAL(ntest-1, dp) )
  end do

  allocate(bmat(ntest, nfreq), umat(ntest, nfreq), vtmat(nfreq, nfreq), sval(nfreq))
  do kfreq=1, nfreq
    do jtest=1, ntest
      bmat(jtest, kfreq) = -2.0_dp * omtest(jtest) / ( wcoord(kfreq)**2 + omtest(jtest)**2 )
    end do
  end do

  allocate(work(1))
  call DGESVD('S', 'S', ntest, nfreq, bmat, ntest, sval, umat, ntest, vtmat, nfreq, work, -1, info)
  lwork = INT(work(1))
  deallocate(work)
  allocate(work(lwork))
  call DGESVD('S', 'S', ntest, nfreq, bmat, ntest, sval, umat, ntest, vtmat, nfreq, work, lwork, info)
  if( info /= 0 ) call die('srg_lsq_setup: SVD failed')

  pinv(:, :) = 0.0_dp
  do mm=1, nfreq
    if( sval(mm) > RCOND * sval(1) ) then
      do jtest=1, ntest
        pinv(:, jtest) = pinv(:, jtest) + vtmat(mm, :) * umat(jtest, mm) / sval(mm)
      end do
    end if
  end do

  deallocate(bmat, umat, vtmat, sval, work)

end subroutine srg_lsq_setup


!=========================================================================
subroutine srg_lsq_weights(pinv, omtest, aa, zk)

  real(dp), intent(in)     :: pinv(:, :), omtest(:)
  complex(dp), intent(in)  :: aa(:)
  complex(dp), intent(out) :: zk(:, :)
  !=====
  integer               :: nfreq, ntest, na, ia, jtest
  real(dp)              :: sgn
  real(dp), allocatable :: tre(:, :), tim(:, :), zre(:, :), zim(:, :)
  real(dp)              :: ar, ai, den
  !=====

  ! Weights z_k(a) such that sum_k z_k [ -2 Om / (w_k^2 + Om^2) ] = 1/(a + Om) if Re(a) >= 0 or 1/(a - Om) if Re(a) < 0
  nfreq = SIZE(pinv, DIM=1)
  ntest = SIZE(pinv, DIM=2)
  na    = SIZE(aa)

  allocate(tre(ntest, na), tim(ntest, na), zre(nfreq, na), zim(nfreq, na))
  !$OMP PARALLEL DO PRIVATE(ia, sgn, jtest, ar, ai, den)
  do ia=1, na
    sgn = 1.0_dp
    if( REAL(aa(ia), dp) < 0.0_dp ) sgn = -1.0_dp
    ar = REAL(aa(ia), dp)
    ai = AIMAG(aa(ia))
    do jtest=1, ntest
      den = ( ar + sgn * omtest(jtest) )**2 + ai**2
      tre(jtest, ia) =  ( ar + sgn * omtest(jtest) ) / den
      tim(jtest, ia) = -ai / den
    end do
  end do
  !$OMP END PARALLEL DO

  call DGEMM('N', 'N', nfreq, na, ntest, 1.0_dp, pinv, nfreq, tre, ntest, 0.0_dp, zre, nfreq)
  call DGEMM('N', 'N', nfreq, na, ntest, 1.0_dp, pinv, nfreq, tim, ntest, 0.0_dp, zim, nfreq)
  zk(:, :) = CMPLX(zre(:, :), zim(:, :), KIND=dp)

  deallocate(tre, tim, zre, zim)

end subroutine srg_lsq_weights


!=========================================================================
subroutine srg_ac_coeff(nZ, Zw, F, nblkmax, nblk, coef)

  ! Symmetric-even continued fraction of an even function of w from values at arbitrary complex frequencies
  ! after I. Duchemin (beDeft, GPLv3): f = a1 / ( b1 + c1 (z-z1) + ( (z-z1)^2 + d1 ) a2 / ( b2 + ... ) ), z = w^2

  integer, intent(in)      :: nZ
  complex(dp), intent(in)  :: Zw(nZ)
  complex(dp), intent(in)  :: F(nZ)
  integer, intent(in)      :: nblkmax
  integer, intent(out)     :: nblk
  real(dp), intent(out)    :: coef(5, nblkmax)
  !=====
  integer            :: RSTACK, ISTACK
  integer, parameter :: CSTACK = 4
  real(dp),parameter    :: eps = 1d-16
  real(dp)              :: rel

  integer                       :: i,j,k,p,m,nrem(3),ic
  integer                       :: cls(nZ)
  integer                       :: top(CSTACK,3),ntop(3),stk(3)
  logical                       :: used(nZ)
  real(dp)              :: res(nZ),resmax(3),thresh,best,rtot,fk
  real(dp)              :: a,b,c,d,z
  real(dp)              :: abest,bbest,cbest,dbest,zbest
  integer                       :: kbest,pbest,cbest_cls
  complex(dp)               :: zz(nZ),FF(nZ),GG(nZ),A0(nZ),A1(nZ),B0(nZ),B1(nZ),Sf(nZ)
  complex(dp)               :: an,bn,A2,B2,Sn,r
  real(dp)              :: nrm, den, rr
  logical                       :: found

  RSTACK = srg_ac_stack
  ISTACK = srg_ac_stack
  rel    = srg_ac_rel
  stk(1) = RSTACK
  stk(2) = ISTACK
  stk(3) = CSTACK

  ! Classify stamps: 1 = real axis, 2 = imaginary axis, 3 = general complex

  do i=1,nZ
    if(abs(aimag(Zw(i))) < eps) then
      cls(i) = 1
    else if(abs(real(Zw(i))) < eps) then
      cls(i) = 2
    else
      cls(i) = 3
    end if
    zz(i) = Zw(i)*Zw(i)
    if(cls(i) == 3) then
      FF(i) = F(i)
    else
      FF(i) = CMPLX(real(F(i)),0d0, KIND=dp)
      zz(i) = CMPLX(real(zz(i)),0d0, KIND=dp)
    end if
  end do

  GG   = FF
  A0   = (1d0,0d0)
  A1   = (0d0,0d0)
  B0   = (0d0,0d0)
  B1   = (1d0,0d0)
  Sf   = (1d0,0d0)
  used = .false.

! Convergence threshold from the initial residuals

  resmax = 0d0
  do i=1,nZ
    resmax(cls(i)) = max(resmax(cls(i)),cabs2(FF(i)))
  end do
  thresh = maxval(resmax)*rel

  nblk = 0

  do while(nblk < nblkmax)

!   Residuals of the current convergent for the stamps not yet used

    nrem   = 0
    resmax = 0d0
    do i=1,nZ
      if(used(i)) then
        res(i) = -1d0
      else
        nrem(cls(i)) = nrem(cls(i)) + 1
        den = cabs2(B1(i))
        if( den > 0d0 ) then
          res(i) = cabs2(A1(i)-FF(i)*B1(i)) / den
        else
          res(i) = -1d0
        end if
        if(.not.(res(i) < huge(1d0))) res(i) = -1d0
        resmax(cls(i)) = max(resmax(cls(i)),res(i))
      end if
    end do

    if(.not.( (resmax(1) > thresh .and. nrem(1) >= 2) .or. &
              (resmax(2) > thresh .and. nrem(2) >= 2) .or. &
              (resmax(3) > thresh .and. nrem(3) >= 1) )) exit

!   Collect the stamps with the largest residual in each class

    ntop = 0
    do ic=1,3
      do m=1,stk(ic)
        found = .false.
        k = 0
        rtot = 0d0
        do i=1,nZ
          if(cls(i) /= ic .or. used(i) .or. res(i) <= 0d0) cycle
          if(any(top(1:ntop(ic),ic) == i)) cycle
          if(res(i) > rtot) then
            rtot  = res(i)
            k     = i
            found = .true.
          end if
        end do
        if(.not.found) exit
        ntop(ic) = ntop(ic) + 1
        top(ntop(ic),ic) = k
      end do
    end do

!   Try all candidate blocks

    best = 1d301
    kbest = 0
    pbest = 0
    cbest_cls = 0
    abest = 0d0; bbest = 0d0; cbest = 0d0; dbest = 0d0; zbest = 0d0

    do ic=1,2
      if(nrem(ic) < 2) cycle
      do i=1,ntop(ic)
        do j=i+1,ntop(ic)
          k = top(i,ic)
          p = top(j,ic)
          a = real(GG(k))*real(GG(p))
          b = 0.5d0*(real(GG(k))+real(GG(p)))
          c = -(real(GG(k))-real(GG(p)))/(real(zz(k))-real(zz(p)))
          d = -(real(zz(k))-real(zz(p)))**2/4d0
          z = 0.5d0*(real(zz(k))+real(zz(p)))
          if(abs(a) <= 0d0) cycle
          fk = 1d0/sqrt(abs(a))
          a = a*fk
          b = b*fk
          c = c*fk
          rtot = 0d0
          do m=1,nZ
            if(used(m) .or. m == k .or. m == p) cycle
            an = a*Sf(m)
            bn = b + c*(zz(m)-z)
            A2 = bn*A1(m) + an*A0(m)
            B2 = bn*B1(m) + an*B0(m)
            den = cabs2(B2)
            if( den > 0d0 ) then
              rr = cabs2(A2 - FF(m)*B2) / den
            else
              rr = huge(1d0)
            end if
            if( rr < huge(1d0) ) then
              rtot = rtot + rr
            else
              rtot = rtot + 1d300
            end if
          end do
          if(rtot < best) then
            best = rtot
            kbest = k
            pbest = p
            cbest_cls = ic
            abest = a; bbest = b; cbest = c; dbest = d; zbest = z
          end if
        end do
      end do
    end do

    if(nrem(3) >= 1) then
      do i=1,ntop(3)
        k = top(i,3)
        a = cabs2(GG(k))
        if(a <= 0d0) cycle
        b = real(GG(k))
        c = -aimag(GG(k))/aimag(zz(k))
        d = aimag(zz(k))**2
        z = real(zz(k))
        fk = 1d0/sqrt(abs(a))
        a = a*fk
        b = b*fk
        c = c*fk
        rtot = 0d0
        do m=1,nZ
          if(used(m) .or. m == k) cycle
          an = a*Sf(m)
          bn = b + c*(zz(m)-z)
          A2 = bn*A1(m) + an*A0(m)
          B2 = bn*B1(m) + an*B0(m)
          den = cabs2(B2)
          if( den > 0d0 ) then
            rr = cabs2(A2 - FF(m)*B2) / den
          else
            rr = huge(1d0)
          end if
          if( rr < huge(1d0) ) then
            rtot = rtot + rr
          else
            rtot = rtot + 1d300
          end if
        end do
        if(rtot < best) then
          best = rtot
          kbest = k
          pbest = 0
          cbest_cls = 3
          abest = a; bbest = b; cbest = c; dbest = d; zbest = z
        end if
      end do
    end if

    if(kbest == 0) exit

!   Accept the best block

    nblk = nblk + 1
    coef(1,nblk) = abest
    coef(2,nblk) = bbest
    coef(3,nblk) = cbest
    coef(4,nblk) = dbest
    coef(5,nblk) = zbest

    used(kbest) = .true.
    if(pbest > 0) used(pbest) = .true.

!   Update the working arrays of all remaining stamps

    do m=1,nZ
      if(used(m)) cycle
      an = abest*Sf(m)
      bn = bbest + cbest*(zz(m)-zbest)
      Sn = (zz(m)-zbest)**2 + dbest
      GG(m) = (abest/GG(m)-bn)/Sn
      A2 = bn*A1(m) + an*A0(m)
      B2 = bn*B1(m) + an*B0(m)
      Sf(m) = Sn
      A0(m) = A1(m)
      A1(m) = A2
      B0(m) = B1(m)
      B1(m) = B2
      nrm = 1d0/max(abs(REAL(A1(m),dp))+abs(AIMAG(A1(m))),abs(REAL(B1(m),dp))+abs(AIMAG(B1(m))))
      A0(m) = A0(m)*nrm
      A1(m) = A1(m)*nrm
      B0(m) = B0(m)*nrm
      B1(m) = B1(m)*nrm
    end do

  end do

end subroutine srg_ac_coeff

!=========================================================================
function srg_ac_eval(nblk, coef, ww) result(fval)

  integer, intent(in)     :: nblk
  real(dp), intent(in)    :: coef(5, nblk)
  complex(dp), intent(in) :: ww
  complex(dp)             :: fval
  !=====
  complex(dp) :: ww1(1), fval1(1)
  !=====

  ww1(1) = ww
  call srg_ac_eval_nodes(nblk, coef, 1, ww1, fval1)
  fval = fval1(1)

end function srg_ac_eval


!=========================================================================
subroutine srg_ac_eval_nodes(nblk, coef, nw, ww, fval)

  ! Continued fraction evaluated backwards at nw frequencies, in real arithmetic so that the loop over frequencies vectorizes
  ! f = a1 / ( D_1 ),  D_k = b_k + c_k (z-z_k) + a_{k+1} ( (z-z_k)^2 + d_k ) / D_{k+1},  D_n = b_n + c_n (z-z_n)

  integer, intent(in)      :: nblk, nw
  real(dp), intent(in)     :: coef(5, nblk)
  complex(dp), intent(in)  :: ww(nw)
  complex(dp), intent(out) :: fval(nw)
  !=====
  integer  :: kblk, iw
  real(dp) :: z2r(nw), z2i(nw), ddr(nw), ddi(nw)
  real(dp) :: ur, ui, sr, si, inv, qr, qi, ak1, bk, ck, dk, zk
  !=====

  do iw=1, nw
    z2r(iw) = REAL(ww(iw), dp)**2 - AIMAG(ww(iw))**2
    z2i(iw) = 2.0_dp * REAL(ww(iw), dp) * AIMAG(ww(iw))
    ddr(iw) = coef(2, nblk) + coef(3, nblk) * ( z2r(iw) - coef(5, nblk) )
    ddi(iw) = coef(3, nblk) * z2i(iw)
  end do

  do kblk=nblk-1, 1, -1
    ak1 = coef(1, kblk+1)
    bk  = coef(2, kblk)
    ck  = coef(3, kblk)
    dk  = coef(4, kblk)
    zk  = coef(5, kblk)
    !$OMP SIMD PRIVATE(ur, ui, sr, si, inv, qr, qi)
    do iw=1, nw
      ur  = z2r(iw) - zk
      ui  = z2i(iw)
      sr  = ur * ur - ui * ui + dk
      si  = 2.0_dp * ur * ui
      inv = 1.0_dp / ( ddr(iw) * ddr(iw) + ddi(iw) * ddi(iw) )
      qr  = ( sr * ddr(iw) + si * ddi(iw) ) * inv
      qi  = ( si * ddr(iw) - sr * ddi(iw) ) * inv
      ddr(iw) = bk + ck * ur + ak1 * qr
      ddi(iw) = ck * ui + ak1 * qi
    end do
  end do

  do iw=1, nw
    inv = coef(1, 1) / ( ddr(iw) * ddr(iw) + ddi(iw) * ddi(iw) )
    fval(iw) = CMPLX( ddr(iw) * inv, -ddi(iw) * inv, KIND=dp )
  end do

end subroutine srg_ac_eval_nodes


!=========================================================================
subroutine srg_contour_nodes(nOrb, e, flow, delta, Omax, nnodes_max, nnodes, xnode, wnode)

  ! Gauss-Legendre panels along z = x + i delta for  St_pq = -(1/pi) Im int dx K_s(e_p - z, e_q - z) Sigma_c,pq(z)
  ! fine panels close to the kernel centres (e_p+e_q)/2, coarser panels in the pole region, growing panels outside

  integer, intent(in)   :: nOrb, nnodes_max
  real(dp), intent(in)  :: e(nOrb), flow, delta, Omax
  integer, intent(out)  :: nnodes
  real(dp), intent(out) :: xnode(nnodes_max), wnode(nnodes_max)
  !=====
  integer,parameter             :: ordF = 10
  integer                       :: ordN
  real(dp)              :: thN, thF = 3d0, gfar = 0.3d0, Lext = 500d0
  integer                       :: p,q,npair,i,k,nz,ord
  real(dp)              :: Rn,elo,ehi,x,w,xa,xb,dist,xs,xe
  real(dp),allocatable  :: tN(:),wN(:)
  real(dp)              :: tF(ordF),wF(ordF)
  real(dp),allocatable  :: zlo(:),zhi(:),tmp(:)
  logical :: innear


  Rn = 3d0/sqrt(flow)

! Gauss-Legendre rules on (-1,1)

  ordN = srg_node_ordn
  thN  = srg_node_thn
  allocate(tN(ordN), wN(ordN))
  call coeffs_gausslegint(-1.0_dp, 1.0_dp, tN, wN, ordN)
  call coeffs_gausslegint(-1.0_dp, 1.0_dp, tF, wF, ordF)

! Near zones: merged intervals around all kernel centres

  npair = nOrb*(nOrb+1)/2
  allocate(zlo(npair),zhi(npair),tmp(npair))
  k = 0
  do p=1,nOrb
    do q=p,nOrb
      k = k + 1
      zlo(k) = 0.5d0*(e(p)+e(q)) - Rn
      zhi(k) = 0.5d0*(e(p)+e(q)) + Rn
    end do
  end do
! sort by lower edge (insertion sort)
  do i=2,npair
    xa = zlo(i); xb = zhi(i); k = i-1
    do while(k >= 1)
      if(zlo(k) <= xa) exit
      zlo(k+1) = zlo(k); zhi(k+1) = zhi(k); k = k-1
    end do
    zlo(k+1) = xa; zhi(k+1) = xb
  end do
! merge
  nz = 1
  do i=2,npair
    if(zlo(i) <= zhi(nz)) then
      zhi(nz) = max(zhi(nz),zhi(i))
    else
      nz = nz + 1
      zlo(nz) = zlo(i); zhi(nz) = zhi(i)
    end if
  end do

  elo = minval(e) - Omax
  ehi = maxval(e) + Omax
  xs  = elo - Lext
  xe  = ehi + Lext

! Build the panels

  nnodes = 0
  x = xs
  do while(x < xe - 1d-12)

    ! inside a near zone?
    innear = .false.
    xb = x
    do i=1,nz
      if(x >= zlo(i)-1d-12 .and. x < zhi(i)-1d-12) then
        innear = .true.
        xb = zhi(i)
        exit
      end if
    end do

    if(innear) then
      w   = thN*delta
      ord = ordN
    else
      ! distance to the pole region
      dist = 0d0
      if(x < elo) dist = elo - x
      if(x > ehi) dist = x - ehi
      w   = max(thF*delta,gfar*dist)
      ord = ordF
      ! do not step over the start of a near zone
      do i=1,nz
        if(zlo(i) > x+1d-12 .and. zlo(i) < x+w) w = zlo(i) - x
      end do
    end if

    xa = x
    xb = min(x+w,xe)
    if(innear) xb = min(xb,zhi(i))
    if(nnodes + ord > nnodes_max) then
      call die('srg_contour_nodes: too many contour nodes')
    end if
    if(ord == ordN) then
      do k=1,ord
        nnodes = nnodes + 1
        xnode(nnodes) = 0.5d0*(xa+xb) + 0.5d0*(xb-xa)*tN(k)
        wnode(nnodes) = 0.5d0*(xb-xa)*wN(k)
      end do
    else
      do k=1,ord
        nnodes = nnodes + 1
        xnode(nnodes) = 0.5d0*(xa+xb) + 0.5d0*(xb-xa)*tF(k)
        wnode(nnodes) = 0.5d0*(xb-xa)*wF(k)
      end do
    end if
    x = xb

  end do

  deallocate(zlo,zhi,tmp)

end subroutine srg_contour_nodes


end module m_srg_contour_tools
