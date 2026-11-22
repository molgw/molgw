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

  ! Tuning of the continued-fraction fit and of the contour nodes
  real(dp), parameter :: SRG_AC_REL = 1.0e-12_dp
  integer, parameter  :: SRG_AC_STACK = 2
  real(dp), parameter :: SRG_NODE_THN = 1.0_dp
  integer, parameter  :: SRG_NODE_ORDN = 8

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
subroutine srg_ac_coeff(nz, zw, f, nblkmax, nblk, coef)

  ! Symmetric-even continued fraction of an even function of w from values at arbitrary complex frequencies
  ! after I. Duchemin (beDeft, GPLv3): f = a1 / ( b1 + c1 (z-z1) + ( (z-z1)^2 + d1 ) a2 / ( b2 + ... ) ), z = w^2

  integer, intent(in)      :: nz
  complex(dp), intent(in)  :: zw(nz)
  complex(dp), intent(in)  :: f(nz)
  integer, intent(in)      :: nblkmax
  integer, intent(out)     :: nblk
  real(dp), intent(out)    :: coef(5, nblkmax)
  !=====
  integer            :: rstack, istack
  integer, parameter :: CSTACK = 4
  real(dp),parameter    :: eps = 1.0e-16_dp
  real(dp)              :: rel

  integer                       :: istamp,jstamp,kstamp,pstamp,mstamp,nrem(3),ic
  integer                       :: cls(nz)
  integer                       :: top(CSTACK,3),ntop(3),stk(3)
  logical                       :: used(nz)
  real(dp)              :: res(nz),resmax(3),thresh,best,rtot,fk
  real(dp)              :: a,b,c,d,z
  real(dp)              :: abest,bbest,cbest,dbest,zbest
  integer                       :: kbest,pbest,cbest_cls
  complex(dp)               :: zz(nz),ff(nz),gg(nz),a0(nz),a1(nz),b0(nz),b1(nz),sf(nz)
  complex(dp)               :: an,bn,a2,b2,sn
  real(dp)              :: nrm, den, rr
  logical                       :: found

  rstack = SRG_AC_STACK
  istack = SRG_AC_STACK
  rel    = SRG_AC_REL
  stk(1) = rstack
  stk(2) = istack
  stk(3) = CSTACK

  ! Classify stamps: 1 = real axis, 2 = imaginary axis, 3 = general complex

  do istamp=1,nz
    if(ABS(AIMAG(zw(istamp))) < eps) then
      cls(istamp) = 1
    else if(ABS(REAL(zw(istamp))) < eps) then
      cls(istamp) = 2
    else
      cls(istamp) = 3
    end if
    zz(istamp) = zw(istamp)*zw(istamp)
    if(cls(istamp) == 3) then
      ff(istamp) = f(istamp)
    else
      ff(istamp) = CMPLX(REAL(f(istamp)),0.0_dp, KIND=dp)
      zz(istamp) = CMPLX(REAL(zz(istamp)),0.0_dp, KIND=dp)
    end if
  end do

  gg   = ff
  a0   = (1.0_dp,0.0_dp)
  a1   = (0.0_dp,0.0_dp)
  b0   = (0.0_dp,0.0_dp)
  b1   = (1.0_dp,0.0_dp)
  sf   = (1.0_dp,0.0_dp)
  used = .FALSE.

! Convergence threshold from the initial residuals

  resmax = 0.0_dp
  do istamp=1,nz
    resmax(cls(istamp)) = MAX(resmax(cls(istamp)),cabs2(ff(istamp)))
  end do
  thresh = MAXVAL(resmax)*rel

  nblk = 0

  do while(nblk < nblkmax)

!   Residuals of the current convergent for the stamps not yet used

    nrem   = 0
    resmax = 0.0_dp
    do istamp=1,nz
      if(used(istamp)) then
        res(istamp) = -1.0_dp
      else
        nrem(cls(istamp)) = nrem(cls(istamp)) + 1
        den = cabs2(b1(istamp))
        if( den > 0.0_dp ) then
          res(istamp) = cabs2(a1(istamp)-ff(istamp)*b1(istamp)) / den
        else
          res(istamp) = -1.0_dp
        end if
        if(.NOT.(res(istamp) < HUGE(1.0_dp))) res(istamp) = -1.0_dp
        resmax(cls(istamp)) = MAX(resmax(cls(istamp)),res(istamp))
      end if
    end do

    if(.NOT.( (resmax(1) > thresh .AND. nrem(1) >= 2) .OR. &
              (resmax(2) > thresh .AND. nrem(2) >= 2) .OR. &
              (resmax(3) > thresh .AND. nrem(3) >= 1) )) exit

!   Collect the stamps with the largest residual in each class

    ntop = 0
    do ic=1,3
      do mstamp=1,stk(ic)
        found = .FALSE.
        kstamp = 0
        rtot = 0.0_dp
        do istamp=1,nz
          if(cls(istamp) /= ic .OR. used(istamp) .OR. res(istamp) <= 0.0_dp) cycle
          if(ANY(top(1:ntop(ic),ic) == istamp)) cycle
          if(res(istamp) > rtot) then
            rtot  = res(istamp)
            kstamp     = istamp
            found = .TRUE.
          end if
        end do
        if(.NOT.found) exit
        ntop(ic) = ntop(ic) + 1
        top(ntop(ic),ic) = kstamp
      end do
    end do

!   Try all candidate blocks

    best = 1.0e301_dp
    kbest = 0
    pbest = 0
    cbest_cls = 0
    abest = 0.0_dp; bbest = 0.0_dp; cbest = 0.0_dp; dbest = 0.0_dp; zbest = 0.0_dp

    do ic=1,2
      if(nrem(ic) < 2) cycle
      do istamp=1,ntop(ic)
        do jstamp=istamp+1,ntop(ic)
          kstamp = top(istamp,ic)
          pstamp = top(jstamp,ic)
          a = REAL(gg(kstamp))*REAL(gg(pstamp))
          b = 0.5_dp*(REAL(gg(kstamp))+REAL(gg(pstamp)))
          c = -(REAL(gg(kstamp))-REAL(gg(pstamp)))/(REAL(zz(kstamp))-REAL(zz(pstamp)))
          d = -(REAL(zz(kstamp))-REAL(zz(pstamp)))**2/4.0_dp
          z = 0.5_dp*(REAL(zz(kstamp))+REAL(zz(pstamp)))
          if(ABS(a) <= 0.0_dp) cycle
          fk = 1.0_dp/SQRT(ABS(a))
          a = a*fk
          b = b*fk
          c = c*fk
          rtot = 0.0_dp
          do mstamp=1,nz
            if(used(mstamp) .OR. mstamp == kstamp .OR. mstamp == pstamp) cycle
            an = a*sf(mstamp)
            bn = b + c*(zz(mstamp)-z)
            a2 = bn*a1(mstamp) + an*a0(mstamp)
            b2 = bn*b1(mstamp) + an*b0(mstamp)
            den = cabs2(b2)
            if( den > 0.0_dp ) then
              rr = cabs2(a2 - ff(mstamp)*b2) / den
            else
              rr = HUGE(1.0_dp)
            end if
            if( rr < HUGE(1.0_dp) ) then
              rtot = rtot + rr
            else
              rtot = rtot + 1.0e300_dp
            end if
          end do
          if(rtot < best) then
            best = rtot
            kbest = kstamp
            pbest = pstamp
            cbest_cls = ic
            abest = a; bbest = b; cbest = c; dbest = d; zbest = z
          end if
        end do
      end do
    end do

    if(nrem(3) >= 1) then
      do istamp=1,ntop(3)
        kstamp = top(istamp,3)
        a = cabs2(gg(kstamp))
        if(a <= 0.0_dp) cycle
        b = REAL(gg(kstamp))
        c = -AIMAG(gg(kstamp))/AIMAG(zz(kstamp))
        d = AIMAG(zz(kstamp))**2
        z = REAL(zz(kstamp))
        fk = 1.0_dp/SQRT(ABS(a))
        a = a*fk
        b = b*fk
        c = c*fk
        rtot = 0.0_dp
        do mstamp=1,nz
          if(used(mstamp) .OR. mstamp == kstamp) cycle
          an = a*sf(mstamp)
          bn = b + c*(zz(mstamp)-z)
          a2 = bn*a1(mstamp) + an*a0(mstamp)
          b2 = bn*b1(mstamp) + an*b0(mstamp)
          den = cabs2(b2)
          if( den > 0.0_dp ) then
            rr = cabs2(a2 - ff(mstamp)*b2) / den
          else
            rr = HUGE(1.0_dp)
          end if
          if( rr < HUGE(1.0_dp) ) then
            rtot = rtot + rr
          else
            rtot = rtot + 1.0e300_dp
          end if
        end do
        if(rtot < best) then
          best = rtot
          kbest = kstamp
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

    used(kbest) = .TRUE.
    if(pbest > 0) used(pbest) = .TRUE.

!   Update the working arrays of all remaining stamps

    do mstamp=1,nz
      if(used(mstamp)) cycle
      an = abest*sf(mstamp)
      bn = bbest + cbest*(zz(mstamp)-zbest)
      sn = (zz(mstamp)-zbest)**2 + dbest
      gg(mstamp) = (abest/gg(mstamp)-bn)/sn
      a2 = bn*a1(mstamp) + an*a0(mstamp)
      b2 = bn*b1(mstamp) + an*b0(mstamp)
      sf(mstamp) = sn
      a0(mstamp) = a1(mstamp)
      a1(mstamp) = a2
      b0(mstamp) = b1(mstamp)
      b1(mstamp) = b2
      nrm = 1.0_dp/MAX(ABS(REAL(a1(mstamp),dp))+ABS(AIMAG(a1(mstamp))),ABS(REAL(b1(mstamp),dp))+ABS(AIMAG(b1(mstamp))))
      a0(mstamp) = a0(mstamp)*nrm
      a1(mstamp) = a1(mstamp)*nrm
      b0(mstamp) = b0(mstamp)*nrm
      b1(mstamp) = b1(mstamp)*nrm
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
subroutine srg_contour_nodes(norb, e, flow, delta, omax, nnodes_max, nnodes, xnode, wnode)

  ! Gauss-Legendre panels along z = x + i delta for  St_pq = -(1/pi) Im int dx K_s(e_p - z, e_q - z) Sigma_c,pq(z)
  ! fine panels close to the kernel centres (e_p+e_q)/2, coarser panels in the pole region, growing panels outside

  integer, intent(in)   :: norb, nnodes_max
  real(dp), intent(in)  :: e(norb), flow, delta, omax
  integer, intent(out)  :: nnodes
  real(dp), intent(out) :: xnode(nnodes_max), wnode(nnodes_max)
  !=====
  integer,parameter             :: ORDF = 10
  integer                       :: ordn
  real(dp)              :: thn, thf = 3.0_dp, gfar = 0.3_dp, lext = 500.0_dp
  integer                       :: pstate,qstate,npair,ipair,jpair,izone,inode,nz,ord
  real(dp)              :: rn,elo,ehi,x,w,xa,xb,dist,xs,xe
  real(dp),allocatable  :: tn(:),wn(:)
  real(dp)              :: tf(ORDF),wf(ORDF)
  real(dp),allocatable  :: zlo(:),zhi(:),tmp(:)
  logical :: innear


  rn = 3.0_dp/SQRT(flow)

! Gauss-Legendre rules on (-1,1)

  ordn = SRG_NODE_ORDN
  thn  = SRG_NODE_THN
  allocate(tn(ordn), wn(ordn))
  call coeffs_gausslegint(-1.0_dp, 1.0_dp, tn, wn, ordn)
  call coeffs_gausslegint(-1.0_dp, 1.0_dp, tf, wf, ORDF)

! Near zones: merged intervals around all kernel centres

  npair = norb*(norb+1)/2
  allocate(zlo(npair),zhi(npair),tmp(npair))
  ipair = 0
  do pstate=1,norb
    do qstate=pstate,norb
      ipair = ipair + 1
      zlo(ipair) = 0.5_dp*(e(pstate)+e(qstate)) - rn
      zhi(ipair) = 0.5_dp*(e(pstate)+e(qstate)) + rn
    end do
  end do
! sort by lower edge (insertion sort)
  do ipair=2,npair
    xa = zlo(ipair); xb = zhi(ipair); jpair = ipair-1
    do while(jpair >= 1)
      if(zlo(jpair) <= xa) exit
      zlo(jpair+1) = zlo(jpair); zhi(jpair+1) = zhi(jpair); jpair = jpair-1
    end do
    zlo(jpair+1) = xa; zhi(jpair+1) = xb
  end do
! merge
  nz = 1
  do ipair=2,npair
    if(zlo(ipair) <= zhi(nz)) then
      zhi(nz) = MAX(zhi(nz),zhi(ipair))
    else
      nz = nz + 1
      zlo(nz) = zlo(ipair); zhi(nz) = zhi(ipair)
    end if
  end do

  elo = MINVAL(e) - omax
  ehi = MAXVAL(e) + omax
  xs  = elo - lext
  xe  = ehi + lext

! Build the panels

  nnodes = 0
  x = xs
  do while(x < xe - 1.0e-12_dp)

    ! inside a near zone?
    innear = .FALSE.
    xb = x
    do izone=1,nz
      if(x >= zlo(izone)-1.0e-12_dp .AND. x < zhi(izone)-1.0e-12_dp) then
        innear = .TRUE.
        xb = zhi(izone)
        exit
      end if
    end do

    if(innear) then
      w   = thn*delta
      ord = ordn
    else
      ! distance to the pole region
      dist = 0.0_dp
      if(x < elo) dist = elo - x
      if(x > ehi) dist = x - ehi
      w   = MAX(thf*delta,gfar*dist)
      ord = ORDF
      ! do not step over the start of a near zone
      do izone=1,nz
        if(zlo(izone) > x+1.0e-12_dp .AND. zlo(izone) < x+w) w = zlo(izone) - x
      end do
    end if

    xa = x
    xb = MIN(x+w,xe)
    if(innear) xb = MIN(xb,zhi(izone))
    if(nnodes + ord > nnodes_max) then
      call die('srg_contour_nodes: too many contour nodes')
    end if
    if(ord == ordn) then
      do inode=1,ord
        nnodes = nnodes + 1
        xnode(nnodes) = 0.5_dp*(xa+xb) + 0.5_dp*(xb-xa)*tn(inode)
        wnode(nnodes) = 0.5_dp*(xb-xa)*wn(inode)
      end do
    else
      do inode=1,ord
        nnodes = nnodes + 1
        xnode(nnodes) = 0.5_dp*(xa+xb) + 0.5_dp*(xb-xa)*tf(inode)
        wnode(nnodes) = 0.5_dp*(xb-xa)*wf(inode)
      end do
    end if
    x = xb

  end do

  deallocate(zlo,zhi,tmp)

end subroutine srg_contour_nodes


end module m_srg_contour_tools
