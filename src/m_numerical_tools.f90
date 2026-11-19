!=========================================================================
! This file is part of MOLGW.
! Author: Fabien Bruneval
!
! This module contains
! some basic numerical algorithms
!
!=========================================================================
#include "molgw.h"
module m_numerical_tools
  use m_definitions
  use m_warning, only: die


  implicit none

contains


!=========================================================================
!
! Compute the coefficients (supports and weights)
! for Gauss-Legendre integration.
! Inspired by a routine due to G. Rybicki.
!
! Input:
! xmin=lower bound of integration
! xmax=upper bound of integration
! n=order of integration
!
! Output:
! x(n)=array of support points
! weights(n)=array of integration weights
!
subroutine coeffs_gausslegint(xmin, xmax, x, weights, n)


  integer, intent(in) :: n
  real(dp), intent(in) :: xmin, xmax
  real(dp), intent(out) :: x(n), weights(n)
  !=====
  real(dp) :: tol, xl, xmean, z, p1, p2, p3, pp, z1
  integer  :: i, j
  !=====

  tol=1.d-13

  xl=(xmax-xmin)*0.50_dp
  xmean=(xmax+xmin)*0.50_dp

  do i=1, (n+1)/2
    z = COS(pi*(i-0.250_dp)/(n+0.50_dp))

    do

      p1=1.0_dp
      p2=0.0_dp

      do j=1, n

        p3=p2
        p2=p1
        p1=((2.0_dp*j - 1.0_dp)*z*p2 - (j-1.0_dp)*p3)/j

      end do

      pp=n*(p2-z*p1)/(1.0_dp - z**2)
      z1=z
      z=z1-p1/pp

      if(abs(z-z1) < tol) exit

    end do

    x(i)=xmean-xl*z
    x(n+1-i)=xmean+xl*z
    weights(i)=2.0_dp * xl/((1.0_dp-z**2)*pp**2)
    weights(n+1-i)=weights(i)

  end do

end subroutine coeffs_gausslegint


!=========================================================================
function pade(z_in, f_in, z_out) RESULT(f_out)

  complex(dp), intent(in) :: z_in(:), f_in(:)
  complex(dp), intent(in) :: z_out
  complex(dp) :: f_out
  !=====
  integer     :: np
  complex(dp), allocatable :: aa(:)
  !=====

  np = SIZE(z_in)
  allocate(aa(np))

  call calculate_pade_a(aa, z_in, f_in)
  f_out = pade_evaluate(z_in, aa, z_out)

  deallocate(aa)

end function pade


!=========================================================================
! Evaluate the Thiele continued fraction with coefficients aa (from calculate_pade_a)
pure function pade_evaluate(z_in, aa, z_out) RESULT(f_out)

  complex(dp), intent(in) :: z_in(:), aa(:)
  complex(dp), intent(in) :: z_out
  complex(dp) :: f_out
  !=====
  integer     :: ip, np
  complex(dp) :: az0, az1, az2, bz0, bz1, bz2
  !=====

  np = SIZE(z_in)

  az0 = (0.0_dp, 0.0_dp)
  az1 = aa(1)
  bz0 = (1.0_dp, 0.0_dp)
  bz1 = (1.0_dp, 0.0_dp)

  do ip=1, np-1
    az2 = az1 + ( z_out - z_in(ip) ) * aa(ip+1) * az0
    bz2 = bz1 + ( z_out - z_in(ip) ) * aa(ip+1) * bz0
    az0 = az1
    az1 = az2
    bz0 = bz1
    bz1 = bz2
  end do

  f_out = az1 / bz1

end function pade_evaluate


!=========================================================================
subroutine calculate_pade_a(aa, z_in, f_in)

  complex(dp), intent(in)  :: z_in(:), f_in(:)
  complex(dp), intent(out) :: aa(:)
  !=====
  integer     :: np, ip, jp
  complex(dp), allocatable :: gtmp(:, :)
  !=====

  np = SIZE(z_in)
  allocate(gtmp(np, np))

  gtmp(1, 1:np) = f_in(1:np)

  do ip=2, np
    do jp=ip, np
      gtmp(ip, jp) = (gtmp(ip-1, ip-1) - gtmp(ip-1, jp)) / ( (z_in(jp) - z_in(ip-1)) * gtmp(ip-1, jp) )
    end do
  end do
  do ip=1, np
    aa(ip) = gtmp(ip, ip)
  end do

  deallocate(gtmp)

end subroutine calculate_pade_a


!=========================================================================
end module m_numerical_tools
!=========================================================================
