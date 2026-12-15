! This file is part of dftd4.
! SPDX-Identifier: LGPL-3.0-or-later
!
! dftd4 is free software: you can redistribute it and/or modify it under
! the terms of the Lesser GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! dftd4 is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! Lesser GNU General Public License for more details.
!
! You should have received a copy of the Lesser GNU General Public License
! along with dftd4.  If not, see <https://www.gnu.org/licenses/>.

!> Utility functions for the dispersion models
module dftd4_model_utils
   use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
   use mctc_env, only : wp
   implicit none
   private

   public :: get_cn_weights, is_exceptional, weight_cn, zeta, dzeta, d2zeta, trapzd

contains


!> Calculate normalized Gaussian CN reference weights and optionally their
!> first and second derivatives with respect to the coordination number.
!>
!> Multiplying numerator and denominator by
!> `exp(-max_arg - da_max*(c - c0) + wf_max*(c - c0)**2)` around the evaluation
!> point `c0` (where `max_arg` is the largest Gaussian exponent) is an exact
!> identity for the weights and their first and second CN derivatives. At
!> `c = c0`, the dominant term becomes unity with zero shifted derivatives,
!> preventing underflow of the normalization denominator, overflow of its
!> inverse powers, and dominant-term cancellation in the CN derivatives.
pure subroutine get_cn_weights(wf_base, cn, cnref, ngw, gwk, dgwk, d2gwk)

   !> Base Gaussian weighting factor
   real(wp), intent(in) :: wf_base

   !> Coordination number of the atom
   real(wp), intent(in) :: cn

   !> Reference coordination numbers for this species
   real(wp), intent(in) :: cnref(:)

   !> Number of Gaussian weights per reference system
   integer, intent(in) :: ngw(:)

   !> Normalized Gaussian weights for each reference system
   real(wp), intent(out) :: gwk(:)

   !> First derivative of the weights w.r.t. the coordination number
   real(wp), intent(out), optional :: dgwk(:)

   !> Second derivative of the weights w.r.t. the coordination number
   real(wp), intent(out), optional :: d2gwk(:)

   integer :: nref, iref, igw
   logical :: has_term
   real(wp) :: dcn, dcn2, wf, arg, max_arg, da_max, wf_max
   real(wp) :: gw, da, expw, expd, expdd, norm, dnorm, d2norm, inv_norm
   real(wp) :: dg(size(cnref))

   intrinsic :: exp

   nref = size(cnref)
   gwk(:) = 0.0_wp
   if (present(dgwk)) dgwk(:) = 0.0_wp
   if (present(d2gwk)) d2gwk(:) = 0.0_wp
   if (nref == 0) return

   ! Find the dominant Gaussian exponent and its CN derivatives (da_max, -2*wf_max).
   has_term = .false.
   max_arg = 0.0_wp
   da_max = 0.0_wp
   wf_max = 0.0_wp
   do iref = 1, nref
      dcn = cnref(iref) - cn
      dcn2 = dcn * dcn
      do igw = 1, ngw(iref)
         wf = igw * wf_base
         arg = -wf * dcn2
         if (.not. has_term .or. arg > max_arg) then
            has_term = .true.
            max_arg = arg
            da_max = 2.0_wp * wf * dcn
            wf_max = wf
         end if
      end do
   end do
   if (.not. has_term) return

   if (present(d2gwk)) then
      ! Accumulate shifted weights in [0, 1] and shifted 1st/2nd CN derivatives.
      norm = 0.0_wp
      dnorm = 0.0_wp
      d2norm = 0.0_wp
      do iref = 1, nref
         dcn = cnref(iref) - cn
         dcn2 = dcn * dcn
         expw = 0.0_wp
         expd = 0.0_wp
         expdd = 0.0_wp
         do igw = 1, ngw(iref)
            wf = igw * wf_base
            arg = -wf * dcn2
            gw = exp(arg - max_arg)
            da = 2.0_wp * wf * dcn - da_max
            expw = expw + gw
            expd = expd + da * gw
            expdd = expdd + (da * da - 2.0_wp * (wf - wf_max)) * gw
         end do
         gwk(iref) = expw
         dg(iref) = expd
         d2gwk(iref) = expdd
         norm = norm + expw
         dnorm = dnorm + expd
         d2norm = d2norm + expdd
      end do

      ! Quotient rule using inv_norm <= 1 only to first power (no norm**2/norm**3).
      inv_norm = 1.0_wp / norm
      do iref = 1, nref
         gwk(iref) = gwk(iref) * inv_norm
         dg(iref) = inv_norm * (dg(iref) - gwk(iref) * dnorm)
         d2gwk(iref) = inv_norm * (d2gwk(iref) - 2.0_wp * dg(iref) * dnorm &
            & - gwk(iref) * d2norm)
      end do
      if (present(dgwk)) dgwk(:nref) = dg(:nref)

   else if (present(dgwk)) then
      ! Accumulate shifted weights and shifted 1st CN derivatives.
      norm = 0.0_wp
      dnorm = 0.0_wp
      do iref = 1, nref
         dcn = cnref(iref) - cn
         dcn2 = dcn * dcn
         expw = 0.0_wp
         expd = 0.0_wp
         do igw = 1, ngw(iref)
            wf = igw * wf_base
            arg = -wf * dcn2
            gw = exp(arg - max_arg)
            da = 2.0_wp * wf * dcn - da_max
            expw = expw + gw
            expd = expd + da * gw
         end do
         gwk(iref) = expw
         dgwk(iref) = expd
         norm = norm + expw
         dnorm = dnorm + expd
      end do

      inv_norm = 1.0_wp / norm
      do iref = 1, nref
         gwk(iref) = gwk(iref) * inv_norm
         dgwk(iref) = inv_norm * (dgwk(iref) - gwk(iref) * dnorm)
      end do

   else
      ! Shifted log-sum-exp weights only.
      norm = 0.0_wp
      do iref = 1, nref
         dcn = cnref(iref) - cn
         dcn2 = dcn * dcn
         expw = 0.0_wp
         do igw = 1, ngw(iref)
            wf = igw * wf_base
            arg = -wf * dcn2
            expw = expw + exp(arg - max_arg)
         end do
         gwk(iref) = expw
         norm = norm + expw
      end do

      inv_norm = 1.0_wp / norm
      gwk(:nref) = gwk(:nref) * inv_norm
   end if

end subroutine get_cn_weights


!> Check whether we are dealing with an exceptional value, NaN or Inf
elemental function is_exceptional(val)
   real(wp), intent(in) :: val
   logical :: is_exceptional
   is_exceptional = ieee_is_nan(val) .or. abs(val) > huge(val)
end function is_exceptional


elemental function weight_cn(wf,cn,cnref) result(cngw)
   real(wp),intent(in) :: wf, cn, cnref
   real(wp) :: cngw
   intrinsic :: exp
   cngw = exp ( -wf * ( cn - cnref )**2 )
end function weight_cn

!> charge scaling function
elemental function zeta(a, c, qref, qmod)
   real(wp), intent(in) :: a
   real(wp), intent(in) :: c
   real(wp), intent(in) :: qref
   real(wp), intent(in) :: qmod
   real(wp) :: zeta

   intrinsic :: exp

   if (qmod < 0.0_wp) then
      zeta = exp( a )
   else
      zeta = exp( a * ( 1.0_wp - exp( c * ( 1.0_wp - qref/qmod ) ) ) )
   end if

end function zeta

!> derivative of charge scaling function w.r.t. charge
elemental function dzeta(a, c, qref, qmod)
   real(wp), intent(in) :: a
   real(wp), intent(in) :: c
   real(wp), intent(in) :: qref
   real(wp), intent(in) :: qmod
   real(wp) :: dzeta

   intrinsic :: exp

   if (qmod < 0.0_wp) then
      dzeta = 0.0_wp
   else
      dzeta = - a * c * exp( c * ( 1.0_wp - qref/qmod ) ) &
         & * zeta(a,c,qref,qmod) * qref / ( qmod**2 )
   end if

end function dzeta

!> Second derivative of charge scaling w.r.t. charge.
elemental function d2zeta(a, c, qref, qmod) result(second)
   real(wp), intent(in) :: a, c, qref, qmod
   real(wp) :: second, ex, slope

   if (qmod < 0.0_wp) then
      second = 0.0_wp
   else
      ex = exp(c*(1.0_wp - qref/qmod))
      slope = c*qref/qmod**2
      second = a*ex*zeta(a, c, qref, qmod) &
         & * ((a*ex - 1.0_wp)*slope**2 + 2.0_wp*slope/qmod)
   end if
end function d2zeta


!> numerical Casimir--Polder integration
pure function trapzd(pol)
   real(wp), intent(in) :: pol(23)
   real(wp) :: trapzd

   real(wp), parameter :: freq(23) = [ &
      & 0.000001_wp, 0.050000_wp, 0.100000_wp, &
      & 0.200000_wp, 0.300000_wp, 0.400000_wp, &
      & 0.500000_wp, 0.600000_wp, 0.700000_wp, &
      & 0.800000_wp, 0.900000_wp, 1.000000_wp, &
      & 1.200000_wp, 1.400000_wp, 1.600000_wp, &
      & 1.800000_wp, 2.000000_wp, 2.500000_wp, &
      & 3.000000_wp, 4.000000_wp, 5.000000_wp, &
      & 7.500000_wp, 10.00000_wp]
   real(wp), parameter :: weights(23) = 0.5_wp * [ &
      &  ( freq (2) - freq (1) ),  &
      &  ( freq (2) - freq (1) ) + ( freq (3) - freq (2) ),  &
      &  ( freq (3) - freq (2) ) + ( freq (4) - freq (3) ),  &
      &  ( freq (4) - freq (3) ) + ( freq (5) - freq (4) ),  &
      &  ( freq (5) - freq (4) ) + ( freq (6) - freq (5) ),  &
      &  ( freq (6) - freq (5) ) + ( freq (7) - freq (6) ),  &
      &  ( freq (7) - freq (6) ) + ( freq (8) - freq (7) ),  &
      &  ( freq (8) - freq (7) ) + ( freq (9) - freq (8) ),  &
      &  ( freq (9) - freq (8) ) + ( freq(10) - freq (9) ),  &
      &  ( freq(10) - freq (9) ) + ( freq(11) - freq(10) ),  &
      &  ( freq(11) - freq(10) ) + ( freq(12) - freq(11) ),  &
      &  ( freq(12) - freq(11) ) + ( freq(13) - freq(12) ),  &
      &  ( freq(13) - freq(12) ) + ( freq(14) - freq(13) ),  &
      &  ( freq(14) - freq(13) ) + ( freq(15) - freq(14) ),  &
      &  ( freq(15) - freq(14) ) + ( freq(16) - freq(15) ),  &
      &  ( freq(16) - freq(15) ) + ( freq(17) - freq(16) ),  &
      &  ( freq(17) - freq(16) ) + ( freq(18) - freq(17) ),  &
      &  ( freq(18) - freq(17) ) + ( freq(19) - freq(18) ),  &
      &  ( freq(19) - freq(18) ) + ( freq(20) - freq(19) ),  &
      &  ( freq(20) - freq(19) ) + ( freq(21) - freq(20) ),  &
      &  ( freq(21) - freq(20) ) + ( freq(22) - freq(21) ),  &
      &  ( freq(22) - freq(21) ) + ( freq(23) - freq(22) ),  &
      &  ( freq(23) - freq(22) ) ]

   trapzd = sum(pol*weights)

end function trapzd


end module dftd4_model_utils
