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

module test_hessian
   use dftd4, only : d4_model, dispersion_model, d4_qmod, new_d4_model, new_dispersion_model, &
      & rational_damping_param, realspace_cutoff, &
      & get_dispersion_hessian, get_dispersion_hessian_numdiff
   use dftd4_disp, only : get_dispersion2_hessian
   use mctc_env, only : wp
   use mctc_env_testing, only : new_unittest, unittest_type, error_type, check
   use mctc_io, only : structure_type, new
   use mstore, only : get_structure
   use test_dftd4, only : check_numhess, check_hess_partition
   implicit none
   private
   public :: collect_hessian

   character(len=3), parameter :: models(*) = ["D4 ", "D4S"]
   type(rational_damping_param), parameter :: two_body = rational_damping_param(&
      & s8=0.95948085_wp, s9=0.0_wp, a1=0.38574991_wp, a2=4.80688534_wp)
   type(realspace_cutoff), parameter :: cutoff = realspace_cutoff(&
      & cn=20.0_wp, disp2=18.0_wp, width2=4.0_wp, disp3=12.0_wp, width3=2.0_wp)
   real(wp), parameter :: lattice(3, 3) = reshape([8.0_wp, 0.0_wp, 0.0_wp, &
      & 1.3_wp, 9.0_wp, 0.0_wp, -0.6_wp, 0.9_wp, 8.5_wp], [3, 3])

contains

subroutine collect_hessian(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [ &
      & new_unittest("C6 second derivatives", test_c6), &
      & new_unittest("constant charge scaling", test_constant_scaling), &
      & new_unittest("molecular two-body Hessian", test_molecular), &
      & new_unittest("periodic two-body Hessian", test_periodic), &
      & new_unittest("single-atom periodic Hessian", test_single_atom), &
      & new_unittest("two-body Hessian partitions", test_partition), &
      & new_unittest("total Hessian with ATM", test_total), &
      & new_unittest("partially periodic numerical fallback", test_partial_periodicity) &
      & ]
end subroutine collect_hessian

subroutine test_c6(error)
   type(error_type), allocatable, intent(out) :: error
   integer :: i

   do i = 1, size(models)
      call check_c6(error, models(i), [1.2_wp, 0.4_wp, 2.3_wp], [-0.4_wp, 0.1_wp, 0.3_wp])
      if (allocated(error)) return
   end do
end subroutine test_c6

subroutine test_constant_scaling(error)
   type(error_type), allocatable, intent(out) :: error
   integer :: i

   ! Negative effective charge on O gives constant scaling. H is far from all CN references.
   do i = 1, size(models)
      call check_c6(error, models(i), [1.2_wp, 1.0e4_wp, 2.3_wp], [-9.0_wp, 0.1_wp, 0.3_wp])
      if (allocated(error)) return
   end do
end subroutine test_constant_scaling

! Differentiate the existing first-derivative API, including diagonal pairs.
subroutine check_c6(error, name, cn, q)
   type(error_type), allocatable, intent(out) :: error
   character(len=*), intent(in) :: name
   real(wp), intent(in) :: cn(3), q(3)
   type(structure_type) :: mol
   class(dispersion_model), allocatable :: model
   real(wp), parameter :: step = 1.0e-5_wp, tol = 2.0e-7_wp
   real(wp) :: dcn(3), dqstep(3), c6(3, 3), dc(3, 3), dcc(3, 3), dccij(3, 3)
   real(wp) :: dq(3, 3), dqq(3, 3), dqqij(3, 3), dcq(3, 3), dcqij(3, 3)
   real(wp) :: cp(3, 3), qp(3, 3), cm(3, 3), qm(3, 3), ec(3, 3), eq(3, 3), scale
   real(wp), allocatable :: gw(:, :, :), gc(:, :, :), gcc(:, :, :)
   real(wp), allocatable :: gq(:, :, :), gqq(:, :, :), gcq(:, :, :)
   integer :: mref, k, variable

   call new(mol, [8, 1, 6], reshape([0.0_wp, 0.0_wp, 0.0_wp, &
      & 1.8_wp, 0.2_wp, 0.1_wp, -0.4_wp, 2.5_wp, 0.3_wp], [3, 3]))
   call new_dispersion_model(error, model, mol, name)
   if (allocated(error)) return
   mref = maxval(model%ref)
   allocate(gw(mref, 3, model%ncoup), gc(mref, 3, model%ncoup), gcc(mref, 3, model%ncoup), &
      & gq(mref, 3, model%ncoup), gqq(mref, 3, model%ncoup), gcq(mref, 3, model%ncoup))
   call model%weight_references_hessian(mol, cn, q, gw, gc, gcc, gq, gqq, gcq)
   call model%get_atomic_c6_hessian(mol, gw, gc, gcc, c6, dc, dcc, dccij, &
      & gq, gqq, gcq, dq, dqq, dqqij, dcq, dcqij)
   do variable = 1, 2
      do k = 1, 3
         dcn = 0.0_wp
         dqstep = 0.0_wp
         ec = 0.0_wp
         eq = 0.0_wp
         if (variable == 1) then
            dcn(k) = step
            ec(k, :) = dcc(k, :)
            ec(:, k) = ec(:, k) + dccij(:, k)
            eq(k, :) = dcq(k, :)
            eq(:, k) = eq(:, k) + dcqij(k, :)
         else
            dqstep(k) = step
            ec(k, :) = dcq(k, :)
            ec(:, k) = ec(:, k) + dcqij(:, k)
            eq(k, :) = dqq(k, :)
            eq(:, k) = eq(:, k) + dqqij(:, k)
         end if

         call model%weight_references(mol, cn+dcn, q+dqstep, gw, gc, gq)
         call model%get_atomic_c6(mol, gw, gc, gq, c6, cp, qp)
         call model%weight_references(mol, cn-dcn, q-dqstep, gw, gc, gq)
         call model%get_atomic_c6(mol, gw, gc, gq, c6, cm, qm)
         scale = max(1.0_wp, maxval(abs(ec)), maxval(abs(eq)))
         call check(error, all(abs(ec-(cp-cm)/(2*step)) <= tol*scale), "C6 CN derivative mismatch")
         if (allocated(error)) return
         call check(error, all(abs(eq-(qp-qm)/(2*step)) <= tol*scale), "C6 charge derivative mismatch")
         if (allocated(error)) return
      end do
   end do
end subroutine check_c6

subroutine periodic_cell(mol)
   type(structure_type), intent(out) :: mol

   call new(mol, [30, 8, 1], reshape([0.0_wp, 0.0_wp, 0.0_wp, &
      & 3.0_wp, 0.1_wp, 0.2_wp, 0.5_wp, 2.0_wp, 0.3_wp], [3, 3]), &
      & charge=1.0_wp, lattice=lattice, periodic=[.true., .true., .true.])
end subroutine periodic_cell

subroutine test_molecular(error)
   type(error_type), allocatable, intent(out) :: error
   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "01")
   call check_two_body(error, mol)
end subroutine test_molecular

subroutine test_periodic(error)
   type(error_type), allocatable, intent(out) :: error
   type(structure_type) :: mol

   call periodic_cell(mol)
   call check_two_body(error, mol)
end subroutine test_periodic

subroutine check_two_body(error, mol)
   type(error_type), allocatable, intent(out) :: error
   type(structure_type), intent(in) :: mol
   integer, parameter :: charges(*) = [d4_qmod%eeq, d4_qmod%eeqbc]
   integer :: i, j

   do i = 1, size(models)
      do j = 1, size(charges)
         call check_numhess(error, mol, models(i), two_body, cutoff, charges(j))
         if (allocated(error)) return
      end do
   end do
end subroutine check_two_body

subroutine test_total(error)
   type(error_type), allocatable, intent(out) :: error
   type(structure_type) :: mol
   type(rational_damping_param) :: param

   call periodic_cell(mol)
   param = two_body
   param%s9 = 1.0_wp
   call check_numhess(error, mol, "D4", param, cutoff)
end subroutine test_total

subroutine test_partial_periodicity(error)
   type(error_type), allocatable, intent(out) :: error
   type(structure_type) :: mol
   type(d4_model) :: d4
   real(wp) :: hess(3, 3, 3, 3), numeric(3, 3, 3, 3)

   call periodic_cell(mol)
   mol%periodic(3) = .false.
   call new_d4_model(error, d4, mol)
   if (allocated(error)) return
   call get_dispersion_hessian(mol, d4, two_body, cutoff, hess, error=error)
   if (allocated(error)) return
   call get_dispersion_hessian_numdiff(mol, d4, two_body, cutoff, numeric, error=error)
   if (allocated(error)) return
   call check(error, all(abs(hess-numeric) <= 1.0e-12_wp))
end subroutine test_partial_periodicity

subroutine test_single_atom(error)
   type(error_type), allocatable, intent(out) :: error
   type(structure_type) :: mol
   type(d4_model) :: d4
   real(wp) :: hess(3, 3)

   call new(mol, [8], reshape([0.0_wp, 0.0_wp, 0.0_wp], [3, 1]), &
      & charge=-1.0_wp, lattice=lattice, periodic=[.true., .true., .true.])
   call new_d4_model(error, d4, mol)
   if (allocated(error)) return
   call get_dispersion2_hessian(error, mol, d4, two_body, cutoff, hess)
   if (allocated(error)) return
   call check(error, all(abs(hess) <= 1.0e-14_wp))
end subroutine test_single_atom

subroutine test_partition(error)
   type(error_type), allocatable, intent(out) :: error
   type(structure_type) :: mol

   call periodic_cell(mol)
   ! Six distinct pairs and eight partitions exercise two empty partitions.
   call check_hess_partition(error, mol, two_body, cutoff, get_dispersion2_hessian, 8)
end subroutine test_partition

end module test_hessian
