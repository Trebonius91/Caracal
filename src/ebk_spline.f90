!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!   CARACAL - Ring polymer molecular dynamics and rate constant calculations
!             on black-box generated potential energy surfaces
!
!   Copyright (c) 2026 by Julien Steffen (mail@j-steffen.org)
!                         Stefan Grimme (grimme@thch.uni-bonn.de) (QMDFF code)
!
!   Permission is hereby granted, free of charge, to any person obtaining a
!   copy of this software and associated documentation files (the "Software"),
!   to deal in the Software without restriction, including without limitation
!   the rights to use, copy, modify, merge, publish, distribute, sublicense,
!   and/or sell copies of the Software, and to permit persons to whom the
!   Software is furnished to do so, subject to the following conditions:
!
!   The above copyright notice and this permission notice shall be included in
!   all copies or substantial portions of the Software.
!
!   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
!   IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
!   FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL
!   THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
!   LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
!   FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
!   DEALINGS IN THE SOFTWARE.
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!
!     subroutine ebk_spline: calculates the second derivatives of a
!      natural cubic spline through the potential energy points V(r)
!      of the diatomic molecule (needed for the EBK quantization)
!     The routine follows: Numerical Recipes, 3rd ed., p. 146-147
!
!     part of EVB
!
subroutine ebk_spline
use ebk_mod
implicit none
integer::i  ! loop index
integer::n  ! number of grid points
real(kind=8)::sig,p  ! intermediate values of the tridiagonal algorithm
real(kind=8),allocatable::u(:)  ! decomposition of the tridiagonal system

n=ebk_npts
if (allocated(ebk_y2)) deallocate(ebk_y2)
allocate(ebk_y2(n),u(n))
!
!     Natural spline: zero second derivatives at both borders
!
ebk_y2(1)=0.d0
u(1)=0.d0
!
!     Decomposition loop of the tridiagonal algorithm
!
do i=2,n-1
   sig=(ebk_r(i)-ebk_r(i-1))/(ebk_r(i+1)-ebk_r(i-1))
   p=sig*ebk_y2(i-1)+2.d0
   ebk_y2(i)=(sig-1.d0)/p
   u(i)=(ebk_v(i+1)-ebk_v(i))/(ebk_r(i+1)-ebk_r(i))-(ebk_v(i)-ebk_v(i-1)) &
      & /(ebk_r(i)-ebk_r(i-1))
   u(i)=(6.d0*u(i)/(ebk_r(i+1)-ebk_r(i-1))-sig*u(i-1))/p
end do
ebk_y2(n)=0.d0
!
!     Backsubstitution loop
!
do i=n-1,1,-1
   ebk_y2(i)=ebk_y2(i)*ebk_y2(i+1)+u(i)
end do
deallocate(u)

return
end subroutine ebk_spline
