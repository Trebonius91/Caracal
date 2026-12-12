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
!     function ebk_veff: returns the effective radial potential of the
!      diatomic molecule for the bond length r: the cubic spline
!      interpolation of V(r) plus the centrifugal term J(J+1)/(2*mu*r^2)
!      (atomic units, hbar=1)
!     r must be within the borders of the bond length grid
!
!     part of EVB
!
real(kind=8) function ebk_veff(r)
use ebk_mod
implicit none
real(kind=8)::r  ! the bond length (bohr)
integer::klo,khi,k  ! indices of the grid interval containing r
real(kind=8)::h,a,b  ! interval length and interpolation weights
!
!     Find the grid interval by bisection (the grid may be nonuniform
!      if it was read in from file)
!
klo=1
khi=ebk_npts
do while (khi-klo .gt. 1)
   k=(khi+klo)/2
   if (ebk_r(k) .gt. r) then
      khi=k
   else
      klo=k
   end if
end do
!
!     The cubic spline value of V(r)
!
h=ebk_r(khi)-ebk_r(klo)
a=(ebk_r(khi)-r)/h
b=(r-ebk_r(klo))/h
ebk_veff=a*ebk_v(klo)+b*ebk_v(khi)+((a*a*a-a)*ebk_y2(klo)+(b*b*b-b)*ebk_y2(khi)) &
   & *(h*h)/6.d0
!
!     Add the centrifugal term
!
ebk_veff=ebk_veff+real(ebk_j*(ebk_j+1),kind=8)/(2.d0*ebk_mu*r*r)

return
end function ebk_veff
