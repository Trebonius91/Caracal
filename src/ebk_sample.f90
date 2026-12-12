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
!     subroutine ebk_sample: samples the bond length r and the radial
!      momentum p_r of the diatomic molecule in the EBK quantized state
!     The bond length is distributed according to the classical time spent
!      at each r, P(r) ~ 1/p_r(r). With r(theta)=(r1+r2)/2-(r2-r1)/2*cos(theta),
!      the distribution of theta is proportional to w(theta)=sin(theta)/p_r,
!      which stays finite at the turning points and is sampled by rejection
!     The radial momentum p_r=sqrt(2*mu*(E-V_eff(r))) gets a random sign
!      (molecule is stretched or compressed)
!
!     part of EVB
!
subroutine ebk_sample(r,p_r)
use ebk_mod
implicit none
real(kind=8)::r  ! the sampled bond length (bohr)
real(kind=8)::p_r  ! the sampled radial momentum (atomic units)
real(kind=8)::rnd(3)  ! random numbers
real(kind=8)::r_cent,r_half  ! center and half width of the turning point interval
real(kind=8)::theta  ! the angle variable
real(kind=8)::w_act  ! the actual sampling weight
real(kind=8)::ebk_veff  ! the effective potential (function)
real(kind=8),parameter::pi_val=3.14159265358979323846d0  ! the pi

r_cent=0.5d0*(ebk_r1+ebk_r2)
r_half=0.5d0*(ebk_r2-ebk_r1)
!
!     Rejection sampling of theta
!
do
   call random_number(rnd)
   theta=pi_val*rnd(1)
   r=r_cent-r_half*cos(theta)
   p_r=sqrt(2.d0*ebk_mu*max(0.d0,ebk_e-ebk_veff(r)))
   if (p_r .le. 0.d0) cycle
   w_act=sin(theta)/p_r
   if (rnd(2)*ebk_wmax .le. w_act) exit
end do
!
!     Random direction of the radial motion
!
if (rnd(3) .lt. 0.5d0) p_r=-p_r

return
end subroutine ebk_sample
