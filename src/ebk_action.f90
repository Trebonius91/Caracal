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
!     subroutine ebk_action: calculates the (noninteger) vibrational quantum
!      number n(e) of the diatomic molecule for the energy e from the
!      EBK quantization condition (atomic units, hbar=1):
!      n(e) = 1/pi * int_{r1}^{r2} sqrt(2*mu*(e-V_eff(r))) dr - 1/2
!     The integral is evaluated with the substitution
!      r(theta)=(r1+r2)/2-(r2-r1)/2*cos(theta), theta in [0,pi], such that
!      the integrand vanishes smoothly at the turning points, and the
!      midpoint rule with ebk_nquad points
!     stat: success status of the turning point search (see ebk_turn)
!
!     part of EVB
!
subroutine ebk_action(e,n_act,stat)
use ebk_mod
implicit none
real(kind=8)::e  ! the energy (hartree)
real(kind=8)::n_act  ! the resulting vibrational quantum number
integer::stat  ! the success status
integer::k  ! loop index
real(kind=8)::r1,r2  ! the turning points (bohr)
real(kind=8)::r_cent,r_half  ! center and half width of the turning point interval
real(kind=8)::theta,dtheta  ! the angle variable and its increment
real(kind=8)::r_act,p_act  ! actual bond length and radial momentum
real(kind=8)::integral  ! the action integral
real(kind=8)::ebk_veff  ! the effective potential (function)
real(kind=8),parameter::pi_val=3.14159265358979323846d0  ! the pi

n_act=-0.5d0
call ebk_turn(e,r1,r2,stat)
if (stat .ne. 0) return
r_cent=0.5d0*(r1+r2)
r_half=0.5d0*(r2-r1)
dtheta=pi_val/real(ebk_nquad,kind=8)
integral=0.d0
do k=1,ebk_nquad
   theta=(real(k,kind=8)-0.5d0)*dtheta
   r_act=r_cent-r_half*cos(theta)
   p_act=sqrt(2.d0*ebk_mu*max(0.d0,e-ebk_veff(r_act)))
   integral=integral+p_act*r_half*sin(theta)*dtheta
end do
n_act=integral/pi_val-0.5d0

return
end subroutine ebk_action
