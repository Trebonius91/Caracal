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
!     subroutine ebk_energy: determines the energy e_res of the EBK state
!      with the vibrational quantum number nu for the actual rotational
!      quantum number ebk_j (global), i.e., the solution of n(E)=nu, by
!      bisection (n(E) increases monotonically with E)
!     The energy borders are the minimum of the effective potential and the
!      lowest of its maxima left (e_left) and right (e_right) of the minimum
!      (repulsive wall at the lower border of the range, dissociation limit
!      at the upper border or top of a centrifugal barrier); n_high is the
!      (noninteger) vibrational quantum number at the highest bound energy
!      e_high, all states with nu <= n_high are bound within the range
!     stat=0: success, stat=1: state not bound (n_high < nu), stat=2: no
!      turning points at e_high (no bound state at all)
!     All energies relative to the minimum of V(r) (hartree)
!
!     part of EVB
!
subroutine ebk_energy(nu,e_res,e_high,e_left,e_right,n_high,stat)
use ebk_mod
implicit none
integer::nu  ! the vibrational quantum number
real(kind=8)::e_res  ! the resulting energy of the state
real(kind=8)::e_high  ! the highest bound energy within the scanned range
real(kind=8)::e_left,e_right  ! maxima of the eff. potential left/right of its minimum
real(kind=8)::n_high  ! vibrational quantum number at the highest bound energy
integer::stat  ! the success status
integer::i,iter  ! loop indices
integer::imin  ! grid index of the minimum of the effective potential
integer::stat_act  ! status of the action integral
real(kind=8)::v_act,e_low  ! actual effective potential and lower energy border
real(kind=8)::e_lo,e_hi,e_mid  ! borders and middle of the bisection interval
real(kind=8)::n_act  ! the actual vibrational quantum number
real(kind=8)::ebk_veff  ! the effective potential (function)

e_res=0.d0
!
!     Energy borders: minimum of the effective potential and its maxima
!      left and right of the minimum
!
imin=1
e_low=ebk_veff(ebk_r(1))
do i=2,ebk_npts
   v_act=ebk_veff(ebk_r(i))
   if (v_act .lt. e_low) then
      e_low=v_act
      imin=i
   end if
end do
e_left=ebk_veff(ebk_r(1))
do i=1,imin
   e_left=max(e_left,ebk_veff(ebk_r(i)))
end do
e_right=ebk_veff(ebk_r(imin))
do i=imin,ebk_npts
   e_right=max(e_right,ebk_veff(ebk_r(i)))
end do
e_high=min(e_left,e_right)
e_high=e_high-1.d-10*(e_high-e_low)
!
!     Check if the state is bound within the scanned range
!
call ebk_action(e_high,n_high,stat_act)
if (stat_act .ne. 0) then
   n_high=-0.5d0
   stat=2
   return
end if
if (n_high .lt. real(nu,kind=8)) then
   stat=1
   return
end if
!
!     Bisection: find E with n(E)=nu
!
e_lo=e_low
e_hi=e_high
do iter=1,200
   e_mid=0.5d0*(e_lo+e_hi)
   call ebk_action(e_mid,n_act,stat_act)
   if (stat_act .ne. 0 .or. n_act .lt. real(nu,kind=8)) then
      e_lo=e_mid
   else
      e_hi=e_mid
   end if
   if (e_hi-e_lo .lt. 1.d-13) exit
end do
e_res=0.5d0*(e_lo+e_hi)
stat=0

return
end subroutine ebk_energy
