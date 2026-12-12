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
!     subroutine ebk_turn: determines the inner (r1) and outer (r2) classical
!      turning points of the radial motion of the diatomic molecule for
!      the energy e, i.e., the bond lengths left and right of the minimum
!      of the effective potential where ebk_veff(r)=e
!     For a centrifugal barrier, r2 is the turning point in front of it
!     stat=0: success, stat=1: no inner turning point in the scan range,
!      stat=2: no outer turning point in the scan range, stat=3: e is
!      below the minimum of the effective potential
!
!     part of EVB
!
subroutine ebk_turn(e,r1,r2,stat)
use ebk_mod
implicit none
real(kind=8)::e  ! the energy (hartree)
real(kind=8)::r1,r2  ! the inner and outer turning points (bohr)
integer::stat  ! the success status
integer::i,iter  ! loop indices
integer::imin  ! grid index of the minimum of the effective potential
real(kind=8)::v_act,v_low  ! actual and lowest effective potential values
real(kind=8)::r_lo,r_hi,r_mid  ! borders and middle of the bisection interval
real(kind=8)::ebk_veff  ! the effective potential (function)

stat=0
r1=0.d0
r2=0.d0
!
!     The minimum of the effective potential on the grid
!
imin=1
v_low=ebk_veff(ebk_r(1))
do i=2,ebk_npts
   v_act=ebk_veff(ebk_r(i))
   if (v_act .lt. v_low) then
      v_low=v_act
      imin=i
   end if
end do
if (e .le. v_low) then
   stat=3
   return
end if
!
!     Inner turning point: first grid point left of the minimum with a
!      higher effective potential, then bisection in the grid interval
!
stat=1
do i=imin-1,1,-1
   if (ebk_veff(ebk_r(i)) .ge. e) then
      r_lo=ebk_r(i)
      r_hi=ebk_r(i+1)
      do iter=1,100
         r_mid=0.5d0*(r_lo+r_hi)
         if (ebk_veff(r_mid) .ge. e) then
            r_lo=r_mid
         else
            r_hi=r_mid
         end if
         if (r_hi-r_lo .lt. 1.d-13) exit
      end do
      r1=0.5d0*(r_lo+r_hi)
      stat=0
      exit
   end if
end do
if (stat .ne. 0) return
!
!     Outer turning point: first grid point right of the minimum with a
!      higher effective potential, then bisection in the grid interval
!
stat=2
do i=imin+1,ebk_npts
   if (ebk_veff(ebk_r(i)) .ge. e) then
      r_lo=ebk_r(i-1)
      r_hi=ebk_r(i)
      do iter=1,100
         r_mid=0.5d0*(r_lo+r_hi)
         if (ebk_veff(r_mid) .ge. e) then
            r_hi=r_mid
         else
            r_lo=r_mid
         end if
         if (r_hi-r_lo .lt. 1.d-13) exit
      end do
      r2=0.5d0*(r_lo+r_hi)
      stat=0
      exit
   end if
end do

return
end subroutine ebk_turn
