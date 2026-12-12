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
!     subroutine stick_result: evaluate the result of a sticking coefficient
!      trajectory, stored in the message array: update the statistics, 
!      write its status and initial state to traj_results.dat (unit 58) and 
!      the final structure (first bead, direct coordinates) to 
!      XDATCAR_final (unit 57)
!      Only called by the master process (or the only process)
!
!     part of EVB
!
subroutine stick_result(traj_act,n_head,message,coord_inv,num_reactive, &
             & num_nonreactive,num_unfinished)
use general
use evb_mod
use pbc_mod
use ebk_mod
implicit none
integer::traj_act  ! number of the evaluated trajectory
integer::n_head  ! number of header entries in the message (result + initial state)
real(kind=8)::message(n_head+3*natoms*nbeads)  ! the trajectory result
real(kind=8)::coord_inv(3,3)  ! inverse of the unit cell matrix
integer::num_reactive,num_nonreactive,num_unfinished  ! the statistics
integer::i  ! loop index
real(kind=8)::pos(3),frac(3)  ! Cartesian and direct position of an atom
character(len=14)::res_name  ! the result of the trajectory

!
!     The result: 1: reactive, 0: not reactive, 0.5: unclassified
!
if (message(1) .gt. 0.99999d0) then
   res_name="reactive"
   num_reactive=num_reactive+1            
else if (message(1) .lt. 0.00001d0) then
   res_name="not_reactive"
   num_nonreactive=num_nonreactive+1
else 
   res_name="unfinished"
   num_unfinished=num_unfinished+1
end if
!
!     For the EBK initial state, also write the bond length and radial momentum
!
if (use_ebk) then
   write(58,'(i9,2x,a14,2f12.5,3f11.4,f12.6,f12.6)') traj_act,res_name,message(2:8)
else
   write(58,'(i9,2x,a14,2f12.5,3f11.4)') traj_act,res_name,message(2:6)
end if
!
!     Write the header of the XDATCAR_final file for the first structure
!
if (xdat_first) then
   write(57,'(a)') "Final sticking coefficient structures, from stick_coeff.x"
   write(57,*) vasp_scale
   write(57,*) vasp_a_vec
   write(57,*) vasp_b_vec
   write(57,*) vasp_c_vec
   do i=1,nelems_vasp
      write(57,'(a,a)',advance="no") " ",trim(vasp_names(i))
   end do
   write(57,*)
   write(57,*) vasp_numbers(1:nelems_vasp)
   xdat_first=.false.
end if
write(57,'(a,i9)') "Direct final structure of trajectory ",traj_act
!
!     As in usual CONTCAR files, give the positions in direct coordinates!
!     convert them back from cartesians, by using the inverse matrix
!
do i=1,natoms
   pos=message(n_head+(i-1)*3+1:n_head+(i-1)*3+3)
   frac=matmul(coord_inv,pos*bohr)
   write(57,*) frac(:)
end do

return
end subroutine stick_result
