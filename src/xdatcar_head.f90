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
!     subroutine xdatcar_head: write the header of one XDATCAR frame 
!      (comment line, scaling factor, unit cell vectors, element names and
!      numbers, "Direct configuration=" line) to the given file unit.
!      Each frame gets its own full header (as in VASP NPT runs or ASE), such
!      that XDATCAR files can be concatenated and the frames are independent
!
!     part of EVB
!
subroutine xdatcar_head(iunit,comment,iframe)
use pbc_mod
implicit none
integer::iunit  ! the file unit of the XDATCAR file
character(len=*)::comment  ! the comment line of the frame
integer::iframe  ! the number of the frame (e.g., the MD step)
integer::i  ! loop index

write(iunit,'(a)') trim(comment)
write(iunit,*) vasp_scale
write(iunit,*) vasp_a_vec
write(iunit,*) vasp_b_vec
write(iunit,*) vasp_c_vec
do i=1,nelems_vasp
   write(iunit,'(a,a)',advance="no") " ",trim(vasp_names(i))
end do
write(iunit,*)
write(iunit,*) vasp_numbers(1:nelems_vasp)
write(iunit,'(a,i9)') "Direct configuration=",iframe

return
end subroutine xdatcar_head
