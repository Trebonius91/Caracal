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
!     subroutine vasp_cell_scale: interpret the scaling factor line of a
!      POSCAR file and apply it to the lattice vectors vasp_a_vec, vasp_b_vec
!      and vasp_c_vec, which must have been read in before.
!      As in VASP, the line may contain:
!      - one positive value: universal scaling factor
!      - one negative value: the volume of the unit cell (Angstrom^3)
!      - three positive values: separate scaling factors for x, y and z
!      Afterwards, the lattice vectors are the true unit cell vectors in 
!      Angstrom, vasp_scale is 1 and vasp_scale_vec contains the factors
!      for Cartesian positions in POSCAR files
!
!     part of EVB
!
subroutine vasp_cell_scale(line,rank)
use pbc_mod
implicit none
character(len=*)::line  ! the scaling factor line of the POSCAR file
integer::rank  ! the current MPI rank
real(kind=8)::fac(3)  ! the scaling factors for x, y and z
real(kind=8)::vol  ! the unscaled volume of the unit cell
integer::readstat

!
!     First, try to read three scaling factors
!
read(line,*,iostat=readstat) fac(1:3)
if (readstat .eq. 0) then
   if (fac(1) .le. 0.d0 .or. fac(2) .le. 0.d0 .or. fac(3) .le. 0.d0) then
      if (rank .eq. 0) then
         write(*,*) "If three scaling factors are given in the POSCAR file, all of"
         write(*,*) " them must be positive!"
      end if
      call fatal
   end if
else
!
!     Else, read one universal scaling factor
!
   read(line,*,iostat=readstat) fac(1)
   if (readstat .ne. 0) then
      if (rank .eq. 0) then
         write(*,*) "The scaling factor line of the POSCAR file could not be read!"
      end if
      call fatal
   end if
   if (abs(fac(1)) .lt. 1.d-10) then
      if (rank .eq. 0) then
         write(*,*) "The scaling factor in the POSCAR file must not be zero!"
      end if
      call fatal
   end if
!
!     Negative value: the desired volume of the unit cell
!
   if (fac(1) .lt. 0.d0) then
      vol=abs(vasp_a_vec(1)*(vasp_b_vec(2)*vasp_c_vec(3)-vasp_b_vec(3)*vasp_c_vec(2)) &
         & -vasp_a_vec(2)*(vasp_b_vec(1)*vasp_c_vec(3)-vasp_b_vec(3)*vasp_c_vec(1)) &
         & +vasp_a_vec(3)*(vasp_b_vec(1)*vasp_c_vec(2)-vasp_b_vec(2)*vasp_c_vec(1)))
      if (vol .lt. 1.d-10) then
         if (rank .eq. 0) then
            write(*,*) "The unit cell vectors in the POSCAR file are linearly dependent!"
         end if
         call fatal
      end if
      fac(1)=(abs(fac(1))/vol)**(1.d0/3.d0)
   end if
   fac(2:3)=fac(1)
end if
!
!     Apply the scaling factors to the unit cell vectors
!
vasp_a_vec=vasp_a_vec*fac
vasp_b_vec=vasp_b_vec*fac
vasp_c_vec=vasp_c_vec*fac
vasp_scale_vec=fac
vasp_scale=1.d0

return
end subroutine vasp_cell_scale
