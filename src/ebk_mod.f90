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
!     ##################################################################
!     ##                                                              ##
!     ##  module ebk_mod  --  EBK initial states of diatomics         ##
!     ##                                                              ##
!     ##################################################################
!
!
!     "ebk_mod" contains the global settings and data for the
!     Einstein-Brillouin-Keller (EBK) semiclassical quantization of the
!     vibrational and rotational state of a diatomic gas phase molecule
!     (used by stick_coeff.x for the initial state of the molecule)
!     Reference: A. J. Larkoski, D. G. Ellis, L. J. Curtis,
!      Am. J. Phys. 74, 572 (2006), DOI: 10.1119/1.2192788
!
!     All values are in atomic units (bohr, hartree, electron masses),
!     unless stated otherwise
!
!     part of EVB
!
module ebk_mod
implicit none
save
!
!     If the EBK initialization of the diatomic molecule is activated
!
logical::use_ebk
!
!     The vibrational (nu) and rotational (J) quantum numbers
!
integer::ebk_nu,ebk_j
!
!     The bond length grid for the potential energy scan V(r)
!
integer::ebk_npts                       ! number of grid points
real(kind=8)::ebk_rmin,ebk_rmax         ! lower and upper border of the grid (bohr)
real(kind=8),allocatable::ebk_r(:)      ! the bond lengths of the grid (bohr)
real(kind=8),allocatable::ebk_v(:)      ! the potential energies on the grid (hartree)
real(kind=8),allocatable::ebk_y2(:)     ! second derivatives of the cubic spline of V(r)
!
!     If the potential V(r) shall be read in from file instead of being calculated
!
logical::ebk_read
character(len=120)::ebk_file            ! name of the file with V(r)
!
!     Properties of the quantized state
!
real(kind=8)::ebk_mu                    ! the reduced mass of the molecule
real(kind=8)::ebk_e                     ! the internal energy of the quantized state
real(kind=8)::ebk_r1,ebk_r2             ! inner and outer classical turning points
real(kind=8)::ebk_req                   ! equilibrium bond length (minimum of V(r))
real(kind=8)::ebk_vmin                  ! minimum of the potential V(r)
real(kind=8)::ebk_wmax                  ! maximum of the sampling weight function
real(kind=8)::ebk_period                ! classical period of the radial motion
!
!     Number of integration points for the angle variable theta,
!      r(theta)=(r1+r2)/2-(r2-r1)/2*cos(theta), between the turning points
!
integer,parameter::ebk_nquad=1000

end module ebk_mod
