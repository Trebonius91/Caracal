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
!     subroutine ebk_levels: calculates all vibrational-rotational energy
!      levels (nu,J) of the diatomic molecule that are bound within the
!      scanned bond length range, according to the EBK quantization, and
!      writes them to the file ebk_levels.dat
!     For each J=0,1,2,..., all nu with nu <= n(E_high(J)) are bound; the
!      loop over J ends at the first J without any bound level
!     Levels above the dissociation limit of the scanned range, V(r_max),
!      are only bound by the centrifugal barrier (quasi-bound, they can
!      dissociate by tunneling)
!     Further, the gnuplot script ebk_levels.gnu is written, which plots the
!      levels as horizontal lines between their classical turning points
!      together with the bond potential (bond_potential.dat) and the
!      effective potentials
!     Only the master process calculates and writes the levels
!
!     part of EVB
!
subroutine ebk_levels(rank)
use general
use ebk_mod
implicit none
integer::rank  ! the actual MPI rank
integer::j_store  ! the stored rotational quantum number of the initial state
integer::j_act,nu,nu_max  ! actual quantum numbers and highest nu for the actual J
integer::j_max  ! highest J with a bound level
integer::stat  ! status flag
integer::num_levels,num_quasi  ! number of all and of quasi-bound levels
integer::nu_max0  ! highest vibrational quantum number for J=0
real(kind=8)::e_res,e_high,e_left,e_right,n_high  ! results of ebk_energy
real(kind=8)::r1,r2  ! classical turning points of a level (bohr)
real(kind=8)::e_diss  ! dissociation limit of the scanned range, V(r_max)
real(kind=8)::e_top  ! highest level energy (for the plot range)
logical::wall_limit  ! if the levels of a J are limited by the lower range border
character(len=12)::lev_type  ! bound or quasi-bound
character(len=120)::pot_file  ! the file with the bond potential (for the plot)
real(kind=8),parameter::hartree_cm=219474.6313705d0  ! hartree to cm^-1

if (rank .ne. 0) return
j_store=ebk_j
if (ebk_read) then
   pot_file=ebk_file
else
   pot_file="bond_potential.dat"
end if
!
!     The dissociation limit of the scanned range (potential at the upper
!      border, relative to the minimum)
!
e_diss=ebk_v(ebk_npts)
open(unit=64,file="ebk_levels.dat",status="replace")
write(64,'(a)') "# EBK vibrational-rotational energy levels of the diatomic gas phase"
write(64,'(a)') "#  molecule, bound within the scanned bond length range of the bond"
write(64,'(a)') "#  potential V(r) (bond_potential.dat), calculated by stick_coeff.x"
write(64,'(a,f14.8,a)') "# Dissociation limit of the scanned range, V(r_max)-V_min: ", &
   & e_diss*evolt," eV"
write(64,'(a)') "#  (equals the dissociation energy D_e only if V(r) is converged at r_max)"
write(64,'(a)') "# Levels above it are quasi-bound (only bound by the centrifugal barrier)"
write(64,'(a)') "# Columns: J, nu, energy above the minimum of V(r) (eV), the same in"
write(64,'(a)') "#  cm^-1, inner and outer classical turning point (Angstrom), type"
write(64,'(a)') "# Plot: gnuplot ebk_levels.gnu (writes ebk_levels.png)"
num_levels=0
num_quasi=0
nu_max0=-1
j_max=-1
e_top=e_diss
wall_limit=.false.
!
!     Loop over the rotational quantum numbers until no bound level exists
!
j_act=0
do
   ebk_j=j_act
   call ebk_energy(0,e_res,e_high,e_left,e_right,n_high,stat)
   if (stat .ne. 0) exit
   if (e_left .lt. e_right) wall_limit=.true.
   nu_max=int(n_high)
   if (j_act .eq. 0) nu_max0=nu_max
   j_max=j_act
!
!     All vibrational levels of the actual J
!
   do nu=0,nu_max
      if (nu .gt. 0) then
         call ebk_energy(nu,e_res,e_high,e_left,e_right,n_high,stat)
         if (stat .ne. 0) exit
      end if
      call ebk_turn(e_res,r1,r2,stat)
      if (e_res .gt. e_diss) then
         lev_type="quasi-bound"
         num_quasi=num_quasi+1
      else
         lev_type="bound"
      end if
      e_top=max(e_top,e_res)
      num_levels=num_levels+1
      write(64,'(2i6,f16.8,f16.4,2f12.6,2x,a)') j_act,nu,e_res*evolt,e_res*hartree_cm, &
         & r1*bohr,r2*bohr,trim(lev_type)
   end do
   write(64,*)
   j_act=j_act+1
end do
close(64)
ebk_j=j_store
!
!     Write the gnuplot script for the plot of the levels
!
open(unit=64,file="ebk_levels.gnu",status="replace")
write(64,'(a)') "# Gnuplot script written by stick_coeff.x: EBK energy levels of the"
write(64,'(a)') "#  diatomic molecule (ebk_levels.dat) as horizontal lines between their"
write(64,'(a)') "#  classical turning points, together with the bond potential V(r)"
write(64,'(a)') "#  (bond_potential.dat) and the effective potentials V(r)+J(J+1)/(2*mu*r^2)"
write(64,'(a)') "# Usage: gnuplot ebk_levels.gnu   (writes the picture ebk_levels.png)"
write(64,'(a)') "#    or: gnuplot -p -e 'interactive=1' ebk_levels.gnu   (plot window)"
write(64,'(a)') "# The rotational quantum numbers J to be plotted are given in j_values,"
write(64,'(a)') "#  e.g., j_values = ""0 5 10"""
write(64,'(a,a,a)') "# The bond potential is read from ",trim(pot_file), &
   & " (change pot_file if needed)"
write(64,'(a)') 'if (!exists("interactive")) interactive=0'
write(64,'(a)') 'j_values = "0"'
write(64,'(a,a,a)') 'pot_file = "',trim(pot_file),'"'
write(64,'(a,f22.10,a)') "e_min = ",ebk_vmin*evolt,"  # minimum of V(r) (eV), the reference energy"
write(64,'(a,f16.6,a)') "mu = ",ebk_mu,"  # reduced mass (electron masses)"
write(64,'(a)') "bohr = 0.52917721092"
write(64,'(a)') "evolt = 27.21138503"
write(64,'(a)') "cent(j,r) = evolt*j*(j+1)/(2.0*mu*(r/bohr)**2)"
write(64,'(a)') "if (interactive == 0) {"
write(64,'(a)') "   set terminal pngcairo size 1000,750 enhanced"
write(64,'(a)') '   set output "ebk_levels.png"'
write(64,'(a)') "}"
write(64,'(a)') 'set xlabel "Bond length (Angstrom)"'
write(64,'(a)') 'set ylabel "Energy above the minimum of V(r) (eV)"'
write(64,'(a,f12.6,a,f12.6,a)') "set xrange [",ebk_rmin*bohr,":",ebk_rmax*bohr,"]"
write(64,'(a,f12.6,a,f12.6,a)') "set yrange [",-0.05d0*e_top*evolt,":",1.15d0*e_top*evolt,"]"
write(64,'(a)') "set key outside right"
write(64,'(a)') 'plot pot_file u 1:($2-e_min) w l lw 2 lc rgb "black" title "V(r)", \'
write(64,'(a)') '   for [i=1:words(j_values)] pot_file u 1:($2-e_min+ \'
write(64,'(a)') '   cent(word(j_values,i)+0,$1)) w l dt 2 lw 1.5 lc i title \'
write(64,'(a)') '   (word(j_values,i)+0 == 0 ? "" : \'
write(64,'(a)') '   sprintf("V_{eff}(r), J=%s",word(j_values,i))), \'
write(64,'(a)') '   for [i=1:words(j_values)] "ebk_levels.dat" u \'
write(64,'(a)') '   (int($1) == word(j_values,i)+0 ? $5 : 1/0):3:($6-$5):(0) w vectors nohead \'
write(64,'(a)') '   lw 1.5 lc i title sprintf("EBK levels, J=%s",word(j_values,i))'
close(64)
!
!     Summary of the levels
!
write(*,*) " - All bound EBK energy levels were written to ebk_levels.dat"
write(*,*) "    (plot them together with V(r): gnuplot ebk_levels.gnu)"
write(*,'(a,f14.8,a)') "     Dissociation limit of the scanned range, V(r_max)-V_min: ", &
   & e_diss*evolt," eV"
write(*,'(a,i8,a,i6,a)') "     Number of bound levels: ",num_levels," (quasi-bound: ",num_quasi,")"
write(*,'(a,i6)') "     Highest vibrational quantum number (J=0): ",nu_max0
write(*,'(a,i6)') "     Highest rotational quantum number (nu=0): ",j_max
if (wall_limit) then
   write(*,*) "    Warning: for some J, the highest levels are limited by the lower"
   write(*,*) "     border of the scanned range! Decrease the lower border of EBK_RANGE"
   write(*,*) "     to obtain all levels."
end if

return
end subroutine ebk_levels
