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
!     subroutine ebk_init: prepares the Einstein-Brillouin-Keller (EBK)
!      initial state (nu,J) of a diatomic gas phase molecule:
!      1. the potential V(r) along the bond length is calculated with the
!         used PES (the molecule is placed at com_scan, with its bond
!         along the x axis, all other atoms stay in their input positions)
!         and written to bond_potential.dat, or V(r) is read in from a
!         file that was written by an earlier calculation
!      2. V(r) is interpolated by a cubic spline
!      3. the energy E of the state is determined by bisection such that
!         1/pi * int_{r1}^{r2} sqrt(2*mu*(E-V(r)-J(J+1)/(2*mu*r^2))) dr = nu+1/2
!      4. the turning points and the maximum of the sampling weight
!         (for ebk_sample) are determined
!     Reference: A. J. Larkoski, D. G. Ellis, L. J. Curtis,
!      Am. J. Phys. 74, 572 (2006), DOI: 10.1119/1.2192788
!
!     part of EVB
!
subroutine ebk_init(xyz_in,mol_first,com_scan,r_in,rank)
use general
use evb_mod
use ebk_mod
implicit none
include 'mpif.h'
real(kind=8)::xyz_in(3,natoms)  ! the input structure (bohr)
integer::mol_first  ! index of the first atom of the molecule
real(kind=8)::com_scan(3)  ! center of mass of the molecule during the scan (bohr)
real(kind=8)::r_in  ! the bond length in the input structure (bohr)
integer::rank  ! the actual MPI rank
integer::i,k,iter  ! loop indices
integer::ierr  ! MPI error flag
integer::stat,readstat  ! status flags
integer::read_err  ! error flag for reading the bond potential file (master process)
integer::imin  ! grid index of the minimum
real(kind=8)::m1,m2,m_tot  ! masses of the two atoms and total mass
real(kind=8)::xyz_act(3,natoms)  ! the actual structure during the scan
real(kind=8)::g_act(3,natoms)  ! gradient (not used)
real(kind=8)::e_act  ! the actual energy
real(kind=8)::r_val,v_val  ! bond length and energy read in from file
real(kind=8)::v_act,e_low,e_high  ! effective potentials and energy borders
real(kind=8)::e_left,e_right  ! maxima of the eff. potential left/right of its minimum
real(kind=8)::r_fine,v_fine  ! refined minimum of V(r) on the spline
real(kind=8)::e_lo,e_hi,e_mid  ! borders and middle of the bisection interval
real(kind=8)::n_act  ! the actual vibrational quantum number
real(kind=8)::r_cent,r_half  ! center and half width of the turning point interval
real(kind=8)::theta,dtheta  ! the angle variable and its increment
real(kind=8)::r_act,p_act,w_act  ! actual bond length, momentum and weight
real(kind=8)::w_sum  ! integral over the sampling weight
real(kind=8)::ebk_veff  ! the effective potential (function)
logical::lexist  ! if the file exists
character(len=120)::record  ! line of the file
real(kind=8),parameter::pi_val=3.14159265358979323846d0  ! the pi

m1=mass(mol_first)
m2=mass(mol_first+1)
m_tot=m1+m2
ebk_mu=m1*m2/m_tot
!
!     A. Read in the potential V(r) from file
!
if (ebk_read) then
!
!     First, count the number of data lines (comment lines start with #)
!     Errors are only detected by the master process and broadcast, such 
!      that all processes are terminated
!
   ebk_npts=0
   read_err=0
   if (rank .eq. 0) then
      inquire(file=trim(ebk_file),exist=lexist)
      if (.not. lexist) then
         write(*,*) "The file ",trim(ebk_file)," with the bond potential (EBK_READ"
         write(*,*) " keyword) could not be found!"
         read_err=1
      else
         open(unit=63,file=trim(ebk_file),status="old")
         do
            read(63,'(a)',iostat=readstat) record
            if (readstat .ne. 0) exit
            record=adjustl(record)
            if (len_trim(record) .eq. 0 .or. record(1:1) .eq. '#') cycle
            ebk_npts=ebk_npts+1
         end do
         close(63)
         if (ebk_npts .lt. 4) then
            write(*,*) "The file ",trim(ebk_file)," contains less than four bond"
            write(*,*) " potential points!"
            read_err=1
         end if
      end if
   end if
   call mpi_bcast(read_err,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
   if (read_err .ne. 0) call fatal
   call mpi_bcast(ebk_npts,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
   allocate(ebk_r(ebk_npts),ebk_v(ebk_npts))
!
!     Then, read in the bond lengths (Angstrom) and energies (eV)
!
   if (rank .eq. 0) then
      open(unit=63,file=trim(ebk_file),status="old")
      k=0
      do
         read(63,'(a)',iostat=readstat) record
         if (readstat .ne. 0) exit
         record=adjustl(record)
         if (len_trim(record) .eq. 0 .or. record(1:1) .eq. '#') cycle
         read(record,*,iostat=readstat) r_val,v_val
         if (readstat .ne. 0) then
            write(*,*) "Error in file ",trim(ebk_file),", line: ",trim(record)
            write(*,*) "Correct format: [bond length (Angstrom)] [energy (eV)]"
            read_err=1
            exit
         end if
         k=k+1
         ebk_r(k)=r_val/bohr
         ebk_v(k)=v_val/evolt
      end do
      close(63)
      if (read_err .eq. 0) then
         do i=2,ebk_npts
            if (ebk_r(i) .le. ebk_r(i-1)) then
               write(*,*) "The bond lengths in file ",trim(ebk_file)," must be strictly"
               write(*,*) " increasing!"
               read_err=1
               exit
            end if
         end do
      end if
      if (read_err .eq. 0) then
         write(*,*) " - The bond potential V(r) of the molecule was read in from file ", &
            & trim(ebk_file)
      end if
   end if
   call mpi_bcast(read_err,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
   if (read_err .ne. 0) call fatal
   call mpi_bcast(ebk_r,ebk_npts,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
   call mpi_bcast(ebk_v,ebk_npts,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
   ebk_rmin=ebk_r(1)
   ebk_rmax=ebk_r(ebk_npts)
!
!     B. Calculate the potential V(r) with the actual PES (master process only)
!
else
   if (ebk_rmin .lt. 0.d0) ebk_rmin=0.5d0*r_in
   if (ebk_rmax .lt. 0.d0) ebk_rmax=4.d0*r_in
   if (ebk_rmin .ge. ebk_rmax) then
      if (rank .eq. 0) then
         write(*,*) "The lower border of the EBK_RANGE must be smaller than the upper one!"
      end if
      call fatal
   end if
   allocate(ebk_r(ebk_npts),ebk_v(ebk_npts))
   do i=1,ebk_npts
      ebk_r(i)=ebk_rmin+real(i-1,kind=8)*(ebk_rmax-ebk_rmin)/real(ebk_npts-1,kind=8)
   end do
   if (rank .eq. 0) then
      write(*,'(a,i6,a)') "  - Calculate the bond potential V(r) of the molecule at ", &
         & ebk_npts," bond lengths ..."
      xyz_act=xyz_in
      do i=1,ebk_npts
!
!     Place the two atoms along the x axis around the center of mass
!
         xyz_act(:,mol_first)=com_scan
         xyz_act(:,mol_first+1)=com_scan
         xyz_act(1,mol_first)=com_scan(1)-m2/m_tot*ebk_r(i)
         xyz_act(1,mol_first+1)=com_scan(1)+m1/m_tot*ebk_r(i)
         call gradient(xyz_act,e_act,g_act,1,rank)
         ebk_v(i)=e_act
      end do
!
!     Write the bond potential to file, such that it can be reused
!
      open(unit=63,file="bond_potential.dat",status="replace")
      write(63,'(a)') "# Bond potential V(r) of the diatomic gas phase molecule (atoms " &
         & //trim(name(mol_first))//" and "//trim(name(mol_first+1))//"), calculated by"
      write(63,'(a)') "#  stick_coeff.x for the EBK initial state, with the molecule at its"
      write(63,'(a)') "#  initial height above the surface (bond parallel to the surface)."
      write(63,'(a)') "# Columns: bond length (Angstrom), total potential energy of the whole"
      write(63,'(a)') "#  system (eV). Only energy differences are used."
      write(63,'(a)') "# Usage: for further calculations with the same PES (and surface/"
      write(63,'(a)') "#  INIT_HEIGHT), add 'EBK_READ bond_potential.dat' to the molecule"
      write(63,'(a)') "#  section of the key file, such that this scan is skipped."
      do i=1,ebk_npts
         write(63,'(f16.10,f28.12)') ebk_r(i)*bohr,ebk_v(i)*evolt
      end do
      close(63)
      write(*,*) " - The bond potential V(r) was written to bond_potential.dat"
   end if
   call mpi_bcast(ebk_v,ebk_npts,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
end if
!
!     Shift the potential such that its minimum is zero (better numerical
!      conditioning), the minimum must be inside the grid
!
imin=minloc(ebk_v,dim=1)
ebk_vmin=ebk_v(imin)
ebk_req=ebk_r(imin)
ebk_v=ebk_v-ebk_vmin
if (imin .eq. 1 .or. imin .eq. ebk_npts) then
   if (rank .eq. 0) then
      write(*,*) "The minimum of the bond potential V(r) is located at the border of the"
      write(*,'(a,f12.6,a)') "  scanned bond length range (r=",ebk_req*bohr," Angstrom)!"
      write(*,*) " Please change the range with the EBK_RANGE keyword (molecule section)."
   end if
   call fatal
end if
!
!     Cubic spline interpolation of V(r)
!
call ebk_spline
!
!     Refine the minimum of V(r) on the spline between the neighbors of the
!      lowest grid point and shift V(r) again, such that the true minimum is
!      zero (a constant shift does not change the spline derivatives)
!     The centrifugal term is subtracted from the effective potential
!
v_fine=0.d0
r_fine=ebk_req
do k=0,1000
   r_act=ebk_r(imin-1)+real(k,kind=8)*(ebk_r(imin+1)-ebk_r(imin-1))/1000.d0
   v_act=ebk_veff(r_act)-real(ebk_j*(ebk_j+1),kind=8)/(2.d0*ebk_mu*r_act*r_act)
   if (v_act .lt. v_fine) then
      v_fine=v_act
      r_fine=r_act
   end if
end do
ebk_v=ebk_v-v_fine
ebk_vmin=ebk_vmin+v_fine
ebk_req=r_fine
!
!     Energy borders for the bisection: the lower one is the minimum of
!      the effective potential, the upper one is the lowest of its maxima
!      left and right of the minimum (dissociation limit or top of the
!      centrifugal barrier within the scanned range)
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
call ebk_action(e_high,n_act,stat)
if (stat .ne. 0 .or. n_act .lt. real(ebk_nu,kind=8)) then
   if (rank .eq. 0) then
      write(*,'(a,i5,a,i5,a)') " The EBK state nu=",ebk_nu,", J=",ebk_j," is not bound within"
      write(*,*) " the scanned bond length range!"
!
!     The highest bound energy is limited either by the repulsive wall at the 
!      lower border of the range or by the potential at the upper border
!
      if (e_left .lt. e_right) then
         write(*,*) " The highest bound energy is limited by the lower border of the"
         write(*,*) " range. Either decrease the lower border of EBK_RANGE or choose"
         write(*,*) " lower quantum numbers."
      else
         write(*,*) " The highest bound energy is limited by the upper border of the"
         write(*,*) " range (or a centrifugal barrier). Either increase the upper border"
         write(*,*) " of EBK_RANGE or choose lower quantum numbers."
      end if
      if (stat .eq. 0) then
         write(*,'(a,f12.4)') "  Highest possible vibrational quantum number: ",n_act
      end if
   end if
   call fatal
end if
!
!     Bisection: find E with n(E)=nu (n(E) increases monotonically)
!
e_lo=e_low
e_hi=e_high
do iter=1,200
   e_mid=0.5d0*(e_lo+e_hi)
   call ebk_action(e_mid,n_act,stat)
   if (stat .ne. 0 .or. n_act .lt. real(ebk_nu,kind=8)) then
      e_lo=e_mid
   else
      e_hi=e_mid
   end if
   if (e_hi-e_lo .lt. 1.d-13) exit
end do
ebk_e=0.5d0*(e_lo+e_hi)
call ebk_action(ebk_e,n_act,stat)
call ebk_turn(ebk_e,ebk_r1,ebk_r2,stat)
!
!     Maximum of the sampling weight w(theta)=sin(theta)/p_r and the
!      classical period of the radial motion T=2*mu*(r2-r1)/2*int w dtheta
!
r_cent=0.5d0*(ebk_r1+ebk_r2)
r_half=0.5d0*(ebk_r2-ebk_r1)
dtheta=pi_val/real(ebk_nquad,kind=8)
ebk_wmax=0.d0
w_sum=0.d0
do k=1,ebk_nquad
   theta=(real(k,kind=8)-0.5d0)*dtheta
   r_act=r_cent-r_half*cos(theta)
   p_act=sqrt(2.d0*ebk_mu*max(0.d0,ebk_e-ebk_veff(r_act)))
   if (p_act .gt. 0.d0) then
      w_act=sin(theta)/p_act
      ebk_wmax=max(ebk_wmax,w_act)
      w_sum=w_sum+w_act*dtheta
   end if
end do
ebk_period=2.d0*ebk_mu*r_half*w_sum
!
!     Safety margin, since the maximum is only known on the grid
!
ebk_wmax=1.05d0*ebk_wmax
!
!     Print information about the quantized state
!
if (rank .eq. 0) then
   write(*,*) " - EBK initial state of the diatomic molecule:"
   write(*,'(a,i6,a,i6)') "     Vibrational quantum number nu: ",ebk_nu, &
      & ",  rotational quantum number J: ",ebk_j
   write(*,'(a,f12.6,a)') "     Reduced mass: ",ebk_mu*emass," amu"
   write(*,'(a,f12.6,a,f12.6,a)') "     Bond length range of V(r): ",ebk_rmin*bohr, &
      & " to ",ebk_rmax*bohr," Angstrom"
   write(*,'(a,f12.6,a)') "     Minimum of V(r) at the bond length: ",ebk_req*bohr," Angstrom"
   write(*,'(a,f14.8,a)') "     Internal energy above the minimum of V(r): ",ebk_e*evolt," eV"
   write(*,'(a,f14.8,a)') "     (approx. rotational energy J(J+1)/(2*mu*r_eq^2): ", &
      & real(ebk_j*(ebk_j+1),kind=8)/(2.d0*ebk_mu*ebk_req**2)*evolt," eV)"
   write(*,'(a,f14.8,a)') "     Highest bound energy within the scanned range: ",e_high*evolt," eV"
   write(*,'(a,f12.6,a,f12.6,a)') "     Classical turning points: ",ebk_r1*bohr," and ", &
      & ebk_r2*bohr," Angstrom"
   write(*,'(a,f12.6,a)') "     Classical vibrational period: ",ebk_period*2.41888428d-2," fs"
   write(*,'(a,f12.8)') "     Check: vibrational quantum number from the EBK integral: ",n_act
end if

return
end subroutine ebk_init
