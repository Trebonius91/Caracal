!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!   CARACAL - Ring polymer molecular dynamics and rate constant calculations
!             on black-box generated potential energy surfaces
!
!   Copyright (c) 2025 by Julien Steffen (mail@j-steffen.org)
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
!     #################################################################
!     ##                                                             ##
!     ##  program stick_coeff -- sticking coefficients on surfaces   ##
!     ##                                                             ##
!     #################################################################
!
!     "stick_coeff" calculates the sticking coefficient of an arbitrary 
!     (diatomic or polyatomic) molecule on an arbitrary surface
!     
!
program stick_coeff
use general
use evb_mod
use omp_lib
use pbc_mod
use ebk_mod

implicit none
!
!     include MPI library
!
include 'mpif.h'
integer i,istep,nstep,asciinum,j,k,nat,l,m
integer mode,next,check,readstatus
integer::qmdffnumber,idum
logical::analyze  ! if temperature etc shall be calculated during verlet step
integer parameters!natoms,parameters  !mod
real*8 dt,dtdump,lengthUnits,energyUnits
real(kind=8),dimension(:),allocatable::int_coord  ! for internal coordinates
real(kind=8),dimension(:,:),allocatable::xyz2
real(kind=8),dimension(:,:),allocatable::ts_coordinates_a,ts_coordinates2_a
logical exist,query
real(kind=8)::etot,epot,ekin  ! the total energy for testing
real(kind=8),allocatable::centroid(:,:)  ! the RPMD centroid
real(kind=8)::dist,dist_first,dist_last
real(kind=8),allocatable::force_avg(:)
real(kind=8),allocatable::force_avgs(:)
real(kind=8),allocatable::len_avg(:),len_avgs(:)
integer::afm_avg
integer::afm_segment
integer::afm_segment_avg
logical::afm_second
character(len=120)::xyzfile

real(kind=8),dimension(:,:,:),allocatable::derivs  ! the derivatives of the potential 
                                             !   energy for all beads at once
real(kind=8)::k_B ! inverse temperature and boltzmann constant
real(kind=8)::afm_force   ! the returned force on the AFM atom
parameter(k_B=0.316679D-5)  ! the boltzmann constant in au/kelvin
real(kind=8)::dt_info ! time in ps for information
real(kind=8)::num_measure  ! how many times the temperature is measured..
integer::nbeads_store   ! the stored number of beads (RPMD)
character(len=20) keyword
character(len=80)::names,a80,coul_method
character(len=120) record
character(len=50)::fix_file ! file with numbers of fixed atoms
character(len=120) string
character(len=1)::qmdffnum
character(len=40)::commarg ! string for command line argument
integer::istat,readstat
character(len=10)::ensemble ! which thermodynamic ensemble is used
!     for MPI parallelization
integer::ierr,impi_error
integer::psize,source,status(MPI_STATUS_SIZE)
! For box simulations with periodic boundary conditions
real(kind=8)::e_pot_avg,e_kin_avg,e_tot_avg  ! averages for energies
real(kind=8)::e_cov_avg,e_noncov_avg 
character(len=50)::baro_name,coul_name ! which barostat shall be used
!     periodic box size
real(kind=8)::xmin,ymin,zmin,xmax,ymax,zmax
!     for read in of local RPMD activation
character(len=1)::at_index(200)
character(len=20)::act_number
!   for umbrella samplings 
real(kind=8),allocatable::dxi_act(:,:)
real(kind=8)::xi_ideal,xi_real
integer::bias_mode,keylines_backup
integer::round,constrain
!   for sticking coefficient calculations
integer::num_traj  ! total number of trajectories
integer::dest
integer,parameter::tag_mpi=0  ! tag for all MPI messages
integer::numwork,traj_act
integer::next_traj,num_active
integer,allocatable::job_of(:)  ! trajectory currently done by each worker
real(kind=8),allocatable::message(:)
real(kind=8)::coord_mat(3,3),coord_inv(3,3)
real(kind=8)::coll_ener,coll_e_at
real(kind=8)::bond_crit
real(kind=8)::z_com_init ! abortion criterion
integer::num_reactive,num_nonreactive,num_unfinished
real(kind=8),allocatable::q_i_initial(:,:,:)  ! the initial structure
logical::write_trajs
!   The OMP time measurement
real(kind=8)::time1_omp,time2_omp
!     the MPI rank 
integer::rank
!     the number of OMP threads 
integer::threads,id
real(kind=8)::duration_omp

!Variables used for the new reactivity criterion:
integer :: num_steps = 0                  !Number of steps the molecule has spent below z_crit
integer :: num_steps_crit                 !Number of steps the molecule needs to stay below z_crit
real(kind=8) :: z_crit                    !Height below which molecule needs to stay for be trapped (q_i(3, num_metal_crit,...) + d_crit)
real(kind=8),parameter :: d_crit = 6.50   !Distance above surface inside which molecule needs to stay, in Bohr               
integer, parameter :: t_crit = 200        !Time during which molecule needs to stay below z_crit, in fs
integer :: num_metal_crit = 0             !Number of the atom used to determine surface height        
logical :: new_crit = .false.             !Logical for switching on new reactivity criteria 

!   For the initial state of the gas phase molecule (molecule { } section)
integer::nat_mol                          ! number of atoms in the gas phase molecule
integer::mol_first                        ! index of its first atom (natoms-nat_mol+1)
real(kind=8)::init_height                 ! initial height of the molecule's COM above the surface (Angstrom)
real(kind=8)::mass_mol                    ! total mass of the molecule
real(kind=8)::z_surf_top                  ! z coordinate of the upper surface edge (bohr)
real(kind=8)::r_mol                       ! largest distance of a molecule atom from its COM (bohr)
real(kind=8)::com_ref(3)
real(kind=8),allocatable::mol_ref(:,:)    ! reference geometry of the molecule, COM in the origin (bohr)
real(kind=8),allocatable::dist_ref(:,:)   ! reference interatomic distances in the molecule (bohr)
logical::mol_section,mol_section_end
real(kind=8)::rnd(5)  ! random numbers for the initial state of the molecule
real(kind=8)::eul(3)  ! Euler angles (z-y-z convention) of the molecule rotation
real(kind=8)::rot(3,3)  ! rotation matrix of the molecule
real(kind=8)::com_act(3)  ! actual initial center of mass of the molecule (bohr)
real(kind=8)::pos_act(3),frac_act(3),vec_act(3)  ! actual position/direct coord./vector
real(kind=8)::v_z,p_com_z  ! COM velocity/momentum of the molecule orthogonal to surface
real(kind=8)::z_com_act  ! actual z coordinate of the molecule's center of mass
real(kind=8),allocatable::mol_act(:,:)  ! molecule geometry before rotation, COM in the origin
!   For the EBK initial state of a diatomic molecule
real(kind=8)::r_bond,p_r  ! sampled bond length (bohr) and radial momentum
real(kind=8)::l_rot  ! the rotational angular momentum sqrt(J(J+1)) (hbar=1)
real(kind=8)::p_body(3,2)  ! momenta of the two atoms in the body frame
real(kind=8)::com_scan(3)  ! center of mass of the molecule during the bond potential scan
real(kind=8),parameter::pi_val=3.14159265358979323846d0  ! the pi
logical::classified  ! if the actual trajectory could be classified
logical::dissociated  ! if the molecule has dissociated (bond length criterion)
character(len=80)::sys_com  ! name of the trajectory file
!   For the PRINT_SAMP option (sampled structures in XDATCAR_samp)
integer::samp_rank  ! loop index over the worker ranks
character(len=80)::samp_file  ! name of the temporary XDATCAR file of a worker
character(len=250)::samp_line  ! one line of a temporary XDATCAR file
character(len=120)::xdat_comment  ! comment line of an XDATCAR frame
logical::samp_exist  ! if a temporary XDATCAR file exists
!   Header of the MPI result message: result + initial COM x,y + 3 Euler angles
!    + initial bond length and radial momentum (EBK)
integer,parameter::n_head=8


!
!     Start MPI parallel computation:
!     Since the whole program is executed by all processes, all "serial"
!     parts will be executed only by processor #0
!
call mpi_init(ierr)
call mpi_comm_size(mpi_comm_world,psize,ierr)
call mpi_comm_rank(mpi_comm_world,rank,ierr)
!
!     Activate the RPMD switch for correct application of gradient calculations
!
use_rpmd=.true.
!
!     The program calc_rate is not used..
!
use_calc_rate=.false.
!
!     No structure generation or recrossing frames are written (calc_rate options);
!      their frequencies are set to valid values nevertheless (used in mod in verlet)
!
print_gen=.false.
print_cross=.false.
print_gen_freq=1
print_cross_freq=1
!
!     The program stick_coeff is used! 
!
use_stick_coeff = .true.
!
!     The explore program is not used
!
use_explore = .false.
!
!     No frequency intensities as default
!
calc_freq_int = .false.

!
!
!     set up the structure and molecular mechanics calculation
!
call prog_initial(rank)
!
!     print out help informations if -help or -h is given as command line argument
!     call the respective subroutine, else, show infos about the possibility
!
if (rank .eq. 0) then
   call get_command_argument(1, commarg)
   if (trim(commarg) .eq. "-help" .or. trim(commarg) .eq. "-h") then
      call help("stick_coeff")
      stop
   else
      write(*,*) "To show some basic infos about the program and a list of all"
      write(*,*) "used keywords in it, type 'stick_coeff.x -help' or 'stick_coeff.x -h'."
      write(*,*)
   end if
end if

!
!     Read keywords from the key-file
!
call getkey(rank)
!
!      Option to change the atomic mass of one element in the system
!
change_mass=.false.
!do i = 1, nkey_lines
!   next = 1
!   record = keyline(i)
!   call gettext (record,keyword,next)
!   call upcase (keyword)
!   string = record(next:120)
!   if (keyword(1:20) .eq. 'CHANGE_MASS ') then
!       read(record,*) names,elem_mass,newmass
!       change_mass=.true.
!   end if
!end do

!if (change_mass) then
!   write(*,*) "The CHANGE_MASS option was activated!"
!   write(*,*) "All ", elem_mass," atoms will be assinged a mass of ",newmass, " a.u."
!end if



!
!     Read in the start structure for dynamics (keyword: XYZSTART)
!
fix_atoms=.false.
call getxyz(rank)
!
!     initialize the temperature, pressure and coupling baths
!
kelvin = 0.0d0
atmsph = 0.0d0
isothermal = .false.
isobaric = .false.
writestat=.true. ! print MD statistics!
allocate(centroid(3,natoms))

!-----------------------Dynamic-inputparameters--------------------------
!!
!!    All the following only for the rank 0 process if MPI us used   !!!
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!     Read the general dynamic input parameters   !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!   the default values:
!
nbeads=1  
ensemble="NVE"
nstep=0
dt=1.d0
dtdump=1.d0
bias_mode=0  ! no umbrella sampling as default
num_traj=0
coll_ener=0.d0
write_trajs=.false.
print_samp=.false.
bond_crit=2.0d0
allocate(dxi_act(3,natoms))
!
!    Read in the commands from the keyfile 
!
!    Both general MD commands and special sticking coefficient commands
!
do i = 1, nkey_lines
   next = 1
   record = keyline(i)
   call gettext (record,keyword,next)
   call upcase (keyword)
   string = record(next:120)
!    Name of xyz input file (for information) 
   if (keyword(1:11) .eq. 'XYZSTART ') then
      read(record,*) names,xyzfile
!    Number of RPMD beads
   else if (keyword(1:20) .eq. 'RPMD_BEADS ') then
      read(record,*) names,nbeads
!    Which thermodynamic ensemble is used
   else if (keyword(1:13) .eq. 'ENSEMBLE ') then
      read(record,*) names,ensemble
!    How many MD steps are simulated 
   else if (keyword(1:11) .eq. 'STEPS ') then
      read(record,*) names,nstep
!    Time step of the Verlet algorithm
   else if (keyword(1:11) .eq. 'DELTAT ') then
      read(record,*) names,dt
!    Time between two xyz trajectory dumps
   else if (keyword(1:11) .eq. 'TDUMP ') then
      read(record,*) names,dtdump
!    Number of sticking coefficient trajectories
   else if (keyword(1:11) .eq. 'NUM_TRAJS ') then
      read(record,*) names,num_traj
!    Obsolete: the collision energy (molecule section) is always 
!     the kinetic energy of the molecule orthogonal to the surface
   else if (keyword(1:11) .eq. 'ENER_REF ') then
      if (rank .eq. 0) then
         write(*,*) "Note: the ENER_REF keyword is obsolete and will be ignored."
         write(*,*) " COLL_ENER (molecule section) is the collision energy orthogonal"
         write(*,*) " to the surface."
      end if
!    If xyz files of all the trajectories shall be written into
!     the main calculation folder (else, only final structures are
!     written)
   else if (keyword(1:15) .eq. 'WRITE_TRAJS ') then
      write_trajs=.true.
!    If the sampled structures of all trajectories (every TDUMP fs) shall
!     be written to XDATCAR_samp (e.g., for VASP recalculations to fine-tune
!     MLIPs)
   else if (keyword(1:15) .eq. 'PRINT_SAMP ') then
      print_samp=.true.
!
!    The criterion for reactivity in terms of the molecular bond
!     length: multiples of the initial bond length required for 
!     a trajectory to be counted as reactive
!
   else if (keyword(1:15) .eq. 'BOND_CRIT ') then
      read(record,*) names,bond_crit

   else if (keyword(1:15) .eq. 'Z_ATOM') then
      read(record,*) names,num_metal_crit

   else if (keyword(1:15) .eq. 'NEW_CRIT') then
      new_crit = .true.
   end if
end do
!
!     Read the molecule { } section: definition of the gas phase molecule 
!     and its initial state
!
nat_mol=2
init_height=-1.d0
mol_section=.false.
use_ebk=.false.
ebk_nu=0
ebk_j=0
ebk_npts=200
ebk_rmin=-1.d0
ebk_rmax=-1.d0
ebk_read=.false.
do i = 1, nkey_lines
   next = 1
   record = keyline(i)
   call upcase (record)
   if (trim(adjustl(record)) .eq. 'MOLECULE {' .or. trim(adjustl(record)) &
              &  .eq. 'MOLECULE{') then
      mol_section=.true.
      mol_section_end=.false.
      do j=1,nkey_lines-i
         next=1
         record = keyline(i+j)
         call gettext (record,keyword,next)
         call upcase (keyword)
         if (keyword(1:1) .eq. '}') then
            mol_section_end=.true.
            exit
         end if
!    The collision energy of the molecule (orthogonal to the surface), in eV
         if (keyword(1:11) .eq. 'COLL_ENER ') then
            read(record,*,iostat=readstat) names,coll_ener
            if (readstat .ne. 0) then
               if (rank .eq. 0) then
                  write(*,*) "Correct format: COLL_ENER [energy (eV)]"
               end if
               call fatal
            end if
!    Initial height of the molecule's center of mass above the surface, in Angstrom
         else if (keyword(1:13) .eq. 'INIT_HEIGHT ') then
            read(record,*,iostat=readstat) names,init_height
            if (readstat .ne. 0) then
               if (rank .eq. 0) then
                  write(*,*) "Correct format: INIT_HEIGHT [height (Angstrom)]"
               end if
               call fatal
            end if
!    Number of atoms in the molecule (the last NATOMS atoms of the structure)
         else if (keyword(1:11) .eq. 'NATOMS ') then
            read(record,*,iostat=readstat) names,nat_mol
            if (readstat .ne. 0) then
               if (rank .eq. 0) then
                  write(*,*) "Correct format: NATOMS [number of atoms]"
               end if
               call fatal
            end if
!    EBK initial vibrational and rotational state of a diatomic molecule
         else if (keyword(1:11) .eq. 'EBK ') then
            read(record,*,iostat=readstat) names,ebk_nu,ebk_j
            if (readstat .ne. 0) then
               if (rank .eq. 0) then
                  write(*,*) "Correct format: EBK [vib. quantum number] [rot. quantum number]"
               end if
               call fatal
            end if
            use_ebk=.true.
!    Bond length range for the EBK bond potential scan, in Angstrom
         else if (keyword(1:11) .eq. 'EBK_RANGE ') then
            read(record,*,iostat=readstat) names,ebk_rmin,ebk_rmax
            if (readstat .ne. 0) then
               if (rank .eq. 0) then
                  write(*,*) "Correct format: EBK_RANGE [lower bond length] [upper bond length]"
                  write(*,*) " (both in Angstrom)"
               end if
               call fatal
            end if
            if (ebk_rmin .le. 0.d0 .or. ebk_rmax .le. ebk_rmin) then
               if (rank .eq. 0) then
                  write(*,*) "For EBK_RANGE, both bond lengths must be positive, and the"
                  write(*,*) " second must be larger than the first!"
               end if
               call fatal
            end if
            ebk_rmin=ebk_rmin/bohr
            ebk_rmax=ebk_rmax/bohr
!    Number of points for the EBK bond potential scan
         else if (keyword(1:12) .eq. 'EBK_POINTS ') then
            read(record,*,iostat=readstat) names,ebk_npts
            if (readstat .ne. 0) then
               if (rank .eq. 0) then
                  write(*,*) "Correct format: EBK_POINTS [number of bond lengths]"
               end if
               call fatal
            end if
!    Read in the EBK bond potential from file (written by an earlier calculation)
         else if (keyword(1:11) .eq. 'EBK_READ ') then
            read(record,*,iostat=readstat) names,ebk_file
            if (readstat .ne. 0) then
               if (rank .eq. 0) then
                  write(*,*) "Correct format: EBK_READ [file with bond potential]"
               end if
               call fatal
            end if
            ebk_read=.true.
!         else if (len_trim(keyword) .gt. 0) then
!            if (rank .eq. 0) then
!               write(*,*) "Unknown keyword in the molecule section: ",trim(keyword)
!            end if
!            call fatal
         end if
      end do
      if (.not. mol_section_end) then
         if (rank .eq. 0) then
            write(*,*) "The molecule section has no second delimiter! (})"
         end if
         call fatal
      end if
      exit
   end if
end do
!
!     Check the the read in settings 
!
nvt=.false.
npt=.false.
nve=.false.
if (nbeads .lt. 1) then
   if (rank .eq. 0) then
      write(*,*) "The number of RPMD beads must be positive!"
   end if
   call fatal
end if
call upcase(ensemble)
if (ensemble .eq. "NVT") then
   nvt=.true.
else if (ensemble .eq. "NPT") then
   npt=.true.
else if (ensemble .eq. "NVE") then
   nve=.true.
else 
   if (rank .eq. 0) then
      write(*,*) "No valid thermodynamic ensemble given! Choose either"
      write(*,*) " NVE, NVT or NPT."
   end if
   call fatal
end if
if (nstep .lt. 1) then
   if (rank .eq. 0) then
      write(*,*) "The number of MD timesteps must be greater than zero!"
   end if
   call fatal
end if
if (dt .lt. 1D-5) then
   if (rank .eq. 0) then
      write(*,*) "The MD timestep is too small to be useful!"
   end if
   call fatal
end if
if (num_traj .eq. 0) then
   if (rank .eq. 0) then
      write(*,*) "Please give the number of single sticking coefficient "
      write(*,*) " trajectories with the NUM_TRAJS command! (> 0)"
   end if
   call fatal 
end if
if (.not. mol_section) then
   if (rank .eq. 0) then
      write(*,*) "Please define the gas phase molecule with the molecule section:"
      write(*,*) " molecule {"
      write(*,*) "    coll_ener [collision energy orthogonal to the surface (eV)]"
      write(*,*) "    init_height [initial height of the COM above the surface (Angstrom)]"
      write(*,*) "    natoms [number of atoms in the molecule (the last ones in POSCAR)]"
      write(*,*) " }"
   end if
   call fatal
end if
if (coll_ener .lt. 1D-9) then
   if (rank .eq. 0) then
      write(*,*) "Please give the collision energy of the molecule with the "
      write(*,*) " COLL_ENER keyword (molecule section) in eV, larger than zero!"
   end if
   call fatal
end if
if (init_height .le. 0.d0) then
   if (rank .eq. 0) then
      write(*,*) "Please give the initial height of the molecule above the surface"
      write(*,*) " with the INIT_HEIGHT keyword (molecule section) in Angstrom, larger than zero!"
   end if
   call fatal
end if
if (nat_mol .lt. 1 .or. nat_mol .ge. natoms) then
   if (rank .eq. 0) then
      write(*,*) "The number of atoms in the molecule (NATOMS keyword, molecule section)"
      write(*,*) " must be at least one and smaller than the total number of atoms!"
   end if
   call fatal
end if
!
!     The EBK initial state is only possible for diatomic molecules and
!      currently only for classical dynamics (one RPMD bead)
!
if (use_ebk) then
   if (nat_mol .ne. 2) then
      if (rank .eq. 0) then
         write(*,*) "The EBK initial state (EBK keyword, molecule section) can only be"
         write(*,*) " used for diatomic molecules (NATOMS 2)!"
      end if
      call fatal
   end if
   if (nbeads .gt. 1) then
      if (rank .eq. 0) then
         write(*,*) "The EBK initial state (EBK keyword, molecule section) is currently"
         write(*,*) " only implemented for classical dynamics! Please set RPMD_BEADS to 1."
      end if
      call fatal
   end if
   if (ebk_nu .lt. 0 .or. ebk_j .lt. 0) then
      if (rank .eq. 0) then
         write(*,*) "The quantum numbers of the EBK keyword must not be negative!"
      end if
      call fatal
   end if
   if (ebk_npts .lt. 10) then
      if (rank .eq. 0) then
         write(*,*) "At least 10 bond lengths are needed for the bond potential scan"
         write(*,*) " (EBK_POINTS keyword, molecule section)!"
      end if
      call fatal
   end if
else if (ebk_read .or. ebk_rmin .gt. 0.d0) then
   if (rank .eq. 0) then
      write(*,*) "The keywords EBK_READ and EBK_RANGE are only used together with the"
      write(*,*) " EBK keyword (molecule section)!"
   end if
   call fatal
end if
!
!     The gas phase molecule is excluded from the thermostats
!
stick_nat_mol=nat_mol
if (nat_mol .eq. 1 .and. .not. new_crit) then
   if (rank .eq. 0) then
      write(*,*) "For a single atom, the bond length reactivity criterion cannot be"
      write(*,*) " used! Please activate the NEW_CRIT option."
   end if
   call fatal
end if
if (write_trajs) then
   if (rank .eq. 0) then
      write(*,*) "xyz files of the single trajectories (trajxxx.xyz) will be written."
   end if
else
   if (rank .eq. 0) then
      write(*,*) "No trajectories will be written to xyz files."
   end if
end if
if (bond_crit .lt. 1.d0) then
   if (rank .eq. 0) then
      write(*,*) "Please give a reactive bond length fraction of at least 1 times the"
      write(*,*) "  initial bond length (keyword BOND_CRIT)!"
   end if
   call fatal
end if
if (new_crit) then
   if (num_metal_crit .lt. 1 .or. num_metal_crit .gt. natoms-nat_mol) then
      if (rank .eq. 0) then
         write(*,*) "The NEW_CRIT option needs the number of a surface atom that"
         write(*,*) " defines the surface height (keyword Z_ATOM)!"
      end if
      call fatal
   end if
end if
!
!     Read in the potential energy surface 
!
call read_pes(rank)

!
!    The write frequency (at least every step, to avoid mod(istep,0))
!
iwrite = max(1,nint(dtdump/(dt)))
!
!    The write frequency of the sampled structures (PRINT_SAMP), independent
!     of WRITE_TRAJS (always set, since it is also used in verlet)
!
print_samp_freq=iwrite
!
!     If write_trajs is false, set the writing frequency to an extremely 
!      low value such that in reality, no frames are written
!
if (.not. write_trajs) then
   iwrite=1000000
end if        


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!     Read the parameter for the NVE ensemble     !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    Currently not needed
if (nve) then
   thermostat = 0
   kelvin=0
   thermo="none"
   ewald=.false.
   zahn=.true.
   coul_method="ZAHN"
   coul_cut=10.d0
   vdw_cut=10.d0
   andersen_step=70
   nose_q=100.d0
   do i = 1, nkey_lines
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      call upcase (record)
      string = record(next:120)
      if (trim(adjustl(record(1:11))) .eq. 'NVE {' .or. trim(adjustl(record(1:11))) &
                 &  .eq. 'NVE{') then
         do j=1,nkey_lines-i+1
            next=1
            record = keyline(i+j)
            call gettext (record,keyword,next)
            call upcase (keyword)
!    For the periodic coulomb interactions
            if (keyword(1:13) .eq. '}') exit
            if (j .eq. nkey_lines-i) then
               if (rank .eq. 0) then
                  write(*,*) "The NVE section has no second delimiter! (})"
               end if
               call fatal
            end if
         end do
         exit
      end if
   end do
end if

!write(*,*) periodic
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!     Read the parameter for the NVT ensemble     !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


if (nvt) then
!
!    The default values:
!
   kelvin=0
   thermo="none"
   andersen_step=70
   nose_q=100.d0
   do i = 1, nkey_lines
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      call upcase (record)
      string = record(next:120)
      if (trim(adjustl(record(1:11))) .eq. 'NVT {' .or. trim(adjustl(record(1:11))) &
                 &  .eq. 'NVT{') then
         do j=1,nkey_lines-i+1
            next=1
            record = keyline(i+j)
            call gettext (record,keyword,next)
            call upcase (keyword)
!    The simulation temperature
            if (keyword(1:11) .eq. 'TEMP ') then
               read(record,*,iostat=readstat) names,kelvin
               if (readstat .ne. 0) then
                  if (rank .eq. 0) then
                     write(*,*) "Correct format: TEMP [temperature (K)]"
                  end if
                  call fatal
               end if
!    The thermostat
            else if (keyword(1:20) .eq. 'THERMOSTAT ') then
               read(record,*,iostat=readstat) names,thermo
               if (readstat .ne. 0) then
                  if (rank .eq. 0) then
                     write(*,*) "Correct format: THERMOSTAT [thermostat]"
                  end if
                  call fatal
               end if
               call upcase(thermo)
!    How often the Andersen thermostat velocity rescaling is applied
            else if (keyword(1:16) .eq. 'ANDERSEN_STEP ') then
               read(record,*,iostat=readstat) names,andersen_step
               if (readstat .ne. 0) then
                  if (rank .eq. 0) then
                     write(*,*) "Correct format: ANDERSEN_STEP [No. of steps]"
                  end if
                  call fatal
               end if
!    The damping factor for the Nose-Hoover thermostat
            else if (keyword(1:13) .eq. 'NOSE_DAMP ') then
               read(record,*,iostat=readstat) names,nose_q
               if (readstat .ne. 0) then
                  if (rank .eq. 0) then
                     write(*,*) "Correct format: NOSE_DAMP [integer (>1)]"
                  end if
                  call fatal
               end if
            end if
            if (keyword(1:13) .eq. '}') exit
            if (j .eq. nkey_lines-i) then
               if (rank .eq. 0) then
                  write(*,*) "The NVT section has no second delimiter! (})"
               end if
               call fatal
            end if
         end do
         exit
      end if
   end do
!
!     Check the the read in settings 
!
   if (kelvin .lt. 0.d0) then
      if (rank .eq. 0) then
         write(*,*) "Give a positive temperature!"
      end if
      call fatal
   end if
     
   if (trim(thermo) .eq. "ANDERSEN") then
      thermostat = 1
   else if (trim(thermo) .eq. "NOSE-HOOVER") then
      thermostat = 2
   else
      if (rank .eq. 0) then 
         write(*,*) "No availiable thermostat was chosen! Only the Andersen"
         write(*,*) "thermostat and the Nose-Hoov(e-Chain) thermostats are availiable at the moment." 
         write(*,*) "Add the keyword THERMOSTAT!"
      end if
      call fatal
   end if   
end if

!
!     define the beta parameter for thermodynamics
!
if (kelvin .gt. 0.d0) beta=1.d0/(kelvin*k_B)
!
!     convert timestep to atomic units!
!
dt_info=0.001*dt ! time in ps for information write out
dt = dt/2.41888428E-2



!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!     Read more detailed/special MD parameters    !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!
!      Evaluate time-dependent values of chosen coordinates
!
eval_coord=.false.
eval_step = 1
do i = 1, nkey_lines
   next = 1
   record = keyline(i)
   call gettext (record,keyword,next)
   call upcase (keyword)
   string = record(next:120)
   if (keyword(1:20) .eq. 'EVAL_COORD ') then
      read(record,*,iostat=readstat) names,eval_step
      if (readstat .ne. 0) then
         if (rank .eq. 0) then
            write(*,*) "Correct format: EVAL_COORD [write frequency (number)]"
         end if
         call fatal
      end if
      if (rank .eq. 0) then
         write(*,*) "The keyword EVAL_COORD was activated! All coordinates listed "
         write(*,*) " in the file 'coord_eval.inp' will be read in and their values "
         write(*,*) " will be written out every ",eval_step," steps to the file "
         write(*,*) " coord_eval.dat"
      end if
      call ev_coord_init  
      eval_coord=.true.
      exit
   end if
end do

!
!      Set random seed of Andersen thermostat to specific value
!
eval_coord=.false.
eval_step = 1
seed_manual = .false.
do i = 1, nkey_lines
   next = 1
   record = keyline(i)
   call gettext (record,keyword,next)
   call upcase (keyword)
   string = record(next:120)
   if (keyword(1:20) .eq. 'RANDOM_SEED ') then
      seed_manual = .true.
      read(record,*,iostat=readstat) names,seed_value
      if (readstat .ne. 0) then
         if (rank .eq. 0) then
            write(*,*) "Correct format: RANDOM_SEED [value (integer)]"
         end if
         call fatal
      end if
      if (rank .eq. 0) then
         write(*,*) "The random seed for the thermostat is set manually to ",seed_value
      end if
      exit
   end if
end do


!
!      Read in velocities from file as starting for momentum
!
read_vel=.false.
do i = 1, nkey_lines
   next = 1
   record = keyline(i)
   call gettext (record,keyword,next)
   call upcase (keyword)
   string = record(next:120)
   if (keyword(1:20) .eq. 'READ_VEL ') then
      read_vel=.true.
      if (rank .eq. 0) then
         write(*,*) "Starting velocities/momenta will be read in from file"
         write(*,*) " 'velocity_start.dat'!"
      end if
   end if
end do

if (read_vel) then
   allocate(vel_start(natoms,3))
   if (rank .eq. 0) then
      open(unit=291,file="velocity_start.dat",status="old")
      read(291,*) 
      read(291,*)
      do i=1,natoms
         read(291,*) idum,idum,vel_start(i,:)
      end do

      close(291)
   end if
!
!     The trajectories are calculated by the worker processes: they need
!     the starting velocities as well!
!
   call mpi_bcast(vel_start,natoms*3,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
end if

!
!     store the number of beads during structure gen.
!
nbeads_store=nbeads


!-----------------------Initialize-MD-Run--------------------------
!
!
!     If the system shall be described periodic of with hard box walls : 
!     Shift the system to the first octand
!     and check if the given box lengths are large enough to contain it     
!
if (periodic .or. box_walls) then
   if (.not. coord_vasp) then
      xmin=minval(x(:))
      ymin=minval(y(:))
      zmin=minval(z(:))

      x(:)=x(:)-xmin
      y(:)=y(:)-ymin
      z(:)=z(:)-zmin
   
      xmax=maxval(x(:))
      ymax=maxval(y(:))
      zmax=maxval(z(:))
      if (xmax .gt. boxlen_x) then
         if (rank .eq. 0) then
            write(*,*) "ERROR! You have chosen a periodic/hard box, but the elongation"
            write(*,*) " of the given structure in x-direction is too large!"
         end if
         call fatal
      else if (ymax .gt. boxlen_y) then
         if (rank .eq. 0) then
            write(*,*) "ERROR! You have chosen a periodic/hard box, but the elongation"
            write(*,*) " of the given structure in y-direction is too large!"
         end if
         call fatal
      else if (zmax .gt. boxlen_z) then
         if (rank .eq. 0) then
            write(*,*) "ERROR! You have chosen a periodic/hard box, but the elongation"
            write(*,*) " of the given structure in z-direction is too large!"
         end if
         call fatal
      end if
!
!     Place the initial structure(s) in the center of the box!
!     Deactivated since it tends to break calculations 
!  
!      x(:)=x(:)+0.5d0*(boxlen_x-xmax)
!      y(:)=y(:)+0.5d0*(boxlen_y-ymax)
!      z(:)=z(:)+0.5d0*(boxlen_z-zmax)
!
!     If a barostat shall be applied, set the initial values 
!
      vel_baro=0.d0
    end if
end if
if (.not. coord_vasp) then
   if (rank .eq. 0) then
      write(*,*) "The stick_coeff program needs a periodic structure in VASP"
      write(*,*) " format (POSCAR) as input, the unit cell vectors are needed!"
   end if
   call fatal
end if
if (npt .and. coord_vasp) then
   if (rank .eq. 0) then
      write(*,*) "Currently, the NpT ensemble cannot be used with VASP coordinates!"
   end if
   call fatal
end if
if (npt .and. .not. periodic) then
   if (rank .eq. 0) then
      write(*,*) "The NPT ensemble can only be used for periodic systems!"
   end if
   call fatal
end if


!
!     initialize and setup dynamics
!     --> allocate arrays for positions (q_i) and momenta (p_i) and 
!     convert to bohr 
!
allocate(q_i(3,natoms,nbeads_store),p_i(3,natoms,nbeads_store))
do k=1,nbeads
   do i=1,natoms
      q_i(1,i,k)=x(i)/bohr
      q_i(2,i,k)=y(i)/bohr
      q_i(3,i,k)=z(i)/bohr
   end do
end do
!
!     Determine all fixed atoms for the dynamics
!
if (allocated(at_move)) deallocate(at_move)
allocate(at_move(natoms))
at_move=.true.
if (fix_atoms) then
   do i=1,natoms
      do j=1,fix_num
         if (fix_list(j) .eq. i) then
            at_move(i) = .false.
         end if
      end do
   end do
end if
!
!     For NPT ensemble: convert the pressure unit
!
if (npt) then
   pressure=pressure/prescon
end if
! 
allocate(derivs(3,natoms,nbeads))
!
!     For the AFM experiment: store the initial position of anchor atom
!
if (afm_run) then
   afm_move_first(:)=q_i(:,afm_move_at,1)
end if

!
!     If the internal coordinates shall be written to file, open it
!
if (int_coord_plot) open(unit=191,file="int_coord.out",status="unknown")
!
!-----------------------Print-Information-for-run------------------------
!
!
if (rank .eq. 0) then
   write(*,*) "----------------------------------------------------------"
   write(*,*) "The following sticking coefficient job will be started:"
   write(*,*) " - Input geometry: ",trim(xyzfile)
   if (nbeads .eq. 1) then
      write(*,*) " - Number of RPMD beads: 1 (classical)"
   else 
      write(*,'(a,i4)') "  - Number of RPMD beads: ",nbeads
   end if
   if (ensemble .eq. "NVT") then
      write(*,*) " - Thermodynamic ensemble: NVT "
   else if (ensemble .eq. "NVE") then
      write(*,*) " - Thermodynamic ensemble: NVE "
   end if
   write(*,'(a,i10)') "  - Total number of sticking coefficient trajectories:",num_traj
   write(*,'(a,i10)') "  - Max. number of simulated MD steps per trajectory:",nstep
   write(*,'(a,f12.5)') "  - MD time step (fs):",dt*2.41888428E-2
   write(*,'(a,f15.5)') "  - Maximum timescale per trajectory (ps):",dt*2.41888428E-2*nstep/1000.d0
   if (write_trajs) then
      write(*,'(a,f13.5,a)') "  - Trajectory frames will be written every",dtdump," fs"
   end if
   if (print_samp) then
      write(*,'(a,f13.5,a)') "  - PRINT_SAMP: sampled structures will be written every",dtdump, &
                 & " fs to XDATCAR_samp"
   end if
   write(*,'(a,i6)') "  - Number of atoms in the gas phase molecule: ",nat_mol
   write(*,'(a,f12.5)') "  - Collision energy orthogonal to the surface (eV): ",coll_ener
   write(*,'(a,f12.5)') "  - Initial height of the molecule above the surface (Angstrom): ", &
              & init_height
   write(*,*) " - Random lateral positions (whole unit cell) and orientations"
   if (use_ebk) then
      write(*,'(a,i5,a,i5,a)') "  - EBK initial state of the diatomic molecule (nu=",ebk_nu, &
         & ", J=",ebk_j,")"
   else
      write(*,*) " - Initial internal state of the molecule: input structure, thermal momenta"
   end if
   if (new_crit) then
      write(*,'(a,i6)') "  - Reactivity criterion: residence time close to surface, ref. atom ", &
                 & num_metal_crit
   else
      write(*,'(a,f12.5)') "  - Bond length elongation reactivity criterion: ",bond_crit
   end if
   if (nvt) then
      write(*,'(a,f12.5)') "  - Desired temperature (K): ",kelvin
      write(*,*) " - The temperature will be applied by the ",trim(thermo)," thermostat"
      if (box_walls) then
         write(*,*) " - The hard walled box has the dimensions (x,y,z) (Angstrom):"
         write(*,'(a,f14.6,f14.6,f14.6)') "    ",boxlen_x*bohr,boxlen_y*bohr,boxlen_z*bohr
      end if
      if (thermo .eq. "ANDERSEN") then
         write(*,'(a,i6,a)') "  - The Andersen velocity rescaling is done every ",andersen_step," MD steps"
      end if 
      if (thermo .eq. "NOSE-HOOVER") then
         write(*,'(a,f12.5,a)') "  - The Nose-Hoover thermostat damping Q is: ",nose_q," time steps"    
      end if 
   end if
end if

!
!     Initialize random seed for initial momenta
!
call random_init_local(rank)
!
!     call the initialization routine
!
!     Broadcast positions to all threads
!
call mpi_bcast(q_i,natoms*3*nbeads,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
call mpi_barrier(mpi_comm_world,ierr)
!
!    Morse for "here is Caracal"
if (rank .eq. 0) then
   write(*,*) 
   write(*,*)  " .... . .-. .  .. ...  -.-. .- .-. .- -.-. .- .-.."
end if
!
!    Measure the needed time for dynamic steps
!
if (rank .eq. 0) then
   call cpu_time(time1)
   time1_omp = omp_get_wtime()
end if
call mpi_barrier(mpi_comm_world,ierr)
!
!     integrate equations of motion to take a time step
!
if (afm_run) afm_steps=nstep

allocate(message(n_head+nbeads*natoms*3))
!
!    The lattice matrix of the periodic cell (columns: a, b and c vectors
!    in Angstrom, the VASP scaling factor is already applied), needed to apply the
!    minimum image convention to the molecular bond vector and to write
!    the final structures in direct coordinates
!
coord_mat(:,1)=vasp_a_vec(:)
coord_mat(:,2)=vasp_b_vec(:)
coord_mat(:,3)=vasp_c_vec(:)
call matinv3(coord_mat,coord_inv)
!
!    The surface plane must be the xy plane: the a and b vectors 
!    must not have z components
!
if (abs(coord_mat(3,1)) .gt. 1.d-6 .or. abs(coord_mat(3,2)) .gt. 1.d-6) then
   if (rank .eq. 0) then
      write(*,*) "The surface must lie in the xy plane: the a and b unit cell vectors"
      write(*,*) " must not have z components!"
   end if
   call fatal
end if
!
!    Reference geometry of the gas phase molecule (the last nat_mol atoms):
!    make it whole (minimum image with respect to its first atom) and 
!    move its center of mass into the origin
!
mol_first=natoms-nat_mol+1
allocate(mol_ref(3,nat_mol),dist_ref(nat_mol,nat_mol))
mass_mol=0.d0
com_ref=0.d0
do i=1,nat_mol
   vec_act=q_i(:,mol_first+i-1,1)-q_i(:,mol_first,1)
   frac_act=matmul(coord_inv,vec_act*bohr)
   frac_act=frac_act-anint(frac_act)
   mol_ref(:,i)=q_i(:,mol_first,1)+matmul(coord_mat,frac_act)/bohr
   mass_mol=mass_mol+mass(mol_first+i-1)
   com_ref=com_ref+mass(mol_first+i-1)*mol_ref(:,i)
end do
com_ref=com_ref/mass_mol
r_mol=0.d0
do i=1,nat_mol
   mol_ref(:,i)=mol_ref(:,i)-com_ref
   r_mol=max(r_mol,sqrt(dot_product(mol_ref(:,i),mol_ref(:,i))))
end do
!
!    Reference interatomic distances of the molecule, for the bond length
!    reactivity criterion
!
do i=1,nat_mol
   do j=1,nat_mol
      dist_ref(i,j)=sqrt(dot_product(mol_ref(:,i)-mol_ref(:,j),mol_ref(:,i)-mol_ref(:,j)))
   end do
end do
!
!    Upper edge of the surface (highest z coordinate of all other atoms) and
!    initial z coordinate of the molecule's center of mass 
!    The latter also is the nonreactivity criterion (molecule moves above it)
!
z_surf_top=maxval(q_i(3,1:mol_first-1,1))
z_com_init=z_surf_top+init_height/bohr
allocate(mol_act(3,nat_mol))
!
!    EBK initial state of the diatomic molecule: calculate (or read in) the
!    bond potential, with the center of mass of the molecule in the middle
!    of the unit cell (lateral) at the initial height, and quantize the
!    vibrational and rotational state
!    The molecule can be stretched up to the outer turning point, which is
!    used as radius of the molecule and as reference bond length for the
!    BOND_CRIT reactivity criterion (an intact molecule never exceeds it in
!    the gas phase)
!
if (use_ebk) then
   com_scan=0.5d0*(coord_mat(:,1)+coord_mat(:,2))/bohr
   com_scan(3)=z_com_init
   call ebk_init(q_i(:,:,1),mol_first,com_scan,dist_ref(1,2),rank)
   r_mol=max(mass(mol_first),mass(mol_first+1))/mass_mol*ebk_r2
   dist_ref(1,2)=ebk_r2
   dist_ref(2,1)=ebk_r2
   if (rank .eq. 0) then
      write(*,'(a,f12.6,a)') "  - Reference bond length for BOND_CRIT (outer turning point): ", &
         & ebk_r2*bohr," Angstrom"
   end if
end if
!
!    The molecule must fit into the unit cell for all orientations 
!
if (z_com_init+r_mol .ge. coord_mat(3,3)/bohr) then
   if (rank .eq. 0) then
      write(*,*) "The molecule does not fit into the unit cell at the chosen INIT_HEIGHT!"
      write(*,'(a,f12.5,a)') "  Upper surface edge: ",z_surf_top*bohr," Angstrom"
      write(*,'(a,f12.5,a)') "  Highest possible molecule atom: ",(z_com_init+r_mol)*bohr, &
                 & " Angstrom"
      write(*,'(a,f12.5,a)') "  Height of the unit cell: ",coord_mat(3,3)," Angstrom"
   end if
   call fatal
end if
if (rank .eq. 0) then
   write(*,'(a,f12.5,a)') "  - Upper edge of the surface (z): ",z_surf_top*bohr," Angstrom"
end if
if (init_height/bohr .le. r_mol) then
   if (rank .eq. 0) then
      write(*,*) "Warning: INIT_HEIGHT is smaller than the radius of the molecule!"
      write(*,*) " For some orientations, atoms of the molecule will be placed below"
      write(*,*) " the upper edge of the surface."
   end if
end if
!
!    Number of MD steps the molecule needs to stay close to the surface
!    in order to be counted as reactive (NEW_CRIT option)
!
if (new_crit) then
   num_steps_crit = max(1,int(t_crit/(dt*2.41888428d-2)))
end if
!
!    Total number of trajectories according to assignment
!
num_reactive=0
num_nonreactive=0
num_unfinished=0
!
!    Store the initial structure to reset the workers after finishing
!
allocate(q_i_initial(3,natoms,nbeads))
q_i_initial=q_i
!
!    Open file where all final trajectory positions 
!    will be written (only the master process writes them!)
!
if (rank .eq. 0) then
   open(unit=57,file="XDATCAR_final",status="replace")
   open(unit=58,file="traj_results.dat",status="replace")
   write(58,'(a)') "# This file contains the final status of all sticking coefficient trajectories!"
   write(58,'(a)') "# Columns: trajectory, result, initial center of mass x and y (Angstrom),"
   if (use_ebk) then
      write(58,'(a)') "#  Euler angles alpha, beta, gamma (degrees, z-y-z convention, rotation"
      write(58,'(a)') "#  of the molecule with its bond along the z axis; beta and alpha are the"
      write(58,'(a)') "#  polar and azimuthal angles of the bond), EBK initial bond length "
      write(58,'(a)') "#  (Angstrom) and radial momentum (atomic units)"
   else
      write(58,'(a)') "#  Euler angles alpha, beta, gamma (degrees, z-y-z convention, rotation"
      write(58,'(a)') "#  relative to the molecule orientation in the input structure)"
   end if
end if
!
!    PRINT_SAMP: open the file for the sampled structures (unit 59)
!    One process: XDATCAR_samp is written directly by it
!    More processes: each worker writes its frames into its own temporary file
!     XDATCAR_samp_tmp<rank>; these files are appended to XDATCAR_samp by the
!     master after all trajectories (each frame has its own full header)
!    The verlet routine shall not write umbrella sampling frames (samp_umbrella)
!
samp_umbrella=.false.
if (print_samp) then
   if (rank .eq. 0) then
      open(unit=59,file="XDATCAR_samp",status="replace")
   else
      write(samp_file,'(a,i0)') "XDATCAR_samp_tmp",rank
      open(unit=59,file=samp_file,status="replace")
   end if
end if

if (rank .eq. 0 .and. psize .gt. 1) then
!
!     Master process: distribute the trajectories dynamically on the 
!     worker processes. Each worker gets a new trajectory as soon as it
!     has sent back the result of its previous one. 
!     job_of(i) stores the trajectory currently calculated by worker i
!
   allocate(job_of(psize-1))
   job_of=-1
   next_traj=1
   num_active=0
   do dest=1,psize-1
      if (next_traj .le. num_traj) then
         call mpi_send(next_traj,1,MPI_INTEGER,dest,tag_mpi,MPI_COMM_WORLD,ierr)
         job_of(dest)=next_traj
         next_traj=next_traj+1
         num_active=num_active+1
      else
         call mpi_send(-1,1,MPI_INTEGER,dest,tag_mpi,MPI_COMM_WORLD,ierr)
      end if
   end do
!
!     Receive the results and send new jobs/termination signals
!
   do while (num_active .gt. 0)
      call mpi_recv(message,3*natoms*nbeads+n_head,MPI_DOUBLE_PRECISION,MPI_ANY_SOURCE, &
         & tag_mpi,MPI_COMM_WORLD,status,ierr)
      source=status(MPI_SOURCE)
      call stick_result(job_of(source),n_head,message,coord_inv,num_reactive, &
         & num_nonreactive,num_unfinished)
      num_active=num_active-1
      if (next_traj .le. num_traj) then
         call mpi_send(next_traj,1,MPI_INTEGER,source,tag_mpi,MPI_COMM_WORLD,ierr)
         job_of(source)=next_traj
         next_traj=next_traj+1
         num_active=num_active+1
      else
         call mpi_send(-1,1,MPI_INTEGER,source,tag_mpi,MPI_COMM_WORLD,ierr)
         job_of(source)=-1
      end if
   end do
else 
!
!     Worker process: calculate trajectories until the termination 
!      signal (-1) is received
!     If only one process is used (serial calculation), it calculates
!      all trajectories one after another
!
   numwork=0
   do
      if (psize .eq. 1) then
         numwork=numwork+1
         if (numwork .gt. num_traj) exit
      else
         call mpi_recv(numwork,1,MPI_INTEGER,0,tag_mpi,MPI_COMM_WORLD,status,ierr)
         if (numwork .eq. -1) exit
      end if
      traj_act=numwork
!
!     Set structure of the worker to the initial structure 
!
      q_i=q_i_initial
      num_steps=0
      write(*,'(a,i7,a,i7,a)') " Start trajectory",traj_act," of ",num_traj," ..."
!
!     Place the gas phase molecule randomly above the surface:
!     - random x,y position of its center of mass in the whole unit cell
!       (uniform in direct coordinates along the a and b vectors)
!     - z position of its center of mass: INIT_HEIGHT above the surface
!     - random orientation: Euler angles (z-y-z convention), sampled 
!       uniformly on the rotation group (cos(beta) uniform in [-1,1])
!     The same structure is used for all beads.
!
      call random_number(rnd)
      eul(1)=2.d0*pi_val*rnd(1)
      eul(2)=acos(2.d0*rnd(2)-1.d0)
      eul(3)=2.d0*pi_val*rnd(3)
!
!     The rotation matrix R=R_z(alpha)*R_y(beta)*R_z(gamma)
!
      rot(1,1)=cos(eul(1))*cos(eul(2))*cos(eul(3))-sin(eul(1))*sin(eul(3))
      rot(1,2)=-cos(eul(1))*cos(eul(2))*sin(eul(3))-sin(eul(1))*cos(eul(3))
      rot(1,3)=cos(eul(1))*sin(eul(2))
      rot(2,1)=sin(eul(1))*cos(eul(2))*cos(eul(3))+cos(eul(1))*sin(eul(3))
      rot(2,2)=-sin(eul(1))*cos(eul(2))*sin(eul(3))+cos(eul(1))*cos(eul(3))
      rot(2,3)=sin(eul(1))*sin(eul(2))
      rot(3,1)=-sin(eul(2))*cos(eul(3))
      rot(3,2)=sin(eul(2))*sin(eul(3))
      rot(3,3)=cos(eul(2))
!
!     New center of mass of the molecule
!
      com_act=(rnd(4)*coord_mat(:,1)+rnd(5)*coord_mat(:,2))/bohr
      com_act(3)=z_com_init
!
!     EBK initial state: sample the bond length and radial momentum and
!      build the molecule in its body frame (bond along the z axis, center
!      of mass in the origin); else, use the input geometry of the molecule
!
      if (use_ebk) then
         call ebk_sample(r_bond,p_r)
         mol_act=0.d0
         mol_act(3,1)=-mass(mol_first+1)/mass_mol*r_bond
         mol_act(3,2)=mass(mol_first)/mass_mol*r_bond
      else
         r_bond=0.d0
         p_r=0.d0
         mol_act=mol_ref
      end if
!
!     Rotate the molecule around its center of mass and move it to its 
!      new position; atoms outside the cell are moved back along a and b
!
      do i=1,nat_mol
         pos_act=com_act+matmul(rot,mol_act(:,i))
         frac_act=matmul(coord_inv,pos_act*bohr)
         frac_act(1:2)=frac_act(1:2)-floor(frac_act(1:2))
         pos_act=matmul(coord_mat,frac_act)/bohr
         do k=1,nbeads
            q_i(:,mol_first+i-1,k)=pos_act
         end do
      end do
!
!     Store the initial state of the molecule in the result message:
!      x,y coordinates of the center of mass (Angstrom) and Euler angles (degrees)
!
      message(2:3)=com_act(1:2)*bohr
      message(4:6)=eul*180.d0/pi_val
      message(7)=r_bond*bohr
      message(8)=p_r
!
!     File name for trajectory file of each trajectory (only if write_trajs is activated!)
!
      write(sys_com,'(a,i0,a)') "traj",traj_act,".xyz"
      if (write_trajs) then
         open(unit=28,file=sys_com,status="replace")
      end if
!
!     Initialize momenta of atoms
!
      call mdinit(derivs,xi_ideal,dxi_act,bias_mode,rank)
!
!     EBK initial state: replace the thermal momenta of the molecule by
!      its quantized vibrational and rotational motion (atomic units, hbar=1)
!     In the body frame (bond along z, atom 1 at negative z), the radial
!      motion gives the momenta -p_r and +p_r along z, and the rotation with
!      angular momentum L=sqrt(J(J+1)) around the body x axis gives the
!      momenta +L/r and -L/r along y (total angular momentum: L along x)
!     The random Euler angle gamma rotates around the bond axis, such that
!      the direction of the rotation axis is random as well
!     The center of mass momentum of the molecule is zero here; its
!      component orthogonal to the surface is set below (COLL_ENER)
!
      if (use_ebk) then
         l_rot=sqrt(real(ebk_j*(ebk_j+1),kind=8))
         p_body(:,1)=(/0.d0,l_rot/r_bond,-p_r/)
         p_body(:,2)=(/0.d0,-l_rot/r_bond,p_r/)
         do i=1,2
            do k=1,nbeads
               p_i(:,mol_first+i-1,k)=matmul(rot,p_body(:,i))
            end do
         end do
      end if
!
!     Ensure that all initial momenta of the two last atoms of the structure 
!     (the gas phase molecule) are directed to the surface:
!     If the z-momentum is positive, add a minus sign
!
!      do j=natoms-1,natoms
!         if (p_i(3,j,1) .gt. 0) then
!            p_i(3,j,1)=-p_i(3,j,1)
!         end if
!      end do
!
!     Scale the total momentum of the gas phase molecule to the value ordered 
!     by COLL_ENER:
!     Calculation: COLL_ENER is the kinetic energy of the molecule orthogonal
!     to the surface, in eV
!     The momentum p_i in Caracal is given in atomic units: hbar/a_0 
!     first, convert kinetic energy to Hartree:
!   
      coll_e_at=coll_ener/evolt
!
!     Determine the total momentum vector of the gas phase molecule
!
!      p_mol_tot=p_i(:,natoms-1,1)+p_i(:,natoms,1)
! 
!     Determine the length of the total momentum vector
!
!      p_mol_abs=sqrt(p_mol_tot(1)**2+p_mol_tot(2)**2+p_mol_tot(3)**2)
!
!     Now increase the length of the total momentum vector of the gas phase
!     molecules until it is equal to the proposed total energy of it
!
!      p_factor=mom_fac/p_mol_abs
! 
!      if (p_factor .gt. 1) then
!         p_i(:,natoms-1,1)=p_i(:,natoms-1,1)+(p_factor-1)*p_mol_tot/p_mol_abs
!         p_i(:,natoms,1)=p_i(:,natoms,1)+(p_factor-1)*p_mol_tot/p_mol_abs 
!      else
!         p_i(:,natoms-1,1)=p_i(:,natoms-1,1)-(1-p_factor)*p_mol_tot
!         p_i(:,natoms,1)=p_i(:,natoms,1)-(1-p_factor)*p_mol_tot
!      end if
!
!     Set the momentum of the molecule's center of mass orthogonal to the 
!      surface such that its kinetic energy equals COLL_ENER: the center 
!      of mass velocity is v_z=-sqrt(2E/M).
!     The internal motion of the molecule and the lateral motion of its 
!      center of mass (e.g., thermal, from mdinit) are kept. Done for all 
!      beads, such that the centroid has the desired momentum.
!
      v_z=-sqrt(2.d0*coll_e_at/mass_mol)
      do k=1,nbeads
         p_com_z=sum(p_i(3,mol_first:natoms,k))
         do i=mol_first,natoms
            p_i(3,i,k)=p_i(3,i,k)+mass(i)*(v_z-p_com_z/mass_mol)
         end do
      end do

      classified=.false.
      do istep = 1, nstep
         analyze=.false.
!
!     Write the trajectory frame every iwrite timesteps
!
         if (write_trajs) then
            if (mod(istep,iwrite) .eq. 0) analyze=.true.
         end if
         round=0
         constrain=-1
         epot=0.d0
         call verlet (istep,dt,derivs,epot,ekin,afm_force,xi_ideal,xi_real,dxi_act, &
                  & round,constrain,analyze,rank)
!
!     PRINT_SAMP: write the actual structure (first bead) every TDUMP fs as
!      a frame of XDATCAR_samp (full header, direct coordinates)
!
         if (print_samp) then
            if (mod(istep,print_samp_freq) .eq. 0) then
               write(xdat_comment,'(a,i9,a,i9,a)') "trajectory ",traj_act,", step ",istep, &
                  & ", written by Caracal (stick_coeff.x)"
               call xdatcar_head(59,xdat_comment,istep)
               do i=1,natoms
                  frac_act=matmul(coord_inv,q_i(:,i,1)*bohr)
                  write(59,*) frac_act(:)
               end do
            end if
         end if
!
!     After each MD step, check if the trajectory was reactive or not! 
!     If a decision can be made, abort it and finish the job
!     Not reactive: z-position (COM) is above the initial position (molecule was 
!       reflected by the surface and moves upwards)
!     Reactive: an interatomic distance in the molecule is more than BOND_CRIT
!       times its initial value (molecule has dissociated), or (NEW_CRIT) 
!       the molecule stays for t_crit close to the surface
!
!     Current z coordinate of the molecule's center of mass (first bead)
!
         z_com_act=0.d0
         do i=mol_first,natoms
            z_com_act=z_com_act+mass(i)*q_i(3,i,1)
         end do
         z_com_act=z_com_act/mass_mol
!
!     The nonreactive case:
!
         if (z_com_act .gt. z_com_init) then
            write(*,'(a,i7,a,i7,a)') " Trajectory No. ",traj_act," was not reactive! (MD step:",istep,")"
            message(1)=0.d0
            classified=.true.
            exit
         end if
!
!     The reactive case (molecule stays longer than t_crit above surface):
!
         if (new_crit .eqv. .true.) then
            z_crit = d_crit + q_i(3,num_metal_crit,1)

            if (z_com_act .le. z_crit) then
               num_steps = num_steps + 1
               if (num_steps .ge. num_steps_crit) then 
                  write(*,'(a,i7,a,i7,a)') " Trajectory No. ",traj_act," was reactive! (MD step:",istep,")"
                  message(1)=1.d0
                  classified=.true.
                  exit
               end if
            else
               num_steps = 0
            end if
         else 
!
!     The reactive case: any interatomic distance in the molecule is longer 
!      than BOND_CRIT times its initial value (minimum image convention, 
!      applied in direct coordinates)
!        
            dissociated=.false.
            do i=1,nat_mol-1
               do j=i+1,nat_mol
                  vec_act=q_i(:,mol_first+i-1,1)-q_i(:,mol_first+j-1,1)
                  frac_act=matmul(coord_inv,vec_act*bohr)
                  frac_act=frac_act-anint(frac_act)
                  vec_act=matmul(coord_mat,frac_act)/bohr
                  if (sqrt(dot_product(vec_act,vec_act)) .gt. bond_crit*dist_ref(i,j)) then
                     dissociated=.true.
                  end if
               end do
            end do
            if (dissociated) then
               write(*,'(a,i7,a,i7,a)') " Trajectory No. ",traj_act," was reactive! (MD step:",istep,")"
               message(1)=1.d0
               classified=.true.
               exit
            end if
         end if
      end do
      if (write_trajs) then
         close(28)
      end if
!
!     If no reactivity could be measured at all (reaction not finished?)
!     assign a message of 0.5 (average case)
!
      if (.not. classified) then
         write(*,'(a,i7,a)') " Trajectory No. ",traj_act," could not be classified!"
         message(1)=0.5d0
      end if
!
!     Store the final positions of all beads in the message array
!
      do i=1,nbeads
         do j=1,natoms
            do k=1,3
               message(n_head+(i-1)*natoms*3+(j-1)*3+k)=q_i(k,j,i)
            end do
         end do
      end do
!
!     Serial calculation: evaluate the result directly, else send it back to 
!      the master process
!
      if (psize .eq. 1) then
         call stick_result(traj_act,n_head,message,coord_inv,num_reactive, &
            & num_nonreactive,num_unfinished)
      else
         call mpi_send(message,natoms*3*nbeads+n_head,MPI_DOUBLE_PRECISION,0,tag_mpi, &
            & MPI_COMM_WORLD,ierr)
      end if
   end do
end if
call mpi_barrier(mpi_comm_world,ierr)
!
!    If MACE is called externally, terminate the python ASE script
!
if (rank .eq. 0) then
   close(57)
   close(58)
end if
!
!    PRINT_SAMP: close the files of the sampled structures; for more than
!     one process, the master appends the temporary files of all workers
!     to XDATCAR_samp and deletes them afterwards
!
if (print_samp) then
   if (rank .ne. 0) then
      close(59)
   end if
   call mpi_barrier(mpi_comm_world,ierr)
   if (rank .eq. 0) then
      do samp_rank=1,psize-1
         write(samp_file,'(a,i0)') "XDATCAR_samp_tmp",samp_rank
         inquire(file=trim(samp_file),exist=samp_exist)
         if (.not. samp_exist) then
            write(*,*) "The temporary file ",trim(samp_file)," could not be found!"
            call fatal
         end if
         open(unit=60,file=trim(samp_file),status="old")
         do
            read(60,'(a)',iostat=readstat) samp_line
            if (readstat .ne. 0) exit
            write(59,'(a)') trim(samp_line)
         end do
         close(60,status="delete")
      end do
      close(59)
   end if
end if

!
!    calculate the needed time for dynamic steps
!
if (rank .eq. 0) then
   call cpu_time(time2)
   time2_omp = omp_get_wtime()

   duration=time2-time1
   duration_omp=time2_omp-time1_omp
   write(*,*) 
   write(*,*) "Final structures of all trajectories are written to "
   write(*,*) " the file XDATCAR_final."
   if (print_samp) then
      write(*,*) "Sampled structures of all trajectories (PRINT_SAMP) are written to"
      write(*,*) " the file XDATCAR_samp."
   end if
   write(*,*) "Reactivities of all structures written to traj_results.dat"
   write(*,*)
!
!     Calculate and write the resulting sticking coefficient:
!
   write(*,'(a,i7)') "  - Number of reactive trajectories: ",num_reactive
   write(*,'(a,i7)') "  - Number of nonreactive trajectories: ",num_nonreactive
   write(*,'(a,i7)') "  - Number of not finished trajectories: ",num_unfinished
   write(*,*) 
   if (num_reactive+num_nonreactive .eq. 0) then
      write(*,*) "All trajectories are unfinished!"
      write(*,*) "No Sticking coefficient can be determined."
   else
      write(*,'(a,f12.7)') "  The resulting sticking coefficient is: ",real(num_reactive,8)/&
                & real(num_reactive+num_nonreactive,8)
   end if
   write(*,*) 

   write(*,'(A, F12.3, A)') " The calculation needed a time of",duration_omp," seconds."
!write(*,'(A, i10, A)') " The calculation needed a time of ",duration_omp," seconds."
   write(*,*)
   write(*,*) ".. .----. -- -.. --- -. . "
   write(*,*) "Sticking coefficient calculation successfully finished!"
end if
call mpi_barrier(mpi_comm_world,ierr)
call mpi_finalize(ierr)
end program stick_coeff
