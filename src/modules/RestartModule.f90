! Copyright Todd J. Martinez and Raphael D. Levine, 1994
module RestartModule
   use GlobalModule
   use ParticleModule
   use TrajectoryModule
   use BundleModule
   implicit none
   private

   public :: GetRestart, PutRestart
   !> Determines whether this is a restart (1 = restart, 0 = not restart)
   integer(kind=DefInt), public :: inIRestart
   !> Number of steps between archived restarts
   integer(kind=DefInt), public :: RestartStep
   !> Number of steps between archived restarts
   integer(kind=DefReal), public :: inIRestartTraj(maxtrajlimit)
   !> Time from which to restart in Checkpoint.txt
   real(kind=DefReal), public :: RestartTime
   !> Redo the electronic structure calculation for restarted step?
   logical, public :: zRedoRestartES
contains

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
   subroutine GetRestart(B, time)
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! if time < 0 then it opens Last_Bundle.txt
! if time > 0 then open Checkpoint.txt and try to find bundle with the
! time specfied.
      type(T_TrajectoryBundle), intent(inout) :: B
      real(kind=DefReal), intent(in) :: time

      integer(DefInt) :: nfile
      character(len=200) :: long_name, short_name, last_line
      logical :: file_exists

! . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
! Setup the file names
      if (time > 0) then
         short_name = 'Checkpoint.txt'
         write (fmiOut, '(a,f10.2)') 'Searching for time=', time, ' in Checkpoint.txt'
      else
         short_name = 'Last_Bundle.txt'
         write (fmiOut, *) 'Taking restart from Last_Bundle.txt'
      end if
      long_name = trim(FMSWorkingDir)//trim(short_name)
!temp_name = trim(FMSWorkingDir)//".tmp."//trim(short_name)

! . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
! Check that the file exists
      inquire (file=long_name, exist=file_exists)
      if (.not. file_exists) then
         call FMS_DieError("Restart file '"//trim(long_name)//"' not found")
      end if

! . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
! Get the restart Bundle

      if (time > 0) then
         open (newunit=nfile, file=long_name, status='old')
         do
            call ReadBundle(B, nfile)

            if (B%numtraj == 0) then
               call FMS_DieError('GetRestart: end of Checkpoint.txt reached, requested time not found')
            end if

            if (abs(B%CurrentTime - time) < 0.25) exit

         end do
! attempt to avoid the use of unix commands
! this is done by reading & writing the last line of the current time step
         backspace (nfile)
         read (nfile, '(A200)') last_line
         backspace (nfile)
         write (nfile, '(A)') trim(last_line)
         close (unit=nfile)
      else
         open (newunit=nfile, file=long_name, action='read', status='old')
         write (fmiOut, '(a)') 'Reading from: '//trim(long_name)
         call B%destroy()
         call ReadBundle(B, nfile)

         if (B%NumTraj == 0) then
            call FMS_DieError('could not read Last_Bundle.txt')
         end if

         close (unit=nfile)
      end if

!select which trajectories to restart from
      call prune_bundle(B)
   end subroutine GetRestart

   subroutine prune_bundle(B)
      type(T_TrajectoryBundle), intent(inout) :: B

      type(T_TrajectoryBundle) :: Btemp
      integer(kind=DefInt) :: ntraj, nlivetraj, ndeadtraj, itraj, jtraj, itrajnew, jtrajnew, iCent
      integer(kind=DefInt) :: CBFi, CBFj
      character(len=4*maxtrajlimit) :: ctrajrestart

      if (inirestarttraj(1) == 0) return !nothing to do

!figure out how many trajectories user requested
      ctrajrestart = ''
      ntraj = 0
      do itraj = 1, maxtrajlimit
         if (inirestarttraj(itraj) /= 0) then
            ntraj = ntraj + 1
            write (ctrajrestart((ntraj - 1) * 4 + 1:ntraj * 4), '(I3,1x)') inirestarttraj(itraj)
         end if
      end do

      write (fmiOut, '(A11,I0,A14)') 'Restarting ', ntraj, ' trajectories:'
      write (fmiOut, '(A)') trim(ctrajrestart)

!figure out how many live trajectories we want to restart
      ctrajrestart = ''
      nlivetraj = 0
      do itraj = 1, B%numtraj
         if (any(inirestarttraj(:) == B%trajectory(itraj)%trajid)) then
            nlivetraj = nlivetraj + 1
            write (ctrajrestart((nlivetraj - 1) * 4 + 1:nlivetraj * 4), '(I3,1x)') B%trajectory(itraj)%trajid
         end if
      end do

      if (nlivetraj > 0) then
         write (fmiOut, '(A6,I0,A19)') 'Found ', nlivetraj, ' live trajectories:'
         write (fmiOut, '(A)') trim(ctrajrestart)
      end if

!figure out if we are restarting a dead trajectory
      ctrajrestart = ''
      ndeadtraj = 0
      do itraj = 1, B%numDeadTraj
         if (any(inIRestartTraj(:) == B%DeadTraj(ITraj)%TrajID)) then
            NdeadTraj = NdeadTraj + 1
            write (ctrajrestart((ndeadtraj - 1) * 4 + 1:ndeadtraj * 4), '(I3,1x)') B%DeadTraj(itraj)%trajid
         end if
      end do

      if (ndeadtraj > 0) then
         write (fmiOut, '(A6,I0,A19)') 'Found ', ndeadtraj, ' dead trajectories:'
         write (fmiOut, '(A)') trim(ctrajrestart)
      end if

      if ((NDeadTraj == 1 .and. NTraj > 1) .or. (NDeadTraj > 1)) then
         call FMS_DieError('Error in PruneBundle. Can only restart one dead trajectory at a time')
      end if

      if (NDeadTraj == 0 .and. NLiveTraj /= NTraj) then
         call FMS_DieError('Error in PruneBundle. Did not find all requested live trajectories')
      end if

      select case (NDeadTraj)
      case (0)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!For GAIMS it was assumed that all nlivetraj trajectories are restarted
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         call Btemp%create(numtraj=nlivetraj, &
                           numdeadtraj=B%NumDeadTraj, &
                           numstates=B%NumStates, &
                           numparticles=B%NumParticles, &
                           ncbfs=B%NCBFs)

         itrajnew = 0
         do itraj = 1, B%numTraj
!    TODO(danielhollas): It looks like this code is currently broken from non-GAIMS simulations?
!    The following if statement should be uncommented!
!    if (any(inirestarttraj(:).eq.B%trajectory(itraj)%trajid)) then
            itrajnew = itrajnew + 1
            call Btemp%Trajectory(itrajnew)%copy_from(B%Trajectory(itraj))

!bfec
            if (glzCentroids) then
               jtrajnew = 0
               CBFi = B%Trajectory(itraj)%CBF
               do jtraj = 1, B%numTraj - 1 !centroid
!         if (any(inirestarttraj(:).eq.B%trajectory(jtraj)%trajid)) then
                  CBFj = B%Trajectory(jtraj)%CBF !not ideal way, but for now let's see
                  jtrajnew = jtrajnew + 1
                  if (CBFi == CBFj) cycle
                  iCent = ((CBFi - 2) * (CBFi - 1)) / 2 + CBFj
!           jCent=((iTrajnew-2)*(iTrajnew-1))/2+jTrajnew
                  call Btemp%Centroids(iCent)%copy_from(B%Centroids(iCent))
!         endif
               end do
!       do jtraj=1,B%numTraj-1 !centroid
!         if (any(inirestarttraj(:).eq.B%trajectory(jtraj)%trajid)) then
!           jtrajnew=jtrajnew+1
!           iCent=((iTraj-2)*(iTraj-1))/2+jTraj
!           jCent=((iTrajnew-2)*(iTrajnew-1))/2+jTrajnew
!           Btemp%Centroids(jCent)=B%Centroids(iCent)
!         endif
!       enddo
            end if
!    endif
         end do

         if (B%NumDeadTraj > 0) then !copy dead trajectories
            do iTraj = 1, B%NumDeadTraj
               call Btemp%DeadTraj(iTraj)%copy_from(B%DeadTraj(iTraj))
            end do
            Btemp%DeadH = B%DeadH
         end if
         Btemp%CurrentTime = B%CurrentTime

      case (1)
         ! Create bundle with a single active trajectory
         call Btemp%create(numtraj=1, &
                           numdeadtraj=0, &
                           numstates=B%NumStates, &
                           numparticles=B%NumParticles, &
                           ncbfs=1)

!Find the dead trajectory to restart from
         do itraj = 1, B%numDeadTraj
            if (inIRestartTraj(1) == B%DeadTraj(ITraj)%TrajID) then
               call Btemp%Trajectory(1)%copy_from(B%DeadTraj(ITraj))
            end if
         end do
!Set the current time to the trajectory's uncoupledtime
         Btemp%CurrentTime = Btemp%Trajectory(1)%UncoupledTime
!Reset ES flags, if not using restarted ES
         if (zRedoRestartES) then
            Btemp%Trajectory(1)%ESFlags%zPotEnCurrent = .false.
            Btemp%Trajectory(1)%ESFlags%zDerivCurrent = .false.
            Btemp%Trajectory(1)%ESFlags%zTransDipsCurrent = .false.
            Btemp%Trajectory(1)%ESFlags%zDipolesCurrent = .false.
         end if

      case default
         call FMS_DieError('Whoops, we should not be here!')

      end select

      call B%copy_from(Btemp)
      call Btemp%destroy()

   end subroutine prune_bundle

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! Made some changes here to make sure that a usable copy of the
! "Last_Bundle.txt" file exists at all times. This was becoming a problem for
! large calculations where writing this file takes non-negligible amounts
! of time. -- EGH
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
   subroutine PutRestart(B)
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      type(T_TrajectoryBundle), intent(in) :: B

      character(len=200) :: temp_file, last_file, check_file
      integer(Defint) :: nfile

      temp_file = trim(FMSWorkingDir)//'tmp.Last_Bundle.txt'
      last_file = trim(FMSWorkingDir)//'Last_Bundle.txt'
      check_file = trim(FMSWorkingDir)//'Checkpoint.txt'

! . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
! Write the temp file
      open (newunit=nfile, file=temp_file)
      call WriteBundle(B, nfile)
      close (unit=nfile)

! Kill old bundle
      call FMS_DeleteFile('Last_Bundle.txt')

! Copy temp bundle to new bundle
      call system('cp '//trim(temp_file)//' '//trim(last_file))

! Kill temp bundle
      call FMS_DeleteFile('tmp.Last_Bundle.txt')

! . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
! Work out if we archive this one or not
      if (mod(int(B%CurrentTime / gldTimeStep), RestartStep) == 0) then
         open (newunit=nfile, file=check_file, position='append')
         call WriteBundle(B, nfile)
         close (unit=nfile)
      end if

   end subroutine PutRestart

! * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
!         BUNDLE
! * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
   subroutine WriteBundle(B, nf)
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! writes the Bundle out to a flat, plain text file
! this is used for restarting the Trajectory
      type(T_TrajectoryBundle), intent(in) :: B
      integer(kind=DefInt), intent(in) :: nf

      integer(kind=DefInt) :: ntraj, ndead, npart, n, ncbfs

1     format(i6, 34x, a) ! integer   format with label
2     format(f14.2, 26x, a) ! time type format with label

      ntraj = B%NumTraj
      ndead = B%NumDeadTraj
      npart = B%NumParticles
      nCBFs = B%NCBFs

      write (nf, *) '############### START BUNDLE #################'
      write (nf, 2) B%CurrentTime, ' / Current time'
      write (nf, 1) ntraj, ' / Number of Live Trajectories'
      write (nf, 1) ndead, ' / Number of Dead Trajectories'
      write (nf, 1) B%NumStates, ' / Number of States'
      write (nf, 1) NSing, ' / Number of Singlet States'
      write (nf, 1) npart, ' / Number of Particles'
      write (nf, 1) NCBFs, ' / Number of Contracted Basis Functions'

      write (nf, *) '############ Common Particle info ###########'
      do n = 1, npart
         call WriteParticle(B%Trajectory(1)%Particle(n), nf)
      end do

      do n = 1, ntraj
         write (nf, '(a,i4,a)') '############### Live trajectory ', n, ' ############'
         call WriteTraj(B%Trajectory(n), nf)
      end do

      if (glzCentroids) then
         do n = 1, nCBFs * (nCBFs - 1) / 2
            write (nf, '(a,i4,a)') '###############   Centroid      ', n, ' ############'
            call WriteTraj(B%Centroids(n), nf)
         end do
      end if

      do n = 1, ndead
         write (nf, '(a,i4,a)') '############### Dead trajectory ', n, ' ############'
         call WriteTraj(B%DeadTraj(n), nf)
      end do

   end subroutine WriteBundle

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
   subroutine ReadBundle(B, nf)
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      type(T_TrajectoryBundle), target, intent(inout) :: B
      integer(kind=DefInt), intent(in) :: nf ! unit number to read from
      integer(kind=DefInt) :: ntraj, ndead, n, &
                              nstate, npart, ncbfs

      type(T_Trajectory), pointer :: T

      real(kind=DefReal) :: time
      character(len=500) :: header

      read (nf, *) ! ######## START BUNDLE ###########
      read (nf, *) time
      read (nf, *) ntraj
      read (nf, *) ndead
      read (nf, *) nstate
      read (nf, *) nsing
      read (nf, *) npart
      read (nf, *) ncbfs

      call B%create(numtraj=ntraj, &
                    numdeadtraj=ndead, &
                    numstates=nstate, &
                    numparticles=npart, &
                    ncbfs=ncbfs)

      B%CurrentTime = time
      B%NCBFs = ncbfs

      read (nf, '(A)') header
      call require_header(header, '############ Common Particle info')

      T => B%Trajectory(1)

      do n = 1, npart
         call ReadParticle(T%Particle(n), nf)
      end do

      ! copy this info to the rest of the trajectories in the bundle
      do n = 2, ntraj
         call B%Trajectory(n)%copy_from(T)
      end do
      do n = 1, ndead
         call B%DeadTraj(n)%copy_from(T)
      end do

      if (glzCentroids) then
         do n = 1, ncbfs * (ncbfs - 1) / 2
            call B%Centroids(n)%copy_from(T)
         end do
      end if

      ! Now read in the Trajectories
      do n = 1, ntraj
         read (nf, '(A)') header
         call require_header(header, '############### Live trajectory')
         call ReadTraj(B%Trajectory(n), nf)
         call B%Trajectory(n)%set_time(time)
      end do

      if (glzCentroids) then
         do n = 1, nCBFs * (nCBFs - 1) / 2
            read (nf, '(A)') header
            call require_header(header, '###############   Centroid')
            call ReadTraj(B%Centroids(n), nf)
            call B%Centroids(n)%set_time(time)
         end do
      end if

      do n = 1, ndead
         read (nf, '(A)') header
         call require_header(header, '############### Dead trajectory')
         call ReadTraj(B%DeadTraj(n), nf)
         call B%DeadTraj(n)%set_time(time)
         B%DeadTraj(n)%ESFlags%zPotEnCurrent = .true.
         B%DeadTraj(n)%ESFlags%zTransDipsCurrent = .true.
         B%DeadTraj(n)%ESFlags%zDipolesCurrent = .true.

      end do
   end subroutine ReadBundle

! * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
!           TRAJECTORY
! * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
!
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
   subroutine WriteTraj(T1, nf)
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! writes out the trajectory structure to a specefied file
      type(T_Trajectory), intent(in) :: T1
      integer(kind=DefInt), intent(in) :: nf

      real(kind=DefReal) :: Coupling(T1%NumStates - 1, T1%NumDimensions), ForceVector(T1%NumDimensions)
      integer(kind=DefInt) :: nstate, i, npart, n, ns, ns2

      logical :: ZCouplingCurrent(T1%NumStates)

      npart = T1%NumParticles
      ns = T1%StateID
      nstate = T1%NumStates

!Translate new derivative matrix into old variables
      ForceVector(:) = -T1%ElecStruc%DerivMat(ns, ns, :)
      ZCouplingCurrent(:) = T1%ESFlags%ZDerivCurrent(ns, :)
      ZCouplingCurrent(ns) = .false.
      ns2 = 0 ! stupid index for coupling array, how I hate this!
      do i = 1, nstate
         if (i == ns) cycle
         ns2 = ns2 + 1
         Coupling(ns2, :) = T1%ElecStruc%DerivMat(ns, i, :)
      end do

1     format(i6, 34x, a) ! integer   format with label
2     format(f12.4, 28x, a) ! time type format with label
3     format(ES23.15, 22x, a) ! real      format with label
5     format(2(2x, i6), 24x, a) ! integer   format with label
6     format(1x, l1, 38x, a) ! logical   format with label

11    format(3(1x, ES23.15E3)) ! 3N vector format, full double precision
13    format(6(1x, f12.4))
14    format(10(1x, l1))

      write (nf, 1) T1%TrajID, ' / Traj ID'
      write (nf, 1) T1%CBF, ' / CBF ID'
      write (nf, 1) T1%StateID, ' / State ID'
      write (nf, 1) T1%Ms, ' / State Ms'
      write (nf, 1) T1%ParentID, ' / Parent ID'
      write (nf, 5) T1%CentID, ' / Centroid ID'
      write (nf, 2) T1%UncoupledTime, ' / Uncoupled time'
      write (nf, 6) T1%zCent, ' / Centroid'
      write (nf, 6) T1%triplet, ' / Triplet'
      if (glzStoSwiss) then
         write (nf, 2) T1%SWISS%SelectionTime, ' / Selection time'
         write (nf, 2) T1%SWISS%BirthDate, ' / Birth date '
         write (nf, 3) T1%SWISS%ParentOverlap, ' / Overlap with Parent'
      end if
      write (nf, *) '# Last spawn'
      write (nf, 13) T1%LastSpawn
      write (nf, *) '# Spawn time'
      write (nf, 13) T1%SpawnTime

      write (nf, *) '# Positions'
      do n = 1, npart
         write (nf, 11) T1%Particle(n)%get_pos()
      end do
      write (nf, *) '# Momenta'
      do n = 1, npart
         write (nf, 11) T1%Particle(n)%get_mom()
      end do

      write (nf, *) '# Energies'
      write (nf, 11) T1%ElecStruc%PotEn

      write (nf, *) '# Dipoles Current'
      write (nf, 14) T1%ESFlags%ZDipolesCurrent
      if (T1%ESFlags%ZDipolesCurrent) then
         do i = 1, nstate
            write (nf, *) '# Dipole', i
            write (nf, 11) T1%ElecStruc%Dipole(i, :)
         end do
      end if

      write (nf, *) '# Transition Dipoles Current'
      write (nf, 14) T1%ESFlags%ZTransDipsCurrent
      if (T1%ESFlags%ZTransDipsCurrent) then
         do i = 2, nstate
            write (nf, *) '# Transition Dipole ', i
            write (nf, 11) T1%ElecStruc%TransDipole(i, :)
         end do
      end if

      write (nf, *) '# Force '
      write (nf, 11) ForceVector

      write (nf, *) '# Coupling status array'
      write (nf, 14) ZCouplingCurrent

      do i = 1, nstate
         if (i == ns) cycle
         write (nf, *) '# Coupling history ', ns, i
         write (nf, 11) T1%CoupHist(:, i)
      end do

      ns2 = 0 ! stupid index for coupling array, how I hate this!
      do i = 1, nstate
         if (i == ns) cycle
         ns2 = ns2 + 1
         if (ZCouplingCurrent(i)) then
            write (nf, *) '# coupling ', ns, i
            write (nf, 11) Coupling(ns2, :)
         end if
      end do

      write (nf, 3) T1%Phase, ' / Phase'
      write (nf, *) T1%Amplitude, ' / Amplitude'

      call WriteElecStruc(T1%ElecStruc, nf)
   end subroutine WriteTraj

   !> Writes out the trajectory structure to a specified file
   subroutine ReadTraj(T1, nf)
      type(T_Trajectory), intent(inout) :: T1
      integer(kind=DefInt), intent(in) :: nf

      real(kind=DefReal) :: Coupling(T1%NumStates - 1, T1%NumDimensions), ForceVector(T1%NumDimensions)

      real(kind=DefReal), allocatable :: vec(:)
      integer(kind=DefInt) :: nstate, i, npart, ndim, n, ns, ns2

      logical :: ZCouplingCurrent(T1%NumStates)
      character(len=512) :: header

      npart = T1%NumParticles
      nstate = T1%NumStates

      read (nf, *) T1%TrajID
      read (nf, *) T1%CBF
      read (nf, *) T1%StateID
      read (nf, *) T1%Ms
      read (nf, *) T1%ParentID
      read (nf, *) T1%CentID
      read (nf, *) T1%UncoupledTime
      read (nf, *) T1%zCent
      read (nf, *) T1%triplet
      if (glzStoSwiss) then
         read (nf, *) T1%SWISS%SelectionTime
         read (nf, *) T1%SWISS%BirthDate
         read (nf, *) T1%SWISS%ParentOverlap
      end if

      read (nf, '(A)') header
      call require_header(header, '# Last spawn')
      read (nf, *) T1%LastSpawn

      read (nf, '(A)') header
      call require_header(header, '# Spawn time')
      read (nf, *) T1%SpawnTime

      ndim = T1%Particle(1)%NumDimensions
      allocate (vec(ndim))

      read (nf, '(A)') header
      call require_header(header, '# Positions')
      do n = 1, npart
         read (nf, *) (vec(i), i=1, ndim)
         call T1%Particle(n)%set_pos(vec)
      end do

      read (nf, '(A)') header
      call require_header(header, '# Momenta')
      do n = 1, npart
         read (nf, *) (vec(i), i=1, ndim)
         call T1%Particle(n)%set_mom(vec)
      end do

      read (nf, '(A)') header
      call require_header(header, '# Energies')
      read (nf, *) T1%ElecStruc%PotEn

      ns = T1%StateID

      read (nf, '(A)') header
      call require_header(header, '# Dipoles Current')
      read (nf, *) T1%ESFlags%ZDipolesCurrent
      if (T1%ESFlags%ZDipolesCurrent) then
         do i = 1, nstate
            read (nf, '(A)') header
            call require_header(header, '# Dipole')
            read (nf, *) T1%ElecStruc%Dipole(i, :)
         end do
      end if

      read (nf, '(A)') header
      call require_header(header, '# Transition Dipoles Current')
      read (nf, *) T1%ESFlags%ZTransDipsCurrent
      if (T1%ESFlags%ZTransDipsCurrent) then
         do i = 2, nstate
            read (nf, '(A)') header
            call require_header(header, '# Transition Dipole')
            read (nf, *) T1%ElecStruc%TransDipole(i, :)
         end do
      end if

      read (nf, '(A)') header
      call require_header(header, '# Force')
      read (nf, *) ForceVector

      read (nf, '(A)') header
      call require_header(header, '# Coupling status array')
      read (nf, *) ZCouplingCurrent

      do i = 1, nstate
         if (i == ns) cycle
         read (nf, '(A)') header
         call require_header(header, '# Coupling history')
         read (nf, *) T1%CoupHist(:, i)
      end do

      ns2 = 0 ! stupid index for coupling array, how I hate this!
      do i = 1, nstate
         if (i == ns) cycle
         ns2 = ns2 + 1
         if (ZCouplingCurrent(i)) then
            read (nf, '(A)') header
            call require_header(header, '# coupling')
            read (nf, *) Coupling(ns2, :)
         end if
      end do

      ! translate old format into new derivmat
      T1%ElecStruc%DerivMat = 0.0d0
      T1%ElecStruc%DerivMat(ns, ns, :) = -ForceVector
      T1%ESFlags%ZDerivCurrent(ns, ns) = .true.
      ns2 = 0
      do i = 1, nstate
         if (i == ns) cycle
         ns2 = ns2 + 1
         T1%ElecStruc%DerivMat(ns, i, :) = Coupling(ns2, :)
         T1%ElecStruc%DerivMat(i, ns, :) = -Coupling(ns2, :)
         T1%ESFlags%ZDerivCurrent(i, ns) = ZCouplingCurrent(i)
         T1%ESFlags%ZDerivCurrent(ns, i) = ZCouplingCurrent(i)
      end do

      read (nf, *) T1%Phase
      read (nf, *) T1%Amplitude
      call ReadElecStruc(T1%ElecStruc, nstate, nf)
      T1%ESFlags%zESExists = .true.
      T1%ESFlags%zPotEnCurrent = .true.
      if (zRedoRestartES) then
         T1%ESFlags%zPotEnCurrent = .false.
         T1%ESFlags%zDerivCurrent = .false.
         T1%ESFlags%zTransDipsCurrent = .false.
         T1%ESFlags%zDipolesCurrent = .false.
      end if

   end subroutine ReadTraj

! * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
!           ELECTRONIC STRUCTURE
! * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
! This should be moved to a the electronic structure module
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
   subroutine WriteElecStruc(ES, nf)
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      type(T_ElecStruc), intent(in) :: ES
      integer(kind=DefInt), intent(in) :: nf
      integer(kind=DefInt) :: rows, cols

3     format(10(1x, es15.8))

      if (allocated(ES%OldOrbitals)) then
         rows = size(ES%OldOrbitals, dim=1)
         cols = size(ES%OldOrbitals, dim=2)
         write (nf, *) '# Orbitals', rows, cols
         write (nf, 3) ES%OldOrbitals
      else
         write (nf, *) '# Orbitals', 0, 0
         write (nf, *)
      end if

      if (allocated(ES%OldCIVecs)) then
         rows = size(ES%OldCIVecs, dim=1)
         cols = size(ES%OldCIVecs, dim=2)
         write (nf, *) '# CI vectors', rows, cols
         write (nf, 3) ES%OldCIVecs
      else
         write (nf, *) '# CI vectors', 0, 0
         write (nf, *)
      end if

      write (nf, *) '# Overlap matrix'
      write (nf, 3) ES%OverlapMatrix
      if (allocated(ES%OldBlob)) then
         write (nf, *) '# TC Blob'
         write (nf, 3) ES%OldBlob
      end if
      if (allocated(ES%ElecPhase)) then
         write (nf, *) '# Electronic Phases'
         write (nf, *) ES%ElecPhase
      end if

   end subroutine WriteElecStruc

   subroutine ReadElecStruc(ES, nstate, nf)

      use ElecStrucModule, only: esNBasis, esLCIVec
      type(T_ElecStruc), intent(inout) :: ES
      integer(kind=DefInt), intent(in) :: nstate
      integer(kind=DefInt), intent(in) :: nf
      integer(kind=DefInt) :: rows, cols
      character(len=500) :: header
      real(DefReal), allocatable :: junk_matrix(:, :)

3     format(10(1x, es15.8))

      ! Read orbitals
      read (nf, '(A)') header
      call parse_matrix_header(header, '# Orbitals', rows, cols)
      call resolve_orbital_restart_dimensions(rows, cols)
      call read_matrix_from_unit(ES%OldOrbitals, nf, rows, cols, 'orbital matrix')
      if (rows > 0) esNBasis = rows

      ! Read CI vectors
      call read_next_restart_header(nf, header)
      call parse_matrix_header(header, '# CI vectors', rows, cols)
      call resolve_ci_restart_dimensions(rows, cols, size(ES%PotEn))
      call read_matrix_from_unit(ES%OldCIVecs, nf, rows, cols, 'CI vector matrix')
      if (cols > 0) esLCIVec = cols

      call read_next_restart_header(nf, header)
      call require_header(header, '# Overlap matrix')
      read (nf, 3) ES%OverlapMatrix

      call read_next_restart_header(nf, header)
      if (allocated(ES%OldBlob)) then
         call require_header(header, '# TC Blob')
         read (nf, 3) ES%OldBlob
         call read_next_restart_header(nf, header)
      else
         if (check_header(header, '# TC Blob')) call read_next_restart_header(nf, header)
      end if

      ! Backwards compatibility
      if (check_header(header, '# MSPT2 Coeffs')) then
         call read_matrix_from_unit(junk_matrix, nf, nstate, nstate, 'MSPT2 Coeffs')
         call read_next_restart_header(nf, header)
      end if

      if (allocated(ES%ElecPhase)) then
         call require_header(header, '# Electronic Phases')
         read (nf, *) ES%ElecPhase
      else
         if (check_header(header, '# Electronic Phases')) read (nf, *)
      end if

      ! We might have read one extra header, in which case we must go back one line
      if (check_header(header, '###############')) backspace (nf)

   end subroutine ReadElecStruc

   subroutine read_next_restart_header(nf, header)
      !!
      !! Reads the next non-empty restart header
      !!
      integer(kind=DefInt), intent(in) :: nf
      character(len=500), intent(out) :: header

      header = ''
      do
         read (nf, '(A)', end=100) header
         if (len_trim(header) > 0) exit
      end do

      ! Reached end-of-file, return empty string
100   return
   end subroutine read_next_restart_header

   subroutine resolve_orbital_restart_dimensions(rows, cols)
      !!
      !! Resolve old-orbital matrix dimensions from the restart header or from
      !! an already-initialized backend, and check that both sources agree.
      !!
      use ElecStrucModule, only: esNBasis
      integer(kind=DefInt), intent(inout) :: rows, cols

      if (rows >= 0 .and. cols >= 0) then
         if (rows == 0 .and. cols == 0) return
         if (esNBasis > 0 .and. (rows /= esNBasis .or. cols /= esNBasis)) then
            call FMS_DieError('Orbital matrix dimensions in restart file do not match initialized backend')
         end if
      else
         if (esNBasis <= 0) then
            call FMS_DieError('Restart orbital header must include dimensions when esNBasis is unknown')
         end if
         rows = esNBasis
         cols = esNBasis
      end if

   end subroutine resolve_orbital_restart_dimensions

   subroutine resolve_ci_restart_dimensions(rows, cols, num_states)
      !!
      !! Resolve CI vector dimensions from the restart header or from an
      !! already-initialized backend, and check that both sources agree.
      !!
      use ElecStrucModule, only: esLCIVec
      integer(kind=DefInt), intent(inout) :: rows, cols
      integer(kind=DefInt), intent(in) :: num_states

      if (rows >= 0 .and. cols >= 0) then
         if (rows == 0 .and. cols == 0) return
         if (rows /= num_states) then
            call FMS_DieError('CI vector row count in restart file does not match number of states')
         end if
         if (esLCIVec > 0 .and. cols /= esLCIVec) then
            call FMS_DieError('CI vector length in restart file does not match initialized backend')
         end if
      else
         if (esLCIVec <= 0) then
            call FMS_DieError('Restart CI vector header must include dimensions when esLCIVec is unknown')
         end if
         rows = num_states
         cols = esLCIVec
      end if

   end subroutine resolve_ci_restart_dimensions

   subroutine read_matrix_from_unit(matrix, nf, rows, cols, name)
      !!
      !! Reads named matrix from nf unit
      !!
      real(kind=DefReal), allocatable, intent(inout) :: matrix(:, :)
      integer(kind=DefInt), intent(in) :: nf, rows, cols
      character(len=*), intent(in) :: name
      integer(kind=DefInt) :: ierr

3     format(10(1x, es15.8))

      if (rows < 0 .or. cols < 0) then
         call FMS_DieError('Invalid dimensions for '//trim(name)//' in restart file')
      end if

      if (allocated(matrix)) deallocate (matrix)
      if (rows > 0 .and. cols > 0) then
         allocate (matrix(rows, cols))
         read (nf, 3, iostat=ierr) matrix
         if (ierr /= 0) call FMS_DieError('Error reading '//trim(name)//' from restart file')
      end if

   end subroutine read_matrix_from_unit

   subroutine parse_matrix_header(header, label, rows, cols)
      !!
      !! Reads header with expected label (e.g., "# CI vectors") and extracts
      !! the dimensions of the stored CI vectors according to the format
      !! "# CI vectors [#rows] [#cols]".
      !!
      character(len=*), intent(in) :: header, label
      integer(kind=DefInt), intent(out) :: rows, cols
      integer(kind=DefInt) :: ios, start_pos
      character(len=len(header)) :: adjusted_header

      call require_header(header, label)

      rows = -1
      cols = -1
      adjusted_header = adjustl(header)
      start_pos = len_trim(label) + 1
      if (len_trim(adjusted_header) >= start_pos) then
         read (adjusted_header(start_pos:), *, iostat=ios) rows, cols
         if (ios /= 0) then
            rows = -1
            cols = -1
         end if
      end if

   end subroutine parse_matrix_header

   function check_header(header, label) result(matches)
      !!
      !! Check that header == label
      !!
      character(len=*), intent(in) :: header, label
      logical :: matches

      matches = .false.
      if (index(adjustl(header), trim(label)) == 1) then
         matches = .true.
      end if
   end function check_header

   subroutine require_header(header, label)
      !!
      !! Sanity check that expected header is actually == label
      !!
      character(len=*), intent(in) :: header, label

      if (.not. check_header(header, label)) then

         call FMS_DieError('Unsupported restart trajectory format: expected ''' &
                           //trim(label)//''' got '''//trim(adjustl(header))//'''')

      end if

   end subroutine require_header

! * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
!           PARTICLE
! * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
!

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
   subroutine WriteParticle(P, nf)
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      type(T_Particle), intent(in) :: P
      integer(kind=DefInt), intent(in) :: nf

1     format(i6, 34x, a) ! integer   format with label
3     format(e17.10, 24x, a) ! real      format with label

      write (nf, 1) P%ParticleID, ' / Particle ID'
      write (nf, *) P%Elmnt, ' / Element'
      write (nf, 3) P%Width, ' / Width'
      write (nf, 3) P%Mass, ' / Mass'
      write (nf, 3) P%Charge, ' / Charge'
      write (nf, 3) P%AtomicNum, ' / Atomic number'
   end subroutine WriteParticle

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
   subroutine ReadParticle(P, nf)
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      type(T_Particle), intent(inout) :: P
      !> Unit number to write to
      integer(kind=DefInt), intent(in) :: nf
      character(len=256) :: header

1     format(i6, a) ! integer   format with label
3     format(e17.10, a) ! real      format with label

      header = ''
      read (nf, 1) P%ParticleID, header
      call require_header(header, '/ Particle ID')

      read (nf, *) P%Elmnt

      header = ''
      read (nf, 3) P%Width, header
      call require_header(header, '/ Width')

      header = ''
      read (nf, 3) P%Mass, header
      call require_header(header, '/ Mass')

      header = ''
      read (nf, 3) P%Charge, header
      call require_header(header, '/ Charge')

      header = ''
      read (nf, 3) P%AtomicNum, header
      call require_header(header, '/ Atomic number')
   end subroutine ReadParticle

end module RestartModule
