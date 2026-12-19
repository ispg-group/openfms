module test_overlap
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use testutils, only: check_dieerror_called
   use GlobalModule
   use OverlapModule, only: overlap, overlap_S_dot, overlap_V, overlap_dx_M_trajectory
   use TrajectoryModule
   implicit none
   private

   public :: collect_overlap_suite
   real(kind=DefReal), parameter :: atol = 1.d-10
   real(kind=DefReal), parameter :: rtol = 1.d-9

contains

!> Collect all exported unit tests
   subroutine collect_overlap_suite(testsuite)
      !> Collection of tests
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest('overlap_S_dot', test_overlap_S_dot), &
                  new_unittest('overlap_V_case_A', test_overlap_V_case_A), &
                  new_unittest('overlap_V_case_B_no_centroids', test_overlap_V_case_B_no_centroids), &
                  new_unittest('overlap_V_case_B_centroids', test_overlap_V_case_B_centroids), &
                  new_unittest('overlap_V_case_B_small_overlap_no_centroids', test_overlap_V_case_B_small_overlap_nocent), &
                  new_unittest('overlap_V_case_B_small_overlap_centroids', test_overlap_V_case_B_small_overlap_cent), &
                  new_unittest('overlap_V_case_C_no_centroids', test_overlap_V_case_C_no_centroids), &
                  new_unittest('overlap_V_case_C_centroids', test_overlap_V_case_C_centroids), &
                  new_unittest('overlap_V_xfaims_case_A', test_overlap_V_xfaims_case_A), &
                  new_unittest('overlap_V_xfaims_case_B', test_overlap_V_xfaims_case_B), &
                  new_unittest('overlap_V_xfaims_case_C', test_overlap_V_xfaims_case_C), &
                  new_unittest('overlap_V_xfaims_case_D', test_overlap_V_xfaims_case_D), &
                  new_unittest('overlap_V_case_D', test_overlap_V_case_D), &
                  new_unittest('overlap_V_case_F', test_overlap_V_case_F), &
                  new_unittest('overlap_V_case_G_different_ms', test_overlap_V_case_G_different_ms), &
                  new_unittest('overlap_V_case_G_same_ms', test_overlap_V_case_G_same_ms), &
                  new_unittest('overlap_V_case_H_same_cbf', test_overlap_V_case_H_same_cbf), &
                  new_unittest('overlap_V_case_H_different_cbf', test_overlap_V_case_H_different_cbf), &
                  new_unittest('overlap_V_case_I_large_ms_difference', test_overlap_V_case_I_large_ms_diff), &
                  new_unittest('overlap_V_case_I_same_cbf', test_overlap_V_case_I_same_cbf), &
                  new_unittest('overlap_V_case_I_soc', test_overlap_V_case_I_soc), &
                  new_unittest('overlap_V_no_centroids_not_implemented', test_overlap_V_no_centroids_not_implemented), &
                  new_unittest('overlap_V_centroid_mismatch', test_overlap_V_centroid_mismatch), &
                  new_unittest('overlap_V_centroid_missing', test_overlap_V_centroid_missing) &
                  ]

   end subroutine collect_overlap_suite

   function get_numerical_time_derivative(T1, T2, integral_type, nr_steps, step_size) result(num_dt)
      use VerletModule, only: FMS_PropVV
      type(T_Trajectory), intent(in) :: T1, T2
      character, intent(in) :: integral_type
      integer(kind=DefInt), intent(in) :: nr_steps
      real(kind=DefReal), intent(in) :: step_size
      real(kind=DefReal) :: step
      type(T_Trajectory) :: T1_tmp, T2_tmp
      complex(kind=DefReal) :: num_dt(nr_steps)
      complex(kind=DefReal) :: tmp_num_deriv, tmp
      integer(kind=DefInt) :: j_step, k

      num_dt = 0.d0
      step = step_size
      do j_step = 1, nr_steps
         tmp_num_deriv = 0.d0

         do k = 1, 2
            T1_tmp = T1
            T2_tmp = T2

            !call FMS_PropVV(T1_tmp, (-1.d0)**k * step_size)
            call FMS_PropVV(T2_tmp, (-1.d0)**k * step)

            select case (integral_type)
            case ('S')
               tmp = overlap(T1_tmp, T2_tmp)
            case default
               print*,'You really should not be seeing this error message!'
               stop 1
            end select
            tmp_num_deriv = tmp_num_deriv + (-1)**k * tmp
         end do

         num_dt = 0.5d0 * tmp_num_deriv / step
         step = step * step_size
      end do
   end function get_numerical_time_derivative

   subroutine test_overlap_S_dot(error)
      use GlobalModule, only: gliModel, gliMethod
      use TrajectoryCalcsModule, only: FMS_Forces
      use ToyModelModule, only: izmaylov_params
      use ElecStrucModule
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: T1, T2
      integer(kind=DefInt) :: num_particles, num_states
      complex(kind=DefReal) :: SDot_analytical(7)
      complex(kind=DefReal) :: SDot_numerical(7)
      real(kind=DefReal) :: pos(6), mom(6), vel(6)
      real(kind=DefReal) :: mass
      real(kind=DefReal) :: min_err

      num_particles = 2
      num_states = 1
      gliModel = 0
      gliMethod = 3
      fmiOut = open_dev_null()
      call izmaylov_params%initialize(W1=0.009557d0, W2=0.003515d0, XA=20.07d0, YA=0.0d0, &
                                      deltaE=0.01984d0, coupC=0.0006127d0)
      call FMS_ESInit(num_particles, num_states)
      call T1%create(numparticles=num_particles, numstates=num_states)
      call T2%create(numparticles=num_particles, numstates=num_states)

      mass = 0.0005485
      pos = [-9.8126, 0.0000, 0.0000, 14.2616, 0.0000, 0.0000]
      mom = [0.0938, 0.0000, 0.0000, 0.0035, 0.0000, 0.0000]
      vel = mom / mass
      call T1%set_pos(pos)
      call T1%set_mom(mom)
      call T1%set_vel(vel)
      T1%StateID = 1
      T1%Phase = 6.1910
      T1%Particle(:)%mass = mass
      T1%Particle(1)%width = 0.004775
      T1%Particle(2)%width = 0.001675

      pos = [-9.4015, 0.0000, 0.0000, 14.2493, 0.0000, 0.0000]
      mom = [0.2116, 0.0000, 0.0000, 0.0022, 0.0000, 0.0000]
      vel = mom / mass
      call T2%set_pos(pos)
      call T2%set_mom(mom)
      call T2%set_vel(vel)
      T2%StateID = 1
      T2%Phase = 0.0320
      T2%Particle(:)%mass = 0.0005485
      T2%Particle(1)%width = 0.004775
      T2%Particle(2)%width = 0.001675

      SDot_analytical = overlap_S_dot(T1, T2)
      ! calculates SDot numerically, (<chi_2(t)|chi_2(t+h)> - <chi_2(t)|chi_2(t-h)>)/2
      ! with seven different step sizes h = 1.d-1, 1.d-2, ..., 1.d-7
      SDot_numerical = get_numerical_time_derivative(T1, T2, 'S', 7, 1.d-1)
      ! since the numerical derivative suffers from catastrophic cancelations
      ! at small h, we look for the smallest error
      ! see, e.g., https://en.wikipedia.org/wiki/Numerical_differentiation#/media/File%3AAbsoluteErrorNumericalDifferentiationExample.png
      min_err = minval(abs(SDot_analytical - SDot_numerical))
      call check(error, min_err < atol + rtol * abs(SDot_analytical(1)), 'Analytical SDot ' &
                 //'significantly from numerical one')
      if (allocated(error)) return

      call T1%destroy()
      call T2%destroy()
   end subroutine test_overlap_S_dot

   !> Case A: energy of a single trajectory, <X_i^I|V|X_i^I> = V(X_i)
   subroutine test_overlap_V_case_A(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: T
      complex(kind=DefReal) :: V
      real(kind=DefReal), parameter :: pot(2) = [0.123d0, 0.456d0]

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.

      call T%create(numparticles=2, numstates=2)
      T%StateID = 2
      ! Mark the potential as up to date, so no electronic structure call is made
      T%ElecStruc%PotEn = pot
      T%ElecStruc%ModPot = 0.d0
      T%ESFlags%ZPotEnCurrent = .true.

      V = overlap_V(T)

      call check(error, real(V), pot(2), thr=atol, more='V should equal potential energy of the trajectory state')
      if (allocated(error)) return
      call check(error, aimag(V), 0.d0, thr=atol, more='V should be purely real in case A')
      if (allocated(error)) return

      ! Modified potential (e.g. SMD) must be included
      T%ElecStruc%ModPot = 0.01d0
      V = overlap_V(T)
      call check(error, real(V), pot(2) + 0.01d0, thr=atol, more='V should include ModPot')
      if (allocated(error)) return

      call T%destroy()
   end subroutine test_overlap_V_case_A

   !> Creates a singlet trajectory with a preset (up-to-date) potential energy,
   !> so that no electronic structure call is needed.
   subroutine create_singlet(T, traj_id, state, x_shift, pot)
      type(t_trajectory), intent(out) :: T
      integer(kind=DefInt), intent(in) :: traj_id, state
      real(kind=DefReal), intent(in) :: x_shift
      real(kind=DefReal), intent(in) :: pot(:)

      call T%create(numparticles=2, numstates=size(pot, kind=DefInt))
      T%TrajID = traj_id
      T%CBF = traj_id
      T%StateID = state
      T%triplet = .false.
      T%Ms = 0
      T%Phase = 0.1d0 * traj_id
      T%Particle(:)%mass = 1000.d0
      T%Particle(:)%width = 4.7d0
      call T%set_pos([x_shift, 0.d0, 0.d0, 1.d0, 0.d0, 0.d0])
      call T%set_mom([0.1d0 * traj_id, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0])
      T%ElecStruc%PotEn = pot
      T%ElecStruc%ModPot = 0.d0
      T%ESFlags%ZPotEnCurrent = .true.
   end subroutine create_singlet

   !> Case B without centroids: V = S_ij * 0.5 * (V(X_i) + V(X_j))
   subroutine test_overlap_V_case_B_no_centroids(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj
      complex(kind=DefReal) :: V, S, S_pre, expected

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .false.
      gldOLapThresh = 1.d-8

      call create_singlet(Ti, 1, 1, 0.d0, [0.10d0, 0.50d0])
      call create_singlet(Tj, 2, 1, 0.05d0, [0.20d0, 0.70d0])

      S = overlap(Ti, Tj)
      call check(error, S, (0.98962895682852869d0, 0.91802656807409955d-1), thr=atol, &
                 more='Test setup: overlap should be non-negligible')
      if (allocated(error)) return

      V = overlap_V(Ti, Tj)
      expected = S * 0.5d0 * (0.10d0 + 0.20d0)
      call check(error, V, expected, thr=atol, more='V should be S * average potential')
      if (allocated(error)) return

      ! precalculated overlap must be used instead of recomputing
      S_pre = (0.3d0, -0.2d0)
      V = overlap_V(Ti, Tj, S_ij_precalc=S_pre)
      expected = S_pre * 0.5d0 * (0.10d0 + 0.20d0)
      call check(error, V, expected, thr=atol, more='V should use precalculated overlap')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
   end subroutine test_overlap_V_case_B_no_centroids

   !> Case B with centroids: V = S_ij * V(X_c)
   subroutine test_overlap_V_case_B_centroids(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V, S, expected

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8

      call create_singlet(Ti, 1, 1, 0.d0, [0.10d0, 0.50d0])
      call create_singlet(Tj, 2, 1, 0.05d0, [0.20d0, 0.70d0])
      call create_singlet(Tc, 3, 1, 0.025d0, [0.33d0, 0.90d0])
      Tc%CentID = [1, 2]

      S = overlap(Ti, Tj)
      V = overlap_V(Ti, Tj, Tc)
      expected = S * 0.33d0
      call check(error, V, expected, thr=atol, more='V should be S * potential at the centroid')
      if (allocated(error)) return

      ! centroid ordering should not matter
      Tc%CentID = [2, 1]
      V = overlap_V(Ti, Tj, Tc)
      call check(error, V, expected, thr=atol, more='V should not depend on centroid ID ordering')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_case_B_centroids

   !> Case B, negligible overlap, no centroids: V = 0
   subroutine test_overlap_V_case_B_small_overlap_nocent(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj
      complex(kind=DefReal) :: V

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .false.
      ! |S| <= 1, so every overlap is below this threshold
      gldOLapThresh = 2.d0

      call create_singlet(Ti, 1, 1, 0.d0, [0.10d0, 0.50d0])
      call create_singlet(Tj, 2, 1, 0.05d0, [0.20d0, 0.70d0])

      V = overlap_V(Ti, Tj)
      call check(error, V, (0.d0, 0.d0), thr=atol, more='V should vanish for negligible overlap')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
   end subroutine test_overlap_V_case_B_small_overlap_nocent

   !> Case B, negligible overlap, with centroids: V = 0 and centroid errors are ignored
   subroutine test_overlap_V_case_B_small_overlap_cent(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .true.
      gldOLapThresh = 2.d0

      call create_singlet(Ti, 1, 1, 0.d0, [0.10d0, 0.50d0])
      call create_singlet(Tj, 2, 1, 0.05d0, [0.20d0, 0.70d0])
      call create_singlet(Tc, 3, 1, 0.025d0, [0.33d0, 0.90d0])
      Tc%CentID = [1, 2]
      Tc%ESFlags%zIgnoreErrors = .false.

      V = overlap_V(Ti, Tj, Tc)
      call check(error, V, (0.d0, 0.d0), thr=atol, more='V should vanish for negligible overlap')
      if (allocated(error)) return
      call check(error, Tc%ESFlags%zIgnoreErrors, more='Centroid should be flagged to ignore errors')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_case_B_small_overlap_cent

   !> Sets the coupling between states 1 and 2 of a trajectory and marks it as up to date
   subroutine set_coupling_12(T, coupling)
      type(t_trajectory), intent(inout) :: T
      real(kind=DefReal), intent(in) :: coupling(6)

      T%ElecStruc%DerivMat(1, 2, :) = coupling
      T%ElecStruc%DerivMat(2, 1, :) = -coupling
      T%ESFlags%ZDerivCurrent(1, 2) = .true.
      T%ESFlags%ZDerivCurrent(2, 1) = .true.
   end subroutine set_coupling_12

   !> Case C without centroids: V = -F_ij . <X_i|P/M|X_j>, where F_ij is the average of the
   !> couplings of the two trajectories
   subroutine test_overlap_V_case_C_no_centroids(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj
      complex(kind=DefReal) :: V, S, expected, dx_M(6)
      real(kind=DefReal) :: F_i(6), F_j(6)

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .false.
      gldOLapThresh = 1.d-8
      NSing = 2

      F_i = [0.3d0, 0.1d0, 0.d0, -0.2d0, 0.d0, 0.4d0]
      F_j = [0.5d0, -0.1d0, 0.2d0, 0.1d0, 0.3d0, 0.d0]

      call create_singlet(Ti, 1, 1, 0.d0, [0.10d0, 0.50d0])
      call create_singlet(Tj, 2, 2, 0.05d0, [0.20d0, 0.70d0])
      call set_coupling_12(Ti, F_i)
      call set_coupling_12(Tj, F_j)

      S = overlap(Ti, Tj)
      dx_M = overlap_dx_M_trajectory(Ti, Tj, S)
      call check(error, abs(sum(dx_M)) > 1.d-6, more='Test setup: <P/M> should be non-zero')
      if (allocated(error)) return

      V = overlap_V(Ti, Tj)
      expected = -sum(0.5d0 * (F_i + F_j) * dx_M)
      call check(error, V, expected, thr=atol, more='V should be -F_avg . <P/M>')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
   end subroutine test_overlap_V_case_C_no_centroids

   !> Case C with centroids: V = -F_ij(X_c) . <X_i|P/M|X_j>
   subroutine test_overlap_V_case_C_centroids(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V, S, expected, dx_M(6)
      real(kind=DefReal) :: F_c(6)

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8
      NSing = 2

      F_c = [0.7d0, 0.2d0, -0.3d0, 0.1d0, 0.d0, 0.6d0]

      call create_singlet(Ti, 1, 1, 0.d0, [0.10d0, 0.50d0])
      call create_singlet(Tj, 2, 2, 0.05d0, [0.20d0, 0.70d0])
      call create_singlet(Tc, 3, 1, 0.025d0, [0.33d0, 0.90d0])
      Tc%CentID = [1, 2]
      ! Couplings of Ti and Tj must be ignored, only the centroid one counts
      call set_coupling_12(Ti, [9.d0, 9.d0, 9.d0, 9.d0, 9.d0, 9.d0])
      call set_coupling_12(Tj, [8.d0, 8.d0, 8.d0, 8.d0, 8.d0, 8.d0])
      call set_coupling_12(Tc, F_c)

      S = overlap(Ti, Tj)
      dx_M = overlap_dx_M_trajectory(Ti, Tj, S)
      V = overlap_V(Ti, Tj, Tc)
      expected = -sum(F_c * dx_M)
      call check(error, V, expected, thr=atol, more='V should be -F(X_c) . <P/M>')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_case_C_centroids

   !> Creates a triplet trajectory (3 states) with a preset potential energy
   subroutine create_triplet(T, traj_id, cbf, state, ms, x_shift, pot)
      type(t_trajectory), intent(out) :: T
      integer(kind=DefInt), intent(in) :: traj_id, cbf, state, ms
      real(kind=DefReal), intent(in) :: x_shift
      real(kind=DefReal), intent(in) :: pot(3)

      call create_singlet(T, traj_id, state, x_shift, pot)
      T%triplet = .true.
      T%CBF = cbf
      T%Ms = ms
   end subroutine create_triplet

   !> Sets the parameters of the XFAIMS laser pulse and returns the electric field at time t,
   !> using an independent implementation of the pulse shape.
   function set_xfaims_params_get_field(t) result(field)
      real(kind=DefReal), intent(in) :: t
      real(kind=DefReal) :: field(3), pulse

      f0_xf = 0.02d0
      polx_xf = 1.d0
      poly_xf = 0.5d0
      polz_xf = -0.3d0
      freq_xf = 0.057d0
      t0_xf = 2.d0
      sigma_xf = 1.5d0
      CEP_xf = 0.3d0

      pulse = exp(-(t - t0_xf)**2 / (2 * sigma_xf**2)) &
              * (cos(freq_xf * t + CEP_xf) - sin(freq_xf * t + CEP_xf) * (t - t0_xf) / (sigma_xf**2 * freq_xf))
      field = f0_xf*[polx_xf, poly_xf, polz_xf] * pulse
   end function set_xfaims_params_get_field

   !> Prepares a trajectory for XFAIMS tests: sets geometry, nuclear charges,
   !> time, population and (up-to-date) dipole of the current state.
   !> Must be called after the PotEn of the trajectory has been set.
   subroutine prepare_xfaims_trajectory(T, time, charges, dipole)
      type(t_trajectory), intent(inout) :: T
      real(kind=DefReal), intent(in) :: time, charges(2), dipole(3)

      call T%set_pos([0.3d0, 0.2d0, -0.1d0, 1.d0, 0.5d0, 0.4d0])
      call T%set_mom([0.1d0, -0.2d0, 0.3d0, 0.d0, 0.1d0, -0.1d0])
      call T%set_time(time)
      T%Pop = 0.5d0
      T%Particle(1)%AtomicNum = charges(1)
      T%Particle(2)%AtomicNum = charges(2)
      T%ElecStruc%Dipole(T%StateID, 1:3) = dipole
      T%ESFlags%ZDipolesCurrent = .true.
      ! Changing the geometry invalidates the electronic structure, restore the preset potential
      T%ESFlags%ZPotEnCurrent = .true.
   end subroutine prepare_xfaims_trajectory

   !> Nuclear dipole of a trajectory with itself: sum_n Z_n * x_n
   !> (the overlap and the momentum term of the Gaussian reduce to 1 and 0, respectively)
   function nuclear_dipole(T) result(dip)
      type(t_trajectory), intent(in) :: T
      real(kind=DefReal) :: dip(3)
      integer :: n

      dip = 0.d0
      do n = 1, 2
         dip = dip + T%Particle(n)%AtomicNum*[T%Particle(n)%get_pos(1), T%Particle(n)%get_pos(2), T%Particle(n)%get_pos(3)]
      end do
   end function nuclear_dipole

   !> XFAIMS, case A: V = V(X_i) - (mu + mu_nuc) . E(t)
   subroutine test_overlap_V_xfaims_case_A(error)
      use ElecStrucModule, only: eszDipoleMoment
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: T
      complex(kind=DefReal) :: V, expected
      real(kind=DefReal) :: field(3), dipole(3)

      glzSPA1_SOC_model = .false.
      glzxfaims = .true.
      glzCentroids = .false.
      eszDipoleMoment = .true.

      call create_singlet(T, 1, 2, 0.d0, [0.10d0, 0.50d0])
      dipole = [0.4d0, -0.3d0, 0.2d0]
      call prepare_xfaims_trajectory(T, 1.3d0, [6.d0, 1.d0], dipole)
      field = set_xfaims_params_get_field(1.3d0)

      V = overlap_V(T)
      expected = 0.50d0 - sum((dipole + nuclear_dipole(T)) * field)
      call check(error, V, expected, thr=atol, more='V should include the interaction with the field')
      if (allocated(error)) return

      ! Without any charge or dipole only the potential remains
      call prepare_xfaims_trajectory(T, 1.3d0, [0.d0, 0.d0], [0.d0, 0.d0, 0.d0])
      V = overlap_V(T)
      call check(error, V, (0.5d0, 0.d0), thr=atol, more='V should reduce to the potential without dipoles')
      if (allocated(error)) return

      glzxfaims = .false.
      call T%destroy()
   end subroutine test_overlap_V_xfaims_case_A

   !> XFAIMS, case B: V = S_ij * (V_avg - (mu_i + mu_nuc,ij) . E(t))
   !> The two trajectories share their geometry, so that the nuclear dipole is known analytically.
   subroutine test_overlap_V_xfaims_case_B(error)
      use ElecStrucModule, only: eszDipoleMoment
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V, S, expected
      real(kind=DefReal) :: field(3), dipole(3)

      glzSPA1_SOC_model = .false.
      glzxfaims = .true.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8
      eszDipoleMoment = .true.

      dipole = [0.4d0, -0.3d0, 0.2d0]
      call create_singlet(Ti, 1, 1, 0.d0, [0.10d0, 0.50d0])
      call create_singlet(Tj, 2, 1, 0.d0, [0.20d0, 0.70d0])
      call create_singlet(Tc, 3, 1, 0.d0, [0.33d0, 0.90d0])
      Tc%CentID = [1, 2]
      call prepare_xfaims_trajectory(Ti, 1.3d0, [6.d0, 1.d0], dipole)
      call prepare_xfaims_trajectory(Tj, 1.3d0, [6.d0, 1.d0], [0.d0, 0.d0, 0.d0])
      field = set_xfaims_params_get_field(1.3d0)

      S = overlap(Ti, Tj)
      V = overlap_V(Ti, Tj, Tc)
      expected = S * 0.33d0 - S * sum((dipole + nuclear_dipole(Ti)) * field)
      call check(error, V, expected, thr=atol, more='V should include the interaction with the field')
      if (allocated(error)) return

      glzxfaims = .false.
      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_xfaims_case_B

   !> XFAIMS, case C: V = -F_c . <P/M> - S_ij * TDip(X_c) . E(t)
   subroutine test_overlap_V_xfaims_case_C(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V, S, expected, dx_M(6)
      real(kind=DefReal) :: field(3), F_c(6), tdip(4)

      glzSPA1_SOC_model = .false.
      glzxfaims = .true.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8
      NSing = 2
      ! Case C writes a diagnostic line to fmiOut
      fmiOut = open_dev_null()

      F_c = [0.7d0, 0.2d0, -0.3d0, 0.1d0, 0.d0, 0.6d0]
      tdip = [0.15d0, -0.25d0, 0.35d0, 0.d0]

      call create_singlet(Ti, 1, 1, 0.d0, [0.10d0, 0.50d0])
      call create_singlet(Tj, 2, 2, 0.05d0, [0.20d0, 0.70d0])
      call create_singlet(Tc, 3, 1, 0.025d0, [0.33d0, 0.90d0])
      Tc%CentID = [1, 2]
      call set_coupling_12(Tc, F_c)
      Tc%ElecStruc%TransDipolexf = tdip
      Tc%ESFlags%ZTransDipsCurrentxf = .true.
      Ti%Pop = 0.5d0
      Tj%Pop = 0.5d0
      call Ti%set_time(1.3d0)
      field = set_xfaims_params_get_field(1.3d0)

      S = overlap(Ti, Tj)
      dx_M = overlap_dx_M_trajectory(Ti, Tj, S)
      V = overlap_V(Ti, Tj, Tc)
      expected = -sum(F_c * dx_M) - S * sum(tdip(1:3) * field)
      call check(error, V, expected, thr=atol, more='V should include the transition dipole interaction')
      if (allocated(error)) return

      glzxfaims = .false.
      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_xfaims_case_C

   !> XFAIMS, case D: there is no field term, V is the same as without XFAIMS (S_ij * SOC_ij(X_c))
   subroutine test_overlap_V_xfaims_case_D(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V, S, expected
      complex(kind=DefReal), parameter :: soc = (0.004d0, 0.001d0)
      real(kind=DefReal) :: field(3)

      glzSPA1_SOC_model = .false.
      glzxfaims = .true.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8
      fmiOut = open_dev_null()
      field = set_xfaims_params_get_field(1.3d0)

      call create_singlet(Ti, 1, 1, 0.d0, [0.1d0, 0.5d0, 0.8d0])
      Ti%Ms = 1
      call create_triplet(Tj, 2, 2, 2, 2, 0.05d0, [0.2d0, 0.7d0, 0.9d0])
      call create_triplet(Tc, 3, 3, 1, 1, 0.025d0, [0.3d0, 0.6d0, 0.95d0])
      Tc%CentID = [1, 2]
      Tc%ElecStruc%SOMat(1, 2, 1, 2) = soc
      Tc%ESFlags%ZSOMCurrent(1, 2, 1, 2) = .true.

      S = overlap(Ti, Tj)
      V = overlap_V(Ti, Tj, Tc)
      expected = S * soc
      call check(error, V, expected, thr=atol, more='XFAIMS should not modify V in case D')
      if (allocated(error)) return

      glzxfaims = .false.
      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_xfaims_case_D

   !> Case D: singlet-triplet coupling, V = S_ij * SOC_ij(X_c)
   subroutine test_overlap_V_case_D(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V, S, expected
      complex(kind=DefReal), parameter :: soc = (0.004d0, 0.001d0)

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8

      ! Ms is used as an index into SOMat, so it must be in 1..3 even for the singlet
      call create_singlet(Ti, 1, 1, 0.d0, [0.1d0, 0.5d0, 0.8d0])
      Ti%Ms = 1
      call create_triplet(Tj, 2, 2, 2, 2, 0.05d0, [0.2d0, 0.7d0, 0.9d0])
      call create_triplet(Tc, 3, 3, 1, 1, 0.025d0, [0.3d0, 0.6d0, 0.95d0])
      Tc%CentID = [1, 2]
      ! SOMat(state_i, state_j, Ms_i, Ms_j)
      Tc%ElecStruc%SOMat(1, 2, 1, 2) = soc
      Tc%ESFlags%ZSOMCurrent(1, 2, 1, 2) = .true.

      S = overlap(Ti, Tj)
      V = overlap_V(Ti, Tj, Tc)
      expected = S * soc
      call check(error, V, expected, thr=atol, more='V should be S * SOC(X_c) in case D')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_case_D

   !> Case F: same state, same contracted basis function (CBF), V = 0
   subroutine test_overlap_V_case_F(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj
      complex(kind=DefReal) :: V

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8

      call create_triplet(Ti, 1, 1, 2, 1, 0.d0, [0.1d0, 0.5d0, 0.8d0])
      call create_triplet(Tj, 2, 1, 2, 1, 0.05d0, [0.2d0, 0.7d0, 0.9d0])

      V = overlap_V(Ti, Tj)
      call check(error, V, (0.d0, 0.d0), thr=atol, more='V should vanish in case F')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
   end subroutine test_overlap_V_case_F

   !> Case G, different Ms: V = 0
   subroutine test_overlap_V_case_G_different_ms(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8

      call create_triplet(Ti, 1, 1, 2, 1, 0.d0, [0.1d0, 0.5d0, 0.8d0])
      call create_triplet(Tj, 2, 2, 2, 2, 0.05d0, [0.2d0, 0.7d0, 0.9d0])
      call create_triplet(Tc, 3, 3, 2, 1, 0.025d0, [0.3d0, 0.6d0, 0.95d0])
      Tc%CentID = [1, 2]

      V = overlap_V(Ti, Tj, Tc)
      call check(error, V, (0.d0, 0.d0), thr=atol, more='V should vanish for different Ms in case G')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_case_G_different_ms

   !> Case G, same Ms: V = S_ij * V(X_c)
   subroutine test_overlap_V_case_G_same_ms(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V, S, expected

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8

      call create_triplet(Ti, 1, 1, 2, 1, 0.d0, [0.1d0, 0.5d0, 0.8d0])
      call create_triplet(Tj, 2, 2, 2, 1, 0.05d0, [0.2d0, 0.7d0, 0.9d0])
      call create_triplet(Tc, 3, 3, 2, 1, 0.025d0, [0.3d0, 0.6d0, 0.95d0])
      Tc%CentID = [1, 2]

      S = overlap(Ti, Tj)
      V = overlap_V(Ti, Tj, Tc)
      expected = S * 0.6d0
      call check(error, V, expected, thr=atol, more='V should be S * potential at the centroid in case G')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_case_G_same_ms

   !> Case H, same CBF: V = 0
   subroutine test_overlap_V_case_H_same_cbf(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8

      call create_triplet(Ti, 1, 1, 2, 1, 0.d0, [0.1d0, 0.5d0, 0.8d0])
      call create_triplet(Tj, 2, 1, 3, 1, 0.05d0, [0.2d0, 0.7d0, 0.9d0])
      call create_triplet(Tc, 3, 1, 2, 1, 0.025d0, [0.3d0, 0.6d0, 0.95d0])
      Tc%CentID = [1, 1]

      V = overlap_V(Ti, Tj, Tc)
      call check(error, V, (0.d0, 0.d0), thr=atol, more='V should vanish for the same CBF in case H')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_case_H_same_cbf

   !> Case H, different CBFs: V = F_ij(X_c) . <X_i|P/M|X_j>
   subroutine test_overlap_V_case_H_different_cbf(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V, S, expected, dx_M(6)
      real(kind=DefReal) :: F_c(6)

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8
      ! States 2 and 3 are both triplets, so that the coupling is not zeroed out
      NSing = 1

      F_c = [0.7d0, 0.2d0, -0.3d0, 0.1d0, 0.d0, 0.6d0]

      call create_triplet(Ti, 1, 1, 2, 1, 0.d0, [0.1d0, 0.5d0, 0.8d0])
      call create_triplet(Tj, 2, 2, 3, 1, 0.05d0, [0.2d0, 0.7d0, 0.9d0])
      call create_triplet(Tc, 3, 3, 2, 1, 0.025d0, [0.3d0, 0.6d0, 0.95d0])
      Tc%CentID = [1, 2]
      Tc%ElecStruc%DerivMat(2, 3, :) = F_c
      Tc%ESFlags%ZDerivCurrent(2, 3) = .true.

      S = overlap(Ti, Tj)
      dx_M = overlap_dx_M_trajectory(Ti, Tj, S)
      V = overlap_V(Ti, Tj, Tc)
      expected = sum(F_c * dx_M)
      call check(error, V, expected, thr=atol, more='V should be F(X_c) . <P/M> in case H')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_case_H_different_cbf

   !> Case I, |Ms_i - Ms_j| > 1: V = 0
   subroutine test_overlap_V_case_I_large_ms_diff(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8

      call create_triplet(Ti, 1, 1, 2, 1, 0.d0, [0.1d0, 0.5d0, 0.8d0])
      call create_triplet(Tj, 2, 2, 3, 3, 0.05d0, [0.2d0, 0.7d0, 0.9d0])
      call create_triplet(Tc, 3, 3, 2, 1, 0.025d0, [0.3d0, 0.6d0, 0.95d0])
      Tc%CentID = [1, 2]

      V = overlap_V(Ti, Tj, Tc)
      call check(error, V, (0.d0, 0.d0), thr=atol, more='V should vanish for |Ms_i - Ms_j| > 1 in case I')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_case_I_large_ms_diff

   !> Case I, same CBF: V = 0
   subroutine test_overlap_V_case_I_same_cbf(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8

      call create_triplet(Ti, 1, 1, 2, 1, 0.d0, [0.1d0, 0.5d0, 0.8d0])
      call create_triplet(Tj, 2, 1, 3, 2, 0.05d0, [0.2d0, 0.7d0, 0.9d0])
      call create_triplet(Tc, 3, 1, 2, 1, 0.025d0, [0.3d0, 0.6d0, 0.95d0])
      Tc%CentID = [1, 1]

      V = overlap_V(Ti, Tj, Tc)
      call check(error, V, (0.d0, 0.d0), thr=atol, more='V should vanish for the same CBF in case I')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_case_I_same_cbf

   !> Case I, different CBFs and Ms differing by one: V = S_ij * SOC_ij(X_c)
   subroutine test_overlap_V_case_I_soc(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V, S, expected
      complex(kind=DefReal), parameter :: soc = (0.003d0, -0.002d0)

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8

      call create_triplet(Ti, 1, 1, 2, 1, 0.d0, [0.1d0, 0.5d0, 0.8d0])
      call create_triplet(Tj, 2, 2, 3, 2, 0.05d0, [0.2d0, 0.7d0, 0.9d0])
      call create_triplet(Tc, 3, 3, 2, 1, 0.025d0, [0.3d0, 0.6d0, 0.95d0])
      Tc%CentID = [1, 2]
      ! SOMat(state_i, state_j, Ms_i, Ms_j)
      Tc%ElecStruc%SOMat(2, 3, 1, 2) = soc
      Tc%ESFlags%ZSOMCurrent(2, 3, 1, 2) = .true.

      S = overlap(Ti, Tj)
      V = overlap_V(Ti, Tj, Tc)
      expected = S * soc
      call check(error, V, expected, thr=atol, more='V should be S * SOC(X_c) in case I')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_case_I_soc

   !> Cases D-I are not implemented without centroids
   subroutine test_overlap_V_no_centroids_not_implemented(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj
      complex(kind=DefReal) :: V

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .false.
      gldOLapThresh = 1.d-8

      ! case G
      call create_triplet(Ti, 1, 1, 2, 1, 0.d0, [0.1d0, 0.5d0, 0.8d0])
      call create_triplet(Tj, 2, 2, 2, 1, 0.05d0, [0.2d0, 0.7d0, 0.9d0])

      V = overlap_V(Ti, Tj)
      call check_dieerror_called(error, 'overlap_V_trajectory :: glzCentroids=.false. not implemented for this mode')
      if (allocated(error)) return
      call check(error, V, (0.d0, 0.d0), thr=atol, more='V should be zero after the error')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
   end subroutine test_overlap_V_no_centroids_not_implemented

   !> With centroids enabled, passing a centroid for different trajectories is an error
   subroutine test_overlap_V_centroid_mismatch(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj, Tc
      complex(kind=DefReal) :: V

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8

      call create_singlet(Ti, 1, 1, 0.d0, [0.10d0, 0.50d0])
      call create_singlet(Tj, 2, 1, 0.05d0, [0.20d0, 0.70d0])
      call create_singlet(Tc, 3, 1, 0.025d0, [0.33d0, 0.90d0])
      Tc%CentID = [1, 3]

      V = overlap_V(Ti, Tj, Tc)
      call check_dieerror_called(error, 'overlap_V_trajectory :: centroids dont match')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
      call Tc%destroy()
   end subroutine test_overlap_V_centroid_mismatch

   !> With centroids enabled, omitting the centroid is an error
   subroutine test_overlap_V_centroid_missing(error)
      type(error_type), allocatable, intent(out) :: error
      type(t_trajectory) :: Ti, Tj
      complex(kind=DefReal) :: V

      glzSPA1_SOC_model = .false.
      glzxfaims = .false.
      glzCentroids = .true.
      gldOLapThresh = 1.d-8

      ! Same CBF, so that the (absent) centroid is not dereferenced before the check
      call create_singlet(Ti, 1, 1, 0.d0, [0.10d0, 0.50d0])
      call create_singlet(Tj, 2, 1, 0.05d0, [0.20d0, 0.70d0])
      Tj%CBF = Ti%CBF

      V = overlap_V(Ti, Tj)
      call check_dieerror_called(error, 'overlap_V_trajectory :: no centroid passed')
      if (allocated(error)) return

      call Ti%destroy()
      call Tj%destroy()
   end subroutine test_overlap_V_centroid_missing

   !> Returns a unit connected to /dev/null. The file is opened only once,
   !> as some compilers (e.g. AOCC) refuse to connect a file to more than one unit.
   function open_dev_null() result(output_unit)
      integer :: output_unit
      integer, save :: dev_null_unit = -1

      if (dev_null_unit == -1) then
         open (newunit=dev_null_unit, file='/dev/null', action='write')
      end if
      output_unit = dev_null_unit
   end function open_dev_null

end module test_overlap
