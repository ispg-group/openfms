module test_qml
   use testdrive, only: new_unittest, unittest_type, error_type, check, skip_test
   use testutils, only: check_dieerror_called
   use GlobalModule
   implicit none
   private

   public :: collect_qml_suite

contains

   !> Collect all exported unit tests
   subroutine collect_qml_suite(testsuite)
      !> Collection of tests
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest('qml_tully_pot', test_tully_pot) &
                  !                  new_unittest('qml_tully_fms', test_tully_fms) &
                  ]

   end subroutine collect_qml_suite

   !> Test the Tully potential energy surfaces
   subroutine test_tully_pot(error)
      type(error_type), allocatable, intent(out) :: error

#ifdef QuantumModelLib
      integer(kind=DefInt) :: ndim = 1, nsurf = 2
      integer(kind=DefInt), parameter :: option = 1 ! Tully model A, single avoided crossing model.
      logical, parameter :: adiabatic = .true.
      character(len=20), parameter :: model_name = 'Tully'

      real(kind=DefReal), allocatable :: Q(:)
      real(kind=DefReal), allocatable :: V(:, :)
      real(kind=DefReal), allocatable :: G(:, :, :)
      real(kind=DefReal), allocatable :: NAC(:, :, :)
      real(kind=DefReal), allocatable :: Vdia(:, :)
      real(kind=DefReal), allocatable :: Vadia(:, :)
      real(kind=DefReal), allocatable :: Vec(:, :)
      real(kind=DefReal), allocatable :: Vec0(:, :)

      call sub_Init_Qmodel(ndim, nsurf, model_name, adiabatic, option)

      call set_Qmodel_Phase_Checking(.true.)
      call set_Qmodel_Phase_Following(.true.)

      allocate (Q(ndim))
      allocate (V(nsurf, nsurf))
      allocate (Vdia(nsurf, nsurf))
      allocate (Vadia(nsurf, nsurf))
      allocate (G(nsurf, nsurf, ndim))
      allocate (NAC(nsurf, nsurf, ndim))
      allocate (Vec(nsurf, nsurf))
      allocate (Vec0(nsurf, nsurf))

      ! Reference matrix for phase checking.
      Vec0 = 0.0_defreal
      Vec0(1, 1) = 1.0_defreal
      Vec0(2, 2) = 1.0_defreal
      Q(1) = 1.0_defreal
      call sub_Qmodel_Vdia_Vadia(Vdia, Vadia, Q)

      call check(error, Vdia(1, 1), 0.007981034820053447d0, thr=1.0d-8, &
                 more='Vdia(1,1) does not match expected value at Q=1')
      if (allocated(error)) return

      call check(error, Vadia(1, 1), -0.00819025633785785d0, thr=1.0d-8, &
                 more='Vadia(1,1) does not match expected value at Q=1')
      if (allocated(error)) return

      call sub_Qmodel_VG_NAC_VecVec0(V, G, NAC, Vec, Vec0, Q)

      call check(error, G(1, 1, 1), -0.002321627711807233d0, thr=1.0d-8, &
                 more='G(1,1,1) does not match expected value at Q=1')
      if (allocated(error)) return

      call check(error, NAC(1, 2, 1), 0.26313592174137784d0, thr=1.0d-8, &
                 more='NAC(1,2,1) does not match expected value at Q=1.0')
      if (allocated(error)) return

      deallocate (NAC)

#else
      call skip_test(error, 'QuantumModelLib not available')
#endif

   end subroutine test_tully_pot

end module test_qml
