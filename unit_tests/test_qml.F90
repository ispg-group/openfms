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
      integer(kind=DefInt) :: ndim, nsurf, option, k
      logical :: adiabatic
      character(len=20) :: model_name

      real(kind=DefReal), allocatable :: Q(:)
      real(kind=DefReal), allocatable :: V(:, :)
      real(kind=DefReal), allocatable :: G(:, :, :)
      real(kind=DefReal), allocatable :: NAC(:, :, :)
      real(kind=DefReal), allocatable :: Vdia(:, :)
      real(kind=DefReal), allocatable :: Vadia(:, :)
      real(kind=DefReal), allocatable :: Vec(:, :)
      real(kind=DefReal), allocatable :: Vec0(:, :)

      model_name = 'Tully'
      ndim = 1
      nsurf = 2
      option = 1
      adiabatic = .true.

      call sub_Init_Qmodel(ndim, nsurf, model_name, adiabatic, option)

      call set_Qmodel_Phase_Checking(.true.)
      call set_Qmodel_Phase_Following(.true.)

      call check(error, ndim == 1, 'Invalid number of dimensions')
      if (allocated(error)) return

      call check(error, nsurf == 2, 'Invalid number of surfaces')
      if (allocated(error)) return

      allocate (Q(ndim))
      allocate (V(nsurf, nsurf))
      allocate (Vdia(nsurf, nsurf))
      allocate (Vadia(nsurf, nsurf))
      allocate (G(nsurf, nsurf, ndim))
      allocate (NAC(nsurf, nsurf, ndim))
      allocate (Vec(nsurf, nsurf))
      allocate (Vec0(nsurf, nsurf))

      Q(1) = 1.0_defreal
      call sub_Qmodel_Vdia_Vadia(Vdia, Vadia, Q)

      call check(error, abs(Vdia(1, 1) - 0.007981034820053447_defreal) < 1.0e-8_defreal, &
                 'Vdia(1,1) does not match expected value at Q=1')
      if (allocated(error)) return

      call check(error, abs(Vadia(1, 1) + 0.00819025633785785_defreal) < 1.0e-8_defreal, &
                 'Vadia(1,1) does not match expected value at Q=1')
      if (allocated(error)) return

      call sub_Qmodel_VVec(V, Vec0, Q)
      call sub_Qmodel_VG_NAC_VecVec0(V, G, NAC, Vec, Vec0, Q)

      call check(error, abs(G(1, 1, 1) + 0.002321627711807233_defreal) < 1.0e-8_defreal, &
                 'G(1,1,1) does not match expected value at Q=1')
      if (allocated(error)) return

      call check(error, abs(NAC(1, 2, 1) + 0.26313592174137784_defreal) < 1.0e-8_defreal, &
                 'NAC(1,2,1) does not match expected value at Q=1.0')
      if (allocated(error)) return

      deallocate (NAC)

#else
      call skip_test(error, 'QuantumModelLib not available')
#endif

   end subroutine test_tully_pot

end module test_qml
