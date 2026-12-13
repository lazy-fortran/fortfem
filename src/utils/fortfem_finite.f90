module fortfem_finite
    !! Finiteness checks for arrays of the ranks fortfem uses. Specific
    !! procedures instead of SELECT RANK, which nvfortran 26.3 cannot parse.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortfem_kinds, only: dp
    implicit none
    private
    public :: all_finite

    interface all_finite
        module procedure finite_r1, finite_r2, finite_r3, finite_r4, finite_r5
        module procedure finite_c0, finite_c1, finite_c2
    end interface all_finite

contains

    pure logical function finite_r1(values) result(valid)
        real(dp), intent(in) :: values(:)
        valid = all(ieee_is_finite(values))
    end function finite_r1

    pure logical function finite_r2(values) result(valid)
        real(dp), intent(in) :: values(:, :)
        valid = all(ieee_is_finite(values))
    end function finite_r2

    pure logical function finite_r3(values) result(valid)
        real(dp), intent(in) :: values(:, :, :)
        valid = all(ieee_is_finite(values))
    end function finite_r3

    pure logical function finite_r4(values) result(valid)
        real(dp), intent(in) :: values(:, :, :, :)
        valid = all(ieee_is_finite(values))
    end function finite_r4

    pure logical function finite_r5(values) result(valid)
        real(dp), intent(in) :: values(:, :, :, :, :)
        valid = all(ieee_is_finite(values))
    end function finite_r5

    pure logical function finite_c0(values) result(valid)
        complex(dp), intent(in) :: values
        valid = ieee_is_finite(real(values, dp)) .and. ieee_is_finite(aimag(values))
    end function finite_c0

    pure logical function finite_c1(values) result(valid)
        complex(dp), intent(in) :: values(:)
        valid = all(ieee_is_finite(real(values, dp))) .and. &
            all(ieee_is_finite(aimag(values)))
    end function finite_c1

    pure logical function finite_c2(values) result(valid)
        complex(dp), intent(in) :: values(:, :)
        valid = all(ieee_is_finite(real(values, dp))) .and. &
            all(ieee_is_finite(aimag(values)))
    end function finite_c2

end module fortfem_finite
