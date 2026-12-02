program test_tc_predicates_exact
    !! Signs of the adaptive Triangle predicates against exact integer
    !! arithmetic on near-degenerate inputs whose decision needs the exact
    !! error terms of the expansion arithmetic.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use tc_predicates, only: tc_counterclockwise, tc_incircle
    use check, only: check_condition, check_summary
    implicit none

    integer, parameter :: i16 = selected_int_kind(38)

    call check_orientation()
    call check_incircle()
    call check_summary('Triangle compat exact predicates')

contains

    subroutine check_orientation()
        !! a = (1/2 + i u, 1/2 + j u), u = 2^-53, against b = (12, 12),
        !! c = (24, 24) (Kettner et al., Comput. Geom. 40, 61, 2008). All
        !! coordinates are integers times u below 2^58 u, so the scaled
        !! determinant is exact in 128-bit integers.
        real(dp), parameter :: u = 2.0_dp**(-53)
        real(dp) :: ax, ay
        integer(i16) :: iax, iay, ib, ic, exact
        integer :: i, j, wrong

        ib = 12_i16*2_i16**53
        ic = 24_i16*2_i16**53
        wrong = 0
        do j = 0, 255
            do i = 0, 255
                ax = 0.5_dp + i*u
                ay = 0.5_dp + j*u
                iax = 2_i16**52 + i
                iay = 2_i16**52 + j
                exact = (iax - ic)*(ib - ic) - (iay - ic)*(ib - ic)
                if (sgn(tc_counterclockwise(ax, ay, 12.0_dp, 12.0_dp, &
                                            24.0_dp, 24.0_dp)) /= sign_i(exact)) &
                    wrong = wrong + 1
            end do
        end do
        print '(a,i0,a)', 'orientation: ', wrong, ' wrong signs of 65536'
        call check_condition(wrong == 0, 'orientation sign is exact near a line')
    end subroutine check_orientation

    subroutine check_incircle()
        !! d = (e, -1) against the unit circle through (1, 0), (0, 1),
        !! (-1, 0): |d|^2 = 1 + e^2, so d lies outside (negative sign) for
        !! e /= 0 and on the circle for e = 0. For e = k 2^-30 the
        !! determinant e^2 lies far below the floating-point filter.
        real(dp) :: e
        integer :: k, wrong

        wrong = 0
        do k = -64, 64
            e = k*2.0_dp**(-30)
            if (sgn(tc_incircle(1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, -1.0_dp, 0.0_dp, &
                                e, -1.0_dp)) /= merge(0, -1, k == 0)) wrong = wrong + 1
        end do
        print '(a,i0,a)', 'incircle: ', wrong, ' wrong signs of 129'
        call check_condition(wrong == 0, 'incircle sign is exact near a circle')
    end subroutine check_incircle

    integer function sgn(x)
        real(dp), intent(in) :: x
        sgn = merge(1, merge(-1, 0, x < 0.0_dp), x > 0.0_dp)
    end function sgn

    integer function sign_i(x)
        integer(i16), intent(in) :: x
        sign_i = merge(1, merge(-1, 0, x < 0), x > 0)
    end function sign_i

end program test_tc_predicates_exact
