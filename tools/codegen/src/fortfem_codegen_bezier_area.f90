module fortfem_codegen_bezier_area
    ! Signed area 1/2 int (x y' - y x') dt of a Bezier edge of degree n in its
    ! control points: sum_{i<j} c_ij (x_i y_j - y_i x_j) with exact rational
    ! c_ij = n/2 (I(i, j-1) - I(i, j) - I(j, i-1) + I(j, i)) and
    ! I(i, k) = int_0^1 B_i^n B_k^(n-1) dt = C(n,i) C(n-1,k)/(2n C(2n-1,i+k)).
    ! Unlike the power basis, whose alternating binomial coefficients reach
    ! 1e5 at degree 11, the coefficients are small and of one scale.
    use fortsym_expr, only: expr_t, operator(+), operator(-), operator(*), rat
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
    private
    public :: bezier_edge_area, bezier_edge_area_power

contains

    function bezier_edge_area(control_x, control_y) result(area)
        type(expr_t), intent(in) :: control_x(0:), control_y(0:)
        type(expr_t) :: area
        integer :: n, i, j
        n = ubound(control_x, 1)
        area = rat(0_int64, 1_int64)
        do j = 1, n
            do i = 0, j - 1
                area = area + rat(int(n, int64), 2_int64)* &
                       (overlap(n, i, j - 1) - overlap(n, i, j) - &
                        overlap(n, j, i - 1) + overlap(n, j, i))* &
                       (control_x(i)*control_y(j) - control_y(i)*control_x(j))
            end do
        end do
    end function bezier_edge_area

    function bezier_edge_area_power(control_x, control_y) result(area)
        ! the same area from the power-basis coefficients, in exact
        ! rationals, for the identity proof
        type(expr_t), intent(in) :: control_x(0:), control_y(0:)
        type(expr_t) :: area, cx(0:ubound(control_x, 1)), cy(0:ubound(control_x, 1))
        integer :: n, d, c, i
        n = ubound(control_x, 1)
        do d = 0, n
            cx(d) = rat(0_int64, 1_int64); cy(d) = rat(0_int64, 1_int64)
            do c = 0, d
                cx(d) = cx(d) + rat(binomial(n, d)*binomial(d, c)*(-1_int64)**(d - c), &
                                    1_int64)*control_x(c)
                cy(d) = cy(d) + rat(binomial(n, d)*binomial(d, c)*(-1_int64)**(d - c), &
                                    1_int64)*control_y(c)
            end do
        end do
        area = rat(0_int64, 1_int64)
        do i = 0, n
            do d = 1, n
                area = area + rat(int(d, int64), int(2*(i + d), int64))* &
                       (cx(i)*cy(d) - cy(i)*cx(d))
            end do
        end do
    end function bezier_edge_area_power

    function overlap(n, i, k) result(value)
        integer, intent(in) :: n, i, k
        type(expr_t) :: value
        if (k < 0 .or. k > n - 1) then
            value = rat(0_int64, 1_int64)
        else
            value = rat(binomial(n, i)*binomial(n - 1, k), &
                        2*n*binomial(2*n - 1, i + k))
        end if
    end function overlap

    pure integer(int64) function binomial(n, k) result(value)
        integer, intent(in) :: n, k
        integer :: factor
        value = 1
        do factor = 1, k
            value = value*(n - factor + 1)/factor
        end do
    end function binomial

end module fortfem_codegen_bezier_area
