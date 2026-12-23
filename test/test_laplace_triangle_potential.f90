program test_laplace_triangle_potential
    use check, only: check_condition, check_summary
    use fortfem_boundary, only: assemble_laplace_single_layer_p0_block_3d, laplace_triangle_potential
    use fortfem_kinds, only: dp
    use fortfem_triangle_duffy_quadrature, only: triangle_duffy_quadrature
    implicit none

    real(dp), parameter :: pi = acos(-1.0_dp), step = 1.0e-5_dp
    real(dp), parameter :: triangle(3, 3) = reshape([ &
        0.1_dp, 0.0_dp, 0.2_dp, 1.0_dp, 0.3_dp, 0.0_dp, &
        0.2_dp, 0.9_dp, -0.4_dp], [3, 3])
    ! Unit square in two triangles, and the same square at a distance of 1/2
    real(dp), parameter :: vertices(3, 8) = reshape([ &
        0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
        1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
        0.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 0.0_dp, 0.5_dp, &
        1.0_dp, 1.0_dp, 0.5_dp, 0.0_dp, 1.0_dp, 0.5_dp], [3, 8])
    real(dp), parameter :: far(3, 8) = &
        reshape([vertices(:, :4), vertices(:, 5:) + spread([0.0_dp, 0.0_dp, &
        9.5_dp], 2, 4)], [3, 8])
    integer, parameter :: square(3, 2) = reshape([1, 2, 3, 1, 3, 4], [3, 2])
    real(dp), allocatable :: eta(:), matrix(:, :), weights(:), xi(:)
    real(dp) :: area(3), below, direction(3), exact, gradient(3), numerical
    real(dp) :: point(3), potential, slope(3), above
    integer :: axis, i, status

    ! Twice the area of the triangle times the quadrature sum
    point = [0.4_dp, 0.5_dp, 0.9_dp]
    call triangle_duffy_quadrature(40, xi, eta, weights, status)
    direction = triangle(:, 2) - triangle(:, 1)
    slope = triangle(:, 3) - triangle(:, 1)
    area = [direction(2)*slope(3) - direction(3)*slope(2), &
        direction(3)*slope(1) - direction(1)*slope(3), &
        direction(1)*slope(2) - direction(2)*slope(1)]
    numerical = 0.0_dp
    do i = 1, size(weights)
        numerical = numerical + weights(i)*norm2(area)/(4.0_dp*pi*norm2( &
            point - triangle(:, 1) - xi(i)*direction - eta(i)*slope))
    end do
    call laplace_triangle_potential(point, triangle, potential, gradient)
    call check_condition(abs(potential/numerical - 1.0_dp) < 1.0e-12_dp, &
        "Triangle potential equals its quadrature")
    do axis = 1, 3
        direction = 0.0_dp
        direction(axis) = step
        call laplace_triangle_potential(point + direction, triangle, above)
        call laplace_triangle_potential(point - direction, triangle, below)
        slope(axis) = (above - below)/(2.0_dp*step)
    end do
    call check_condition(norm2(slope - gradient) < 1.0e-9_dp*norm2(gradient), &
        "Triangle field equals the difference quotient of its potential")
    call laplace_triangle_potential([0.5_dp, 0.5_dp, 0.0_dp], &
        vertices(:, square(:, 1)), above)
    call laplace_triangle_potential([0.5_dp, 0.5_dp, 0.0_dp], &
        vertices(:, square(:, 2)), below)
    call check_condition(abs((above + below)*pi/log(1.0_dp + sqrt(2.0_dp)) &
        - 1.0_dp) < 1.0e-13_dp, "Potential in the centre of a square")

    ! Integral of 1/r over all pairs of points in the unit square
    exact = (4.0_dp*log(1.0_dp + sqrt(2.0_dp)) &
        + 4.0_dp*(1.0_dp - sqrt(2.0_dp))/3.0_dp)/(4.0_dp*pi)
    call assemble_laplace_single_layer_p0_block_3d( &
        vertices, square, square, 2, matrix, status)
    call check_condition(status == 0 .and. &
        abs(sum(matrix)/exact - 1.0_dp) < 1.0e-3_dp, &
        "Self-energy of a square from triangles with a common edge")
    call assemble_laplace_single_layer_p0_block_3d( &
        vertices, square, square + 4, 2, matrix, status)
    call check_condition(status == 0 .and. &
        abs(sum(matrix)/parallel_squares(0.5_dp) - 1.0_dp) < 1.0e-4_dp, &
        "Energy between two parallel squares")
    ! Far pairs use the product rule: squares at a distance of 10
    call assemble_laplace_single_layer_p0_block_3d( &
        far, square, square + 4, 2, matrix, status)
    call check_condition(status == 0 .and. &
        abs(sum(matrix)/parallel_squares(10.0_dp) - 1.0_dp) < 1.0e-5_dp, &
        "Energy between two distant squares")
    call check_summary("Laplace triangle potential")
contains

    !! Integral of 1/(4 pi r) between two unit squares at the distance d,
    !! 4 int (1 - x)(1 - y)/sqrt(x^2 + y^2 + d^2) over the unit square.
    function parallel_squares(d) result(value)
        real(dp), intent(in) :: d
        real(dp) :: value

        integer, parameter :: n = 400
        integer :: k, l

        value = 0.0_dp
        do k = 1, n
            do l = 1, n
                value = value + 4.0_dp/n**2*(1.0_dp - (k - 0.5_dp)/n)* &
                    (1.0_dp - (l - 0.5_dp)/n)/(4.0_dp*pi*sqrt( &
                    ((k - 0.5_dp)/n)**2 + ((l - 0.5_dp)/n)**2 + d**2))
            end do
        end do
    end function parallel_squares
end program test_laplace_triangle_potential
