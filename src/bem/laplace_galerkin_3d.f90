module fortfem_laplace_galerkin_3d
    use fortfem_kinds, only: dp
    use fortfem_triangle_duffy_quadrature, only: triangle_duffy_quadrature
    use fortnum_linalg, only: dense_solve
    implicit none

    private

    public :: assemble_laplace_single_layer_p0_3d
    public :: assemble_laplace_single_layer_p0_block_3d
    public :: laplace_single_layer_p0_vertex_gradient_3d
    public :: laplace_triangle_potential
    public :: assemble_laplace_single_layer_p0_adaptive_3d
    public :: assemble_laplace_calderon_p1_p0_3d
    public :: solve_laplace_dirichlet_p0_3d

    type :: panel_t
        real(dp) :: vertices(3, 3), center(3), radius
        real(dp), allocatable :: points(:, :), weights(:)
        real(dp), allocatable :: near_points(:, :), near_weights(:)
    end type panel_t

contains

    subroutine assemble_laplace_single_layer_p0_adaptive_3d( &
            vertices, triangles, tolerance, max_depth, matrix, status)
        real(dp), intent(in) :: vertices(:, :), tolerance
        integer, intent(in) :: triangles(:, :), max_depth
        real(dp), allocatable, intent(out) :: matrix(:, :)
        integer, intent(out) :: status

        real(dp) :: first_vertices(3, 3), second_vertices(3, 3)
        integer :: first, second

        status = 1
        if (tolerance <= 0.0_dp .or. max_depth < 1) return
        call assemble_laplace_single_layer_p0_3d( &
            vertices, triangles, 6, matrix, status)
        if (status /= 0) return
        do first = 1, size(triangles, 2)
            first_vertices = vertices(:, triangles(:, first))
            do second = 1, first - 1
                second_vertices = vertices(:, triangles(:, second))
                matrix(first, second) = adaptive_panel_pair( &
                    first_vertices, second_vertices, tolerance, 0, max_depth)
                matrix(second, first) = matrix(first, second)
            end do
        end do
        status = 0
    end subroutine assemble_laplace_single_layer_p0_adaptive_3d

    recursive function adaptive_panel_pair( &
            first_vertices, second_vertices, tolerance, depth, max_depth) &
            result(value)
        real(dp), intent(in) :: first_vertices(3, 3), second_vertices(3, 3)
        real(dp), intent(in) :: tolerance
        integer, intent(in) :: depth, max_depth
        real(dp) :: value

        real(dp) :: first_children(3, 3, 4), refined
        real(dp) :: second_children(3, 3, 4)
        integer :: first, second

        value = centroid_panel_pair(first_vertices, second_vertices)
        call subdivide_triangle(first_vertices, first_children)
        call subdivide_triangle(second_vertices, second_children)
        refined = 0.0_dp
        do first = 1, 4
            do second = 1, 4
                refined = refined + centroid_panel_pair( &
                    first_children(:, :, first), &
                    second_children(:, :, second))
            end do
        end do
        if (depth >= max_depth .or. &
            abs(refined - value) <= tolerance*max( &
            tiny(1.0_dp), abs(refined))) then
            value = refined
            return
        end if
        value = 0.0_dp
        do first = 1, 4
            do second = 1, 4
                value = value + adaptive_panel_pair( &
                    first_children(:, :, first), &
                    second_children(:, :, second), tolerance, depth + 1, &
                    max_depth)
            end do
        end do
    end function adaptive_panel_pair

    pure function centroid_panel_pair(first_vertices, second_vertices) &
            result(value)
        real(dp), intent(in) :: first_vertices(3, 3), second_vertices(3, 3)
        real(dp) :: value

        real(dp) :: distance

        distance = norm2( &
            sum(first_vertices, dim=2)/3.0_dp - &
            sum(second_vertices, dim=2)/3.0_dp)
        value = triangle_area(first_vertices)*triangle_area(second_vertices)/ &
            (4.0_dp*acos(-1.0_dp)*distance)
    end function centroid_panel_pair

    pure subroutine subdivide_triangle(vertices, children)
        real(dp), intent(in) :: vertices(3, 3)
        real(dp), intent(out) :: children(3, 3, 4)

        real(dp) :: midpoint_12(3), midpoint_23(3), midpoint_31(3)

        midpoint_12 = 0.5_dp*(vertices(:, 1) + vertices(:, 2))
        midpoint_23 = 0.5_dp*(vertices(:, 2) + vertices(:, 3))
        midpoint_31 = 0.5_dp*(vertices(:, 3) + vertices(:, 1))
        children(:, :, 1) = reshape( &
            [vertices(:, 1), midpoint_12, midpoint_31], [3, 3])
        children(:, :, 2) = reshape( &
            [midpoint_12, vertices(:, 2), midpoint_23], [3, 3])
        children(:, :, 3) = reshape( &
            [midpoint_31, midpoint_23, vertices(:, 3)], [3, 3])
        children(:, :, 4) = reshape( &
            [midpoint_12, midpoint_23, midpoint_31], [3, 3])
    end subroutine subdivide_triangle

    subroutine assemble_laplace_calderon_p1_p0_3d( &
            vertices, triangles, quadrature_degree, single_layer, &
            double_layer, adjoint_double_layer, hypersingular, status)
        real(dp), intent(in) :: vertices(:, :)
        integer, intent(in) :: triangles(:, :), quadrature_degree
        real(dp), allocatable, intent(out) :: single_layer(:, :)
        real(dp), allocatable, intent(out) :: double_layer(:, :)
        real(dp), allocatable, intent(out) :: adjoint_double_layer(:, :)
        real(dp), allocatable, intent(out) :: hypersingular(:, :)
        integer, intent(out) :: status

        real(dp), allocatable :: eta(:), weights(:), xi(:)
        real(dp) :: barycentric(3), displacement(3)
        real(dp) :: first_gradients(3, 3), first_jacobian
        real(dp) :: first_point_value(3), first_vertices(3, 3)
        real(dp) :: normal(3), radius, second_gradients(3, 3)
        real(dp) :: second_jacobian, second_vertices(3, 3)
        integer :: first, first_local, first_point, quadrature_status
        integer :: second, second_local, second_point

        status = 1
        call assemble_laplace_single_layer_p0_3d( &
            vertices, triangles, quadrature_degree, single_layer, status)
        if (status /= 0) return
        call triangle_duffy_quadrature( &
            quadrature_degree, xi, eta, weights, quadrature_status)
        if (quadrature_status /= 0) return
        allocate(double_layer(size(triangles, 2), size(vertices, 2)))
        allocate(adjoint_double_layer(size(vertices, 2), size(triangles, 2)))
        allocate(hypersingular(size(vertices, 2), size(vertices, 2)))
        double_layer = 0.0_dp
        hypersingular = 0.0_dp

        do second = 1, size(triangles, 2)
            second_vertices = vertices(:, triangles(:, second))
            call triangle_geometry( &
                second_vertices, second_jacobian, normal, second_gradients)
            if (second_jacobian <= 0.0_dp) return
            do first = 1, size(triangles, 2)
                first_vertices = vertices(:, triangles(:, first))
                call triangle_geometry( &
                    first_vertices, first_jacobian, normal, first_gradients)
                if (first_jacobian <= 0.0_dp) return
                do first_local = 1, 3
                    do second_local = 1, 3
                        hypersingular( &
                            triangles(first_local, first), &
                            triangles(second_local, second)) = &
                            hypersingular( &
                            triangles(first_local, first), &
                            triangles(second_local, second)) + &
                            dot_product( &
                            first_gradients(:, first_local), &
                            second_gradients(:, second_local))* &
                            single_layer(first, second)
                    end do
                end do
                if (first == second) cycle
                call triangle_geometry( &
                    second_vertices, second_jacobian, normal, &
                    second_gradients)
                do first_point = 1, size(weights)
                    first_point_value = triangle_point( &
                        first_vertices, xi(first_point), eta(first_point))
                    do second_point = 1, size(weights)
                        displacement = first_point_value - triangle_point( &
                            second_vertices, xi(second_point), &
                            eta(second_point))
                        radius = norm2(displacement)
                        barycentric = [ &
                            1.0_dp - xi(second_point) - eta(second_point), &
                            xi(second_point), eta(second_point)]
                        do second_local = 1, 3
                            double_layer( &
                                first, triangles(second_local, second)) = &
                                double_layer( &
                                first, triangles(second_local, second)) + &
                                first_jacobian*second_jacobian* &
                                weights(first_point)*weights(second_point)* &
                                barycentric(second_local)* &
                                dot_product(displacement, normal)/ &
                                (4.0_dp*acos(-1.0_dp)*radius**3)
                        end do
                    end do
                end do
            end do
        end do
        adjoint_double_layer = transpose(double_layer)
        status = 0
    end subroutine assemble_laplace_calderon_p1_p0_3d

    subroutine solve_laplace_dirichlet_p0_3d( &
            vertices, triangles, boundary_value, quadrature_degree, density, &
            capacity, status)
        real(dp), intent(in) :: vertices(:, :)
        integer, intent(in) :: triangles(:, :)
        real(dp), intent(in) :: boundary_value
        integer, intent(in) :: quadrature_degree
        real(dp), allocatable, intent(out) :: density(:)
        real(dp), intent(out) :: capacity
        integer, intent(out) :: status

        real(dp), allocatable :: matrix(:, :), right_hand_side(:)
        real(dp) :: area
        integer :: element, info

        capacity = 0.0_dp
        status = 1
        call assemble_laplace_single_layer_p0_3d( &
            vertices, triangles, quadrature_degree, matrix, status)
        if (status /= 0) return
        allocate( &
            density(size(triangles, 2)), &
            right_hand_side(size(triangles, 2)))
        do element = 1, size(triangles, 2)
            area = triangle_area( &
                vertices(:, triangles(:, element)))
            right_hand_side(element) = boundary_value*area
        end do
        call dense_solve(matrix, right_hand_side, density, info)
        if (info /= 0) then
            status = 2
            return
        end if
        do element = 1, size(triangles, 2)
            capacity = capacity + density(element)*triangle_area( &
                vertices(:, triangles(:, element)))
        end do
        status = 0
    end subroutine solve_laplace_dirichlet_p0_3d

    subroutine assemble_laplace_single_layer_p0_3d( &
            vertices, triangles, quadrature_degree, matrix, status)
        real(dp), intent(in) :: vertices(:, :)
        integer, intent(in) :: triangles(:, :)
        integer, intent(in) :: quadrature_degree
        real(dp), allocatable, intent(out) :: matrix(:, :)
        integer, intent(out) :: status

        real(dp), allocatable :: eta(:), weights(:), xi(:)
        real(dp) :: first_jacobian, point(3), second_jacobian
        real(dp) :: first_vertices(3, 3), second_vertices(3, 3)
        integer :: first, first_point, quadrature_status, second
        integer :: second_point

        status = 1
        if (.not. valid_surface(vertices, triangles)) return
        if (quadrature_degree < 1) return
        call triangle_duffy_quadrature( &
            quadrature_degree, xi, eta, weights, quadrature_status)
        if (quadrature_status /= 0) return
        allocate(matrix(size(triangles, 2), size(triangles, 2)))
        matrix = 0.0_dp
        do first = 1, size(triangles, 2)
            first_vertices = vertices(:, triangles(:, first))
            first_jacobian = 2.0_dp*triangle_area(first_vertices)
            if (first_jacobian <= 0.0_dp) return
            do second = 1, first
                second_vertices = vertices(:, triangles(:, second))
                second_jacobian = 2.0_dp*triangle_area(second_vertices)
                if (second_jacobian <= 0.0_dp) return
                if (first == second) then
                    do first_point = 1, size(weights)
                        point = triangle_point( &
                            first_vertices, xi(first_point), eta(first_point))
                        matrix(first, second) = matrix(first, second) + &
                            first_jacobian*weights(first_point)* &
                            singular_triangle_potential( &
                            point, second_vertices)/(4.0_dp*acos(-1.0_dp))
                    end do
                else
                    do first_point = 1, size(weights)
                        point = triangle_point( &
                            first_vertices, xi(first_point), eta(first_point))
                        do second_point = 1, size(weights)
                            matrix(first, second) = matrix(first, second) + &
                                first_jacobian*second_jacobian* &
                                weights(first_point)*weights(second_point)/ &
                                (4.0_dp*acos(-1.0_dp)*norm2( &
                                point - triangle_point( &
                                second_vertices, xi(second_point), &
                                eta(second_point))))
                        end do
                    end do
                end if
                matrix(second, first) = matrix(first, second)
            end do
        end do
        status = 0
    end subroutine assemble_laplace_single_layer_p0_3d

    subroutine assemble_laplace_single_layer_p0_block_3d( &
            vertices, rows, columns, quadrature_degree, matrix, status)
        !! Integrals of 1/(4 pi r) between the triangles rows and columns, which
        !! may contain the same triangles. For pairs that touch or are close the
        !! inner integral is exact, unlike in assemble_laplace_single_layer_p0_3d.
        real(dp), intent(in) :: vertices(:, :)
        integer, intent(in) :: rows(:, :), columns(:, :)
        integer, intent(in) :: quadrature_degree
        real(dp), allocatable, intent(out) :: matrix(:, :)
        integer, intent(out) :: status

        type(panel_t), allocatable :: row_panels(:), column_panels(:)
        integer :: row, column

        call build_panels(vertices, rows, quadrature_degree, row_panels, status)
        if (status /= 0) return
        call build_panels( &
            vertices, columns, quadrature_degree, column_panels, status)
        if (status /= 0) return
        allocate(matrix(size(row_panels), size(column_panels)))
        !$omp parallel do schedule(static) private(row)
        do column = 1, size(column_panels)
            do row = 1, size(row_panels)
                matrix(row, column) = &
                    panel_pair(row_panels(row), column_panels(column))
            end do
        end do
    end subroutine assemble_laplace_single_layer_p0_block_3d

    subroutine laplace_single_layer_p0_vertex_gradient_3d( &
            vertices, rows, columns, quadrature_degree, factors, gradient, status)
        !! Gradient of sum(factors*matrix) with respect to the vertices, matrix
        !! that of assemble_laplace_single_layer_p0_block_3d.
        real(dp), intent(in) :: vertices(:, :)
        integer, intent(in) :: rows(:, :), columns(:, :)
        integer, intent(in) :: quadrature_degree
        real(dp), intent(in) :: factors(:, :)
        real(dp), allocatable, intent(out) :: gradient(:, :)
        integer, intent(out) :: status

        type(panel_t), allocatable :: row_panels(:), column_panels(:)
        real(dp) :: first(3, 3), second(3, 3)
        integer :: column, corner, row

        call build_panels(vertices, rows, quadrature_degree, row_panels, status)
        if (status /= 0) return
        call build_panels( &
            vertices, columns, quadrature_degree, column_panels, status)
        if (status /= 0) return
        status = 1
        if (any(shape(factors) /= [size(rows, 2), size(columns, 2)])) return
        allocate(gradient(3, size(vertices, 2)), source=0.0_dp)
        !$omp parallel do schedule(static) private(row, corner, first, second) &
        !$omp reduction(+: gradient)
        do column = 1, size(column_panels)
            do row = 1, size(row_panels)
                call panel_pair_gradient(row_panels(row), &
                    column_panels(column), first, second)
                do corner = 1, 3
                    gradient(:, rows(corner, row)) = &
                        gradient(:, rows(corner, row)) + &
                        factors(row, column)*first(:, corner)
                    gradient(:, columns(corner, column)) = &
                        gradient(:, columns(corner, column)) + &
                        factors(row, column)*second(:, corner)
                end do
            end do
        end do
        status = 0
    end subroutine laplace_single_layer_p0_vertex_gradient_3d

    subroutine build_panels( &
            vertices, triangles, quadrature_degree, panels, status)
        real(dp), intent(in) :: vertices(:, :)
        integer, intent(in) :: triangles(:, :), quadrature_degree
        type(panel_t), allocatable, intent(out) :: panels(:)
        integer, intent(out) :: status

        integer, parameter :: near_degree = 6
        real(dp), allocatable :: eta(:), weights(:), xi(:)
        real(dp), allocatable :: near_eta(:), near_weights(:), near_xi(:)
        real(dp) :: jacobian
        integer :: panel, point

        status = 1
        if (.not. valid_surface(vertices, triangles)) return
        if (quadrature_degree < 1) return
        call triangle_duffy_quadrature(quadrature_degree, xi, eta, weights, status)
        if (status /= 0) return
        call triangle_duffy_quadrature(max(quadrature_degree, near_degree), &
            near_xi, near_eta, near_weights, status)
        if (status /= 0) return
        status = 1
        allocate(panels(size(triangles, 2)))
        do panel = 1, size(panels)
            associate (current => panels(panel))
                current%vertices = vertices(:, triangles(:, panel))
                jacobian = 2.0_dp*triangle_area(current%vertices)
                if (jacobian <= 0.0_dp) return
                current%center = sum(current%vertices, 2)/3.0_dp
                current%radius = 0.0_dp
                do point = 1, 3
                    current%radius = max(current%radius, &
                        norm2(current%vertices(:, point) - current%center))
                end do
                current%weights = jacobian*weights
                current%near_weights = jacobian*near_weights
                allocate(current%points(3, size(weights)))
                do point = 1, size(weights)
                    current%points(:, point) = triangle_point( &
                        current%vertices, xi(point), eta(point))
                end do
                allocate(current%near_points(3, size(near_weights)))
                do point = 1, size(near_weights)
                    current%near_points(:, point) = triangle_point( &
                        current%vertices, near_xi(point), near_eta(point))
                end do
            end associate
        end do
        status = 0
    end subroutine build_panels

    pure logical function near(first, second)
        type(panel_t), intent(in) :: first, second

        near = norm2(first%center - second%center) < &
            3.0_dp*(first%radius + second%radius)
    end function near

    pure function panel_pair(first, second) result(value)
        type(panel_t), intent(in) :: first, second
        real(dp) :: value

        real(dp) :: potential, row
        integer :: i, j

        value = 0.0_dp
        if (near(first, second)) then
            ! The kernel varies too fast for a product rule here. The inner
            ! integral is exact, and the mean of both orders is symmetric.
            do i = 1, size(first%near_weights)
                call laplace_triangle_potential( &
                    first%near_points(:, i), second%vertices, potential)
                value = value + 0.5_dp*first%near_weights(i)*potential
            end do
            do i = 1, size(second%near_weights)
                call laplace_triangle_potential( &
                    second%near_points(:, i), first%vertices, potential)
                value = value + 0.5_dp*second%near_weights(i)*potential
            end do
        else
            do i = 1, size(first%weights)
                row = 0.0_dp
                do j = 1, size(second%weights)
                    row = row + second%weights(j)/sqrt( &
                        (first%points(1, i) - second%points(1, j))**2 + &
                        (first%points(2, i) - second%points(2, j))**2 + &
                        (first%points(3, i) - second%points(3, j))**2)
                end do
                value = value + first%weights(i)*row
            end do
            value = value/(4.0_dp*acos(-1.0_dp))
        end if
    end function panel_pair

    pure subroutine panel_pair_gradient(first, second, at_first, at_second)
        !! Derivatives of panel_pair in the vertices of both triangles. A
        !! quadrature point moves with its barycentric mean of the vertices.
        type(panel_t), intent(in) :: first, second
        real(dp), intent(out) :: at_first(3, 3), at_second(3, 3)

        real(dp) :: distance(3), pull(3), value
        integer :: i, j

        at_first = 0.0_dp
        at_second = 0.0_dp
        if (near(first, second)) then
            call add_near(first, second, at_first, at_second)
            call add_near(second, first, at_second, at_first)
        else
            value = 0.0_dp
            do i = 1, size(first%weights)
                do j = 1, size(second%weights)
                    distance = first%points(:, i) - second%points(:, j)
                    pull = distance*first%weights(i)*second%weights(j)/ &
                        (4.0_dp*acos(-1.0_dp)*norm2(distance)**3)
                    value = value + dot_product(pull, distance)
                    call spread_pull(first%vertices, first%points(:, i), &
                        -pull, at_first)
                    call spread_pull(second%vertices, second%points(:, j), &
                        pull, at_second)
                end do
            end do
            at_first = at_first + value*barycentric_slopes(first%vertices)
            at_second = at_second + value*barycentric_slopes(second%vertices)
        end if
    end subroutine panel_pair_gradient

    pure subroutine add_near(from, over, at_from, at_over)
        !! Half the integral over from of the exact potential of over
        type(panel_t), intent(in) :: from, over
        real(dp), intent(inout) :: at_from(3, 3), at_over(3, 3)

        real(dp) :: field(3), potential, slope(3, 3), value, weight
        integer :: i

        value = 0.0_dp
        do i = 1, size(from%near_weights)
            weight = 0.5_dp*from%near_weights(i)
            call laplace_triangle_potential(from%near_points(:, i), &
                over%vertices, potential, field, slope)
            value = value + weight*potential
            call spread_pull(from%vertices, from%near_points(:, i), &
                weight*field, at_from)
            at_over = at_over + weight*slope
        end do
        at_from = at_from + value*barycentric_slopes(from%vertices)
    end subroutine add_near

    pure subroutine spread_pull(vertices, point, pull, gradient)
        !! Adds a derivative in a point of the triangle to those in its vertices.
        real(dp), intent(in) :: vertices(3, 3), point(3), pull(3)
        real(dp), intent(inout) :: gradient(3, 3)

        real(dp) :: slopes(3, 3), share
        integer :: corner

        slopes = barycentric_slopes(vertices)
        do corner = 1, 3
            share = 1.0_dp/3.0_dp + dot_product(slopes(:, corner), &
                point - sum(vertices, 2)/3.0_dp)
            gradient(:, corner) = gradient(:, corner) + share*pull
        end do
    end subroutine spread_pull

    pure function barycentric_slopes(vertices) result(slopes)
        !! Gradients of the three barycentric coordinates in the plane, equal to
        !! the derivatives of the logarithm of the area in the vertices
        real(dp), intent(in) :: vertices(3, 3)
        real(dp) :: slopes(3, 3)

        real(dp) :: normal(3)
        integer :: corner

        normal = cross_product(vertices(:, 2) - vertices(:, 1), &
            vertices(:, 3) - vertices(:, 1))
        normal = normal/dot_product(normal, normal)
        do corner = 1, 3
            slopes(:, corner) = cross_product(normal, &
                vertices(:, modulo(corner + 1, 3) + 1) - &
                vertices(:, modulo(corner, 3) + 1))
        end do
    end function barycentric_slopes

    pure subroutine laplace_triangle_potential( &
            point, vertices, potential, gradient, vertex_gradient)
        !! Integral of 1/(4 pi |point - y|) over a flat triangle and its gradient
        !! with respect to point, both in closed form. On the triangle the normal
        !! part of the gradient is the mean of both sides, on its edges the
        !! gradient is infinite. vertex_gradient: derivatives in the vertices, for
        !! a displacement d linear on the triangle the integral of d.nu/r along
        !! the edges and of d.n dn(1/r) over the triangle.
        real(dp), intent(in) :: point(3), vertices(3, 3)
        real(dp), intent(out) :: potential
        real(dp), intent(out), optional :: gradient(3), vertex_gradient(3, 3)

        real(dp) :: angle, distance, end_length, first(3), height, length
        real(dp) :: logarithm, normal(3), outward(3), rows(3), second(3)
        real(dp) :: ending, flux, slopes(3, 3), solid_angle, start_length, tangent(3)
        integer :: edge, next

        normal = cross_product(vertices(:, 2) - vertices(:, 1), &
            vertices(:, 3) - vertices(:, 1))
        normal = normal/norm2(normal)
        height = dot_product(point - vertices(:, 1), normal)
        potential = 0.0_dp
        rows = 0.0_dp
        solid_angle = 0.0_dp
        if (present(vertex_gradient)) vertex_gradient = 0.0_dp
        do edge = 1, 3
            next = modulo(edge, 3) + 1
            first = vertices(:, edge) - point
            second = vertices(:, next) - point
            length = norm2(second - first)
            tangent = (second - first)/length
            outward = cross_product(tangent, normal)
            distance = dot_product(first, outward)
            start_length = norm2(first)
            end_length = norm2(second)
            ! On the edge itself its distance removes the infinite logarithm.
            logarithm = log((start_length + end_length + length)/ &
                max(start_length + end_length - length, &
                epsilon(1.0_dp)*length))
            angle = atan2(distance*dot_product(second, tangent), &
                distance**2 + height**2 + abs(height)*end_length) - &
                atan2(distance*dot_product(first, tangent), &
                distance**2 + height**2 + abs(height)*start_length)
            potential = potential + distance*logarithm - abs(height)*angle
            rows = rows + outward*logarithm
            solid_angle = solid_angle + angle
            if (.not. present(vertex_gradient)) cycle
            ! Integrals of (1 - s)/r and s/r along the edge, s from 0 to 1
            ending = (end_length - start_length - &
                dot_product(first, tangent)*logarithm)/length
            vertex_gradient(:, edge) = vertex_gradient(:, edge) + &
                (logarithm - ending)*outward
            vertex_gradient(:, next) = vertex_gradient(:, next) + ending*outward
        end do
        potential = potential/(4.0_dp*acos(-1.0_dp))
        if (height == 0.0_dp) solid_angle = 0.0_dp
        if (present(vertex_gradient)) then
            slopes = barycentric_slopes(vertices)
            do edge = 1, 3
                flux = (1.0_dp/3.0_dp + dot_product(slopes(:, edge), &
                    point - sum(vertices, 2)/3.0_dp))* &
                    sign(solid_angle, height) - &
                    height*dot_product(slopes(:, edge), rows)
                vertex_gradient(:, edge) = (vertex_gradient(:, edge) + &
                    flux*normal)/(4.0_dp*acos(-1.0_dp))
            end do
        end if
        if (.not. present(gradient)) return
        gradient = -(rows + sign(solid_angle, height)*normal)/ &
            (4.0_dp*acos(-1.0_dp))
    end subroutine laplace_triangle_potential

    pure function singular_triangle_potential(point, vertices) result(value)
        real(dp), intent(in) :: point(3), vertices(3, 3)
        real(dp) :: value

        real(dp) :: first(3), height, length, numerator, second(3)
        real(dp) :: denominator
        integer :: edge, next

        value = 0.0_dp
        do edge = 1, 3
            next = modulo(edge, 3) + 1
            first = vertices(:, edge) - point
            second = vertices(:, next) - point
            length = norm2(second - first)
            height = norm2(cross_product(first, second))/length
            if (height <= tiny(1.0_dp)) cycle
            numerator = norm2(first) + norm2(second) + length
            denominator = norm2(first) + norm2(second) - length
            value = value + height*log(numerator/denominator)
        end do
    end function singular_triangle_potential

    pure function triangle_point(vertices, xi, eta) result(point)
        real(dp), intent(in) :: vertices(3, 3), xi, eta
        real(dp) :: point(3)

        point = vertices(:, 1) + xi*(vertices(:, 2) - vertices(:, 1)) + &
            eta*(vertices(:, 3) - vertices(:, 1))
    end function triangle_point

    pure function triangle_area(vertices) result(area)
        real(dp), intent(in) :: vertices(3, 3)
        real(dp) :: area

        area = 0.5_dp*norm2(cross_product( &
            vertices(:, 2) - vertices(:, 1), &
            vertices(:, 3) - vertices(:, 1)))
    end function triangle_area

    pure subroutine triangle_geometry( &
            vertices, jacobian, normal, gradients)
        real(dp), intent(in) :: vertices(3, 3)
        real(dp), intent(out) :: jacobian, normal(3), gradients(3, 3)

        normal = cross_product( &
            vertices(:, 2) - vertices(:, 1), &
            vertices(:, 3) - vertices(:, 1))
        jacobian = norm2(normal)
        if (jacobian <= 0.0_dp) then
            gradients = 0.0_dp
            return
        end if
        normal = normal/jacobian
        gradients(:, 1) = &
            cross_product(normal, vertices(:, 3) - vertices(:, 2))/jacobian
        gradients(:, 2) = &
            cross_product(normal, vertices(:, 1) - vertices(:, 3))/jacobian
        gradients(:, 3) = &
            cross_product(normal, vertices(:, 2) - vertices(:, 1))/jacobian
    end subroutine triangle_geometry

    pure function valid_surface(vertices, triangles) result(valid)
        real(dp), intent(in) :: vertices(:, :)
        integer, intent(in) :: triangles(:, :)
        logical :: valid

        valid = size(vertices, 1) == 3 .and. size(vertices, 2) >= 3 .and. &
            size(triangles, 1) == 3 .and. size(triangles, 2) >= 1
        if (.not. valid) return
        valid = all(triangles >= 1) .and. &
            all(triangles <= size(vertices, 2))
    end function valid_surface

    pure function cross_product(first, second) result(product)
        real(dp), intent(in) :: first(3), second(3)
        real(dp) :: product(3)

        product = [ &
            first(2)*second(3) - first(3)*second(2), &
            first(3)*second(1) - first(1)*second(3), &
            first(1)*second(2) - first(2)*second(1)]
    end function cross_product

end module fortfem_laplace_galerkin_3d
