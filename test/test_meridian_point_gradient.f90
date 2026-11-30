program test_meridian_point_gradient
    !! Physical gradients of the Lagrange space returned by
    !! meridian_point_basis at arbitrary reference points.  Along each
    !! reference direction e the chain rule gives d(phi)/de = grad phi . dx/de;
    !! both derivatives on the right and left are fourth-order central
    !! differences of the routine's own values and mapped points, so the
    !! check does not use the inverse Jacobian of the implementation.
    use check, only: check_condition, check_summary
    use fortfem_kinds, only: dp
    use fortfem_meridian_curved_mesh, only: meridian_mesh_t
    use fortfem_meridian_feec_n, only: meridian_feec_t, meridian_feec_build, &
        meridian_point_basis_t, meridian_point_basis_init, meridian_point_basis
    use meridian_test_meshes, only: make_warped_rectangle_mesh
    implicit none

    logical :: all_passed
    integer :: k, g
    real(dp) :: err

    all_passed = .true.
    do g = 1, 2
        do k = 1, 3
            call run(k, g, err)
            print '(a,i0,a,i0,a,es12.4)', "order ", k, " geometry ", g, &
                " gradient error ", err
            call record(err < 1.0e-8_dp, "Lagrange point gradient, order " &
                //char(48 + k)//", geometry "//char(48 + g))
        end do
    end do
    call check_summary("Meridian point gradient")
    if (.not. all_passed) error stop 1

contains

    subroutine record(c, d)
        logical, intent(in) :: c
        character(len=*), intent(in) :: d
        all_passed = all_passed .and. c
        call check_condition(c, d)
    end subroutine record

    subroutine run(k, g, err)
        integer, intent(in) :: k, g
        real(dp), intent(out) :: err
        type(meridian_mesh_t) :: mm
        type(meridian_feec_t) :: fs
        type(meridian_point_basis_t) :: pb
        real(dp), allocatable :: phi(:, :), grad(:, :), dphi(:)
        real(dp), parameter :: stencil(-2:2) = [1.0_dp/12, -2.0_dp/3, 0.0_dp, &
            2.0_dp/3, -1.0_dp/12]
        real(dp), parameter :: pts(2, 4) = reshape([0.2_dp, 0.3_dp, 0.6_dp, &
            0.15_dp, 0.1_dp, 0.7_dp, 1.0_dp/3, 1.0_dp/3], [2, 4])
        real(dp) :: x(2), xs(2), dx(2), h, e(2), scale
        integer :: status, tri, p, d, s

        call make_warped_rectangle_mesh(3, g, mm)
        call meridian_feec_build(mm, k, fs, status)
        call record(status == 0, "build")
        call meridian_point_basis_init(fs, pb, status)
        call record(status == 0, "point basis")
        allocate (phi(3, fs%nl0), grad(2, fs%nl0), dphi(fs%nl0))
        h = 1.0e-3_dp
        err = 0; scale = 0
        do tri = 1, fs%mm%topology%n_triangles
            do p = 1, size(pts, 2)
                call meridian_point_basis(fs, pb, 0, tri, pts(1, p), pts(2, p), &
                    x, phi, status, grad=grad)
                call record(status == 0, "evaluate")
                do d = 1, 2
                    e = 0; e(d) = 1
                    dx = 0; dphi = 0
                    do s = -2, 2
                        if (s == 0) cycle
                        call meridian_point_basis(fs, pb, 0, tri, &
                            pts(1, p) + s*h*e(1), pts(2, p) + s*h*e(2), xs, &
                            phi, status)
                        dx = dx + stencil(s)*xs/h
                        dphi = dphi + stencil(s)*phi(1, :)/h
                    end do
                    err = max(err, maxval(abs(dphi - matmul(dx, grad))))
                    scale = max(scale, maxval(abs(dphi)))
                end do
            end do
        end do
        err = err/scale
    end subroutine run

end program test_meridian_point_gradient
