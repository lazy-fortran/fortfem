program test_toroidal_nystrom_matrix_free
    ! Matrix-free toroidal Nystrom solve (GMRES on 1/2 - K) against the dense
    ! one and against the exact exterior field u = sum_m 1/|x - y_m|, y_m
    ! inside the surface. The matrix-free form keeps the quadrature, so the
    ! two agree to the GMRES tolerance, also where the patch of the target
    ! is wider than the grid (r0 = nt/2) and where it spans field periods.
    use fortfem_kinds, only: dp
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_exterior_neumann, toroidal_nystrom_solve, TNYS_OK
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp) :: d1, d2, d3, e(3), order
    ! dense and matrix-free agree: shaped torus with the patch radius at
    ! half the poloidal grid, and a rotating ellipse of three periods
    call compare(1, 24, 48, 0, 12.0_dp, 12, d1)
    call compare(1, 32, 64, 0, 10.0_dp, 10, d2)
    call compare(3, 48, 36, 1, 10.0_dp, 10, d3)
    write (*, '(a,3es10.2)') 'matrix-free minus dense, relative: ', d1, d2, d3
    if (max(d1, d2, d3) > 1.0e-9_dp) error stop 'matrix-free differs from dense'
    ! convergence in the grid of the matrix-free solve with the rule
    ! r0 = 12, order 12, admissible from nt = 24 on
    call converge(24, 48, e(1))
    call converge(32, 64, e(2))
    call converge(48, 96, e(3))
    order = log(e(1)/e(3))/log(2.0_dp)
    write (*, '(a,3es10.2,a,f5.2)') 'matrix-free u error ', e, '  order ', order
    ! measured 2.8e-4, 8.0e-5, 7.0e-6: order 5.4
    if (order < 4 .or. e(2) > e(1) .or. e(3) > e(2)) error stop 'convergence'
    write (*, '(a)') 'toroidal Nystrom matrix-free PASS'
contains
    subroutine compare(nfp, nt, np, shape, r0, q, diff)
        ! largest |u_mf - u_dense| over largest |u|, for the exterior
        ! Neumann solve and for (1/2 - K)^-1 applied to the data
        integer, intent(in) :: nfp, nt, np, shape, q
        real(dp), intent(in) :: r0
        real(dp), intent(out) :: diff
        type(toroidal_nystrom_t) :: dense, mf
        real(dp), allocatable :: x(:, :), g(:), ud(:), um(:), sd(:), sm(:), ue(:)
        integer :: st
        call surface(nfp, nt, np, shape, x)
        call toroidal_nystrom_build(dense, x, nt, np, nfp, st, r0=r0, nradial=24, &
                                    nangle=48, order=q)
        if (st /= TNYS_OK) error stop 'dense build'
        call toroidal_nystrom_build(mf, x, nt, np, nfp, st, r0=r0, nradial=24, &
                                    nangle=48, order=q, matrix_free=.true.)
        if (st /= TNYS_OK) error stop 'matrix-free build'
        if (allocated(mf%single) .or. allocated(mf%double)) error stop 'dense storage'
        call exact(dense, nfp, shape, g, ue)
        allocate (ud(nt*np), um(nt*np), sd(nt*np), sm(nt*np))
        call toroidal_nystrom_exterior_neumann(dense, g, ud, st)
        if (st /= TNYS_OK) error stop 'dense solve'
        call toroidal_nystrom_exterior_neumann(mf, g, um, st, tol=1.0e-13_dp)
        if (st /= TNYS_OK) error stop 'matrix-free solve'
        call toroidal_nystrom_solve(dense, g, sd, st)
        if (st /= TNYS_OK) error stop 'dense second kind'
        call toroidal_nystrom_solve(mf, g, sm, st, tol=1.0e-13_dp)
        if (st /= TNYS_OK) error stop 'matrix-free second kind'
        diff = max(maxval(abs(um - ud))/maxval(abs(ud)), &
                   maxval(abs(sm - sd))/maxval(abs(sd)))
    end subroutine

    subroutine converge(nt, np, err)
        integer, intent(in) :: nt, np
        real(dp), intent(out) :: err
        type(toroidal_nystrom_t) :: op
        real(dp), allocatable :: x(:, :), g(:), u(:), ue(:)
        integer :: st
        call surface(1, nt, np, 0, x)
        call toroidal_nystrom_build(op, x, nt, np, 1, st, r0=12.0_dp, nradial=24, &
                                    nangle=48, order=12, matrix_free=.true.)
        if (st /= TNYS_OK) error stop 'build'
        call exact(op, 1, 0, g, ue)
        allocate (u(nt*np))
        call toroidal_nystrom_exterior_neumann(op, g, u, st)
        if (st /= TNYS_OK) error stop 'solve'
        err = maxval(abs(u - ue))/maxval(abs(ue))
    end subroutine

    subroutine surface(nfp, nt, np, shape, x)
        integer, intent(in) :: nfp, nt, np, shape
        real(dp), allocatable, intent(out) :: x(:, :)
        real(dp) :: th, ze, r, z
        integer :: i, j
        allocate (x(3, nt*np))
        do j = 1, np
            ze = 2*pi*(j - 1)/(np*nfp)
            do i = 1, nt
                th = 2*pi*(i - 1)/nt
                if (shape == 0) then
                    r = 3 + cos(th) + 0.15_dp*cos(2*th)
                    z = 1.3_dp*sin(th) - 0.1_dp*sin(2*th)
                else
                    r = 4 + cos(th) + 0.3_dp*cos(th - nfp*ze)
                    z = sin(th) - 0.3_dp*sin(th - nfp*ze)
                end if
                x(:, i + (j - 1)*nt) = [r*cos(ze), r*sin(ze), z]
            end do
        end do
    end subroutine

    subroutine exact(op, nfp, shape, g, ue)
        ! g = du/dn and u on the grid, sources and their rotated copies
        type(toroidal_nystrom_t), intent(in) :: op
        integer, intent(in) :: nfp, shape
        real(dp), allocatable, intent(out) :: g(:), ue(:)
        real(dp) :: y(3, 2), c, s, yr(3), d(3), du(3)
        integer :: k, m, p, nsrc
        if (shape == 0) then
            nsrc = 2
            y(:, 1) = [3.1_dp, 0.0_dp, 0.2_dp]
            y(:, 2) = [-2.9_dp, 0.5_dp, -0.3_dp]
        else
            nsrc = 1
            y(:, 1) = [4.2_dp, 0.0_dp, 0.1_dp]
        end if
        allocate (g(op%n1), ue(op%n1))
        do k = 1, op%n1
            ue(k) = 0; du = 0
            do m = 1, nsrc
                do p = 0, nfp - 1
                    c = cos(2*pi*p/nfp); s = sin(2*pi*p/nfp)
                    yr = [c*y(1, m) - s*y(2, m), s*y(1, m) + c*y(2, m), y(3, m)]
                    d = op%x(:, k) - yr
                    ue(k) = ue(k) + 1/norm2(d)
                    du = du - d/norm2(d)**3
                end do
            end do
            g(k) = dot_product(du, op%normal(:, k))
        end do
    end subroutine
end program
