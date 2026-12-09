program test_toroidal_nystrom_slow
    ! Exterior Neumann problem on toroidal surfaces against exact exterior
    ! fields: u = sum_m 1/|x - y_m| with the y_m inside the surface is
    ! harmonic outside, single valued and decaying. From g = du/dn on the
    ! surface the Nystrom solve must return u, and its surface gradient the
    ! tangential part of grad u.
    use fortfem_kinds, only: dp
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_exterior_neumann, toroidal_nystrom_surface_gradient, &
        toroidal_nystrom_exterior_dirichlet, TNYS_OK
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp) :: e1, e2, e3, g1, g2, g3, d1, d2, d3
    ! convergence in the grid: shaped torus with two monopoles off the axis
    call solve(1, 32, 64, 0, e1, g1, d1)
    call solve(1, 40, 96, 0, e2, g2, d2)
    write (*, '(a,2es10.2,a,2es10.2)') 'torus nfp 1: u error ', e1, e2, &
        '  gradient error ', g1, g2
    write (*, '(a,2es10.2)') 'torus nfp 1: du/dn error ', d1, d2
    ! measured 1.2e-4, 2.2e-5 and 1.6e-3, 4.7e-4 (high order in the grid)
    if (e2 > 4.0e-5_dp .or. g2 > 8.0e-4_dp .or. e2 > e1/4) error stop 'torus'
    ! Dirichlet-to-Neumann: measured 9.9e-4, 2.0e-4 (first-kind single layer)
    if (d2 > 4.0e-4_dp .or. d2 > d1/3) error stop 'torus du/dn'
    call solve(1, 80, 192, 0, e3, g3, d3)
    write (*, '(a,es10.2,a,es10.2)') 'torus nfp 1, 80 x 192: u error ', e3, &
        '  gradient error ', g3
    ! measured 4.2e-8 and 9.5e-7; a patch fixed at 10 grid points left
    ! 1.2e-6 and 4.4e-6, a floor that does not fall with the grid
    if (e3 > 1.0e-7_dp .or. g3 > 2.0e-6_dp) error stop 'torus patch scaling'
    ! rotating ellipse of three periods, three rotated monopoles
    call solve(3, 48, 36, 1, e1, g1, d1)
    call solve(3, 64, 48, 1, e2, g2, d2)
    write (*, '(a,2es10.2,a,2es10.2)') 'ellipse nfp 3: u error ', e1, e2, &
        '  gradient error ', g1, g2
    write (*, '(a,2es10.2)') 'ellipse nfp 3: du/dn error ', d1, d2
    ! measured 2.4e-4, 6.4e-5 and 8.6e-3, 1.7e-3
    if (e2 > 1.2e-4_dp .or. g2 > 4.0e-3_dp .or. e2 > e1/3) error stop 'ellipse'
    ! Dirichlet-to-Neumann: measured 1.7e-3, 5.4e-4
    if (d2 > 1.0e-3_dp .or. d2 > d1/2) error stop 'ellipse du/dn'
    write (*, '(a)') 'toroidal Nystrom exterior Neumann PASS'
contains
    subroutine solve(nfp, nt, np, shape, err, gerr, derr)
        integer, intent(in) :: nfp, nt, np, shape
        real(dp), intent(out) :: err, gerr, derr
        type(toroidal_nystrom_t) :: op
        real(dp), allocatable :: x(:, :), g(:), u(:), ue(:), grad(:, :), gt(:, :)
        real(dp) :: th, ze, r, z, y(3, 2), du(3)
        integer :: i, j, k, st, nsrc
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
        if (shape == 0) then
            nsrc = 2
            y(:, 1) = [3.1_dp, 0.0_dp, 0.2_dp]
            y(:, 2) = [-2.9_dp, 0.5_dp, -0.3_dp]
        else
            nsrc = 1
            y(:, 1) = [4.2_dp, 0.0_dp, 0.1_dp]
        end if
        call toroidal_nystrom_build(op, x, nt, np, nfp, st)
        if (st /= TNYS_OK) error stop 'build'
        allocate (g(op%n1), u(op%n1), ue(op%n1), grad(3, op%n1), gt(3, op%n1))
        do k = 1, op%n1
            call field(op%x(:, k), y(:, :nsrc), nfp, ue(k), du)
            g(k) = dot_product(du, op%normal(:, k))
            gt(:, k) = du - g(k)*op%normal(:, k)
        end do
        call toroidal_nystrom_exterior_neumann(op, g, u, st)
        if (st /= TNYS_OK) error stop 'solve'
        err = maxval(abs(u - ue))/maxval(abs(ue))
        call toroidal_nystrom_surface_gradient(op, u, grad, st)
        if (st /= TNYS_OK) error stop 'gradient'
        gerr = maxval(abs(grad - gt))/maxval(abs(gt))
        ! Dirichlet-to-Neumann map on the exact trace
        call toroidal_nystrom_exterior_dirichlet(op, ue, u, st)
        if (st /= TNYS_OK) error stop 'dirichlet'
        derr = maxval(abs(u - g))/maxval(abs(g))
    end subroutine

    subroutine field(x, y, nfp, u, du)
        ! sum over the sources y and their rotated copies in the nfp periods
        real(dp), intent(in) :: x(3), y(:, :)
        integer, intent(in) :: nfp
        real(dp), intent(out) :: u, du(3)
        real(dp) :: c, s, yr(3), d(3)
        integer :: m, p
        u = 0; du = 0
        do m = 1, size(y, 2)
            do p = 0, nfp - 1
                c = cos(2*pi*p/nfp); s = sin(2*pi*p/nfp)
                yr = [c*y(1, m) - s*y(2, m), s*y(1, m) + c*y(2, m), y(3, m)]
                d = x - yr
                u = u + 1/norm2(d)
                du = du - d/norm2(d)**3
            end do
        end do
    end subroutine
end program
