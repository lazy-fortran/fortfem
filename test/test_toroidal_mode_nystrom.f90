program test_toroidal_mode_nystrom
    ! Exterior Neumann problem of one toroidal mode on a surface of revolution
    ! against exact exterior fields: u = sum_m q_m G_n(x; y_m), the field of
    ! mode-n ring sources at y_m inside the meridional curve, is harmonic
    ! outside, single valued and decaying. From g = du/dn on the curve the
    ! Nystrom solve must return u, and its surface gradient the tangential
    ! part of the meridional gradient of u. The errors must fall spectrally
    ! in the number of points, for either orientation of the curve.
    use fortfem_kinds, only: dp
    use fortfem_toroidal_mode_kernel, only: tm_green_gradient
    use fortfem_toroidal_mode_nystrom, only: toroidal_mode_nystrom_t, &
        toroidal_mode_nystrom_build, toroidal_mode_nystrom_exterior_neumann, &
        toroidal_mode_nystrom_surface_gradient, toroidal_mode_nystrom_solve, TMNYS_OK
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp) :: e(2), g(2)
    integer :: k, n
    integer, parameter :: modes(3) = [0, 1, 4]
    do k = 1, size(modes)
        n = modes(k)
        call solve(n, 32, 1, e(1), g(1))
        call solve(n, 64, 1, e(2), g(2))
        write (*, '(a,i0,a,2es10.2,a,2es10.2)') 'mode ', n, ': u error ', e, &
            '  gradient error ', g
        ! measured n = 0: 8.0e-6, 8.6e-10 and 1.6e-3, 6.6e-7; n = 1: 1.4e-5,
        ! 1.5e-9 and 1.8e-3, 7.6e-7; n = 4: 3.4e-5, 2.4e-9 and 3.1e-3, 1.5e-6
        ! (at 96 points 1e-13 and 3e-10 for n = 0)
        if (e(2) > 5.0e-9_dp .or. g(2) > 3.0e-6_dp) error stop 'accuracy at 64 points'
        if (e(2) > 1.0e-3_dp*e(1)) error stop 'no spectral convergence'
    end do
    call solve(1, 64, -1, e(1), g(1))
    write (*, '(a,2es10.2)') 'mode 1, clockwise curve: u, gradient error ', e(1), g(1)
    if (e(1) > 5.0e-9_dp .or. g(1) > 3.0e-6_dp) error stop 'clockwise curve'
    call solve_residuals(e(1), e(2))
    write (*, '(a,2es10.2)') 'solve and transposed solve residuals ', e
    if (maxval(e) > 1.0e-13_dp) error stop 'solve residual'
    write (*, '(a)') 'toroidal-mode Nystrom exterior Neumann PASS'
contains
    subroutine solve_residuals(rn, rt)
        ! A x = b and A^T y = b with A = 1/2 - K must hold to rounding;
        ! the two differ since K is not symmetric.
        real(dp), intent(out) :: rn, rt
        integer, parameter :: nt = 48
        type(toroidal_mode_nystrom_t) :: op
        real(dp) :: rz(2, nt), b(nt, 2), x(nt, 2), y(nt, 2), a(nt, nt), th
        integer :: i, st
        do i = 1, nt
            th = 2*pi*(i - 1)/nt
            rz(:, i) = [3 + cos(th + 0.3_dp*sin(th)), 1.4_dp*sin(th)]
            b(i, :) = [cos(3*th) + 0.2_dp, sin(th)*exp(cos(th))]
        end do
        call toroidal_mode_nystrom_build(op, rz, 2, st)
        if (st /= TMNYS_OK) error stop 'build'
        a = -op%double
        do i = 1, nt
            a(i, i) = a(i, i) + 0.5_dp
        end do
        call toroidal_mode_nystrom_solve(op, b, x, st)
        if (st /= TMNYS_OK) error stop 'solve'
        call toroidal_mode_nystrom_solve(op, b, y, st, transposed=.true.)
        if (st /= TMNYS_OK) error stop 'transposed solve'
        rn = maxval(abs(matmul(a, x) - b))/maxval(abs(b))
        rt = maxval(abs(matmul(transpose(a), y) - b))/maxval(abs(b))
        if (maxval(abs(x - y)) < 1.0e-6_dp*maxval(abs(x))) error stop 'K symmetric'
    end subroutine
    subroutine solve(n, nt, orientation, err, gerr)
        integer, intent(in) :: n, nt, orientation
        real(dp), intent(out) :: err, gerr
        type(toroidal_mode_nystrom_t) :: op
        real(dp) :: rz(2, nt), u(nt), ue(nt), gn(nt), grad(2, nt), gt(2, nt)
        real(dp) :: th, du(2), y(2, 2), q(2)
        integer :: i, st
        ! shaped section (elongation, triangularity) at aspect ratio 3
        do i = 1, nt
            th = orientation*2*pi*(i - 1)/nt
            rz(:, i) = [3 + cos(th + 0.3_dp*sin(th)) + 0.1_dp*cos(2*th), &
                1.4_dp*sin(th) - 0.1_dp*sin(2*th)]
        end do
        y(:, 1) = [3.1_dp, 0.2_dp]; q(1) = 1
        y(:, 2) = [2.9_dp, -0.3_dp]; q(2) = -0.7_dp
        call toroidal_mode_nystrom_build(op, rz, n, st)
        if (st /= TMNYS_OK) error stop 'build'
        do i = 1, nt
            call field(n, y, q, rz(:, i), ue(i), du)
            gn(i) = dot_product(du, op%normal(:, i))
            gt(:, i) = du - gn(i)*op%normal(:, i)
        end do
        call toroidal_mode_nystrom_exterior_neumann(op, gn, u, st)
        if (st /= TMNYS_OK) error stop 'solve'
        err = maxval(abs(u - ue))/maxval(abs(ue))
        call toroidal_mode_nystrom_surface_gradient(op, u, grad, st)
        if (st /= TMNYS_OK) error stop 'gradient'
        gerr = maxval(abs(grad - gt))/maxval(abs(gt))
    end subroutine

    subroutine field(n, y, q, x, u, du)
        ! u = sum_m q_m G_n(x; y_m) and its meridional gradient
        integer, intent(in) :: n
        real(dp), intent(in) :: y(:, :), q(:), x(2)
        real(dp), intent(out) :: u, du(2)
        real(dp) :: gm, dg(4)
        integer :: m
        u = 0; du = 0
        do m = 1, size(q)
            call tm_green_gradient(n, x(1), x(2), y(1, m), y(2, m), gm, dg)
            u = u + q(m)*gm
            du = du + q(m)*dg(1:2)
        end do
    end subroutine
end program
