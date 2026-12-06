program test_toroidal_nystrom_shape_jvp
    ! Exact shape derivative of the discrete toroidal Nystrom operators
    ! against central differences of rebuilt operators (same quadrature
    ! pattern, O(h^2) in the step): (dS.V) v, (dK.V) w, the surface gradient
    ! and the solve chain du = (1/2 - K)^-1 (dK u - dS g) at fixed g.
    use fortfem_kinds, only: dp
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_operator_jvp, toroidal_nystrom_solve, &
        toroidal_nystrom_exterior_neumann, toroidal_nystrom_surface_gradient, &
        toroidal_nystrom_surface_gradient_jvp, toroidal_nystrom_operator_jvp_many, &
        toroidal_nystrom_solve_many, toroidal_nystrom_surface_gradient_jvp_many, TNYS_OK
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), h = 1.0e-5_dp
    integer, parameter :: nfp = 3, nt = 32, np = 24, n1 = nt*np
    type(toroidal_nystrom_t) :: op, opp, opm
    real(dp) :: x(3, n1), v(3, n1), sv(n1), kw(n1), a(n1), b(n1), u(n1), up(n1), um(n1)
    real(dp) :: du(n1), rhs(n1), gs(3, n1), gp(3, n1), gm(3, n1), gd(3, n1), ud(n1)
    real(dp) :: e_s, e_k, e_u, e_g, e_m, vm(3, n1, 3), svm(n1, 3), kwm(n1, 3), dum(n1, 3)
    real(dp) :: gdm(3, n1, 3)
    integer :: st, k
    call surface(x, v)
    do k = 1, n1
        a(k) = cos(3*th_of(k)) + 0.3_dp*sin(ze_of(k)*nfp)
        b(k) = sin(2*th_of(k) - nfp*ze_of(k))
    end do
    call toroidal_nystrom_build(op, x, nt, np, nfp, st)
    call toroidal_nystrom_build(opp, x + h*v, nt, np, nfp, st)
    call toroidal_nystrom_build(opm, x - h*v, nt, np, nfp, st)
    if (st /= TNYS_OK) error stop 'build'
    call toroidal_nystrom_operator_jvp(op, v, a, b, sv, kw, st)
    if (st /= TNYS_OK) error stop 'jvp'
    e_s = maxval(abs(sv - matmul(opp%single - opm%single, a)/(2*h)))/maxval(abs(sv))
    e_k = maxval(abs(kw - matmul(opp%double - opm%double, b)/(2*h)))/maxval(abs(kw))
    ! u(X) = (1/2 - K)^-1 (-S g) at fixed g = b
    call toroidal_nystrom_exterior_neumann(op, b, u, st)
    call toroidal_nystrom_exterior_neumann(opp, b, up, st)
    call toroidal_nystrom_exterior_neumann(opm, b, um, st)
    call toroidal_nystrom_operator_jvp(op, v, b, u, sv, kw, st)
    rhs = kw - sv
    call toroidal_nystrom_solve(op, rhs, du, st)
    e_u = maxval(abs(du - (up - um)/(2*h)))/maxval(abs(du))
    ! surface gradient of u along (du, V)
    call toroidal_nystrom_surface_gradient(opp, up, gp, st)
    call toroidal_nystrom_surface_gradient(opm, um, gm, st)
    call toroidal_nystrom_surface_gradient_jvp(op, u, du, v, gd, st)
    e_g = maxval(abs(gd - (gp - gm)/(2*h)))/maxval(abs(gd))
    print '(a,4es10.2)', 'shape jvp - differences: S, K, u, grad_s u ', &
        e_s, e_k, e_u, e_g
    ! measured 7.8e-11, 1.8e-8, 1.2e-8, 3.3e-8 (difference error O(h^2))
    if (max(e_s, e_k, e_u, e_g) > 1.0e-7_dp) error stop 'shape jvp'
    ! many directions at once against one at a time
    vm(:, :, 1) = v
    vm(:, :, 2) = 0.5_dp*v + spread([0.1_dp, -0.2_dp, 0.3_dp], 2, n1)
    do k = 1, n1
        vm(:, k, 3) = [sin(th_of(k)), cos(2*th_of(k) + nfp*ze_of(k)), 0.4_dp*cos(th_of(k))]
    end do
    call toroidal_nystrom_operator_jvp_many(op, vm, b, u, svm, kwm, st)
    if (st /= TNYS_OK) error stop 'jvp many'
    call toroidal_nystrom_solve_many(op, kwm - svm, dum, st)
    if (st /= TNYS_OK) error stop 'solve many'
    call toroidal_nystrom_surface_gradient_jvp_many(op, u, dum, vm, gdm, st)
    if (st /= TNYS_OK) error stop 'surface gradient jvp many'
    e_m = 0
    do k = 1, 3
        call toroidal_nystrom_operator_jvp(op, vm(:, :, k), b, u, sv, kw, st)
        call toroidal_nystrom_solve(op, kw - sv, du, st)
        call toroidal_nystrom_surface_gradient_jvp(op, u, du, vm(:, :, k), gd, st)
        e_m = max(e_m, maxval(abs(svm(:, k) - sv))/maxval(abs(sv)), &
                  maxval(abs(kwm(:, k) - kw))/maxval(abs(kw)), &
                  maxval(abs(dum(:, k) - du))/maxval(abs(du)), &
                  maxval(abs(gdm(:, :, k) - gd))/maxval(abs(gd)))
    end do
    print '(a,es10.2)', 'shape jvp, many directions - one at a time ', e_m
    if (e_m > 1.0e-11_dp) error stop 'shape jvp many'
    print '(a)', 'toroidal Nystrom shape JVP PASS'
contains
    real(dp) function th_of(k)
        integer, intent(in) :: k
        th_of = 2*pi*mod(k - 1, nt)/nt
    end function
    real(dp) function ze_of(k)
        integer, intent(in) :: k
        ze_of = 2*pi*((k - 1)/nt)/(np*nfp)
    end function
    subroutine surface(x, v)
        ! rotating ellipse and a smooth period-symmetric displacement
        real(dp), intent(out) :: x(3, n1), v(3, n1)
        real(dp) :: r, z, dr, dz, t, p
        integer :: kk
        do kk = 1, n1
            t = th_of(kk); p = ze_of(kk)
            r = 4 + cos(t) + 0.3_dp*cos(t - nfp*p); z = sin(t) - 0.3_dp*sin(t - nfp*p)
            dr = 0.2_dp*cos(2*t) + 0.1_dp*cos(t + nfp*p); dz = 0.15_dp*sin(t - nfp*p)
            x(:, kk) = [r*cos(p), r*sin(p), z]
            v(:, kk) = [dr*cos(p), dr*sin(p), dz]
        end do
    end subroutine
end program
