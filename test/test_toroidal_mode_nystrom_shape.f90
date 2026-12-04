program test_toroidal_mode_nystrom_shape
    ! Exact shape derivatives of the assembled toroidal-mode Nystrom S and K
    ! against central differences of the assembled matrices (rebuilt at
    ! rz +- eps e_(c,k)): gradient and Jacobians against differences of
    ! lam^T A mu, A mu and A^T lam, the Hessian against differences of the
    ! exact gradient. n = 3 puts the far pairs of the curve beyond the log
    ! split limit, so both kernel branches are checked.
    use fortfem_kinds, only: dp
    use fortfem_toroidal_mode_nystrom, only: toroidal_mode_nystrom_t, &
        toroidal_mode_nystrom_build, toroidal_mode_nystrom_shape_derivatives, &
        TMNYS_OK, TMNYS_SINGLE_LAYER, TMNYS_DOUBLE_LAYER
    implicit none
    integer, parameter :: nt = 16
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp) :: rz(2, nt), lam(nt), mu(nt)
    integer :: i, nfail
    nfail = 0
    do i = 1, nt
        associate (th => 2*pi*(i - 1)/nt)
            rz(:, i) = [3 + cos(th + 0.3_dp*sin(th)) + 0.1_dp*cos(2*th), &
                        1.4_dp*sin(th) + 0.1_dp*sin(3*th)]
            lam(i) = 1 + 0.5_dp*cos(th) - 0.2_dp*sin(2*th)
            mu(i) = 0.7_dp - 0.4_dp*sin(th) + 0.3_dp*cos(3*th)
        end associate
    end do
    call check(0, TMNYS_SINGLE_LAYER)
    call check(0, TMNYS_DOUBLE_LAYER)
    call check(3, TMNYS_SINGLE_LAYER)
    call check(3, TMNYS_DOUBLE_LAYER)
    if (nfail > 0) error stop 1
    print '(a)', 'toroidal-mode Nystrom shape derivatives PASS'
contains
    subroutine check(n, which)
        integer, intent(in) :: n, which
        type(toroidal_mode_nystrom_t) :: op, opp, opm
        real(dp) :: grad(2, nt), hess(2, nt, 2, nt), jr(nt, 2, nt), jl(nt, 2, nt)
        real(dp) :: gp(2, nt), gm(2, nt), hfd(2, nt, 2, nt), x(2, nt)
        real(dp) :: gfd(2, nt), jrfd(nt, 2, nt), jlfd(nt, 2, nt), h, asym
        integer :: st, c, k
        call toroidal_mode_nystrom_build(op, rz, n, st)
        call require(st == TMNYS_OK, 'build')
        call toroidal_mode_nystrom_shape_derivatives(op, which, lam, mu, grad, hess, &
                                                     jr, jl, st)
        call require(st == TMNYS_OK, 'shape derivatives')
        h = 1.0e-5_dp
        do k = 1, nt
            do c = 1, 2
                x = rz; x(c, k) = x(c, k) + h
                call toroidal_mode_nystrom_build(opp, x, n, st)
                call toroidal_mode_nystrom_shape_derivatives(opp, which, lam, mu, gp, &
                                                             status=st)
                x = rz; x(c, k) = x(c, k) - h
                call toroidal_mode_nystrom_build(opm, x, n, st)
                call toroidal_mode_nystrom_shape_derivatives(opm, which, lam, mu, gm, &
                                                             status=st)
                hfd(:, :, c, k) = (gp - gm)/(2*h)
                gfd(c, k) = (dot_product(lam, matmul(layer(opp, which), mu)) &
                    - dot_product(lam, matmul(layer(opm, which), mu)))/(2*h)
                jrfd(:, c, k) = (matmul(layer(opp, which), mu) - matmul(layer(opm, which), mu))/(2*h)
                jlfd(:, c, k) = (matmul(lam, layer(opp, which)) &
                    - matmul(lam, layer(opm, which)))/(2*h)
            end do
        end do
        call compare(n, which, 'gradient', reshape(grad, [size(grad)]), reshape(gfd, [size(gfd)]), &
                     1.0e-7_dp)
        call compare(n, which, 'Jacobian of A mu', reshape(jr, [size(jr)]), reshape(jrfd, [size(jrfd)]), &
                     1.0e-7_dp)
        call compare(n, which, 'Jacobian of A^T lam', reshape(jl, [size(jl)]), reshape(jlfd, [size(jlfd)]), &
                     1.0e-7_dp)
        call compare(n, which, 'Hessian', reshape(hess, [size(hess)]), reshape(hfd, [size(hfd)]), &
                     1.0e-6_dp)
        asym = maxval(abs(hess - reshape(transpose(reshape(hess, [2*nt, 2*nt])), &
                                         [2, nt, 2, nt])))/maxval(abs(hess))
        call require(asym < 1.0e-12_dp, 'Hessian symmetric')
    end subroutine
    function layer(o, which) result(a)
        type(toroidal_mode_nystrom_t), intent(in) :: o
        integer, intent(in) :: which
        real(dp) :: a(nt, nt)
        if (which == TMNYS_SINGLE_LAYER) then
            a = o%single
        else
            a = o%double
        end if
    end function
    subroutine compare(n, which, label, a, b, tol)
        integer, intent(in) :: n, which
        character(*), intent(in) :: label
        real(dp), intent(in) :: a(:), b(:), tol
        real(dp) :: err
        err = maxval(abs(a - b))/maxval(abs(b))
        print '(a,i0,a,i0,3a,es10.2)', 'n = ', n, ' operator ', which, ' ', label, &
            ' relative error', err
        call require(err < tol, label)
    end subroutine
    subroutine require(ok, label)
        logical, intent(in) :: ok
        character(*), intent(in) :: label
        if (.not. ok) then
            print '(2a)', 'FAIL: ', label
            nfail = nfail + 1
        end if
    end subroutine
end program
