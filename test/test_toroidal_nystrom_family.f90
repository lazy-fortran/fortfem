program test_toroidal_nystrom_family
    ! Exterior Neumann problem with the phase exp(2 pi i n0/nfp) between field
    ! periods.
    ! 1. Stellarator surface, nfp = 3: the monopole inside the surface and its
    !    rotated copies with strengths phase**p have an exact exterior field.
    !    With a second surface around it, monopoles outside that surface join
    !    and Neumann data on both surfaces give the field between them.
    ! 2. Axisymmetric torus cut into 5 periods: exp(2 i zeta) belongs to the
    !    family 2, and -3 to the same one. Reference: the axisymmetric operator
    !    of fortfem_toroidal_mode_nystrom, a different kernel and quadrature.
    use fortfem_kinds, only: dp
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_family_neumann, toroidal_nystrom_family_annulus, TNYS_OK, &
        TNYS_BAD_INPUT
    use fortfem_toroidal_mode_nystrom, only: toroidal_mode_nystrom_t, &
        toroidal_mode_nystrom_build, toroidal_mode_nystrom_exterior_neumann
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: gap(2) = [1.4_dp, 1.1_dp]
    real(dp) :: coarse, fine, mode
    integer :: i, n0, st
    do n0 = 0, 2
        coarse = monopoles(n0, 24, 12); fine = monopoles(n0, 36, 18)
        write (*, '(a,i2,2es10.2)') 'stellarator family, error on two grids', n0, &
            coarse, fine
        ! family 0, the real operator's case, falls from 2.5e-2 to 3.7e-3
        if (fine > 8.0e-3_dp .or. fine > coarse/4) error stop 'monopoles'
    end do
    do n0 = 0, 2
        coarse = annulus(n0, 36, 18, 2.5_dp, st); fine = annulus(n0, 54, 27, 2.5_dp, st)
        write (*, '(a,i2,2es10.2)') 'between two surfaces, error on two grids', n0, &
            coarse, fine
        if (st /= TNYS_OK .or. fine > 8.0e-3_dp .or. fine > coarse/4) &
            error stop 'annulus'
    end do
    ! Surfaces 0.28 and 0.07 apart, a third and a twelfth of the coarse
    ! toroidal grid spacing.
    do i = 1, 2
        coarse = annulus(1, 36, 18, gap(i), st); fine = annulus(1, 54, 27, gap(i), st)
        write (*, '(a,f5.2,2es10.2)') 'close surfaces, error on two grids', gap(i), &
            coarse, fine
        if (st /= TNYS_OK .or. fine > 8.0e-3_dp .or. fine > coarse/4) &
            error stop 'close surfaces'
    end do
    fine = annulus(1, 24, 12, 1.01_dp, st)
    if (st /= TNYS_BAD_INPUT) error stop 'surfaces closer than the grid accepted'
    do n0 = -3, 2, 5
        mode = axisymmetric(n0)
        write (*, '(a,i3,es10.2)') 'torus family against mode operator', n0, mode
        if (mode > 5.0e-5_dp) error stop 'axisymmetric'
    end do
    write (*, '(a)') 'toroidal Nystrom family PASS'
contains
    real(dp) function monopoles(n0, nt, np) result(err)
        integer, intent(in) :: n0, nt, np
        integer, parameter :: nfp = 3
        type(toroidal_nystrom_t) :: op
        real(dp) :: x(3, nt*np), th, ze, r, d(3), a
        complex(dp) :: g(nt*np, 1), u(nt*np, 1), exact(nt*np, 1), c
        integer :: i, j, k, p, st
        do j = 1, np
            ze = 2*pi*(j - 1)/(np*nfp)
            do i = 1, nt
                th = 2*pi*(i - 1)/nt
                r = 4 + cos(th) + 0.3_dp*cos(th - nfp*ze)
                x(:, i + (j - 1)*nt) = [r*cos(ze), r*sin(ze), &
                    sin(th) - 0.3_dp*sin(th - nfp*ze)]
            end do
        end do
        call toroidal_nystrom_build(op, x, nt, np, nfp, st, family=n0)
        if (st /= TNYS_OK) error stop 'build'
        g = 0; exact = 0
        do k = 1, nt*np
            do p = 0, nfp - 1
                a = 2*pi*p/nfp
                c = exp(cmplx(0, n0*a, dp))
                d = x(:, k) - [4.2_dp*cos(a), 4.2_dp*sin(a), 0.1_dp]
                exact(k, 1) = exact(k, 1) + c/norm2(d)
                g(k, 1) = g(k, 1) - c*dot_product(d, op%normal(:, k))/norm2(d)**3
            end do
        end do
        call toroidal_nystrom_family_neumann(op, g, u, st)
        if (st /= TNYS_OK) error stop 'solve'
        err = maxval(abs(u - exact))/maxval(abs(exact))
    end function

    real(dp) function annulus(n0, nt, np, scale, st) result(err)
        ! The second surface has the cross section times scale. One monopole
        ! per period inside the inner surface, one outside the outer.
        integer, intent(in) :: n0, nt, np
        real(dp), intent(in) :: scale
        integer, intent(out) :: st
        integer, parameter :: nfp = 3
        real(dp), parameter :: source(3, 2) = reshape([4.2_dp, 0.0_dp, 0.1_dp, &
            8.5_dp, 0.5_dp, 0.8_dp], [3, 2])
        type(toroidal_nystrom_t) :: op(2)
        real(dp) :: x(3, nt*np), th, ze, a, d(3), y(3), r
        complex(dp) :: g(nt*np, 1, 2), u(nt*np, 1, 2), exact(nt*np, 1, 2), c
        integer :: i, j, k, l, p, q
        err = huge(1.0_dp)
        do l = 1, 2
            do j = 1, np
                ze = 2*pi*(j - 1)/(np*nfp)
                do i = 1, nt
                    th = 2*pi*(i - 1)/nt
                    a = merge(1.0_dp, scale, l == 1)
                    r = 4 + a*(cos(th) + 0.3_dp*cos(th - nfp*ze))
                    x(:, i + (j - 1)*nt) = [r*cos(ze), r*sin(ze), &
                        a*(sin(th) - 0.3_dp*sin(th - nfp*ze))]
                end do
            end do
            call toroidal_nystrom_build(op(l), x, nt, np, nfp, st, family=n0)
            if (st /= TNYS_OK) error stop 'build'
        end do
        g = 0; exact = 0
        do l = 1, 2
            do k = 1, nt*np
                do p = 0, nfp - 1
                    a = 2*pi*p/nfp
                    do q = 1, 2
                        c = q*exp(cmplx(0, n0*a, dp))
                        y = [source(1, q)*cos(a) - source(2, q)*sin(a), &
                            source(1, q)*sin(a) + source(2, q)*cos(a), source(3, q)]
                        d = op(l)%x(:, k) - y
                        exact(k, 1, l) = exact(k, 1, l) + c/norm2(d)
                        g(k, 1, l) = g(k, 1, l) &
                            - c*dot_product(d, op(l)%normal(:, k))/norm2(d)**3
                    end do
                end do
            end do
        end do
        call toroidal_nystrom_family_annulus(op(1), op(2), g(:, :, 1), g(:, :, 2), &
            u(:, :, 1), u(:, :, 2), st)
        if (st /= TNYS_OK) return
        ! the constant of family 0: zero mean over both surfaces
        if (n0 == 0) exact = exact - (sum(exact(:, 1, 1)*op(1)%jac) &
            + sum(exact(:, 1, 2)*op(2)%jac))/(sum(op(1)%jac) + sum(op(2)%jac))
        err = maxval(abs(u - exact))/maxval(abs(exact))
    end function

    real(dp) function axisymmetric(n0) result(err)
        integer, intent(in) :: n0
        integer, parameter :: nfp = 5, nt = 32, np = 12
        type(toroidal_nystrom_t) :: op
        type(toroidal_mode_nystrom_t) :: mode
        real(dp) :: x(3, nt*np), rz(2, nt), th, ze, gm(nt), um(nt)
        complex(dp) :: g(nt*np, 1), u(nt*np, 1), want(nt*np)
        integer :: i, j, k, st
        do i = 1, nt
            th = 2*pi*(i - 1)/nt
            rz(:, i) = [3 + cos(th) + 0.15_dp*cos(2*th), 1.3_dp*sin(th)]
            gm(i) = cos(3*th) + 0.4_dp*sin(th)
        end do
        call toroidal_mode_nystrom_build(mode, rz, 2, st)
        if (st /= 0) error stop 'mode operator'
        call toroidal_mode_nystrom_exterior_neumann(mode, gm, um, st)
        if (st /= 0) error stop 'mode solve'
        do j = 1, np
            ze = 2*pi*(j - 1)/(np*nfp)
            do i = 1, nt
                k = i + (j - 1)*nt
                x(:, k) = [rz(1, i)*cos(ze), rz(1, i)*sin(ze), rz(2, i)]
                g(k, 1) = gm(i)*exp(cmplx(0, 2*ze, dp))
                want(k) = um(i)*exp(cmplx(0, 2*ze, dp))
            end do
        end do
        call toroidal_nystrom_build(op, x, nt, np, nfp, st, family=n0)
        if (st /= TNYS_OK) error stop 'build'
        call toroidal_nystrom_family_neumann(op, g, u, st)
        if (st /= TNYS_OK) error stop 'solve'
        err = maxval(abs(u(:, 1) - want))/maxval(abs(want))
    end function
end program
