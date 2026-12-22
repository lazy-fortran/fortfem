program test_toroidal_nystrom_family
    ! Exterior Neumann problem with the phase exp(2 pi i n0/nfp) between field
    ! periods.
    ! 1. Stellarator surface, nfp = 3: the monopole inside the surface and its
    !    rotated copies with strengths phase**p have an exact exterior field.
    ! 2. Axisymmetric torus cut into 5 periods: exp(2 i zeta) belongs to the
    !    family 2, and -3 to the same one. Reference: the axisymmetric operator
    !    of fortfem_toroidal_mode_nystrom, a different kernel and quadrature.
    use fortfem_kinds, only: dp
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_family_neumann, TNYS_OK
    use fortfem_toroidal_mode_nystrom, only: toroidal_mode_nystrom_t, &
        toroidal_mode_nystrom_build, toroidal_mode_nystrom_exterior_neumann
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp) :: coarse, fine, mode
    integer :: n0
    do n0 = 0, 2
        coarse = monopoles(n0, 24, 12); fine = monopoles(n0, 36, 18)
        write (*, '(a,i2,2es10.2)') 'stellarator family, error on two grids', n0, &
            coarse, fine
        ! family 0, the real operator's case, falls from 2.5e-2 to 3.7e-3
        if (fine > 8.0e-3_dp .or. fine > coarse/4) error stop 'monopoles'
    end do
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
