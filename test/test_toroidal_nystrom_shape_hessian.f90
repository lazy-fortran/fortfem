program test_toroidal_nystrom_shape_hessian
    ! Second shape derivatives and transposed first shape derivatives of the
    ! discrete toroidal Nystrom operators (quadrature pattern fixed).
    ! Oracles: rebuilt operators, whose Taylor remainder
    !     e2(h) = |v^T (S(x + h d) - S(x)) w - h v^T dS[d] w - h^2/2 Hs(d, d)|
    ! falls like h^3 (like h^2 without the second-order term), for smooth and
    ! rough (full-spectrum) displacements; the adjoint identity
    ! v^T (dS[d] w) = ((dS[d])^T v) . w; and identities exact for the discrete
    ! operators: S(lambda x) = lambda S(x) and K(lambda x) = K(x), and both are
    ! invariant under translation along z and rotation about z (generator J),
    ! so with e(x) = v^T S(x) w and any d
    !     d2S[x, d] = 0,  d2K[x, d] = -dK[d],  d2[e_z, d] = 0,
    !     d2[Jx, d] = -d[J d],  (dS[x])^T v = S^T v,  (dK[x])^T w = 0.
    use fortfem_kinds, only: dp
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_operator_jvp_many, toroidal_nystrom_operator_hessian_many, &
        toroidal_nystrom_operator_jvp_transpose_many, TNYS_OK
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    call check_case(32, 24, 3, 1)
    ! nfp = 1: the highest zeta modes reach the full-turn Nyquist mode
    call check_case(32, 32, 1, 2)
    print '(a)', 'toroidal Nystrom second shape derivative PASS'
contains
    subroutine check_case(nt, np, nfp, dir1)
        ! Taylor remainders along the directions dir1, ..., 3
        integer, intent(in) :: nt, np, nfp, dir1
        integer, parameter :: nh = 5
        type(toroidal_nystrom_t) :: op, oph
        real(dp), allocatable :: x(:, :), dd(:, :, :), v(:), w(:), u(:), y(:), y3(:, :)
        real(dp), allocatable :: sv(:, :), kw(:, :), st(:, :), kt(:, :)
        real(dp), allocatable :: hs(:, :), hk(:, :)
        real(dp), allocatable :: e1s(:), e2s(:), e1k(:), e2k(:), ets(:), etk(:), hh(:)
        real(dp) :: f0s, f0k, f1s, f1k, f2s, f2k, fs, fk, err, scale, slope(6), alpha(6)
        integer :: n1, k, c, st_, ih, dir
        n1 = nt*np
        allocate (x(3, n1), dd(3, n1, 6), v(n1), w(n1), u(n1), y(n1))
        allocate (e1s(nh), e2s(nh), e1k(nh), e2k(nh), ets(nh), etk(nh), hh(nh))
        call surface(nt, np, nfp, x)
        do k = 1, n1
            v(k) = cos(3*th(k, nt)) + 0.3_dp*sin(nfp*ze(k, nt, np, nfp)) + 0.2_dp
            w(k) = sin(2*th(k, nt) - nfp*ze(k, nt, np, nfp)) + 0.5_dp*hash(k, 7)
        end do
        ! directions: smooth random, rough random, their sum, and the motions
        ! x (dilation), e_z (translation), J x (rotation)
        call smooth_field(nt, np, nfp, 1, dd(:, :, 1))
        call rough_field(nt, np, nfp, 2, dd(:, :, 2))
        dd(:, :, 3) = dd(:, :, 1) + dd(:, :, 2)
        dd(:, :, 4) = x
        dd(:, :, 5) = 0; dd(3, :, 5) = 1
        dd(1, :, 6) = -x(2, :); dd(2, :, 6) = x(1, :); dd(3, :, 6) = 0
        ! comparable magnitudes, so that one tolerance fits all entries
        do c = 1, 6
            alpha(c) = 0.05_dp/maxval(abs(dd(:, :, c)))
            dd(:, :, c) = alpha(c)*dd(:, :, c)
        end do
        dd(:, :, 3) = dd(:, :, 1) + dd(:, :, 2)
        allocate (sv(n1, 6), kw(n1, 6), st(n1, 6), kt(n1, 6), hs(6, 6), hk(6, 6))
        call toroidal_nystrom_build(op, x, nt, np, nfp, st_)
        if (st_ /= TNYS_OK) error stop 'build'
        call toroidal_nystrom_operator_jvp_many(op, dd, w, w, sv, kw, st_)
        if (st_ /= TNYS_OK) error stop 'jvp many'
        call toroidal_nystrom_operator_jvp_transpose_many(op, dd, v, v, st, kt, st_)
        if (st_ /= TNYS_OK) error stop 'jvp transpose many'
        call toroidal_nystrom_operator_hessian_many(op, dd, v, w, v, w, hs, hk, st_)
        if (st_ /= TNYS_OK) error stop 'hessian many'
        print '(a,3i4)', 'nt, np, nfp:', nt, np, nfp
        ! adjoint identity of the transposed products (the motions are checked
        ! below by their exact values)
        err = 0
        do c = 1, 3
            err = max(err, abs(dot_product(v, sv(:, c)) - dot_product(st(:, c), w))/ &
                      sum(abs(v*sv(:, c))))
            err = max(err, abs(dot_product(v, kw(:, c)) - dot_product(kt(:, c), w))/ &
                      sum(abs(v*kw(:, c))))
        end do
        print '(a,es10.2)', '  adjoint identity, relative       ', err
        if (err > 1e-12_dp) error stop 'adjoint identity'
        ! symmetry (exact by construction)
        err = max(maxval(abs(hs - transpose(hs)))/maxval(abs(hs)), &
                  maxval(abs(hk - transpose(hk)))/maxval(abs(hk)))
        print '(a,es10.2)', '  symmetry, relative               ', err
        if (err > 1e-14_dp) error stop 'symmetry'
        ! invariance identities, relative to the scale of the terms
        scale = maxval(abs(hs(1:3, 1:3)))
        err = maxval(abs(hs(4, :)))/scale
        print '(a,es10.2)', '  d2S[x, d] = 0                    ', err
        if (err > 1e-11_dp) error stop 'homogeneity S'
        do c = 1, 6
            f1k = dot_product(v, kw(:, c))
            err = abs(hk(4, c) + alpha(4)*f1k)/maxval(abs(hk(1:3, 1:3)))
            if (err > 1e-11_dp) error stop 'homogeneity K'
        end do
        print '(a,es10.2)', '  d2K[x, d] = -dK[d]               ', err
        err = max(maxval(abs(hs(5, :)))/scale, &
                  maxval(abs(hk(5, :)))/maxval(abs(hk(1:3, 1:3))))
        print '(a,es10.2)', '  d2[e_z, d] = 0                   ', err
        if (err > 1e-11_dp) error stop 'translation'
        call rotation_check(op, dd, v, w, hs, hk, n1, alpha(6))
        ! transposed products along the motions
        u = matmul(v, op%single)
        err = maxval(abs(st(:, 4) - alpha(4)*u))/maxval(abs(alpha(4)*u))
        err = max(err, maxval(abs(kt(:, 4)))/maxval(abs(kt(:, 1:3))))
        err = max(err, maxval(abs(st(:, 5)))/maxval(abs(st(:, 1:3))), &
                  maxval(abs(kt(:, 5)))/maxval(abs(kt(:, 1:3))))
        print '(a,es10.2)', '  (dS[x])^T v = S^T v, (dK[x])^T v = 0, e_z ', err
        if (err > 1e-11_dp) error stop 'transposed motions'
        ! Taylor remainders along the smooth, rough and combined directions
        do dir = dir1, 3
            f0s = dot_product(v, matmul(op%single, w))
            f0k = dot_product(v, matmul(op%double, w))
            f1s = dot_product(v, sv(:, dir)); f1k = dot_product(v, kw(:, dir))
            f2s = hs(dir, dir); f2k = hk(dir, dir)
            ! the sum direction through the off-diagonal entries
            if (dir == 3) f2s = hs(1, 1) + 2*hs(1, 2) + hs(2, 2)
            if (dir == 3) f2k = hk(1, 1) + 2*hk(1, 2) + hk(2, 2)
            do ih = 1, nh
                ! two decades of h, remainders well above roundoff
                hh(ih) = merge(0.4_dp, 0.06_dp, dir == 1)* &
                         10.0_dp**(-2*(ih - 1)/real(nh - 1, dp))
                y3 = x + hh(ih)*dd(:, :, dir)
                call toroidal_nystrom_build(oph, y3, nt, np, nfp, st_)
                if (st_ /= TNYS_OK) error stop 'rebuild'
                fs = dot_product(v, matmul(oph%single, w))
                fk = dot_product(v, matmul(oph%double, w))
                e1s(ih) = abs(fs - f0s - hh(ih)*f1s)
                e2s(ih) = abs(fs - f0s - hh(ih)*f1s - hh(ih)**2/2*f2s)
                e1k(ih) = abs(fk - f0k - hh(ih)*f1k)
                e2k(ih) = abs(fk - f0k - hh(ih)*f1k - hh(ih)**2/2*f2k)
                ! transposed first derivative: |S(x + h d)^T v - S^T v - h st| ~ h^2
                y = matmul(v, oph%single) - matmul(v, op%single) - hh(ih)*st(:, dir)
                ets(ih) = maxval(abs(y))
                y = matmul(v, oph%double) - matmul(v, op%double) - hh(ih)*kt(:, dir)
                etk(ih) = maxval(abs(y))
            end do
            slope = [fit(hh, e1s), fit(hh, e2s), fit(hh, e1k), fit(hh, e2k), &
                     fit(hh, ets), fit(hh, etk)]
            print '(a,i2,a,2es9.1,a,6f6.2)', '  direction', dir, ', h', hh(1), hh(nh), &
                '; slopes e1 e2 (S, K), transposed (S, K):', slope
            print '(a,5es9.1)', '    e2 S:', e2s
            print '(a,5es9.1)', '    e2 K:', e2k
            if (any(abs(slope([2, 4]) - 3) > 0.15_dp)) error stop 'second-order Taylor'
            if (any(abs(slope([1, 3, 5, 6]) - 2) > 0.15_dp)) &
                error stop 'first-order Taylor'
        end do
    end subroutine

    subroutine rotation_check(op, dd, v, w, hs, hk, n1, alpha)
        ! d2[alpha Jx, d] = -alpha d[J d] for the directions d of the case
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: dd(:, :, :), v(:), w(:), hs(:, :), hk(:, :), alpha
        integer, intent(in) :: n1
        real(dp) :: jd(3, n1, 6), sj(n1, 6), kj(n1, 6), err
        integer :: c, st
        jd(1, :, :) = -dd(2, :, :); jd(2, :, :) = dd(1, :, :); jd(3, :, :) = 0
        call toroidal_nystrom_operator_jvp_many(op, jd, w, w, sj, kj, st)
        if (st /= TNYS_OK) error stop 'jvp rotation'
        err = 0
        do c = 1, 6
            err = max(err, abs(hs(6, c) + alpha*dot_product(v, sj(:, c)))/ &
                      maxval(abs(hs(1:3, 1:3))), &
                      abs(hk(6, c) + alpha*dot_product(v, kj(:, c)))/ &
                      maxval(abs(hk(1:3, 1:3))))
        end do
        print '(a,es10.2)', '  d2[Jx, d] = -d[J d]              ', err
        if (err > 1e-11_dp) error stop 'rotation'
    end subroutine

    real(dp) function fit(h, e)
        ! least-squares slope of log e against log h
        real(dp), intent(in) :: h(:), e(:)
        real(dp) :: a(size(h)), b(size(h))
        a = log(h) - sum(log(h))/size(h)
        b = log(e) - sum(log(e))/size(e)
        fit = sum(a*b)/sum(a*a)
    end function

    subroutine surface(nt, np, nfp, x)
        ! rotating ellipse with a bean term
        integer, intent(in) :: nt, np, nfp
        real(dp), intent(out) :: x(:, :)
        real(dp) :: r, z, t, p
        integer :: k
        do k = 1, nt*np
            t = th(k, nt); p = ze(k, nt, np, nfp)
            r = 4 + cos(t) + 0.3_dp*cos(t - nfp*p) + 0.1_dp*cos(2*t)
            z = sin(t) - 0.3_dp*sin(t - nfp*p)
            x(:, k) = [r*cos(p), r*sin(p), z]
        end do
    end subroutine

    subroutine smooth_field(nt, np, nfp, seed, d)
        ! cylindrical components sum_mn c cos(m theta - n nfp zeta + phase),
        ! m <= 3, |n| <= 2, random coefficients
        integer, intent(in) :: nt, np, nfp, seed
        real(dp), intent(out) :: d(:, :)
        real(dp) :: t, p, c(3), arg
        integer :: k, mm, nn, a, i
        do k = 1, nt*np
            t = th(k, nt); p = ze(k, nt, np, nfp)
            c = 0
            i = 0
            do mm = 0, 3
                do nn = -2, 2
                    do a = 1, 3
                        i = i + 1
                        arg = mm*t - nn*nfp*p + 2*pi*hash(i, seed + 11)
                        c(a) = c(a) + 0.04_dp*hash(i, seed)*cos(arg)/(1 + mm + abs(nn))
                    end do
                end do
            end do
            d(:, k) = [c(1)*cos(p) - c(2)*sin(p), c(1)*sin(p) + c(2)*cos(p), c(3)]
        end do
    end subroutine

    subroutine rough_field(nt, np, nfp, seed, d)
        ! independent random cylindrical components at every grid point
        integer, intent(in) :: nt, np, nfp, seed
        real(dp), intent(out) :: d(:, :)
        real(dp) :: p, c(3)
        integer :: k
        do k = 1, nt*np
            p = ze(k, nt, np, nfp)
            c = 0.002_dp*[hash(3*k, seed), hash(3*k + 1, seed), hash(3*k + 2, seed)]
            d(:, k) = [c(1)*cos(p) - c(2)*sin(p), c(1)*sin(p) + c(2)*cos(p), c(3)]
        end do
    end subroutine

    real(dp) function hash(k, seed)
        ! deterministic pseudo-random number in [-1/2, 1/2)
        integer, intent(in) :: k, seed
        real(dp) :: s
        s = sin(12.9898_dp*k + 78.233_dp*seed)*43758.5453_dp
        hash = s - floor(s) - 0.5_dp
    end function

    real(dp) function th(k, nt)
        integer, intent(in) :: k, nt
        th = 2*pi*mod(k - 1, nt)/nt
    end function

    real(dp) function ze(k, nt, np, nfp)
        integer, intent(in) :: k, nt, np, nfp
        ze = 2*pi*((k - 1)/nt)/(np*nfp)
    end function
end program
