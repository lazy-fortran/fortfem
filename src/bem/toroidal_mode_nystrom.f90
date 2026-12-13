module fortfem_toroidal_mode_nystrom
    ! High-order Nystrom discretisation of the Laplace single- and double-layer
    ! operators on a surface of revolution, for one toroidal mode e^{i n phi}.
    ! It is the toroidal Fourier reduction of fortfem_toroidal_nystrom: with
    ! data u(theta) e^{i n phi} the surface integrals over phi' collapse onto
    ! the modal Green's function of fortfem_toroidal_mode_kernel,
    !     G_n(x, y) = int_0^{2 pi} e^{-i n D} dD/(4 pi |x - y(D)|),
    ! and the operators become integrals over the meridional curve
    ! (R(theta), Z(theta)), sampled at nt (even) equispaced theta in [0, 2 pi):
    !     S u(x) = int G_n(x, y) u(y) R_y l_y dtheta_y,
    !     K u(x) = int (n_y . grad_y G_n(x, y)) u(y) R_y l_y dtheta_y,
    ! l = |d(R, Z)/dtheta| and n the unit normal out of the enclosed region.
    ! G_n = -ln(d) c + s (d the meridional distance, c and s analytic) has a
    ! logarithmic singularity, and so has n_y . grad_y G_n. Each kernel is
    ! split as
    !     k(theta, theta') = -ln(4 sin^2((theta - theta')/2)) a/2 + b,
    ! with a the coefficient of -ln d (log split of fortfem_toroidal_mode_kernel
    ! near the target, P_{n-1/2} away from it) and b analytic; the log part
    ! takes the product rule of Kress (Colton and Kress, Inverse Acoustic and
    ! Electromagnetic Scattering Theory, 3rd ed., Sec. 3.6), the smooth part b
    ! the trapezoidal rule. Both converge spectrally for an
    ! analytic curve and data.
    !
    ! Exterior Neumann problem: u e^{i n phi} harmonic outside the surface,
    ! decaying, du/dn = g, gives on the surface (as in the 3D module)
    !     (1/2 - K) u = -S g.
    ! The same operators serve the cos(n phi) and the sin(n phi) parts of real
    ! data. The surface gradient of u(theta) cos(n phi) at phi = 0 is the
    ! meridional part u_theta/l^2 d(R, Z)/dtheta returned here; that of
    ! u(theta) sin(n phi) adds n u/R along e_phi.
    !
    ! Shape derivatives: toroidal_mode_nystrom_shape_derivatives gives, for
    ! the assembled S or K as functions of the sampled curve rz, the gradient
    ! and Hessian of lam^T S mu and the Jacobians of S mu and S^T lam. Every
    ! entry is a function of the points, the tangents X' = D rz and (on the
    ! diagonal of K) X'' = D^2 rz, D the spectral derivative; the FortSym
    ! leaves of fortfem_toroidal_mode_nystrom_products give its gradient and
    ! Hessian in these, with p = P_{n-1/2}(1+2t) and q = Q_{n-1/2}(1+2t) as
    ! third-order jets in t from fortnum (q = -ln(t) p/2 + r below the log
    ! split limit, the Legendre equation from Q, Q' above it).
    use fortfem_kinds, only: dp
    use fortfem_toroidal_mode_kernel, only: tm_green_gradient, &
        tm_green_log_split_gradient, tm_log_split_limit
    use fortnum_special_toroidal, only: toroidal_p, toroidal_p_derivative, &
        toroidal_q_log_split, toroidal_q_log_split_jet, toroidal_q_sequence
    use fortfem_generated_tm_nystrom_pair_entries, only: tm_nystrom_pair_entries
    use fortfem_generated_tm_nystrom_self_entries, only: tm_nystrom_self_entries
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_periodic_derivative
    implicit none
    private
    public :: toroidal_mode_nystrom_t, toroidal_mode_nystrom_build
    public :: toroidal_mode_nystrom_exterior_neumann, toroidal_mode_nystrom_solve
    public :: toroidal_mode_nystrom_surface_gradient
    public :: toroidal_mode_nystrom_shape_derivatives
    public :: TMNYS_OK, TMNYS_BAD_INPUT, TMNYS_SINGULAR
    public :: TMNYS_SINGLE_LAYER, TMNYS_DOUBLE_LAYER

    integer, parameter :: TMNYS_OK = 0, TMNYS_BAD_INPUT = 1, TMNYS_SINGULAR = 2
    ! operator selector of toroidal_mode_nystrom_shape_derivatives
    integer, parameter :: TMNYS_SINGLE_LAYER = 1, TMNYS_DOUBLE_LAYER = 2
    real(dp), parameter :: pi = acos(-1.0_dp)

    interface
        subroutine dgetrf(m, n, a, lda, ipiv, info)
            import :: dp
            integer, intent(in) :: m, n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgetrf
        subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            character, intent(in) :: trans
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(in) :: a(lda, *)
            integer, intent(in) :: ipiv(*)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine dgetrs
    end interface

    interface toroidal_mode_nystrom_exterior_neumann
        module procedure exterior_neumann_one, exterior_neumann_many
    end interface

    type :: toroidal_mode_nystrom_t
        integer :: nt = 0, n = 0
        ! +1 if (R, Z) runs counter-clockwise in the (R, Z) plane, else -1
        real(dp) :: orientation = 1
        ! points (R, Z), d(R, Z)/dtheta, unit normal out of the enclosed
        ! region and the area element R l per dtheta dphi
        real(dp), allocatable :: rz(:, :), tangent(:, :), normal(:, :), jac(:)
        real(dp), allocatable :: single(:, :), double(:, :), factors(:, :)
        integer, allocatable :: pivots(:)
    end type

contains

    subroutine toroidal_mode_nystrom_build(op, rz, n, status)
        ! rz(2, nt): the meridional curve (R > 0) at theta_i = 2 pi (i - 1)/nt,
        ! nt even; n the toroidal mode number.
        type(toroidal_mode_nystrom_t), intent(out) :: op
        real(dp), intent(in) :: rz(:, :)
        integer, intent(in) :: n
        integer, intent(out) :: status
        real(dp), allocatable :: d(:, :), second(:, :), ell(:), kress(:)
        real(dp) :: area, ts
        integer :: nt, i, j, k, info
        status = TMNYS_BAD_INPUT
        nt = size(rz, 2)
        if (size(rz, 1) /= 2 .or. nt < 8 .or. mod(nt, 2) /= 0) return
        if (any(.not. rz(1, :) > 0)) return
        op%nt = nt; op%n = abs(n)
        d = toroidal_nystrom_periodic_derivative(nt)
        op%rz = rz
        op%tangent = transpose(matmul(d, transpose(rz)))
        second = transpose(matmul(d, transpose(op%tangent)))
        area = 0
        do i = 1, nt
            area = area + rz(1, i)*op%tangent(2, i) - rz(2, i)*op%tangent(1, i)
        end do
        if (area < 0) op%orientation = -1
        allocate (op%normal(2, nt), op%jac(nt), ell(nt))
        do i = 1, nt
            ell(i) = norm2(op%tangent(:, i))
            if (.not. ell(i) > 0) return
            op%normal(:, i) = op%orientation*[op%tangent(2, i), -op%tangent(1, i)] &
                /ell(i)
            op%jac(i) = rz(1, i)*ell(i)
        end do
        ! Kress weights R_k for theta_i - theta_j = 2 pi k/nt
        allocate (kress(0:nt - 1))
        do k = 0, nt - 1
            kress(k) = -(pi/(nt/2)**2)*cos(pi*k)
            do j = 1, nt/2 - 1
                kress(k) = kress(k) - (2*pi/(nt/2))*cos(2*pi*j*k/nt)/j
            end do
        end do
        ts = tm_log_split_limit(op%n)
        allocate (op%single(nt, nt), op%double(nt, nt))
        call assemble(op, second, ell, kress, ts)
        allocate (op%factors(nt, nt), op%pivots(nt))
        op%factors = -op%double
        do i = 1, nt
            op%factors(i, i) = op%factors(i, i) + 0.5_dp
        end do
        call dgetrf(nt, nt, op%factors, nt, op%pivots, info)
        status = TMNYS_SINGULAR
        if (info /= 0) return
        status = TMNYS_OK
    end subroutine

    subroutine assemble(op, second, ell, kress, ts)
        type(toroidal_mode_nystrom_t), intent(inout) :: op
        real(dp), intent(in) :: second(:, :), ell(:), kress(0:), ts
        real(dp) :: c, dc(4), s, ds(4), g, dg(4), t, tau, lg, dist, nj(2), xy(2)
        real(dp) :: ad, bs, bd, h, curv
        integer :: nt, i, j, k
        nt = op%nt
        h = 2*pi/nt
        !$omp parallel do default(shared) schedule(static) private(j, k, c, dc, &
        !$omp s, ds, g, dg, t, tau, lg, dist, nj, xy, ad, bs, bd, curv)
        do i = 1, nt
            do j = 1, nt
                k = modulo(i - j, nt)
                tau = h*k
                nj = op%normal(:, j)
                xy = op%rz(:, j) - op%rz(:, i)
                t = sum(xy**2)/(4*op%rz(1, i)*op%rz(1, j))
                if (i == j) then
                    call tm_green_log_split_gradient(op%n, op%rz(1, i), op%rz(2, i), &
                        op%rz(1, i), op%rz(2, i), c, dc, s, ds)
                    ! n_y . (y - x)/d^2 -> -(X'' . n)/(2 l^2) along the curve
                    curv = -dot_product(second(:, i), nj)/(2*ell(i)**2)
                    ad = dot_product(nj, dc(3:4))
                    bs = s - c*log(ell(i))
                    bd = -c*curv + dot_product(nj, ds(3:4)) - ad*log(ell(i))
                else
                    dist = sqrt(sum(xy**2))
                    if (t < ts) then
                        call tm_green_log_split_gradient(op%n, op%rz(1, i), &
                            op%rz(2, i), op%rz(1, j), op%rz(2, j), c, dc, s, ds)
                        g = -log(dist)*c + s
                        dg(3:4) = -log(dist)*dc(3:4) - c*xy/dist**2 + ds(3:4)
                    else
                        call tm_green_gradient(op%n, op%rz(1, i), op%rz(2, i), &
                            op%rz(1, j), op%rz(2, j), g, dg)
                        call log_coefficient(op%n, op%rz(:, i), op%rz(:, j), t, c, &
                            dc(3:4))
                    end if
                    ad = dot_product(nj, dc(3:4))
                    lg = 0.5_dp*log(4*sin(tau/2)**2)
                    bs = g + lg*c
                    bd = dot_product(nj, dg(3:4)) + lg*ad
                end if
                op%single(i, j) = (-0.5_dp*kress(k)*c + h*bs)*op%jac(j)
                op%double(i, j) = (-0.5_dp*kress(k)*ad + h*bd)*op%jac(j)
            end do
        end do
        !$omp end parallel do
    end subroutine

    subroutine log_coefficient(n, x, y, t, c, dc)
        ! c = P_{n-1/2}(1 + 2 t)/(2 pi sqrt(R R')), the coefficient of -ln d
        ! in G_n away from coincidence, and its gradient in y = (R', Z').
        integer, intent(in) :: n
        real(dp), intent(in) :: x(2), y(2), t
        real(dp), intent(out) :: c, dc(2)
        real(dp) :: w, p, dp_, dt(2)
        w = 0.5_dp/(pi*sqrt(x(1)*y(1)))
        p = toroidal_p(n, 0, 1 + 2*t)
        dp_ = toroidal_p_derivative(n, 0, 1 + 2*t)
        dt = [(y(1) - x(1))/(2*x(1)*y(1)) - t/y(1), (y(2) - x(2))/(2*x(1)*y(1))]
        c = w*p
        dc = [-0.5_dp*c/y(1), 0.0_dp] + 2*w*dp_*dt
    end subroutine

    subroutine exterior_neumann_one(op, g, u, status)
        ! u on the curve from the Neumann data g = du/dn (n out of the
        ! enclosed region) of the mode n exterior field.
        type(toroidal_mode_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: g(:)
        real(dp), intent(out) :: u(:)
        integer, intent(out) :: status
        real(dp) :: uu(size(u), 1)
        call exterior_neumann_many(op, reshape(g, [size(g), 1]), uu, status)
        u = uu(:, 1)
    end subroutine

    subroutine exterior_neumann_many(op, g, u, status)
        ! The same for the columns of g(nt, k).
        type(toroidal_mode_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: g(:, :)
        real(dp), intent(out) :: u(:, :)
        integer, intent(out) :: status
        integer :: info
        status = TMNYS_BAD_INPUT
        if (.not. allocated(op%factors)) return
        if (size(g, 1) /= op%nt .or. any(shape(u) /= shape(g))) return
        u = -matmul(op%single, g)
        call dgetrs('N', op%nt, size(g, 2), op%factors, op%nt, op%pivots, u, op%nt, &
            info)
        status = TMNYS_SINGULAR
        if (info /= 0) return
        status = TMNYS_OK
    end subroutine

    subroutine toroidal_mode_nystrom_solve(op, rhs, x, status, transposed)
        ! x(:, k) = A^-1 rhs(:, k) with A = 1/2 - K from the factors of the
        ! build, or A^-T rhs(:, k) if transposed (adjoint of the exterior
        ! solve in shape derivatives of energies).
        type(toroidal_mode_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: rhs(:, :)
        real(dp), intent(out) :: x(:, :)
        integer, intent(out) :: status
        logical, intent(in), optional :: transposed
        character :: trans
        integer :: info
        status = TMNYS_BAD_INPUT
        if (.not. allocated(op%factors)) return
        if (size(rhs, 1) /= op%nt .or. any(shape(x) /= shape(rhs))) return
        trans = 'N'
        if (present(transposed)) then
            if (transposed) trans = 'T'
        end if
        x = rhs
        call dgetrs(trans, op%nt, size(x, 2), op%factors, op%nt, op%pivots, x, &
            op%nt, info)
        status = TMNYS_SINGULAR
        if (info /= 0) return
        status = TMNYS_OK
    end subroutine

    subroutine toroidal_mode_nystrom_surface_gradient(op, u, grad, status)
        ! Meridional surface gradient (R, Z components) u_theta/l^2 dX/dtheta.
        type(toroidal_mode_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: u(:)
        real(dp), intent(out) :: grad(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: ut(:)
        integer :: i
        status = TMNYS_BAD_INPUT
        if (size(u) /= op%nt .or. size(grad, 1) /= 2 .or. size(grad, 2) /= op%nt) return
        ut = matmul(toroidal_nystrom_periodic_derivative(op%nt), u)
        do i = 1, op%nt
            grad(:, i) = ut(i)*op%tangent(:, i)/sum(op%tangent(:, i)**2)
        end do
        status = TMNYS_OK
    end subroutine

    subroutine toroidal_mode_nystrom_shape_derivatives(op, which, lam, mu, grad, hess, &
            jac_right, jac_left, status)
        ! Exact derivatives in the curve points rz(2, nt) of the assembled
        ! operator A = S (which = TMNYS_SINGLE_LAYER) or K (TMNYS_DOUBLE_LAYER):
        !     grad(c, k) = d(lam^T A mu)/d rz(c, k),
        !     hess(c, k, c', k') = d^2(lam^T A mu)/d rz(c, k) d rz(c', k'),
        !     jac_right(i, c, k) = d(A mu)_i/d rz(c, k),
        !     jac_left(j, c, k) = d(A^T lam)_j/d rz(c, k).
        ! The orientation and the branch of each pair (log split or Q) are
        ! those of the assembled operator.
        type(toroidal_mode_nystrom_t), intent(in) :: op
        integer, intent(in) :: which
        real(dp), intent(in) :: lam(:), mu(:)
        real(dp), intent(out), optional :: grad(:, :), hess(:, :, :, :)
        real(dp), intent(out), optional :: jac_right(:, :, :), jac_left(:, :, :)
        integer, intent(out) :: status
        real(dp), allocatable :: gp(:, :, :), hp(:, :, :), gself(:, :), hself(:, :)
        real(dp), allocatable :: m(:, :), ge(:), he(:, :), je(:, :), w(:, :)
        integer :: nt, i, j, a, b, ne
        integer :: pv(6), sv(5)
        status = TMNYS_BAD_INPUT
        nt = op%nt
        if (.not. allocated(op%single)) return
        if (which /= TMNYS_SINGLE_LAYER .and. which /= TMNYS_DOUBLE_LAYER) return
        if (size(lam) /= nt .or. size(mu) /= nt) return
        if (present(grad)) then
            if (any(shape(grad) /= [2, nt])) return
        end if
        if (present(hess)) then
            if (any(shape(hess) /= [2, nt, 2, nt])) return
        end if
        if (present(jac_right)) then
            if (any(shape(jac_right) /= [nt, 2, nt])) return
        end if
        if (present(jac_left)) then
            if (any(shape(jac_left) /= [nt, 2, nt])) return
        end if
        call entry_derivatives(op, which, gp, hp, gself, hself)
        ! extended variables e = (rz, X', X'') in (component, point) order
        ne = 6*nt
        if (present(grad) .or. present(hess)) then
            allocate (ge(ne), source=0.0_dp)
            if (present(hess)) allocate (he(ne, ne), source=0.0_dp)
            do j = 1, nt
                do i = 1, nt
                    if (i == j) then
                        sv = self_vars(i, nt)
                        do a = 1, 5
                            ge(sv(a)) = ge(sv(a)) + lam(i)*mu(i)*gself(a, i)
                        end do
                        if (present(hess)) then
                            do b = 1, 5
                                do a = 1, 5
                                    he(sv(a), sv(b)) = he(sv(a), sv(b)) &
                                        + lam(i)*mu(i)*hself(sym_index(a, b), i)
                                end do
                            end do
                        end if
                        cycle
                    end if
                    pv = pair_vars(i, j, nt)
                    do a = 1, 6
                        ge(pv(a)) = ge(pv(a)) + lam(i)*mu(j)*gp(a, i, j)
                    end do
                    if (present(hess)) then
                        do b = 1, 6
                            do a = 1, 6
                                he(pv(a), pv(b)) = he(pv(a), pv(b)) &
                                    + lam(i)*mu(j)*hp(sym_index(a, b), i, j)
                            end do
                        end do
                    end if
                end do
            end do
        end if
        m = extension(nt)
        if (present(grad)) grad = reshape(matmul(ge, m), [2, nt])
        if (present(hess)) then
            w = matmul(he, m)
            hess = reshape(matmul(transpose(m), w), [2, nt, 2, nt])
        end if
        if (present(jac_right)) then
            allocate (je(nt, ne), source=0.0_dp)
            !$omp parallel do default(shared) private(j, pv, sv, a) schedule(static)
            do i = 1, nt
                do j = 1, nt
                    if (i == j) then
                        sv = self_vars(i, nt)
                        je(i, sv) = je(i, sv) + mu(i)*gself(:, i)
                    else
                        pv = pair_vars(i, j, nt)
                        do a = 1, 6
                            je(i, pv(a)) = je(i, pv(a)) + mu(j)*gp(a, i, j)
                        end do
                    end if
                end do
            end do
            !$omp end parallel do
            jac_right = reshape(matmul(je, m), [nt, 2, nt])
            deallocate (je)
        end if
        if (present(jac_left)) then
            allocate (je(nt, ne), source=0.0_dp)
            !$omp parallel do default(shared) private(i, pv, sv, a) schedule(static)
            do j = 1, nt
                do i = 1, nt
                    if (i == j) then
                        sv = self_vars(j, nt)
                        je(j, sv) = je(j, sv) + lam(j)*gself(:, j)
                    else
                        pv = pair_vars(i, j, nt)
                        do a = 1, 6
                            je(j, pv(a)) = je(j, pv(a)) + lam(i)*gp(a, i, j)
                        end do
                    end if
                end do
            end do
            !$omp end parallel do
            jac_left = reshape(matmul(je, m), [nt, 2, nt])
        end if
        status = TMNYS_OK
    end subroutine

    ! Module procedures, not internal ones: nvfortran 26.3 emits invalid IR for
    ! host-associated internal functions called inside these OpenMP loops.
    pure function pair_vars(ii, jj, nt) result(idx)
        ! (xr, xz) at ii, (yr, yz) and (tr, tz) at jj
        integer, intent(in) :: ii, jj, nt
        integer :: idx(6)
        idx = [2*ii - 1, 2*ii, 2*jj - 1, 2*jj, 2*nt + 2*jj - 1, 2*nt + 2*jj]
    end function

    pure function self_vars(ii, nt) result(idx)
        ! xr, (tr, tz) and (sr, sz) at ii
        integer, intent(in) :: ii, nt
        integer :: idx(5)
        idx = [2*ii - 1, 2*nt + 2*ii - 1, 2*nt + 2*ii, 4*nt + 2*ii - 1, 4*nt + 2*ii]
    end function

    pure integer function sym_index(a, b)
        ! position of the Hessian entry (a, b) in the generated upper triangle
        integer, intent(in) :: a, b
        integer :: lo, hi
        lo = min(a, b); hi = max(a, b)
        sym_index = hi*(hi - 1)/2 + lo
    end function

    function extension(nt) result(m)
        ! e = m rz for e = (rz, D rz, D^2 rz), each in (component, point) order
        integer, intent(in) :: nt
        real(dp) :: m(6*nt, 2*nt)
        real(dp), allocatable :: d(:, :), d2(:, :)
        integer :: c, k, l
        d = toroidal_nystrom_periodic_derivative(nt)
        d2 = matmul(d, d)
        m = 0
        do l = 1, nt
            do c = 1, 2
                m(2*l - 2 + c, 2*l - 2 + c) = 1
                do k = 1, nt
                    m(2*nt + 2*k - 2 + c, 2*l - 2 + c) = d(k, l)
                    m(4*nt + 2*k - 2 + c, 2*l - 2 + c) = d2(k, l)
                end do
            end do
        end do
    end function

    subroutine entry_derivatives(op, which, gp, hp, gself, hself)
        ! Gradients and Hessians (upper triangle) of the entries of S or K:
        ! gp(:, i, j), hp(:, i, j) for i /= j in (xr_i, xz_i, yr_j, yz_j,
        ! tr_j, tz_j), gself(:, i), hself(:, i) in (xr_i, tr_i, tz_i, sr_i, sz_i).
        type(toroidal_mode_nystrom_t), intent(in) :: op
        integer, intent(in) :: which
        real(dp), allocatable, intent(out) :: gp(:, :, :), hp(:, :, :), gself(:, :), &
            hself(:, :)
        real(dp), allocatable :: rz(:, :), tg(:, :), sc(:, :), d(:, :), kress(:)
        real(dp) :: p0(0:op%n), r0(0:op%n), pt(0:3), qt(0:3), v(56), t, lg, h, ts
        integer :: nt, i, j, k, off, l
        nt = op%nt
        h = 2*pi/nt
        rz = op%rz
        tg = op%tangent
        d = toroidal_nystrom_periodic_derivative(nt)
        sc = transpose(matmul(d, transpose(tg)))
        allocate (kress(0:nt - 1))
        do k = 0, nt - 1
            kress(k) = -(pi/(nt/2)**2)*cos(pi*k)
            do l = 1, nt/2 - 1
                kress(k) = kress(k) - (2*pi/(nt/2))*cos(2*pi*l*k/nt)/l
            end do
        end do
        ts = tm_log_split_limit(op%n)
        call toroidal_q_log_split(op%n, 1 + epsilon(1.0_dp), p0, r0)
        allocate (gp(6, nt, nt), hp(21, nt, nt), gself(5, nt), hself(15, nt))
        off = 0
        if (which == TMNYS_DOUBLE_LAYER) off = 28
        !$omp parallel do default(shared) schedule(static) private(j, k, t, lg, pt, qt, v)
        do i = 1, nt
            do j = 1, nt
                if (i == j) then
                    call tm_nystrom_self_entries(rz(1, i), tg(1, i), tg(2, i), sc(1, &
                        i), sc(2, i), p0(op%n), r0(op%n), kress(0), h, op%orientation, &
                        v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
                        v(11), v(12), v(13), v(14), v(15), v(16), v(17), v(18), v(19), &
                        v(20), v(21), v(22), v(23), v(24), v(25), v(26), v(27), v(28), &
                        v(29), v(30), v(31), v(32), v(33), v(34), v(35), v(36), v(37), &
                        v(38), v(39), v(40), v(41), v(42))
                    if (which == TMNYS_DOUBLE_LAYER) then
                        gself(:, i) = v(23:27); hself(:, i) = v(28:42)
                    else
                        gself(:, i) = v(2:6); hself(:, i) = v(7:21)
                    end if
                    cycle
                end if
                k = modulo(i - j, nt)
                t = ((rz(1, j) - rz(1, i))**2 + (rz(2, j) - rz(2, i))**2) &
                    /(4*rz(1, i)*rz(1, j))
                lg = 0.5_dp*log(4*sin(h*k/2)**2)
                call kernel_jets(op%n, t, t < ts, pt, qt)
                call tm_nystrom_pair_entries(rz(1, i), rz(2, i), rz(1, j), rz(2, j), &
                    tg(1, j), tg(2, j), t, pt(0), pt(1), pt(2), pt(3), qt(0), qt(1), &
                    qt(2), qt(3), kress(k), lg, h, op%orientation, v(1), v(2), v(3), &
                    v(4), v(5), v(6), v(7), v(8), v(9), v(10), v(11), v(12), v(13), &
                    v(14), v(15), v(16), v(17), v(18), v(19), v(20), v(21), v(22), &
                    v(23), v(24), v(25), v(26), v(27), v(28), v(29), v(30), v(31), &
                    v(32), v(33), v(34), v(35), v(36), v(37), v(38), v(39), v(40), &
                    v(41), v(42), v(43), v(44), v(45), v(46), v(47), v(48), v(49), &
                    v(50), v(51), v(52), v(53), v(54), v(55), v(56))
                gp(:, i, j) = v(off + 2:off + 7)
                hp(:, i, j) = v(off + 8:off + 28)
            end do
        end do
        !$omp end parallel do
    end subroutine

    pure subroutine kernel_jets(n, t, split, pt, qt)
        ! t derivatives 0..3 of p(t) = P_{n-1/2}(1+2t) and q(t) = Q_{n-1/2}(1+2t),
        ! from the log split q = -ln(t) p/2 + r (split) or from Q, Q' and the
        ! Legendre equation (x^2-1) Q'' = -2x Q' + lam Q differentiated once.
        integer, intent(in) :: n
        real(dp), intent(in) :: t
        logical, intent(in) :: split
        real(dp), intent(out) :: pt(0:3), qt(0:3)
        real(dp) :: pj(0:3, 0:n), rj(0:3, 0:n), x, lam, gap, q(0:n), dq(0:n), qx(0:3)
        real(dp) :: lt(0:3), rt(0:3)
        integer, parameter :: binom(0:3, 0:3) = reshape([1, 0, 0, 0, 1, 1, 0, 0, &
            1, 2, 1, 0, 1, 3, 3, 1], [4, 4])
        integer :: k, mm
        x = 1 + 2*t
        call toroidal_q_log_split_jet(n, x, 3, pj, rj)
        do k = 0, 3
            pt(k) = 2.0_dp**k*pj(k, n)
            rt(k) = 2.0_dp**k*rj(k, n)
        end do
        if (split) then
            ! (ln t)^(m) = (-1)^(m-1) (m-1)!/t^m
            lt = [log(t), 1/t, -1/t**2, 2/t**3]
            do k = 0, 3
                qt(k) = rt(k)
                do mm = 0, k
                    qt(k) = qt(k) - 0.5_dp*binom(mm, k)*lt(mm)*pt(k - mm)
                end do
            end do
        else
            call toroidal_q_sequence(n, x, q, dq)
            lam = real(n, dp)**2 - 0.25_dp
            gap = (x - 1)*(x + 1)
            qx(0) = q(n); qx(1) = dq(n)
            qx(2) = (-2*x*qx(1) + lam*qx(0))/gap
            qx(3) = (-4*x*qx(2) - (2 - lam)*qx(1))/gap
            do k = 0, 3
                qt(k) = 2.0_dp**k*qx(k)
            end do
        end if
    end subroutine
end module
