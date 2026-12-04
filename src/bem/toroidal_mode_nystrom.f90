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
    use fortfem_kinds, only: dp
    use fortfem_toroidal_mode_kernel, only: tm_green_gradient, &
        tm_green_log_split_gradient, tm_log_split_limit
    use fortnum_special_toroidal, only: toroidal_p, toroidal_p_derivative
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_periodic_derivative
    implicit none
    private
    public :: toroidal_mode_nystrom_t, toroidal_mode_nystrom_build
    public :: toroidal_mode_nystrom_exterior_neumann
    public :: toroidal_mode_nystrom_surface_gradient
    public :: TMNYS_OK, TMNYS_BAD_INPUT, TMNYS_SINGULAR

    integer, parameter :: TMNYS_OK = 0, TMNYS_BAD_INPUT = 1, TMNYS_SINGULAR = 2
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
end module
