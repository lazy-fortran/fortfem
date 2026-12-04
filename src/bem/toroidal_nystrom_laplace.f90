module fortfem_toroidal_nystrom
    ! High-order Nystrom discretisation of the Laplace single- and double-layer
    ! potentials on a smooth toroidal surface, after Malhotra et al., J. Comput.
    ! Phys. 397 (2019) 108791 and Plasma Phys. Control. Fusion 62 (2020) 024004.
    !
    ! The surface X(theta, zeta) of nfp identical field periods is sampled on a
    ! uniform grid of one period, nt points in theta in [0, 2 pi) and np points
    ! in zeta in [0, 2 pi/nfp); the other periods follow by rotation about z.
    ! An integral over the surface splits with the partition of unity
    ! eta(rho), rho the distance to the target in grid units over r0: the
    ! smooth part (1 - eta) K takes the trapezoidal rule on the grid, the
    ! singular part eta K a polar rule about the target (Gauss-Legendre in the
    ! radius, whose Jacobian cancels the 1/r singularity, trapezoidal in the
    ! angle), with density and geometry from local Lagrange interpolation.
    !
    ! Exterior Neumann problem: u harmonic outside the surface, single valued,
    ! decaying, du/dn = g with n pointing out of the enclosed region. Green's
    ! representation u = D u - S g outside and the jump of the double layer
    ! give on the surface
    !     (1/2 - K) u = -S g,
    ! with S, K the single- and double-layer operators. The same identity
    ! read the other way is the exterior Dirichlet-to-Neumann map
    !     g = Lambda u,   Lambda = -S^-1 (1/2 - K),
    ! which closes a Galerkin interior problem on the surface. The operators are
    ! stored summed over the field periods, which is exact for data with the
    ! period symmetry of the surface.
    use fortfem_kinds, only: dp
    use fortnum_quadrature, only: gauss_legendre
    use fortfem_generated_nystrom_laplace_kernels, only: nystrom_laplace_kernels
    use fortfem_generated_nystrom_partition_of_unity, only: &
        nystrom_partition_of_unity
    implicit none
    private
    public :: toroidal_nystrom_t, toroidal_nystrom_build
    public :: toroidal_nystrom_exterior_neumann, toroidal_nystrom_surface_gradient
    public :: toroidal_nystrom_exterior_dirichlet, toroidal_nystrom_dirichlet_to_neumann
    public :: toroidal_nystrom_periodic_derivative
    public :: TNYS_OK, TNYS_BAD_INPUT, TNYS_SINGULAR

    integer, parameter :: TNYS_OK = 0, TNYS_BAD_INPUT = 1, TNYS_SINGULAR = 2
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

    type :: toroidal_nystrom_t
        integer :: nt = 0, np = 0, nfp = 1, nz = 0, n1 = 0
        ! +1 if d/dtheta x d/dzeta points out of the enclosed region, else -1
        real(dp) :: ht = 0, hz = 0, orientation = 1
        ! points, tangents d/dtheta and d/dzeta, outward unit normal and area
        ! element of one period, point k = i + (j - 1) nt
        real(dp), allocatable :: x(:, :), xt(:, :), xz(:, :), normal(:, :), jac(:)
        ! single- and double-layer operators summed over the periods (n1, n1)
        real(dp), allocatable :: single(:, :), double(:, :)
        real(dp), allocatable :: factors(:, :)
        integer, allocatable :: pivots(:)
    end type

contains

    subroutine toroidal_nystrom_build(op, x, nt, np, nfp, status, r0, nradial, &
                                      nangle, order)
        ! x(3, nt*np): the surface on the grid of one period (m). r0 the patch
        ! radius in grid units (default min(10, (min(nt, nz) - order)/2)),
        ! nradial, nangle the polar rule (default 16, 40) and order the
        ! Lagrange stencil (default 10). The trapezoidal error of the smooth
        ! part falls with r0, the polar and interpolation errors with the
        ! rule and the order; the cost of the polar part grows like
        ! nradial nangle order^2.
        type(toroidal_nystrom_t), intent(out) :: op
        real(dp), intent(in) :: x(:, :)
        integer, intent(in) :: nt, np, nfp
        integer, intent(out) :: status
        real(dp), intent(in), optional :: r0
        integer, intent(in), optional :: nradial, nangle, order
        real(dp), allocatable :: xf(:, :, :), tf(:, :, :), zf(:, :, :), nf(:, :, :)
        real(dp), allocatable :: jf(:, :), dt(:, :), dz(:, :), gx(:), gw(:)
        real(dp) :: radius, volume, c, s, rot(3, 3)
        integer :: nr, na, q, i, j, p, jf0, info
        status = TNYS_BAD_INPUT
        nr = 16; na = 40; q = 10
        if (present(nradial)) nr = nradial
        if (present(nangle)) na = nangle
        if (present(order)) q = order
        radius = min(10.0_dp, 0.5_dp*(min(nt, np*nfp) - q))
        if (present(r0)) radius = r0
        if (nt < 2*q .or. np < 1 .or. nfp < 1) return
        if (np*nfp < 2*q .or. size(x, 1) /= 3 .or. size(x, 2) /= nt*np) return
        if (radius < 1 .or. 2*radius + q > min(nt, np*nfp)) return
        op%nt = nt; op%np = np; op%nfp = nfp; op%nz = np*nfp; op%n1 = nt*np
        op%ht = 2*pi/nt; op%hz = 2*pi/op%nz
        ! the full torus by rotation, xf(3, nt, nz)
        allocate (xf(3, nt, op%nz), tf(3, nt, op%nz), zf(3, nt, op%nz))
        allocate (nf(3, nt, op%nz), jf(nt, op%nz))
        do p = 0, nfp - 1
            c = cos(2*pi*p/nfp); s = sin(2*pi*p/nfp)
            rot = reshape([c, s, 0.0_dp, -s, c, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
            do j = 1, np
                jf0 = p*np + j
                do i = 1, nt
                    xf(:, i, jf0) = matmul(rot, x(:, i + (j - 1)*nt))
                end do
            end do
        end do
        dt = periodic_derivative(nt)
        dz = periodic_derivative(op%nz)
        do i = 1, 3
            tf(i, :, :) = matmul(dt, xf(i, :, :))
            zf(i, :, :) = transpose(matmul(dz, transpose(xf(i, :, :))))
        end do
        volume = 0
        do j = 1, op%nz
            do i = 1, nt
                nf(:, i, j) = cross(tf(:, i, j), zf(:, i, j))
                jf(i, j) = norm2(nf(:, i, j))
                if (jf(i, j) <= 0) return
                nf(:, i, j) = nf(:, i, j)/jf(i, j)
                volume = volume + dot_product(xf(:, i, j), nf(:, i, j))*jf(i, j)
            end do
        end do
        ! orient n out of the enclosed region (positive enclosed volume)
        if (volume < 0) then
            nf = -nf; op%orientation = -1
        end if
        allocate (op%x(3, op%n1), op%xt(3, op%n1), op%xz(3, op%n1))
        allocate (op%normal(3, op%n1), op%jac(op%n1))
        do j = 1, np
            do i = 1, nt
                op%x(:, i + (j - 1)*nt) = xf(:, i, j)
                op%xt(:, i + (j - 1)*nt) = tf(:, i, j)
                op%xz(:, i + (j - 1)*nt) = zf(:, i, j)
                op%normal(:, i + (j - 1)*nt) = nf(:, i, j)
                op%jac(i + (j - 1)*nt) = jf(i, j)
            end do
        end do
        allocate (gx(nr), gw(nr))
        call gauss_legendre(nr, gx, gw)
        gx = (gx + 1)/2; gw = gw/2
        allocate (op%single(op%n1, op%n1), op%double(op%n1, op%n1))
        call assemble(op, xf, tf, zf, nf, jf, radius, gx, gw, na, q)
        allocate (op%factors(op%n1, op%n1), op%pivots(op%n1))
        op%factors = -op%double
        do i = 1, op%n1
            op%factors(i, i) = op%factors(i, i) + 0.5_dp
        end do
        call dgetrf(op%n1, op%n1, op%factors, op%n1, op%pivots, info)
        status = TNYS_SINGULAR
        if (info /= 0) return
        status = TNYS_OK
    end subroutine

    subroutine assemble(op, xf, tf, zf, nf, jf, r0, gx, gw, na, q)
        ! Rows: targets of period 0. Columns: grid points of period 0, each
        ! collecting its rotated copies in all periods. The polar nodes sit
        ! at the same grid offsets about every target, so their Lagrange
        ! weights, stencil offsets and quadrature weights are computed once.
        type(toroidal_nystrom_t), intent(inout) :: op
        real(dp), intent(in) :: xf(:, :, :), tf(:, :, :), zf(:, :, :), nf(:, :, :)
        real(dp), intent(in) :: jf(:, :), r0, gx(:), gw(:)
        integer, intent(in) :: na, q
        real(dp), allocatable :: an(:, :, :), wi(:, :), wj(:, :), wpol(:)
        integer, allocatable :: oi(:), oj(:)
        real(dp) :: x0(3), y(3), ay(3), r(3), g, dg, eta, rho, w, pi_, pj, alpha, ja
        real(dp) :: wij, row(6, q)
        integer :: k0, i0, j0, i, j, di, dj, col, a, b, mi, mj, ii, jj, node, nnode
        integer :: nt, nz
        nt = op%nt; nz = op%nz
        ! area-weighted outward normal dX/dtheta x dX/dzeta on the full grid
        allocate (an(3, nt, nz))
        do j = 1, nz
            do i = 1, nt
                an(:, i, j) = nf(:, i, j)*jf(i, j)
            end do
        end do
        nnode = na*size(gx)
        allocate (wi(q, nnode), wj(q, nnode), wpol(nnode), oi(nnode), oj(nnode))
        node = 0
        do a = 1, na
            alpha = 2*pi*(a - 1)/na
            do b = 1, size(gx)
                node = node + 1
                call nystrom_partition_of_unity(gx(b), eta)
                pi_ = r0*gx(b)*cos(alpha); pj = r0*gx(b)*sin(alpha)
                oi(node) = floor(pi_) - q/2 + 1; oj(node) = floor(pj) - q/2 + 1
                call lagrange_weights(pi_ - oi(node), q, wi(:, node))
                call lagrange_weights(pj - oj(node), q, wj(:, node))
                ! d theta d zeta = ht hz r0^2 rho d rho d alpha
                wpol(node) = op%ht*op%hz*r0*r0*gx(b)*gw(b)*(2*pi/na)*eta
            end do
        end do
        op%single = 0; op%double = 0
        !$omp parallel do default(shared) schedule(dynamic, 8) private(k0, i0, j0, &
        !$omp i, j, di, dj, col, node, mi, mj, ii, jj, x0, y, ay, r, g, dg, eta, &
        !$omp rho, w, ja, wij, row)
        do k0 = 1, op%n1
            i0 = mod(k0 - 1, nt) + 1; j0 = (k0 - 1)/nt + 1
            x0 = xf(:, i0, j0)
            ! smooth part (1 - eta) K by the trapezoidal rule
            do j = 1, nz
                dj = wrap(j - j0, nz)
                col = (mod(j - 1, op%np))*nt
                do i = 1, nt
                    di = wrap(i - i0, nt)
                    rho = sqrt(real(di*di + dj*dj, dp))/r0
                    eta = 0
                    if (rho < 1) call nystrom_partition_of_unity(rho, eta)
                    if (eta >= 1) cycle
                    r = x0 - xf(:, i, j)
                    call nystrom_laplace_kernels(r(1), r(2), r(3), nf(1, i, j), &
                                                 nf(2, i, j), nf(3, i, j), g, dg)
                    w = (1 - eta)*op%ht*op%hz*jf(i, j)
                    op%single(k0, col + i) = op%single(k0, col + i) + w*g
                    op%double(k0, col + i) = op%double(k0, col + i) + w*dg
                end do
            end do
            ! singular part eta K by the polar rule about the target
            do node = 1, nnode
                ! position and area normal by the tensor stencil, theta first
                do mj = 1, q
                    jj = modulo(j0 + oj(node) + mj - 2, nz) + 1
                    row(:, mj) = 0
                    do mi = 1, q
                        ii = modulo(i0 + oi(node) + mi - 2, nt) + 1
                        row(1:3, mj) = row(1:3, mj) + wi(mi, node)*xf(:, ii, jj)
                        row(4:6, mj) = row(4:6, mj) + wi(mi, node)*an(:, ii, jj)
                    end do
                end do
                y = matmul(row(1:3, :), wj(:, node))
                ay = matmul(row(4:6, :), wj(:, node))
                ja = norm2(ay)
                r = x0 - y
                call nystrom_laplace_kernels(r(1), r(2), r(3), ay(1)/ja, ay(2)/ja, &
                                             ay(3)/ja, g, dg)
                w = wpol(node)*ja
                do mj = 1, q
                    jj = modulo(j0 + oj(node) + mj - 2, nz) + 1
                    col = (mod(jj - 1, op%np))*nt
                    do mi = 1, q
                        ii = modulo(i0 + oi(node) + mi - 2, nt) + 1
                        wij = w*wi(mi, node)*wj(mj, node)
                        op%single(k0, col + ii) = op%single(k0, col + ii) + wij*g
                        op%double(k0, col + ii) = op%double(k0, col + ii) + wij*dg
                    end do
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine

    subroutine toroidal_nystrom_exterior_neumann(op, g, u, status)
        ! u on the grid of one period from the Neumann data g = du/dn there,
        ! both with the period symmetry of the surface.
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: g(:)
        real(dp), intent(out) :: u(:)
        integer, intent(out) :: status
        real(dp), allocatable :: rhs(:, :)
        integer :: info
        status = TNYS_BAD_INPUT
        if (.not. allocated(op%factors)) return
        if (size(g) /= op%n1 .or. size(u) /= op%n1) return
        allocate (rhs(op%n1, 1))
        rhs(:, 1) = -matmul(op%single, g)
        call dgetrs('N', op%n1, 1, op%factors, op%n1, op%pivots, rhs, op%n1, info)
        status = TNYS_SINGULAR
        if (info /= 0) return
        u = rhs(:, 1)
        status = TNYS_OK
    end subroutine

    subroutine toroidal_nystrom_exterior_dirichlet(op, u, g, status)
        ! The normal derivative g = du/dn on the grid of one period of the
        ! decaying exterior harmonic u with the given trace, both with the
        ! period symmetry of the surface.
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: u(:)
        real(dp), intent(out) :: g(:)
        integer, intent(out) :: status
        real(dp), allocatable :: lam(:, :)
        status = TNYS_BAD_INPUT
        if (size(u) /= op%n1 .or. size(g) /= op%n1) return
        call toroidal_nystrom_dirichlet_to_neumann(op, lam, status)
        if (status /= TNYS_OK) return
        g = matmul(lam, u)
    end subroutine

    subroutine toroidal_nystrom_dirichlet_to_neumann(op, lam, status)
        ! Lambda (n1, n1) with du/dn = Lambda u on the grid of one period,
        ! from the factored single layer: S Lambda = -(1/2 - K).
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), allocatable, intent(out) :: lam(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: sf(:, :)
        integer, allocatable :: piv(:)
        integer :: i, info
        status = TNYS_BAD_INPUT
        if (.not. allocated(op%single)) return
        allocate (sf(op%n1, op%n1), piv(op%n1), lam(op%n1, op%n1))
        sf = op%single
        lam = op%double
        do i = 1, op%n1
            lam(i, i) = lam(i, i) - 0.5_dp
        end do
        call dgetrf(op%n1, op%n1, sf, op%n1, piv, info)
        status = TNYS_SINGULAR
        if (info /= 0) return
        call dgetrs('N', op%n1, op%n1, sf, op%n1, piv, lam, op%n1, info)
        if (info /= 0) return
        status = TNYS_OK
    end subroutine

    subroutine toroidal_nystrom_surface_gradient(op, u, grad, status)
        ! Surface gradient (3, n1) of a period-symmetric u on the grid.
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: u(:)
        real(dp), intent(out) :: grad(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: uu(:, :), ut(:, :), uz(:, :)
        real(dp) :: gtt, gtz, gzz, det, at, az
        integer :: k
        status = TNYS_BAD_INPUT
        if (size(u) /= op%n1 .or. size(grad, 1) /= 3 .or. size(grad, 2) /= op%n1) return
        uu = reshape(u, [op%nt, op%np])
        ut = matmul(periodic_derivative(op%nt), uu)
        ! within one period zeta spans 2 pi/nfp: d/dzeta = nfp d/d(nfp zeta)
        uz = op%nfp*transpose(matmul(periodic_derivative(op%np), transpose(uu)))
        do k = 1, op%n1
            gtt = dot_product(op%xt(:, k), op%xt(:, k))
            gtz = dot_product(op%xt(:, k), op%xz(:, k))
            gzz = dot_product(op%xz(:, k), op%xz(:, k))
            det = gtt*gzz - gtz*gtz
            associate (dut => ut(mod(k - 1, op%nt) + 1, (k - 1)/op%nt + 1), &
                       duz => uz(mod(k - 1, op%nt) + 1, (k - 1)/op%nt + 1))
                at = (gzz*dut - gtz*duz)/det
                az = (gtt*duz - gtz*dut)/det
            end associate
            grad(:, k) = at*op%xt(:, k) + az*op%xz(:, k)
        end do
        status = TNYS_OK
    end subroutine

    function toroidal_nystrom_periodic_derivative(n) result(d)
        ! periodic_derivative for the grids of other modules
        integer, intent(in) :: n
        real(dp) :: d(n, n)
        d = periodic_derivative(n)
    end function

    function periodic_derivative(n) result(d)
        ! Spectral derivative on n equispaced points of [0, 2 pi): entries
        ! (-1)^(i-j)/2 cot((i-j) h/2) for even n, csc for odd n; the Nyquist
        ! mode of even n is dropped.
        integer, intent(in) :: n
        real(dp) :: d(n, n), h, t
        integer :: i, j
        h = 2*pi/n
        d = 0
        do j = 1, n
            do i = 1, n
                if (i == j) cycle
                t = (i - j)*h/2
                if (mod(n, 2) == 0) then
                    d(i, j) = 0.5_dp*(-1)**(i - j)/tan(t)
                else
                    d(i, j) = 0.5_dp*(-1)**(i - j)/sin(t)
                end if
            end do
        end do
    end function

    pure subroutine lagrange_weights(s, q, w)
        ! Weights of the q nodes 0, ..., q - 1 for the value at s.
        real(dp), intent(in) :: s
        integer, intent(in) :: q
        real(dp), intent(out) :: w(q)
        integer :: k, m
        do k = 1, q
            w(k) = 1
            do m = 1, q
                if (m /= k) w(k) = w(k)*(s - (m - 1))/real(k - m, dp)
            end do
        end do
    end subroutine

    pure integer function wrap(d, n)
        integer, intent(in) :: d, n
        wrap = modulo(d + n/2, n) - n/2
    end function

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function
end module
