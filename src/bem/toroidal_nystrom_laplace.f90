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
    use fortfem_generated_nystrom_layer_entries_jvp, only: nystrom_layer_entries_jvp
    use fortfem_generated_nystrom_layer_entries_gradient, only: &
        nystrom_layer_entries_gradient
    use fortfem_generated_nystrom_surface_gradient_point, only: &
        nystrom_surface_gradient_point
    use fortfem_generated_nystrom_surface_gradient_point_jvp, only: &
        nystrom_surface_gradient_point_jvp
    implicit none
    private
    public :: toroidal_nystrom_t, toroidal_nystrom_build
    public :: toroidal_nystrom_exterior_neumann, toroidal_nystrom_surface_gradient
    public :: toroidal_nystrom_exterior_dirichlet, toroidal_nystrom_dirichlet_to_neumann
    public :: toroidal_nystrom_periodic_derivative
    public :: toroidal_nystrom_solve, toroidal_nystrom_operator_jvp
    public :: toroidal_nystrom_solve_many, toroidal_nystrom_operator_jvp_many
    public :: toroidal_nystrom_surface_gradient_jvp, toroidal_nystrom_surface_gradient_jvp_many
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
        subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character, intent(in) :: transa, transb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
            real(dp), intent(inout) :: c(ldc, *)
        end subroutine dgemm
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
        ! full torus (3, nt, nz): points, tangents and area normal, and the
        ! polar pattern of the singular part, kept for the shape derivative
        real(dp), allocatable :: xf(:, :, :), tf(:, :, :), zf(:, :, :), af(:, :, :)
        real(dp), allocatable :: wi(:, :), wj(:, :), wpol(:)
        integer, allocatable :: oi(:), oj(:)
        real(dp) :: r0 = 0
        integer :: q = 0
        ! spectral derivative matrices in theta (nt), zeta over one period (np)
        ! and over the full torus (nz)
        real(dp), allocatable :: dt(:, :), dzp(:, :), dzf(:, :)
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
        op%dt = periodic_derivative(nt)
        op%dzf = periodic_derivative(op%nz)
        op%dzp = periodic_derivative(np)
        dt = op%dt
        dz = op%dzf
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
        ! rows accumulated in contiguous buffers, stored transposed (column k0)
        real(dp), allocatable :: srow(:), drow(:), st(:, :), dtr(:, :)
        integer, allocatable :: oi(:), oj(:)
        real(dp) :: x0(3), y(3), ay(3), r(3), g, dg, eta, rho, w, pi_, pj, alpha, ja
        real(dp) :: wij, row(6, q)
        integer :: k0, i0, j0, i, j, di, dj, col, a, b, mi, mj, ii, jj, node, nnode
        integer, allocatable :: wt(:), wz(:)
        integer :: lo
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
        op%xf = xf; op%tf = tf; op%zf = zf; op%af = an
        op%wi = wi; op%wj = wj; op%wpol = wpol; op%oi = oi; op%oj = oj
        op%r0 = r0; op%q = q
        allocate (st(op%n1, op%n1), dtr(op%n1, op%n1))
        ! wrapped indices of the polar stencils (no integer division per entry)
        lo = -(2*q + ceiling(r0) + 2)
        allocate (wt(lo:nt + 2*q + ceiling(r0) + 2), wz(lo:nz + 2*q + ceiling(r0) + 2))
        do i = lbound(wt, 1), ubound(wt, 1)
            wt(i) = modulo(i, nt) + 1
        end do
        do i = lbound(wz, 1), ubound(wz, 1)
            wz(i) = modulo(i, nz) + 1
        end do
        !$omp parallel default(shared) private(k0, i0, j0, &
        !$omp i, j, di, dj, col, node, mi, mj, ii, jj, x0, y, ay, r, g, dg, eta, &
        !$omp rho, w, ja, wij, row, srow, drow)
        allocate (srow(op%n1), drow(op%n1))
        !$omp do schedule(dynamic, 8)
        do k0 = 1, op%n1
            srow = 0; drow = 0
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
                    srow(col + i) = srow(col + i) + w*g
                    drow(col + i) = drow(col + i) + w*dg
                end do
            end do
            ! singular part eta K by the polar rule about the target
            do node = 1, nnode
                ! position and area normal by the tensor stencil, theta first
                do mj = 1, q
                    jj = wz(j0 + oj(node) + mj - 2)
                    row(:, mj) = 0
                    do mi = 1, q
                        ii = wt(i0 + oi(node) + mi - 2)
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
                    jj = wz(j0 + oj(node) + mj - 2)
                    col = (mod(jj - 1, op%np))*nt
                    do mi = 1, q
                        ii = wt(i0 + oi(node) + mi - 2)
                        wij = w*wi(mi, node)*wj(mj, node)
                        srow(col + ii) = srow(col + ii) + wij*g
                        drow(col + ii) = drow(col + ii) + wij*dg
                    end do
                end do
            end do
            st(:, k0) = srow; dtr(:, k0) = drow
        end do
        !$omp end do
        !$omp end parallel
        op%single = transpose(st)
        op%double = transpose(dtr)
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
        integer :: k
        status = TNYS_BAD_INPUT
        if (size(u) /= op%n1 .or. size(grad, 1) /= 3 .or. size(grad, 2) /= op%n1) return
        uu = reshape(u, [op%nt, op%np])
        ut = matmul(op%dt, uu)
        ! within one period zeta spans 2 pi/nfp: d/dzeta = nfp d/d(nfp zeta)
        uz = op%nfp*transpose(matmul(op%dzp, transpose(uu)))
        do k = 1, op%n1
            associate (dut => ut(mod(k - 1, op%nt) + 1, (k - 1)/op%nt + 1), &
                       duz => uz(mod(k - 1, op%nt) + 1, (k - 1)/op%nt + 1))
                call nystrom_surface_gradient_point(op%xt(1, k), op%xt(2, k), &
                    op%xt(3, k), op%xz(1, k), op%xz(2, k), op%xz(3, k), dut, duz, &
                    grad(1, k), grad(2, k), grad(3, k))
            end associate
        end do
        status = TNYS_OK
    end subroutine

    function toroidal_nystrom_periodic_derivative(n) result(d)
        ! periodic_derivative for the grids of other modules
        integer, intent(in) :: n
        real(dp) :: d(n, n)
        d = periodic_derivative(n)
    end function
    subroutine toroidal_nystrom_solve(op, rhs, x, status)
        ! x = (1/2 - K)^-1 rhs with the factors of the build.
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: rhs(:)
        real(dp), intent(out) :: x(:)
        integer, intent(out) :: status
        real(dp), allocatable :: b(:, :)
        integer :: info
        status = TNYS_BAD_INPUT
        if (.not. allocated(op%factors)) return
        if (size(rhs) /= op%n1 .or. size(x) /= op%n1) return
        b = reshape(rhs, [op%n1, 1])
        call dgetrs('N', op%n1, 1, op%factors, op%n1, op%pivots, b, op%n1, info)
        status = TNYS_SINGULAR
        if (info /= 0) return
        x = b(:, 1)
        status = TNYS_OK
    end subroutine

    subroutine toroidal_nystrom_operator_jvp(op, xdot, v, w, sv, kw, status)
        ! Exact shape derivative of the discrete operators along the surface
        ! displacement xdot(3, n1) of one period (rotated into the others):
        ! sv = (dS . xdot) v and kw = (dK . xdot) w. The quadrature pattern
        ! is fixed, so this is the derivative of the assembled matrices; the
        ! entries per unit parameter area depend on r = x - y and the area
        ! normal A, whose tangents come from the generated leaf.
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: xdot(:, :), v(:), w(:)
        real(dp), intent(out) :: sv(:), kw(:)
        integer, intent(out) :: status
        real(dp), allocatable :: df(:, :, :), adot(:, :, :)
        real(dp) :: x0(3), x0d(3), y(3), yd(3), ay(3), ayd(3), r(3), rd(3)
        real(dp) :: sed, ded, eta, rho, wgt, vs, ws, row(12, op%q)
        integer :: k0, i0, j0, i, j, di, dj, col, node, mi, mj, ii, jj, nt, nz, q
        integer, allocatable :: wt(:), wz(:)
        integer :: lo
        status = TNYS_BAD_INPUT
        if (.not. allocated(op%af)) return
        if (any(shape(xdot) /= [3, op%n1])) return
        if (size(v) /= op%n1 .or. size(w) /= op%n1) return
        if (size(sv) /= op%n1 .or. size(kw) /= op%n1) return
        nt = op%nt; nz = op%nz; q = op%q
        call full_turn_shape(op, xdot, df, adot)
        sv = 0; kw = 0
        ! wrapped indices of the polar stencils (no integer division per entry)
        lo = -(2*q + ceiling(op%r0) + 2)
        allocate (wt(lo:nt + 2*q + ceiling(op%r0) + 2), wz(lo:nz + 2*q + ceiling(op%r0) + 2))
        do i = lbound(wt, 1), ubound(wt, 1)
            wt(i) = modulo(i, nt) + 1
        end do
        do i = lbound(wz, 1), ubound(wz, 1)
            wz(i) = modulo(i, nz) + 1
        end do
        !$omp parallel do default(shared) schedule(dynamic, 8) private(k0, i0, j0, &
        !$omp i, j, di, dj, col, node, mi, mj, ii, jj, x0, x0d, y, yd, ay, ayd, r, &
        !$omp rd, sed, ded, eta, rho, wgt, vs, ws, row)
        do k0 = 1, op%n1
            i0 = mod(k0 - 1, nt) + 1; j0 = (k0 - 1)/nt + 1
            x0 = op%xf(:, i0, j0); x0d = df(:, i0, j0)
            do j = 1, nz
                dj = wrap(j - j0, nz)
                col = (mod(j - 1, op%np))*nt
                do i = 1, nt
                    di = wrap(i - i0, nt)
                    rho = sqrt(real(di*di + dj*dj, dp))/op%r0
                    eta = 0
                    if (rho < 1) call nystrom_partition_of_unity(rho, eta)
                    if (eta >= 1) cycle
                    r = x0 - op%xf(:, i, j); rd = x0d - df(:, i, j)
                    call nystrom_layer_entries_jvp(r(1), r(2), r(3), op%af(1, i, j), &
                        op%af(2, i, j), op%af(3, i, j), rd(1), rd(2), rd(3), &
                        adot(1, i, j), adot(2, i, j), adot(3, i, j), sed, ded)
                    wgt = (1 - eta)*op%ht*op%hz
                    sv(k0) = sv(k0) + wgt*sed*v(col + i)
                    kw(k0) = kw(k0) + wgt*ded*w(col + i)
                end do
            end do
            do node = 1, size(op%wpol)
                do mj = 1, q
                    jj = wz(j0 + op%oj(node) + mj - 2)
                    row(:, mj) = 0
                    do mi = 1, q
                        ii = wt(i0 + op%oi(node) + mi - 2)
                        row(1:3, mj) = row(1:3, mj) + op%wi(mi, node)*op%xf(:, ii, jj)
                        row(4:6, mj) = row(4:6, mj) + op%wi(mi, node)*op%af(:, ii, jj)
                        row(7:9, mj) = row(7:9, mj) + op%wi(mi, node)*df(:, ii, jj)
                        row(10:12, mj) = row(10:12, mj) + &
                                         op%wi(mi, node)*adot(:, ii, jj)
                    end do
                end do
                y = matmul(row(1:3, :), op%wj(:, node))
                ay = matmul(row(4:6, :), op%wj(:, node))
                yd = matmul(row(7:9, :), op%wj(:, node))
                ayd = matmul(row(10:12, :), op%wj(:, node))
                r = x0 - y; rd = x0d - yd
                call nystrom_layer_entries_jvp(r(1), r(2), r(3), ay(1), ay(2), ay(3), &
                    rd(1), rd(2), rd(3), ayd(1), ayd(2), ayd(3), sed, ded)
                vs = 0; ws = 0
                do mj = 1, q
                    jj = wz(j0 + op%oj(node) + mj - 2)
                    col = (mod(jj - 1, op%np))*nt
                    do mi = 1, q
                        ii = wt(i0 + op%oi(node) + mi - 2)
                        vs = vs + op%wi(mi, node)*op%wj(mj, node)*v(col + ii)
                        ws = ws + op%wi(mi, node)*op%wj(mj, node)*w(col + ii)
                    end do
                end do
                sv(k0) = sv(k0) + op%wpol(node)*sed*vs
                kw(k0) = kw(k0) + op%wpol(node)*ded*ws
            end do
        end do
        !$omp end parallel do
        status = TNYS_OK
    end subroutine

    subroutine toroidal_nystrom_solve_many(op, rhs, x, status)
        ! x(:, k) = (1/2 - K)^-1 rhs(:, k) for all columns at once.
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: rhs(:, :)
        real(dp), intent(out) :: x(:, :)
        integer, intent(out) :: status
        integer :: info
        status = TNYS_BAD_INPUT
        if (.not. allocated(op%factors)) return
        if (size(rhs, 1) /= op%n1 .or. any(shape(x) /= shape(rhs))) return
        x = rhs
        call dgetrs('N', op%n1, size(x, 2), op%factors, op%n1, op%pivots, x, op%n1, info)
        status = TNYS_SINGULAR
        if (info /= 0) return
        status = TNYS_OK
    end subroutine

    subroutine toroidal_nystrom_operator_jvp_many(op, xdot, v, w, sv, kw, status)
        ! toroidal_nystrom_operator_jvp along the m displacements xdot(3, n1, m)
        ! at once: sv(:, k) = (dS . xdot(:, :, k)) v, kw(:, k) = (dK . xdot(:, :, k)) w.
        ! The entries are linear in the tangents of r and A, so per target
        ! their gradients are gathered on the full torus, folded into one
        ! period by the period rotations (the displacement and the area-normal
        ! tangent of period p are R_p times those of the first period) and
        ! applied to all directions in one matrix product.
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: xdot(:, :, :), v(:), w(:)
        real(dp), intent(out) :: sv(:, :), kw(:, :)
        integer, intent(out) :: status
        integer, parameter :: nb = 16
        real(dp), allocatable :: d(:, :, :), df(:, :, :), adot(:, :, :)
        real(dp), allocatable :: cs(:, :, :), ck(:, :, :)
        real(dp), allocatable :: os(:, :), ok(:, :)
        real(dp) :: rot(3, 3, op%nfp), x0(3), y(3), ay(3), r(3), row(6, op%q)
        real(dp) :: gs(6), gd(6), gs0(6), gd0(6), ts(3), tk(3), eta, rho, a, b, c, s, vs, ws, wq, rt(3, 3), x0p(3), tsp(3), tkp(3)
        integer :: m, k, b0, nbb, t, k0, i0, j0, i, j, di, dj, col, node, mi, mj
        integer, allocatable :: wt(:), wz(:)
        integer :: lo
        integer :: ii, jj, nt, nz, q, p, jl, l
        status = TNYS_BAD_INPUT
        if (.not. allocated(op%af)) return
        m = size(xdot, 3)
        if (size(xdot, 1) /= 3 .or. size(xdot, 2) /= op%n1) return
        if (size(v) /= op%n1 .or. size(w) /= op%n1) return
        if (any(shape(sv) /= [op%n1, m]) .or. any(shape(kw) /= [op%n1, m])) return
        nt = op%nt; nz = op%nz; q = op%q
        do p = 1, op%nfp
            c = cos(2*pi*(p - 1)/op%nfp); s = sin(2*pi*(p - 1)/op%nfp)
            rot(:, :, p) = reshape([c, s, 0.0_dp, -s, c, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], &
                                   [3, 3])
        end do
        allocate (d(6, op%n1, m))
        ! wrapped indices of the polar stencils (no integer division per entry)
        lo = -(2*q + ceiling(op%r0) + 2)
        allocate (wt(lo:nt + 2*q + ceiling(op%r0) + 2), wz(lo:nz + 2*q + ceiling(op%r0) + 2))
        do i = lbound(wt, 1), ubound(wt, 1)
            wt(i) = modulo(i, nt) + 1
        end do
        do i = lbound(wz, 1), ubound(wz, 1)
            wz(i) = modulo(i, nz) + 1
        end do
        !$omp parallel do default(shared) private(k, df, adot) schedule(dynamic, 1)
        do k = 1, m
            call full_turn_shape(op, xdot(:, :, k), df, adot)
            d(1:3, :, k) = xdot(:, :, k)
            d(4:6, :, k) = reshape(adot(:, :, 1:op%np), [3, op%n1])
        end do
        !$omp end parallel do
        !$omp parallel default(shared) private(cs, ck, os, ok, b0, nbb, t, k0, i0, j0, &
        !$omp i, j, di, dj, col, node, mi, mj, ii, jj, p, jl, l, x0, y, ay, r, row, gs, &
        !$omp gd, gs0, gd0, ts, tk, eta, rho, a, b, vs, ws, wq, rt, x0p, tsp, tkp)
        allocate (cs(6, op%n1, nb), ck(6, op%n1, nb))
        allocate (os(nb, m), ok(nb, m))
        !$omp do schedule(dynamic, 1)
        do b0 = 1, op%n1, nb
            nbb = min(nb, op%n1 - b0 + 1)
            cs = 0; ck = 0
            do t = 1, nbb
                k0 = b0 + t - 1
                i0 = mod(k0 - 1, nt) + 1; j0 = (k0 - 1)/nt + 1
                x0 = op%xf(:, i0, j0)
                ts = 0; tk = 0
                ! smooth part in the frame of each period: r = R_p^T x0 - y with
                ! y of period 0, so the gradients come out folded (no rotation
                ! per point); the target's own sum is rotated once per period
                do p = 1, op%nfp
                    x0p = matmul(transpose(rot(:, :, p)), x0)
                    tsp = 0; tkp = 0
                    do jl = 1, op%np
                        j = (p - 1)*op%np + jl
                        dj = wrap(j - j0, nz)
                        col = (jl - 1)*nt
                        do i = 1, nt
                            di = wrap(i - i0, nt)
                            rho = sqrt(real(di*di + dj*dj, dp))/op%r0
                            eta = 0
                            if (rho < 1) call nystrom_partition_of_unity(rho, eta)
                            if (eta >= 1) cycle
                            r = x0p - op%xf(:, i, jl)
                            call layer_gradient(r, op%af(:, i, jl), gs, gd)
                            a = (1 - eta)*op%ht*op%hz*v(col + i)
                            b = (1 - eta)*op%ht*op%hz*w(col + i)
                            tsp = tsp + a*gs(1:3); tkp = tkp + b*gd(1:3)
                            l = col + i
                            cs(1:3, l, t) = cs(1:3, l, t) - a*gs(1:3)
                            cs(4:6, l, t) = cs(4:6, l, t) + a*gs(4:6)
                            ck(1:3, l, t) = ck(1:3, l, t) - b*gd(1:3)
                            ck(4:6, l, t) = ck(4:6, l, t) + b*gd(4:6)
                        end do
                    end do
                    ts = ts + matmul(rot(:, :, p), tsp); tk = tk + matmul(rot(:, :, p), tkp)
                end do
                do node = 1, size(op%wpol)
                    do mj = 1, q
                        jj = wz(j0 + op%oj(node) + mj - 2)
                        row(:, mj) = 0
                        do mi = 1, q
                            ii = wt(i0 + op%oi(node) + mi - 2)
                            row(1:3, mj) = row(1:3, mj) + op%wi(mi, node)*op%xf(:, ii, jj)
                            row(4:6, mj) = row(4:6, mj) + op%wi(mi, node)*op%af(:, ii, jj)
                        end do
                    end do
                    y = matmul(row(1:3, :), op%wj(:, node))
                    ay = matmul(row(4:6, :), op%wj(:, node))
                    call layer_gradient(x0 - y, ay, gs0, gd0)
                    vs = 0; ws = 0
                    do mj = 1, q
                        jj = wz(j0 + op%oj(node) + mj - 2)
                        col = (mod(jj - 1, op%np))*nt
                        do mi = 1, q
                            ii = wt(i0 + op%oi(node) + mi - 2)
                            vs = vs + op%wi(mi, node)*op%wj(mj, node)*v(col + ii)
                            ws = ws + op%wi(mi, node)*op%wj(mj, node)*w(col + ii)
                        end do
                    end do
                    a = op%wpol(node)*vs; b = op%wpol(node)*ws
                    ts = ts + a*gs0(1:3); tk = tk + b*gd0(1:3)
                    do mj = 1, q
                        jj = wz(j0 + op%oj(node) + mj - 2)
                        col = (mod(jj - 1, op%np))*nt
                        rt = transpose(rot(:, :, (jj - 1)/op%np + 1))
                        gs(1:3) = matmul(rt, gs0(1:3)); gs(4:6) = matmul(rt, gs0(4:6))
                        gd(1:3) = matmul(rt, gd0(1:3)); gd(4:6) = matmul(rt, gd0(4:6))
                        do mi = 1, q
                            ii = wt(i0 + op%oi(node) + mi - 2)
                            l = col + ii
                            wq = op%wi(mi, node)*op%wj(mj, node)
                            cs(1:3, l, t) = cs(1:3, l, t) - wq*a*gs(1:3)
                            cs(4:6, l, t) = cs(4:6, l, t) + wq*a*gs(4:6)
                            ck(1:3, l, t) = ck(1:3, l, t) - wq*b*gd(1:3)
                            ck(4:6, l, t) = ck(4:6, l, t) + wq*b*gd(4:6)
                        end do
                    end do
                end do
                ! the target lies in period 0
                cs(1:3, k0, t) = cs(1:3, k0, t) + ts
                ck(1:3, k0, t) = ck(1:3, k0, t) + tk
            end do
            call dgemm('T', 'N', nbb, m, 6*op%n1, 1.0_dp, cs, 6*op%n1, d, 6*op%n1, &
                       0.0_dp, os, nb)
            call dgemm('T', 'N', nbb, m, 6*op%n1, 1.0_dp, ck, 6*op%n1, d, 6*op%n1, &
                       0.0_dp, ok, nb)
            sv(b0:b0 + nbb - 1, :) = os(1:nbb, :)
            kw(b0:b0 + nbb - 1, :) = ok(1:nbb, :)
        end do
        !$omp end do
        !$omp end parallel
        status = TNYS_OK
    end subroutine

    pure subroutine layer_gradient(r, av, gs, gd)
        ! gradients of the single- and double-layer entries in (r, A)
        real(dp), intent(in) :: r(3), av(3)
        real(dp), intent(out) :: gs(6), gd(6)
        call nystrom_layer_entries_gradient(r(1), r(2), r(3), av(1), av(2), av(3), &
            gs(1), gs(2), gs(3), gs(4), gs(5), gs(6), gd(1), gd(2), gd(3), gd(4), &
            gd(5), gd(6))
    end subroutine

    subroutine toroidal_nystrom_surface_gradient_jvp(op, u, udot, xdot, gdot, status)
        ! Tangent of toroidal_nystrom_surface_gradient along the density
        ! direction udot and the surface displacement xdot(3, n1).
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: u(:), udot(:), xdot(:, :)
        real(dp), intent(out) :: gdot(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: df(:, :, :), adot(:, :, :), uu(:, :)
        real(dp), allocatable :: ut(:, :), uz(:, :)
        real(dp), allocatable :: utd(:, :), uzd(:, :), dt(:, :), dz(:, :)
        real(dp), allocatable :: tfd(:, :, :), zfd(:, :, :)
        integer :: k, i, j
        status = TNYS_BAD_INPUT
        if (.not. allocated(op%af)) return
        if (size(u) /= op%n1 .or. size(udot) /= op%n1) return
        if (any(shape(xdot) /= [3, op%n1]) .or. any(shape(gdot) /= [3, op%n1])) return
        call full_turn_shape(op, xdot, df, adot, tfd, zfd)
        dt = op%dt; dz = op%dzp
        uu = reshape(u, [op%nt, op%np])
        ut = matmul(dt, uu); uz = op%nfp*transpose(matmul(dz, transpose(uu)))
        uu = reshape(udot, [op%nt, op%np])
        utd = matmul(dt, uu); uzd = op%nfp*transpose(matmul(dz, transpose(uu)))
        do k = 1, op%n1
            i = mod(k - 1, op%nt) + 1; j = (k - 1)/op%nt + 1
            call nystrom_surface_gradient_point_jvp(op%xt(1, k), op%xt(2, k), &
                op%xt(3, k), op%xz(1, k), op%xz(2, k), op%xz(3, k), ut(i, j), &
                uz(i, j), &
                tfd(1, i, j), tfd(2, i, j), tfd(3, i, j), zfd(1, i, j), zfd(2, i, j), &
                zfd(3, i, j), utd(i, j), uzd(i, j), gdot(1, k), gdot(2, k), gdot(3, k))
        end do
        status = TNYS_OK
    end subroutine

    subroutine toroidal_nystrom_surface_gradient_jvp_many(op, u, udot, xdot, gdot, status)
        ! toroidal_nystrom_surface_gradient_jvp for the m pairs udot(:, k),
        ! xdot(:, :, k) at once: gdot(:, :, k).
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: u(:), udot(:, :), xdot(:, :, :)
        real(dp), intent(out) :: gdot(:, :, :)
        integer, intent(out) :: status
        integer :: k, m, st, bad
        status = TNYS_BAD_INPUT
        m = size(udot, 2)
        if (size(udot, 1) /= op%n1 .or. any(shape(xdot) /= [3, op%n1, m])) return
        if (any(shape(gdot) /= [3, op%n1, m])) return
        bad = 0
        !$omp parallel do default(shared) private(k, st) reduction(+:bad) schedule(dynamic, 1)
        do k = 1, m
            call toroidal_nystrom_surface_gradient_jvp(op, u, udot(:, k), xdot(:, :, k), &
                                                       gdot(:, :, k), st)
            if (st /= TNYS_OK) bad = bad + 1
        end do
        !$omp end parallel do
        if (bad == 0) status = TNYS_OK
    end subroutine

    subroutine full_turn_shape(op, xdot, df, adot, tfd, zfd)
        ! The displacement of one period rotated into all periods, and the
        ! tangents of the area normal and of the parameter tangents. With
        ! v_c = R(-zeta) v periodic over one period, d/dzeta v = R(zeta)
        ! (v_c' + J v_c), J the generator of rotations about z: the period
        ! derivative replaces the full-turn one (nfp^2 fewer operations).
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: xdot(:, :)
        real(dp), allocatable, intent(out) :: df(:, :, :), adot(:, :, :)
        real(dp), allocatable, intent(out), optional :: tfd(:, :, :), zfd(:, :, :)
        real(dp), allocatable :: v(:, :, :), vc(:, :, :), td(:, :, :), zd(:, :, :), w(:, :)
        real(dp) :: c, s, ze, rot(3, 3)
        integer :: p, i, j, k
        allocate (v(3, op%nt, op%np), vc(3, op%nt, op%np), td(3, op%nt, op%np), &
                  zd(3, op%nt, op%np))
        v = reshape(xdot, [3, op%nt, op%np])
        do j = 1, op%np
            ze = (j - 1)*op%hz; c = cos(ze); s = sin(ze)
            vc(1, :, j) = c*v(1, :, j) + s*v(2, :, j)
            vc(2, :, j) = -s*v(1, :, j) + c*v(2, :, j)
            vc(3, :, j) = v(3, :, j)
        end do
        do k = 1, 3
            td(k, :, :) = matmul(op%dt, v(k, :, :))
            w = op%nfp*transpose(matmul(op%dzp, transpose(vc(k, :, :))))
            zd(k, :, :) = w
        end do
        ! zd holds v_c'; add J v_c and rotate back by zeta
        do j = 1, op%np
            ze = (j - 1)*op%hz; c = cos(ze); s = sin(ze)
            do i = 1, op%nt
                associate (a1 => zd(1, i, j) - vc(2, i, j), a2 => zd(2, i, j) + vc(1, i, j))
                    zd(1:2, i, j) = [c*a1 - s*a2, s*a1 + c*a2]
                end associate
            end do
        end do
        allocate (df(3, op%nt, op%nz), adot(3, op%nt, op%nz))
        do j = 1, op%np
            do i = 1, op%nt
                adot(:, i, j) = op%orientation*(cross(td(:, i, j), op%zf(:, i, j)) + &
                                                cross(op%tf(:, i, j), zd(:, i, j)))
            end do
        end do
        df(:, :, 1:op%np) = v
        do p = 1, op%nfp - 1
            c = cos(2*pi*p/op%nfp); s = sin(2*pi*p/op%nfp)
            rot = reshape([c, s, 0.0_dp, -s, c, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
            do j = 1, op%np
                do i = 1, op%nt
                    df(:, i, p*op%np + j) = matmul(rot, v(:, i, j))
                    adot(:, i, p*op%np + j) = matmul(rot, adot(:, i, j))
                end do
            end do
        end do
        if (present(tfd)) tfd = td
        if (present(zfd)) zfd = zd
    end subroutine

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
