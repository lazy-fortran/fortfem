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
    !
    ! Families: data that gain the phase exp(2 pi i n0/nfp) from one period to
    ! the next, such as exp(i (m theta + n zeta)) with n = n0 mod nfp, stay in
    ! that class. With family = n0 the periods are summed with this phase and
    ! the operators are complex.
    !
    ! Two surfaces, P inside W: u harmonic between them with du/dn = g on both,
    ! n out of the region enclosed by the surface itself. Green's representation
    !     u = D_P u_P - S_P g_P - D_W u_W + S_W g_W
    ! and the jumps on P from outside and on W from inside give
    !     (1/2 - K_PP) u_P + K_PW u_W = -S_PP g_P + S_PW g_W,
    !     -K_WP u_P + (1/2 + K_WW) u_W = -S_WP g_P + S_WW g_W.
    use fortfem_kinds, only: dp
    use fortnum_quadrature, only: gauss_legendre
    use fortnum_krylov, only: real_linear_operator_t, real_gmres, KRYLOV_OK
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
    use fortfem_generated_nystrom_layer_entries_hessian, only: &
        nystrom_layer_entries_hessian
    use fortfem_generated_nystrom_area_normal_second, only: nystrom_area_normal_second
    implicit none
    private
    public :: toroidal_nystrom_t, toroidal_nystrom_build
    public :: toroidal_nystrom_exterior_neumann, toroidal_nystrom_surface_gradient
    public :: toroidal_nystrom_exterior_dirichlet, toroidal_nystrom_dirichlet_to_neumann
    public :: toroidal_nystrom_periodic_derivative
    public :: toroidal_nystrom_solve, toroidal_nystrom_operator_jvp
    public :: toroidal_nystrom_family_neumann, toroidal_nystrom_family_annulus
    public :: toroidal_nystrom_solve_many, toroidal_nystrom_operator_jvp_many
    public :: toroidal_nystrom_surface_gradient_jvp, toroidal_nystrom_surface_gradient_jvp_many
    public :: toroidal_nystrom_operator_jvp_transpose_many
    public :: toroidal_nystrom_operator_hessian_many
    public :: TNYS_OK, TNYS_BAD_INPUT, TNYS_SINGULAR

    integer, parameter :: TNYS_OK = 0, TNYS_BAD_INPUT = 1, TNYS_SINGULAR = 2
    real(dp), parameter :: pi = acos(-1.0_dp)
    ! packed upper triangle of a symmetric 6 x 6 block in (r, A): the index of
    ! (e, f), the pair (pe, pf) of an index, and the sign of the block in the
    ! source variables (y, A) for r = x - y
    integer, parameter :: hp(6, 6) = reshape([1, 2, 3, 4, 5, 6, 2, 7, 8, 9, 10, 11, &
        3, 8, 12, 13, 14, 15, 4, 9, 13, 16, 17, 18, 5, 10, 14, 17, 19, 20, &
        6, 11, 15, 18, 20, 21], [6, 6])
    integer, parameter :: pe(21) = [1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, &
        4, 5, 5, 6]
    integer, parameter :: pf(21) = [1, 2, 3, 4, 5, 6, 2, 3, 4, 5, 6, 3, 4, 5, 6, 4, 5, &
        6, 5, 6, 6]
    real(dp), parameter :: psgn(21) = [1, 1, 1, -1, -1, -1, 1, 1, -1, -1, -1, 1, -1, &
        -1, -1, 1, 1, 1, 1, 1, 1]

    interface
        subroutine zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character, intent(in) :: transa, transb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            complex(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
            complex(dp), intent(inout) :: c(ldc, *)
        end subroutine zgemm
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
        subroutine zgetrf(m, n, a, lda, ipiv, info)
            import :: dp
            integer, intent(in) :: m, n, lda
            complex(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine zgetrf
        subroutine zgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            character, intent(in) :: trans
            integer, intent(in) :: n, nrhs, lda, ldb
            complex(dp), intent(in) :: a(lda, *)
            integer, intent(in) :: ipiv(*)
            complex(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine zgetrs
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
        ! n0 of the family of the phased operators
        integer :: family = 0
        ! +1 if d/dtheta x d/dzeta points out of the enclosed region, else -1
        real(dp) :: ht = 0, hz = 0, orientation = 1
        ! points, tangents d/dtheta and d/dzeta, outward unit normal and area
        ! element of one period, point k = i + (j - 1) nt
        real(dp), allocatable :: x(:, :), xt(:, :), xz(:, :), normal(:, :), jac(:)
        ! single- and double-layer operators summed over the periods (n1, n1)
        real(dp), allocatable :: single(:, :), double(:, :)
        real(dp), allocatable :: factors(:, :)
        ! the same summed with the phase of a family, instead of the real ones
        complex(dp), allocatable :: family_single(:, :), family_double(:, :)
        complex(dp), allocatable :: family_factors(:, :)
        integer, allocatable :: pivots(:)
        ! full torus (3, nt, nz): points, tangents and area normal, and the
        ! polar pattern of the singular part, kept for the shape derivative
        real(dp), allocatable :: xf(:, :, :), tf(:, :, :), zf(:, :, :), af(:, :, :)
        real(dp), allocatable :: wi(:, :), wj(:, :), wpol(:)
        ! zeta position of each polar node in its stencil (wj = Lagrange
        ! weights at fz on the nodes 0, ..., q - 1)
        real(dp), allocatable :: fz(:)
        integer, allocatable :: oi(:), oj(:)
        real(dp) :: r0 = 0
        integer :: q = 0
        ! spectral derivative matrices in theta (nt), zeta over one period (np)
        ! and over the full torus (nz)
        real(dp), allocatable :: dt(:, :), dzp(:, :), dzf(:, :)
        ! position and area normal at the polar nodes of each target (6,
        ! node, target), interpolated once in assemble for the tangents
        real(dp), allocatable :: pgeo(:, :, :)
        ! matrix-free form: the full torus as sources, src(nt nz, 6) the
        ! position and the area normal times ht hz/(4 pi), srca its length;
        ! cs, cd (pw^2, n1) the patch corrections of S and K on the grid
        ! offsets plo, ..., plo + pw - 1 about each target
        logical :: matrix_free = .false.
        real(dp), allocatable :: src(:, :), srca(:), cs(:, :), cd(:, :)
        integer :: plo = 0, pw = 0
    end type

    type, extends(real_linear_operator_t) :: second_kind_t
        ! 1/2 - K of a matrix-free operator, for GMRES
        type(toroidal_nystrom_t), pointer :: op => null()
    contains
        procedure :: apply => second_kind_apply
    end type

contains

    subroutine toroidal_nystrom_build(op, x, nt, np, nfp, status, r0, nradial, &
                                      nangle, order, matrix_free, family)
        ! x(3, nt*np): the surface on the grid of one period (m). r0 the patch
        ! radius in grid units, at most min(nt, nz)/2 (default
        ! max(10, 1.5 (nt nz)^(1/4)), at most (min(nt, nz) - order)/2),
        ! nradial, nangle the polar rule (default max(16, 2 r0), max(40, 4 r0))
        ! and order the Lagrange stencil (default 12, 10 when min(nt, nz) < 32, where
        ! order 12 would cap r0 below 10).
        ! A rule fixed in grid units leaves an error floor that does not fall
        ! with the grid; r0 and the rule grow like (nt nz)^(1/4) as in
        ! Malhotra et al., J. Comput. Phys. 397 (2019) 108791, section 3.2.
        ! The trapezoidal error of the smooth
        ! part falls with r0, the polar and interpolation errors with the
        ! rule and the order; the cost of the polar part grows like
        ! nradial nangle order^2. With matrix_free the dense operators are
        ! not formed: the build keeps the patch corrections (O(n1 r0^2)
        ! memory) and toroidal_nystrom_exterior_neumann and
        ! toroidal_nystrom_solve iterate with GMRES, each step one sweep over
        ! all source-target pairs. With family = n0 only the phased operators
        ! are formed, for toroidal_nystrom_family_neumann.
        type(toroidal_nystrom_t), intent(out) :: op
        real(dp), intent(in) :: x(:, :)
        integer, intent(in) :: nt, np, nfp
        integer, intent(out) :: status
        real(dp), intent(in), optional :: r0
        integer, intent(in), optional :: nradial, nangle, order
        logical, intent(in), optional :: matrix_free
        integer, intent(in), optional :: family
        real(dp), allocatable :: xf(:, :, :), tf(:, :, :), zf(:, :, :), nf(:, :, :)
        real(dp), allocatable :: jf(:, :), dt(:, :), dz(:, :), gx(:), gw(:)
        real(dp) :: radius, volume, c, s, rot(3, 3)
        integer :: nr, na, q, i, j, p, jf0, info
        status = TNYS_BAD_INPUT
        q = merge(12, 10, min(nt, np*nfp) >= 32)
        if (present(order)) q = order
        radius = min(max(10.0_dp, 1.5_dp*(real(nt, dp)*np*nfp)**0.25_dp), &
                     0.5_dp*(min(nt, np*nfp) - q))
        if (present(r0)) radius = r0
        nr = max(16, 2*ceiling(radius)); na = max(40, 4*ceiling(radius))
        if (present(nradial)) nr = nradial
        if (present(nangle)) na = nangle
        if (nt < 2*q .or. np < 1 .or. nfp < 1) return
        if (np*nfp < 2*q .or. size(x, 1) /= 3 .or. size(x, 2) /= nt*np) return
        ! the disc of radius r0 must not reach its periodic image; the
        ! stencils wrap
        if (radius < 1 .or. 2*radius > min(nt, np*nfp)) return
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
        if (present(matrix_free)) op%matrix_free = matrix_free
        if (present(family)) then
            if (op%matrix_free) return
            op%family = family
            call assemble(op, xf, tf, zf, nf, jf, radius, gx, gw, na, q, &
                [(exp(cmplx(0, 2*pi*modulo(family*p, nfp)/nfp, dp)), p = 0, nfp - 1)])
            allocate (op%pivots(op%n1))
            op%family_factors = -op%family_double
            do i = 1, op%n1
                op%family_factors(i, i) = op%family_factors(i, i) + 0.5_dp
            end do
            call zgetrf(op%n1, op%n1, op%family_factors, op%n1, op%pivots, info)
            status = merge(TNYS_OK, TNYS_SINGULAR, info == 0)
            return
        end if
        if (op%matrix_free) then
            call setup_matrix_free(op, xf, nf, jf, radius, gx, gw, na, q)
            status = TNYS_OK
            return
        end if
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

    subroutine assemble(op, xf, tf, zf, nf, jf, r0, gx, gw, na, q, phase)
        ! Rows: targets of period 0. Columns: grid points of period 0, each
        ! collecting its rotated copies in all periods, times phase(p) of the
        ! density in period p if present. The polar nodes sit
        ! at the same grid offsets about every target, so their Lagrange
        ! weights, stencil offsets and quadrature weights are computed once.
        type(toroidal_nystrom_t), intent(inout) :: op
        real(dp), intent(in) :: xf(:, :, :), tf(:, :, :), zf(:, :, :), nf(:, :, :)
        real(dp), intent(in) :: jf(:, :), r0, gx(:), gw(:)
        integer, intent(in) :: na, q
        complex(dp), intent(in), optional :: phase(0:)
        real(dp), allocatable :: an(:, :, :), wi(:, :), wj(:, :), wpol(:), fz(:)
        ! rows accumulated in contiguous buffers, stored transposed (column k0)
        real(dp), allocatable :: srow(:, :), drow(:, :), st(:, :), dtr(:, :)
        real(dp), allocatable :: geo(:, :, :)
        complex(dp), allocatable :: cst(:, :), cdt(:, :)
        integer, allocatable :: oi(:), oj(:)
        real(dp) :: x0(3), y(3), ay(3), r(3), g, dg, eta, rho, w, pi_, pj, alpha, ja
        real(dp) :: wij, row(6, q)
        integer :: k0, i0, j0, i, j, di, dj, col, a, b, mi, mj, ii, jj, node, nnode
        integer, allocatable :: wt(:), wz(:)
        integer :: lo, p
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
        allocate (wi(q, nnode), wj(q, nnode), wpol(nnode), fz(nnode), oi(nnode), &
            oj(nnode))
        node = 0
        do a = 1, na
            alpha = 2*pi*(a - 1)/na
            do b = 1, size(gx)
                node = node + 1
                call nystrom_partition_of_unity(gx(b), eta)
                pi_ = r0*gx(b)*cos(alpha); pj = r0*gx(b)*sin(alpha)
                oi(node) = floor(pi_) - q/2 + 1; oj(node) = floor(pj) - q/2 + 1
                call lagrange_weights(pi_ - oi(node), q, wi(:, node))
                fz(node) = pj - oj(node)
                call lagrange_weights(fz(node), q, wj(:, node))
                ! d theta d zeta = ht hz r0^2 rho d rho d alpha
                wpol(node) = op%ht*op%hz*r0*r0*gx(b)*gw(b)*(2*pi/na)*eta
            end do
        end do
        op%xf = xf; op%tf = tf; op%zf = zf; op%af = an
        op%wi = wi; op%wj = wj; op%wpol = wpol; op%fz = fz; op%oi = oi; op%oj = oj
        op%r0 = r0; op%q = q
        allocate (op%pgeo(6, nnode, op%n1))
        if (present(phase)) then
            allocate (cst(op%n1, op%n1), cdt(op%n1, op%n1))
        else
            allocate (st(op%n1, op%n1), dtr(op%n1, op%n1))
        end if
        ! position and area normal side by side: one contiguous gather per point
        allocate (geo(6, nt, nz))
        geo(1:3, :, :) = xf; geo(4:6, :, :) = an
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
        !$omp p, i, j, di, dj, col, node, mi, mj, ii, jj, x0, y, ay, r, g, dg, eta, &
        !$omp rho, w, ja, wij, row, srow, drow)
        ! one column of the buffers per source period
        allocate (srow(op%n1, 0:op%nfp - 1), drow(op%n1, 0:op%nfp - 1))
        !$omp do schedule(dynamic, 8)
        do k0 = 1, op%n1
            srow = 0; drow = 0
            i0 = mod(k0 - 1, nt) + 1; j0 = (k0 - 1)/nt + 1
            x0 = xf(:, i0, j0)
            ! smooth part (1 - eta) K by the trapezoidal rule
            do j = 1, nz
                dj = wrap(j - j0, nz)
                p = (j - 1)/op%np
                col = (j - 1 - p*op%np)*nt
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
                    srow(col + i, p) = srow(col + i, p) + w*g
                    drow(col + i, p) = drow(col + i, p) + w*dg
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
                        row(:, mj) = row(:, mj) + wi(mi, node)*geo(:, ii, jj)
                    end do
                end do
                y = matmul(row(1:3, :), wj(:, node))
                ay = matmul(row(4:6, :), wj(:, node))
                op%pgeo(1:3, node, k0) = y; op%pgeo(4:6, node, k0) = ay
                ja = norm2(ay)
                r = x0 - y
                call nystrom_laplace_kernels(r(1), r(2), r(3), ay(1)/ja, ay(2)/ja, &
                                             ay(3)/ja, g, dg)
                w = wpol(node)*ja
                do mj = 1, q
                    jj = wz(j0 + oj(node) + mj - 2)
                    p = (jj - 1)/op%np
                    col = (jj - 1 - p*op%np)*nt
                    do mi = 1, q
                        ii = wt(i0 + oi(node) + mi - 2)
                        wij = w*wi(mi, node)*wj(mj, node)
                        srow(col + ii, p) = srow(col + ii, p) + wij*g
                        drow(col + ii, p) = drow(col + ii, p) + wij*dg
                    end do
                end do
            end do
            if (present(phase)) then
                cst(:, k0) = matmul(srow, phase); cdt(:, k0) = matmul(drow, phase)
            else
                st(:, k0) = sum(srow, 2); dtr(:, k0) = sum(drow, 2)
            end if
        end do
        !$omp end do
        !$omp end parallel
        if (present(phase)) then
            op%family_single = transpose(cst)
            op%family_double = transpose(cdt)
        else
            op%single = transpose(st)
            op%double = transpose(dtr)
        end if
    end subroutine

    subroutine setup_matrix_free(op, xf, nf, jf, r0, gx, gw, na, q)
        ! Matrix-free form. The trapezoidal rule with weight 1 at every grid
        ! point but the target takes the sweep of apply_layer; the patch
        ! correction of each target adds the polar rule of eta K and removes
        ! eta K from the trapezoidal sum, on the grid offsets within the
        ! polar stencils. Equal to the rows of assemble up to rounding.
        type(toroidal_nystrom_t), intent(inout) :: op
        real(dp), intent(in) :: xf(:, :, :), nf(:, :, :), jf(:, :), r0, gx(:), gw(:)
        integer, intent(in) :: na, q
        real(dp), allocatable :: wi(:, :), wj(:, :), wpol(:), geo(:, :, :)
        real(dp), allocatable :: ps(:, :), pd(:, :)
        integer, allocatable :: oi(:), oj(:), wt(:), wz(:)
        real(dp) :: x0(3), y(3), ay(3), r(3), g, dg, eta, rho, w, pi_, pj, alpha, ja
        real(dp) :: wij, row(6, q), c4
        integer :: k0, i0, j0, a, b, mi, mj, ii, jj, node, nnode, nt, nz, plo, phi
        nt = op%nt; nz = op%nz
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
                wpol(node) = op%ht*op%hz*r0*r0*gx(b)*gw(b)*(2*pi/na)*eta
            end do
        end do
        op%r0 = r0; op%q = q
        ! the grid offsets of the patch: the polar stencils and the disc
        plo = min(minval(oi), minval(oj), -ceiling(r0))
        phi = max(maxval(oi), maxval(oj)) + q - 1
        phi = max(phi, ceiling(r0))
        op%plo = plo; op%pw = phi - plo + 1
        allocate (geo(6, nt, nz))
        geo(1:3, :, :) = xf
        do b = 1, nz
            do a = 1, nt
                geo(4:6, a, b) = nf(:, a, b)*jf(a, b)
            end do
        end do
        call wrap_tables(op, wt, wz)
        ! sources of the full torus, point i + (j - 1) nt
        c4 = op%ht*op%hz/(4*pi)
        allocate (op%src(nt*nz, 6), op%srca(nt*nz))
        do b = 1, nz
            do a = 1, nt
                op%src(a + (b - 1)*nt, 1:3) = xf(:, a, b)
                op%src(a + (b - 1)*nt, 4:6) = geo(4:6, a, b)*c4
                op%srca(a + (b - 1)*nt) = jf(a, b)*c4
            end do
        end do
        allocate (op%cs(op%pw**2, op%n1), op%cd(op%pw**2, op%n1))
        !$omp parallel default(shared) private(k0, i0, j0, a, b, node, mi, mj, &
        !$omp ii, jj, x0, y, ay, r, g, dg, eta, rho, w, ja, wij, row, ps, pd)
        allocate (ps(plo:phi, plo:phi), pd(plo:phi, plo:phi))
        !$omp do schedule(dynamic, 16)
        do k0 = 1, op%n1
            ps = 0; pd = 0
            i0 = mod(k0 - 1, nt) + 1; j0 = (k0 - 1)/nt + 1
            x0 = xf(:, i0, j0)
            ! polar rule of eta K
            do node = 1, nnode
                do mj = 1, q
                    jj = wz(j0 + oj(node) + mj - 2)
                    row(:, mj) = 0
                    do mi = 1, q
                        ii = wt(i0 + oi(node) + mi - 2)
                        row(:, mj) = row(:, mj) + wi(mi, node)*geo(:, ii, jj)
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
                    b = oj(node) + mj - 1
                    do mi = 1, q
                        a = oi(node) + mi - 1
                        wij = w*wi(mi, node)*wj(mj, node)
                        ps(a, b) = ps(a, b) + wij*g
                        pd(a, b) = pd(a, b) + wij*dg
                    end do
                end do
            end do
            ! minus eta K by the trapezoidal rule, each grid point once (its
            ! nearest image), the target left out as in the sweep
            do b = plo, phi
                if (wrap(b, nz) /= b) cycle
                jj = wz(j0 + b - 1)
                do a = plo, phi
                    if (wrap(a, nt) /= a .or. (a == 0 .and. b == 0)) cycle
                    rho = sqrt(real(a*a + b*b, dp))/r0
                    if (rho >= 1) cycle
                    call nystrom_partition_of_unity(rho, eta)
                    ii = wt(i0 + a - 1)
                    r = x0 - xf(:, ii, jj)
                    call nystrom_laplace_kernels(r(1), r(2), r(3), nf(1, ii, jj), &
                                                 nf(2, ii, jj), nf(3, ii, jj), g, dg)
                    w = eta*op%ht*op%hz*jf(ii, jj)
                    ps(a, b) = ps(a, b) - w*g
                    pd(a, b) = pd(a, b) - w*dg
                end do
            end do
            op%cs(:, k0) = reshape(ps, [op%pw**2])
            op%cd(:, k0) = reshape(pd, [op%pw**2])
        end do
        !$omp end do
        !$omp end parallel
    end subroutine

    subroutine apply_layer(op, double, v, out)
        ! out = S v (double false) or K v (double true) of the matrix-free
        ! form, v and out on the grid of one period with the period symmetry.
        type(toroidal_nystrom_t), intent(in) :: op
        logical, intent(in) :: double
        real(dp), intent(in) :: v(:)
        real(dp), intent(out) :: out(:)
        real(dp), allocatable :: vf(:)
        integer, allocatable :: wt(:), wz(:)
        real(dp) :: x0(3), acc
        integer :: k0, i0, j0, ks, a, b, p, nf, nt, plo, pw, col, c
        nt = op%nt; nf = nt*op%nz; plo = op%plo; pw = op%pw
        allocate (vf(nf))
        do p = 0, op%nfp - 1
            vf(p*op%n1 + 1:(p + 1)*op%n1) = v
        end do
        call wrap_tables(op, wt, wz)
        !$omp parallel do default(shared) schedule(static) private(k0, i0, j0, ks, &
        !$omp a, b, x0, acc, col, c)
        do k0 = 1, op%n1
            i0 = mod(k0 - 1, nt) + 1; j0 = (k0 - 1)/nt + 1
            ks = i0 + (j0 - 1)*nt
            x0 = op%src(ks, 1:3)
            ! every source but the target itself
            if (double) then
                acc = double_sum(x0, op%src, vf, 1, ks - 1) &
                    + double_sum(x0, op%src, vf, ks + 1, nf)
            else
                acc = single_sum(x0, op%src, op%srca, vf, 1, ks - 1) &
                    + single_sum(x0, op%src, op%srca, vf, ks + 1, nf)
            end if
            ! patch correction, columns folded into period 0
            c = 0
            do b = plo, plo + pw - 1
                col = mod(wz(j0 + b - 1) - 1, op%np)*nt
                if (double) then
                    do a = plo, plo + pw - 1
                        c = c + 1
                        acc = acc + op%cd(c, k0)*v(col + wt(i0 + a - 1))
                    end do
                else
                    do a = plo, plo + pw - 1
                        c = c + 1
                        acc = acc + op%cs(c, k0)*v(col + wt(i0 + a - 1))
                    end do
                end if
            end do
            out(k0) = acc
        end do
        !$omp end parallel do
    end subroutine

    ! Not PURE: nvfortran rejects the OpenMP SIMD reduction in PURE procedures.
    real(dp) function double_sum(x0, src, v, j1, j2) result(acc)
        ! sum over the sources j1..j2 of (x0 - y).A v/|x0 - y|^3
        real(dp), intent(in) :: x0(3), src(:, :), v(:)
        integer, intent(in) :: j1, j2
        real(dp) :: dx, dy, dz, ri
        integer :: j
        acc = 0
        !$omp simd reduction(+:acc) private(dx, dy, dz, ri)
        do j = j1, j2
            dx = x0(1) - src(j, 1); dy = x0(2) - src(j, 2); dz = x0(3) - src(j, 3)
            ri = 1/sqrt(dx*dx + dy*dy + dz*dz)
            acc = acc + ri*ri*ri*(dx*src(j, 4) + dy*src(j, 5) + dz*src(j, 6))*v(j)
        end do
    end function

    real(dp) function single_sum(x0, src, area, v, j1, j2) result(acc)
        ! sum over the sources j1..j2 of |A| v/|x0 - y|
        real(dp), intent(in) :: x0(3), src(:, :), area(:), v(:)
        integer, intent(in) :: j1, j2
        real(dp) :: dx, dy, dz
        integer :: j
        acc = 0
        !$omp simd reduction(+:acc) private(dx, dy, dz)
        do j = j1, j2
            dx = x0(1) - src(j, 1); dy = x0(2) - src(j, 2); dz = x0(3) - src(j, 3)
            acc = acc + area(j)*v(j)/sqrt(dx*dx + dy*dy + dz*dz)
        end do
    end function

    subroutine second_kind_apply(self, input, output)
        class(second_kind_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        ! the GMRES start x = 0 costs no sweep
        if (all(input == 0)) then
            output = 0
            return
        end if
        call apply_layer(self%op, .true., input, output)
        output = 0.5_dp*input - output
    end subroutine

    subroutine second_kind_solve(op, rhs, x, tol, status)
        ! x = (1/2 - K)^-1 rhs by restarted GMRES to the relative residual tol
        type(toroidal_nystrom_t), intent(in), target :: op
        real(dp), intent(in) :: rhs(:), tol
        real(dp), intent(out) :: x(:)
        integer, intent(out) :: status
        type(second_kind_t) :: a
        real(dp) :: scale, res
        integer :: info, iters
        a%op => op
        status = TNYS_OK
        scale = norm2(rhs)
        x = 0
        if (scale == 0) return
        ! unit right-hand side: real_gmres stops at tol max(|rhs|, 1)
        call real_gmres(a, rhs/scale, x, tol, 500, min(op%n1, 100), info, iters, res)
        x = x*scale
        if (info /= KRYLOV_OK) status = TNYS_SINGULAR
    end subroutine

    subroutine toroidal_nystrom_family_neumann(op, g, u, status)
        ! Columns u from the Neumann data g = du/dn on the grid of one period,
        ! both with the phase of the family of op between the periods.
        type(toroidal_nystrom_t), intent(in) :: op
        complex(dp), intent(in) :: g(:, :)
        complex(dp), intent(out) :: u(:, :)
        integer, intent(out) :: status
        integer :: info
        status = TNYS_BAD_INPUT
        if (.not. allocated(op%family_factors)) return
        if (size(g, 1) /= op%n1 .or. any(shape(u) /= shape(g))) return
        call zgemm('N', 'N', op%n1, size(g, 2), op%n1, (-1.0_dp, 0.0_dp), op%family_single, &
            op%n1, g, op%n1, (0.0_dp, 0.0_dp), u, op%n1)
        call zgetrs('N', op%n1, size(g, 2), op%family_factors, op%n1, op%pivots, u, &
            op%n1, info)
        status = merge(TNYS_OK, TNYS_SINGULAR, info == 0)
    end subroutine

    subroutine toroidal_nystrom_family_annulus(inner, outer, g_inner, g_outer, &
                                               u_inner, u_outer, status)
        ! Traces u on both surfaces of the harmonic function between them from
        ! its Neumann data there. inner and outer hold the same family. In the
        ! family of the constants the net flux of the data has to vanish, and u
        ! has zero mean over both surfaces. Surfaces closer than a twentieth of
        ! the grid spacing are rejected.
        type(toroidal_nystrom_t), intent(in) :: inner, outer
        complex(dp), intent(in) :: g_inner(:, :), g_outer(:, :)
        complex(dp), intent(out) :: u_inner(:, :), u_outer(:, :)
        integer, intent(out) :: status
        complex(dp), allocatable :: a(:, :), b(:, :), s_pw(:, :), s_wp(:, :)
        complex(dp), allocatable :: k_pw(:, :), k_wp(:, :)
        integer, allocatable :: pivots(:)
        real(dp) :: area
        integer :: n, m, i, info, columns
        status = TNYS_BAD_INPUT
        if (.not. (allocated(inner%family_single) .and. allocated(outer%family_single))) &
            return
        if (inner%nfp /= outer%nfp) return
        if (modulo(inner%family - outer%family, inner%nfp) /= 0) return
        n = inner%n1; m = outer%n1
        if (size(g_inner, 1) /= n .or. size(g_outer, 1) /= m) return
        if (size(g_inner, 2) /= size(g_outer, 2)) return
        if (any(shape(u_inner) /= shape(g_inner))) return
        if (any(shape(u_outer) /= shape(g_outer))) return
        call cross_layers(outer, inner%x, s_pw, k_pw, status)
        if (status /= TNYS_OK) return
        call cross_layers(inner, outer%x, s_wp, k_wp, status)
        if (status /= TNYS_OK) return
        allocate (a(n + m, n + m), b(n + m, size(g_inner, 2)), pivots(n + m))
        a(:n, :n) = -inner%family_double; a(:n, n+1:) = k_pw
        a(n+1:, :n) = -k_wp; a(n+1:, n+1:) = outer%family_double
        do i = 1, n + m
            a(i, i) = a(i, i) + 0.5_dp
        end do
        if (modulo(inner%family, inner%nfp) == 0) then
            ! The constants are the null space. Adding the mean to every row
            ! removes it and leaves the solution of zero mean.
            area = sum(inner%jac(:n)) + sum(outer%jac(:m))
            do i = 1, n
                a(:, i) = a(:, i) + inner%jac(i)/area
            end do
            do i = 1, m
                a(:, n + i) = a(:, n + i) + outer%jac(i)/area
            end do
        end if
        columns = size(g_inner, 2)
        call zgemm('N', 'N', n, columns, m, (1.0_dp, 0.0_dp), s_pw, n, g_outer, m, &
            (0.0_dp, 0.0_dp), b, n + m)
        call zgemm('N', 'N', n, columns, n, (-1.0_dp, 0.0_dp), inner%family_single, n, &
            g_inner, n, (1.0_dp, 0.0_dp), b, n + m)
        call zgemm('N', 'N', m, columns, m, (1.0_dp, 0.0_dp), outer%family_single, m, &
            g_outer, m, (0.0_dp, 0.0_dp), b(n + 1, 1), n + m)
        call zgemm('N', 'N', m, columns, n, (-1.0_dp, 0.0_dp), s_wp, m, g_inner, n, &
            (1.0_dp, 0.0_dp), b(n + 1, 1), n + m)
        call zgetrf(n + m, n + m, a, n + m, pivots, info)
        status = TNYS_SINGULAR
        if (info /= 0) return
        call zgetrs('N', n + m, size(b, 2), a, n + m, pivots, b, n + m, info)
        if (info /= 0) return
        u_inner = b(:n, :); u_outer = b(n+1:, :)
        status = TNYS_OK
    end subroutine

    subroutine cross_layers(op, x, single, double, status)
        ! Phased single and double layer of the surface of op at points x off
        ! it. The trapezoidal rule on the grid of op refined ref times in
        ! theta and zeta, geometry and density by trigonometric interpolation:
        ! its error is about exp(-2 pi distance/spacing), and ref makes the
        ! smallest distance three fine spacings.
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: x(:, :)
        complex(dp), allocatable, intent(out) :: single(:, :), double(:, :)
        integer, intent(out) :: status
        integer, parameter :: max_refinement = 60
        real(dp), allocatable :: pt(:, :), pz(:, :), y(:, :, :), an(:, :, :)
        real(dp), allocatable :: g(:, :), dg(:, :), rt(:, :), rz(:, :)
        complex(dp), allocatable :: fold(:, :)
        real(dp) :: r(3), area, distance, ratio_t, ratio_z, kernel, normal_kernel
        integer :: i, j, k, p, ref(2), nt, nz
        ratio_t = huge(1.0_dp); ratio_z = ratio_t
        !$omp parallel do default(shared) private(j, i, k, distance) &
        !$omp reduction(min: ratio_t, ratio_z)
        do j = 1, op%nz
            do i = 1, op%nt
                distance = huge(1.0_dp)
                do k = 1, size(x, 2)
                    distance = min(distance, norm2(x(:, k) - op%xf(:, i, j)))
                end do
                ratio_t = min(ratio_t, distance/(op%ht*norm2(op%tf(:, i, j))))
                ratio_z = min(ratio_z, distance/(op%hz*norm2(op%zf(:, i, j))))
            end do
        end do
        !$omp end parallel do
        status = TNYS_BAD_INPUT
        if (3 > max_refinement*min(ratio_t, ratio_z)) return
        ref = max(1, ceiling(3/[ratio_t, ratio_z]))
        nt = ref(1)*op%nt; nz = ref(2)*op%nz
        pt = trigonometric_interpolation(op%nt, ref(1))
        pz = trigonometric_interpolation(op%nz, ref(2))
        ! density of period p from that of period 0
        allocate (fold(nz, op%np), source=(0.0_dp, 0.0_dp))
        do p = 0, op%nfp - 1
            fold = fold + pz(:, p*op%np + 1:(p + 1)*op%np)*exp(cmplx(0, &
                2*pi*modulo(op%family*p, op%nfp)/op%nfp, dp))
        end do
        allocate (y(3, nt, nz), an(3, nt, nz))
        do i = 1, 3
            y(i, :, :) = matmul(matmul(pt, op%xf(i, :, :)), transpose(pz))
            an(i, :, :) = matmul(matmul(pt, op%af(i, :, :)), transpose(pz))
        end do
        an = an*op%ht*op%hz/product(ref)
        allocate (single(size(x, 2), op%n1), double(size(x, 2), op%n1))
        !$omp parallel do default(shared) &
        !$omp private(k, j, i, r, area, kernel, normal_kernel, g, dg, rt, rz)
        do k = 1, size(x, 2)
            allocate (g(nt, nz), dg(nt, nz))
            do j = 1, nz
                do i = 1, nt
                    r = x(:, k) - y(:, i, j)
                    area = norm2(an(:, i, j))
                    call nystrom_laplace_kernels(r(1), r(2), r(3), an(1, i, j)/area, &
                        an(2, i, j)/area, an(3, i, j)/area, kernel, normal_kernel)
                    g(i, j) = kernel*area; dg(i, j) = normal_kernel*area
                end do
            end do
            rt = matmul(transpose(pt), g); rz = matmul(transpose(pt), dg)
            single(k, :) = reshape(matmul(rt, fold), [op%n1])
            double(k, :) = reshape(matmul(rz, fold), [op%n1])
            deallocate (g, dg)
        end do
        !$omp end parallel do
        status = TNYS_OK
    end subroutine

    pure function trigonometric_interpolation(n, ref) result(p)
        ! Values on ref*n points of the trigonometric interpolant of n values
        ! on [0, 2 pi).
        integer, intent(in) :: n, ref
        real(dp) :: p(ref*n, n), a
        integer :: i, j
        do j = 1, n
            do i = 1, ref*n
                if (i - 1 == ref*(j - 1)) then
                    p(i, j) = 1
                    cycle
                end if
                a = pi*(real(i - 1, dp)/(ref*n) - real(j - 1, dp)/n)
                if (mod(n, 2) == 0) then
                    p(i, j) = sin(n*a)/(n*tan(a))
                else
                    p(i, j) = sin(n*a)/(n*sin(a))
                end if
            end do
        end do
    end function

    subroutine toroidal_nystrom_exterior_neumann(op, g, u, status, tol)
        ! u on the grid of one period from the Neumann data g = du/dn there,
        ! both with the period symmetry of the surface. tol: relative GMRES
        ! residual of the matrix-free form (default 1e-12).
        type(toroidal_nystrom_t), intent(in), target :: op
        real(dp), intent(in) :: g(:)
        real(dp), intent(out) :: u(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tol
        real(dp), allocatable :: rhs(:, :)
        integer :: info
        status = TNYS_BAD_INPUT
        if (size(g) /= op%n1 .or. size(u) /= op%n1) return
        if (op%matrix_free) then
            allocate (rhs(op%n1, 1))
            call apply_layer(op, .false., g, rhs(:, 1))
            call second_kind_solve(op, -rhs(:, 1), u, gmres_tol(tol), status)
            return
        end if
        if (.not. allocated(op%factors)) return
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
    subroutine toroidal_nystrom_solve(op, rhs, x, status, tol)
        ! x = (1/2 - K)^-1 rhs with the factors of the build, or by GMRES to
        ! the relative residual tol (default 1e-12) in the matrix-free form.
        type(toroidal_nystrom_t), intent(in), target :: op
        real(dp), intent(in) :: rhs(:)
        real(dp), intent(out) :: x(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tol
        real(dp), allocatable :: b(:, :)
        integer :: info
        status = TNYS_BAD_INPUT
        if (size(rhs) /= op%n1 .or. size(x) /= op%n1) return
        if (op%matrix_free) then
            call second_kind_solve(op, rhs, x, gmres_tol(tol), status)
            return
        end if
        if (.not. allocated(op%factors)) return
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
                    call layer_gradient(x0 - op%pgeo(1:3, node, k0), op%pgeo(4:6, node, k0), &
                                        gs0, gd0)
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

    subroutine toroidal_nystrom_operator_jvp_transpose_many(op, xdot, v, w, sv, kw, &
        status)
        ! Transposed shape derivatives along the m displacements xdot(3, n1, m):
        ! sv(:, c) = (dS . xdot(:, :, c))^T v and kw(:, c) = (dK . xdot(:, :, c))^T w,
        ! with the quadrature pattern of toroidal_nystrom_operator_jvp_many.
        ! Column l of an operator collects the smooth entries with source l and
        ! the polar entries whose stencil holds l. The target and smooth parts
        ! are gathered per target and applied in one matrix product; a polar
        ! entry also depends on the other nodes of its stencil, which couples l
        ! to its stencil neighbours (polar_pairs).
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: xdot(:, :, :), v(:), w(:)
        real(dp), intent(out) :: sv(:, :), kw(:, :)
        integer, intent(out) :: status
        integer, parameter :: nb = 16
        real(dp), allocatable :: d(:, :, :), xc(:, :, :), es(:, :), ek(:, :)
        real(dp), allocatable :: rot(:, :, :)
        real(dp), allocatable :: osl(:, :), okl(:, :), esl(:, :), ekl(:, :)
        real(dp), allocatable :: cs(:, :, :), ck(:, :, :)
        integer :: m, n1, b0, nbb, l, c
        status = TNYS_BAD_INPUT
        if (.not. allocated(op%af)) return
        m = size(xdot, 3); n1 = op%n1
        if (size(xdot, 1) /= 3 .or. size(xdot, 2) /= n1) return
        if (size(v) /= n1 .or. size(w) /= n1) return
        if (any(shape(sv) /= [n1, m]) .or. any(shape(kw) /= [n1, m])) return
        call column_tangents(op, xdot, d)
        xc = xdot
        rot = period_rotations(op%nfp)
        allocate (es(6, n1), ek(6, n1))
        sv = 0; kw = 0; es = 0; ek = 0
        !$omp parallel default(shared) private(osl, okl, esl, ekl, cs, ck, b0, nbb)
        allocate (osl(n1, m), okl(n1, m), esl(6, n1), ekl(6, n1))
        allocate (cs(3, nb, n1), ck(3, nb, n1))
        osl = 0; okl = 0; esl = 0; ekl = 0
        !$omp do schedule(dynamic, 1)
        do b0 = 1, n1, nb
            nbb = min(nb, n1 - b0 + 1)
            call transpose_targets(op, v, w, rot, b0, nbb, cs, ck, esl, ekl)
            call dgemm('T', 'N', n1, m, 3*nbb, 1.0_dp, cs, 3*nb, xc(1, b0, 1), 3*n1, &
                       1.0_dp, osl, n1)
            call dgemm('T', 'N', n1, m, 3*nbb, 1.0_dp, ck, 3*nb, xc(1, b0, 1), 3*n1, &
                       1.0_dp, okl, n1)
        end do
        !$omp end do
        !$omp critical
        sv = sv + osl; kw = kw + okl; es = es + esl; ek = ek + ekl
        !$omp end critical
        !$omp end parallel
        do c = 1, m
            do l = 1, n1
                sv(l, c) = sv(l, c) + dot_product(es(:, l), d(:, l, c))
                kw(l, c) = kw(l, c) + dot_product(ek(:, l), d(:, l, c))
            end do
        end do
        call polar_pairs(op, d, v, v, 1, 2, rot, out=sv)
        call polar_pairs(op, d, w, w, 2, 2, rot, out=kw)
        status = TNYS_OK
    end subroutine

    subroutine transpose_targets(op, v, w, rot, b0, nbb, cs, ck, es, ek)
        ! For the targets k0 = b0 + t - 1, t = 1, ..., nbb: cs(:, t, l) the
        ! gradient in x_k0 of v_k0 S(k0, l) (ck: w_k0 K(k0, l)); es(:, l) collects
        ! the gradient in (x_l, A_l) of the smooth entries v_k0 S(k0, l).
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: v(:), w(:), rot(:, :, :)
        integer, intent(in) :: b0, nbb
        real(dp), intent(out) :: cs(:, :, :), ck(:, :, :)
        real(dp), intent(inout) :: es(:, :), ek(:, :)
        real(dp) :: x0(3), x0p(3), gs(6), gd(6), gr(3), gq(3), eta, rho, wg, a, b, &
            wq, c, sn
        integer :: t, k0, i0, j0, p, jl, j, dj, col, i, di, l, node, mi, mj, jj
        integer :: nt, nz, q
        integer, allocatable :: wt(:), wz(:)
        nt = op%nt; nz = op%nz; q = op%q
        call wrap_tables(op, wt, wz)
        cs = 0; ck = 0
        do t = 1, nbb
            k0 = b0 + t - 1
            i0 = mod(k0 - 1, nt) + 1; j0 = (k0 - 1)/nt + 1
            x0 = op%xf(:, i0, j0)
            ! smooth part in the frame of each period, as in operator_jvp_many
            do p = 1, op%nfp
                c = rot(1, 1, p); sn = rot(2, 1, p)
                x0p = matmul(transpose(rot(:, :, p)), x0)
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
                        l = col + i
                        call layer_gradient(x0p - op%xf(:, i, jl), op%af(:, i, jl), &
                            gs, gd)
                        gr = gs(1:3); gq = gd(1:3)
                        wg = (1 - eta)*op%ht*op%hz
                        a = v(k0)*wg; b = w(k0)*wg
                        if (p > 1) then
                            gs(1:2) = [c*gs(1) - sn*gs(2), sn*gs(1) + c*gs(2)]
                            gd(1:2) = [c*gd(1) - sn*gd(2), sn*gd(1) + c*gd(2)]
                        end if
                        cs(:, t, l) = cs(:, t, l) + a*gs(1:3)
                        ck(:, t, l) = ck(:, t, l) + b*gd(1:3)
                        es(1:3, l) = es(1:3, l) - a*gr(1:3)
                        es(4:6, l) = es(4:6, l) + a*gs(4:6)
                        ek(1:3, l) = ek(1:3, l) - b*gq(1:3)
                        ek(4:6, l) = ek(4:6, l) + b*gd(4:6)
                    end do
                end do
            end do
            do node = 1, size(op%wpol)
                call layer_gradient(x0 - op%pgeo(1:3, node, k0), &
                                    op%pgeo(4:6, node, k0), gs, gd)
                a = v(k0)*op%wpol(node); b = w(k0)*op%wpol(node)
                do mj = 1, q
                    jj = wz(j0 + op%oj(node) + mj - 2)
                    col = mod(jj - 1, op%np)*nt
                    do mi = 1, q
                        l = col + wt(i0 + op%oi(node) + mi - 2)
                        wq = op%wi(mi, node)*op%wj(mj, node)
                        cs(:, t, l) = cs(:, t, l) + wq*a*gs(1:3)
                        ck(:, t, l) = ck(:, t, l) + wq*b*gd(1:3)
                    end do
                end do
            end do
        end do
    end subroutine

    subroutine toroidal_nystrom_operator_hessian_many(op, xdot, sl, sr, kl, kr, &
                                                      hs, hk, status)
        ! Second shape derivatives of the discrete operators along the m
        ! displacements xdot(3, n1, m), contracted with two densities each:
        ! hs(c, e) = sl^T (d2S[xdot_c, xdot_e]) sr and
        ! hk(c, e) = kl^T (d2K[xdot_c, xdot_e]) kr, with the quadrature pattern of
        ! toroidal_nystrom_operator_jvp_many.
        ! An entry is the generated leaf of r = x - y and the area normal A at
        ! the source; y and A of a polar node are Lagrange interpolants and A is
        ! bilinear in the tangents. The second derivative is the leaf Hessian on
        ! the tangents (dr, dA) plus the leaf gradient on the second tangent of
        ! A. The blocks between a target and all source nodes are gathered per
        ! target and applied to the displacements in one matrix product, the
        ! blocks between two nodes of one polar stencil as node pairs over all
        ! targets (polar_pairs). hs and hk are symmetric by construction.
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: xdot(:, :, :), sl(:), sr(:), kl(:), kr(:)
        real(dp), intent(out) :: hs(:, :), hk(:, :)
        integer, intent(out) :: status
        integer, parameter :: nb = 4
        real(dp), allocatable :: d(:, :, :), td(:, :, :), zd(:, :, :), xc(:, :, :)
        real(dp), allocatable :: rot(:, :, :), qs(:, :, :), qk(:, :, :)
        real(dp), allocatable :: mhs(:, :), mhk(:, :), gas(:, :), gak(:, :)
        real(dp), allocatable :: sss(:, :), ssk(:, :), msl(:, :), mkl(:, :)
        real(dp), allocatable :: gasl(:, :), gakl(:, :), sssl(:, :), sskl(:, :)
        real(dp), allocatable :: bt(:, :), et(:, :)
        integer :: m, n1, b0, nbb, l, c
        status = TNYS_BAD_INPUT
        if (.not. allocated(op%af)) return
        m = size(xdot, 3); n1 = op%n1
        if (size(xdot, 1) /= 3 .or. size(xdot, 2) /= n1) return
        if (size(sl) /= n1 .or. size(sr) /= n1) return
        if (size(kl) /= n1 .or. size(kr) /= n1) return
        if (any(shape(hs) /= [m, m]) .or. any(shape(hk) /= [m, m])) return
        call column_tangents(op, xdot, d, td, zd)
        xc = xdot
        rot = period_rotations(op%nfp)
        allocate (mhs(m, m), mhk(m, m), gas(3, n1), gak(3, n1), sss(21, n1), ssk(21, &
            n1))
        mhs = 0; mhk = 0; gas = 0; gak = 0; sss = 0; ssk = 0
        !$omp parallel default(shared) private(msl, mkl, gasl, gakl, sssl, sskl, bt, &
        !$omp et, b0, nbb)
        allocate (msl(m, m), mkl(m, m), gasl(3, n1), gakl(3, n1), sssl(21, n1), &
            sskl(21, n1))
        allocate (bt(6*n1, 6*nb), et(m, 6*nb))
        msl = 0; mkl = 0; gasl = 0; gakl = 0; sssl = 0; sskl = 0
        !$omp do schedule(dynamic, 1)
        do b0 = 1, n1, nb
            nbb = min(nb, n1 - b0 + 1)
            call hessian_targets(op, sl, sr, kl, kr, rot, b0, nbb, bt, gasl, gakl, &
                sssl, sskl)
            ! the target-source blocks of both operators: X^T (B D) over the block
            call dgemm('T', 'N', m, 6*nb, 6*n1, 1.0_dp, d, 6*n1, bt, 6*n1, 0.0_dp, &
                et, m)
            call dgemm('N', 'N', m, m, 3*nbb, 1.0_dp, et, m, xc(1, b0, 1), 3*n1, &
                       1.0_dp, msl, m)
            call dgemm('N', 'N', m, m, 3*nbb, 1.0_dp, et(1, 3*nb + 1), m, &
                       xc(1, b0, 1), 3*n1, 1.0_dp, mkl, m)
        end do
        !$omp end do
        !$omp critical
        mhs = mhs + msl; mhk = mhk + mkl; gas = gas + gasl; gak = gak + gakl
        sss = sss + sssl; ssk = ssk + sskl
        !$omp end critical
        !$omp end parallel
        ! gradient in A on the second tangent of A: orientation g . (X_theta' x
        ! X_zeta'')
        allocate (qs(3, n1, m), qk(3, n1, m))
        do c = 1, m
            do l = 1, n1
                call nystrom_area_normal_second(gas(1, l), gas(2, l), gas(3, l), &
                    zd(1, l, c), zd(2, l, c), zd(3, l, c), qs(1, l, c), qs(2, l, c), &
                        qs(3, l, c))
                call nystrom_area_normal_second(gak(1, l), gak(2, l), gak(3, l), &
                    zd(1, l, c), zd(2, l, c), zd(3, l, c), qk(1, l, c), qk(2, l, c), &
                        qk(3, l, c))
            end do
        end do
        call dgemm('T', 'N', m, m, 3*n1, op%orientation, td, 3*n1, qs, 3*n1, 1.0_dp, &
            mhs, m)
        call dgemm('T', 'N', m, m, 3*n1, op%orientation, td, 3*n1, qk, 3*n1, 1.0_dp, &
            mhk, m)
        call polar_pairs(op, d, sl, sr, 1, 1, rot, sdiag=sss, mh=mhs)
        call polar_pairs(op, d, kl, kr, 2, 1, rot, sdiag=ssk, mh=mhk)
        hs = mhs + transpose(mhs)
        hk = mhk + transpose(mhk)
        status = TNYS_OK
    end subroutine

    subroutine hessian_targets(op, sl, sr, kl, kr, rot, b0, nbb, b, gas, gak, sss, ssk)
        ! For the targets k0 = b0 + t - 1, t = 1, ..., nbb, with F = sl^T S sr:
        ! b(6 (l - 1) + e, 3 (t - 1) + a) = d2F/(dx_k0,a dz_l,e), z_l = (x_l, A_l)
        ! of period 0, and the columns 3 nb + 3 (t - 1) + a likewise for
        ! G = kl^T K kr (nb = size(b, 2)/6). The target-target blocks are added
        ! to sss(:, k0), the source-source blocks of the smooth part to
        ! sss(:, l) (packed, hp, without the source signs psgn), the gradients
        ! in A_l to gas(:, l); ssk, gak for G.
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: sl(:), sr(:), kl(:), kr(:), rot(:, :, :)
        integer, intent(in) :: b0, nbb
        real(dp), intent(out) :: b(:, :)
        real(dp), intent(inout) :: gas(:, :), gak(:, :), sss(:, :), ssk(:, :)
        real(dp) :: x0(3), x0p(3), gs(6), gd(6), hs(21), hd(21), ms(3, 6), mk(3, 6)
        real(dp) :: tts(3, 3), ttk(3, 3), tps(3, 3), tpk(3, 3), rp(3, 3), row(6)
        real(dp) :: eta, rho, wg, as, ak, vs, ws, gsr(3), gkr(3), c, sn
        integer :: t, k0, i0, j0, p, jl, j, dj, col, i, di, l, node, mi, mj, jj, e
        integer :: nt, nz, q, nb, pr, cs, ck, i1, nseg, seg, mlo, mhi, k
        integer, allocatable :: wt(:), wz(:)
        nt = op%nt; nz = op%nz; q = op%q; nb = size(b, 2)/6
        call wrap_tables(op, wt, wz)
        b = 0
        do t = 1, nbb
            k0 = b0 + t - 1
            i0 = mod(k0 - 1, nt) + 1; j0 = (k0 - 1)/nt + 1
            x0 = op%xf(:, i0, j0)
            cs = 3*(t - 1); ck = 3*nb + 3*(t - 1)
            tts = 0; ttk = 0
            ! smooth part in the frame of each period: r = R_p^T x0 - y, so the
            ! source blocks come out folded and the target ones turn by R_p
            do p = 1, op%nfp
                rp = rot(:, :, p); c = rp(1, 1); sn = rp(2, 1)
                x0p = matmul(transpose(rp), x0)
                tps = 0; tpk = 0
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
                        l = col + i
                        wg = (1 - eta)*op%ht*op%hz
                        as = sl(k0)*wg*sr(l); ak = kl(k0)*wg*kr(l)
                        call layer_hessian(x0p - op%xf(:, i, jl), op%af(:, i, jl), &
                                           gs, gd, hs, hd)
                        call add_rr(tps, as, hs); call add_rr(tpk, ak, hd)
                        ms = target_block(as, hs); mk = target_block(ak, hd)
                        if (p > 1) then
                            row = ms(1, :); ms(1, :) = c*row - sn*ms(2, :)
                            ms(2, :) = sn*row + c*ms(2, :)
                            row = mk(1, :); mk(1, :) = c*row - sn*mk(2, :)
                            mk(2, :) = sn*row + c*mk(2, :)
                        end if
                        do e = 1, 3
                            b(6*l - 5:6*l, cs + e) = b(6*l - 5:6*l, cs + e) + ms(e, :)
                            b(6*l - 5:6*l, ck + e) = b(6*l - 5:6*l, ck + e) + mk(e, :)
                        end do
                        sss(:, l) = sss(:, l) + as*hs
                        ssk(1:15, l) = ssk(1:15, l) + ak*hd(1:15)
                        gas(:, l) = gas(:, l) + as*gs(4:6)
                        gak(:, l) = gak(:, l) + ak*gd(4:6)
                    end do
                end do
                tts = tts + matmul(rp, matmul(tps, transpose(rp)))
                ttk = ttk + matmul(rp, matmul(tpk, transpose(rp)))
            end do
            ! polar part: y and A interpolated from the stencil, whose rows lie in
            ! the period pr of jj, rotated back by R^T. A stencil row is one or,
            ! across theta = 0, two runs of consecutive nodes.
            do node = 1, size(op%wpol)
                call layer_hessian(x0 - op%pgeo(1:3, node, k0), op%pgeo(4:6, node, &
                    k0), &
                                   gs, gd, hs, hd)
                i1 = wt(i0 + op%oi(node) - 1)
                nseg = merge(1, 2, i1 + q - 1 <= nt)
                vs = 0; ws = 0
                do mj = 1, q
                    jj = wz(j0 + op%oj(node) + mj - 2)
                    col = mod(jj - 1, op%np)*nt
                    do mi = 1, q
                        l = col + wt(i0 + op%oi(node) + mi - 2)
                        vs = vs + op%wi(mi, node)*op%wj(mj, node)*sr(l)
                        ws = ws + op%wi(mi, node)*op%wj(mj, node)*kr(l)
                    end do
                end do
                as = sl(k0)*op%wpol(node)*vs; ak = kl(k0)*op%wpol(node)*ws
                call add_rr(tts, as, hs); call add_rr(ttk, ak, hd)
                do mj = 1, q
                    jj = wz(j0 + op%oj(node) + mj - 2)
                    col = mod(jj - 1, op%np)*nt
                    pr = (jj - 1)/op%np + 1
                    ms = target_block(op%wj(mj, node)*as, hs)
                    mk = target_block(op%wj(mj, node)*ak, hd)
                    gsr = op%wj(mj, node)*as*gs(4:6); gkr = op%wj(mj, node)*ak*gd(4:6)
                    if (pr > 1) then
                        rp = rot(:, :, pr)
                        ms(:, 1:3) = matmul(ms(:, 1:3), rp)
                        ms(:, 4:6) = matmul(ms(:, 4:6), rp)
                        mk(:, 1:3) = matmul(mk(:, 1:3), rp)
                        mk(:, 4:6) = matmul(mk(:, 4:6), rp)
                        gsr = matmul(transpose(rp), gsr)
                        gkr = matmul(transpose(rp), gkr)
                    end if
                    do seg = 1, nseg
                        if (seg == 1) then
                            mlo = 1; mhi = min(q, nt - i1 + 1); l = col + i1
                        else
                            mlo = nt - i1 + 2; mhi = q; l = col + 1
                        end if
                        do e = 1, 3
                            k = 6*l - 5
                            do mi = mlo, mhi
                                b(k:k + 5, cs + e) = b(k:k + 5, cs + e) + op%wi(mi, &
                                    node)*ms(e, :)
                                b(k:k + 5, ck + e) = b(k:k + 5, ck + e) + op%wi(mi, &
                                    node)*mk(e, :)
                                k = k + 6
                            end do
                        end do
                        k = l
                        do mi = mlo, mhi
                            gas(:, k) = gas(:, k) + op%wi(mi, node)*gsr
                            gak(:, k) = gak(:, k) + op%wi(mi, node)*gkr
                            k = k + 1
                        end do
                    end do
                end do
            end do
            do e = 1, 3
                do j = e, 3
                    sss(hp(e, j), k0) = sss(hp(e, j), k0) + tts(e, j)
                    ssk(hp(e, j), k0) = ssk(hp(e, j), k0) + ttk(e, j)
                end do
            end do
        end do
    end subroutine

    pure function target_block(a, h) result(blk)
        ! a d2e/(dr d(y, A)) of the leaf for r = x - y: a [-h_rr | h_rA]
        real(dp), intent(in) :: a, h(21)
        real(dp) :: blk(3, 6)
        blk(1, 1) = -a*h(1); blk(2, 1) = -a*h(2); blk(3, 1) = -a*h(3)
        blk(1, 2) = -a*h(2); blk(2, 2) = -a*h(7); blk(3, 2) = -a*h(8)
        blk(1, 3) = -a*h(3); blk(2, 3) = -a*h(8); blk(3, 3) = -a*h(12)
        blk(1, 4) = a*h(4); blk(2, 4) = a*h(9); blk(3, 4) = a*h(13)
        blk(1, 5) = a*h(5); blk(2, 5) = a*h(10); blk(3, 5) = a*h(14)
        blk(1, 6) = a*h(6); blk(2, 6) = a*h(11); blk(3, 6) = a*h(15)
    end function

    pure subroutine add_rr(t, a, h)
        ! t += a h_rr (h packed, hp)
        real(dp), intent(inout) :: t(3, 3)
        real(dp), intent(in) :: a, h(21)
        t(:, 1) = t(:, 1) + a*[h(1), h(2), h(3)]
        t(:, 2) = t(:, 2) + a*[h(2), h(7), h(8)]
        t(:, 3) = t(:, 3) + a*[h(3), h(8), h(12)]
    end subroutine

    subroutine polar_pairs(op, d, left, right, which, mode, rot, sdiag, mh, out)
        ! A polar entry of target k0 at node nu weights the stencil node s with
        ! W(s) = wi wj, so its second derivative (mode 1) and its transposed
        ! first derivative (mode 2) pair two nodes s, s' = s + delta of one
        ! stencil with W(s) W(s'), |delta| < q per index. These pair blocks P(s,
        ! s + delta) of the operator which (1: S, 2: K) are gathered over all
        ! targets and nodes row by row on the full turn and applied to the
        ! rotated displacements d (6, n1, m) at once:
        !   mode 1, F = left^T op right: mh += sum d(s)^T P d(s + delta) over the
        !       half plane of delta, delta = 0 halved, P the blocks of the leaf
        !       Hessian in the source variables; sdiag(:, l) adds the blocks
        !       collected on the diagonal of node l of period 0;
        !   mode 2: out(l(s), :) += sum P . d(s + delta), P = left_k0 times the
        !       leaf gradient in the source variables.
        ! The theta pass runs per node. In zeta, wj(m) wj(m + dj) is a
        ! polynomial of degree 2 q - 2 in the node's stencil position fz, so it
        ! equals its interpolant on 2 q - 1 points, and the zeta pass runs once
        ! per point instead of once per node.
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: d(:, :, :), left(:), right(:), rot(:, :, :)
        integer, intent(in) :: which, mode
        real(dp), intent(in), optional :: sdiag(:, :)
        real(dp), intent(inout), optional :: mh(:, :), out(:, :)
        real(dp), allocatable :: tc(:), utab(:, :, :), lam(:, :), lw(:), dx(:, :, :, :)
        real(dp), allocatable :: gb(:, :, :, :, :), fx(:, :, :), g(:, :, :)
        real(dp), allocatable :: h(:, :, :, :)
        real(dp), allocatable :: zc(:, :, :), dz(:, :, :), mloc(:, :)
        integer :: nt, np, q, nb, ncomp, dilo, m, nnode, alo, ahi, zlo, zhi, shlo, shhi
        integer :: chunk, nw, n, k, mj, dj, node, z, zr, p, c, i, l, z1, z2, a2
        integer :: adone, a
        nt = op%nt; np = op%np; q = op%q; nb = 2*q - 1; m = size(d, 3)
        nnode = size(op%wpol)
        if (mode == 1) then
            ncomp = merge(21, 15, which == 1); dilo = 0
        else
            ncomp = 6; dilo = -(q - 1)
        end if
        ! interpolation points of the stencil position, the pair weights there
        ! and the Lagrange basis at every node's position
        allocate (tc(nb), utab(nb, q, -(q - 1):q - 1), lam(nb, nnode), lw(q))
        utab = 0
        do n = 1, nb
            tc(n) = q/2 - 0.5_dp + 0.5_dp*cos(pi*(2*n - 1)/(2*nb))
            call lagrange_weights(tc(n), q, lw)
            do dj = -(q - 1), q - 1
                do mj = max(1, 1 - dj), min(q, q - dj)
                    utab(n, mj, dj) = lw(mj)*lw(mj + dj)
                end do
            end do
        end do
        do node = 1, nnode
            do n = 1, nb
                lam(n, node) = 1
                do k = 1, nb
                    if (k == n) cycle
                    lam(n, node) = lam(n, node)*(op%fz(node) - tc(k))/(tc(n) - tc(k))
                end do
            end do
        end do
        ! anchor rows a = j0 + oj (stencil rows a, ..., a + q - 1), the pair
        ! rows z on the full turn, and d rotated into them
        alo = 1 + minval(op%oj); ahi = np + maxval(op%oj)
        zlo = alo; zhi = ahi + q - 1
        shlo = minval(op%oi); shhi = maxval(op%oi) + q - 1
        allocate (dx(1 - q:nt + q, 6, m, zlo - q + 1:zhi + q - 1))
        do z = lbound(dx, 4), ubound(dx, 4)
            zr = modulo(z - 1, np) + 1
            p = modulo((z - zr)/np, op%nfp) + 1
            do c = 1, m
                do i = 1 - q, nt + q
                    l = modulo(i - 1, nt) + 1 + (zr - 1)*nt
                    dx(i, 1:3, c, z) = matmul(rot(:, :, p), d(1:3, l, c))
                    dx(i, 4:6, c, z) = matmul(rot(:, :, p), d(4:6, l, c))
                end do
            end do
        end do
        ! a chunk of pair rows at a time, its anchors in a ring of nw rows; in
        ! mode 2 the rows of a chunk fold to distinct rows of period 0
        chunk = max_threads()
        if (mode == 2) chunk = min(chunk, np)
        nw = chunk + q
        allocate (gb(nt, dilo:q - 1, nb, ncomp, 0:nw - 1))
        !$omp parallel default(shared) private(fx, g, h, zc, dz, mloc, z1, z2, a2, &
        !$omp adone, a, z)
        allocate (fx(1 - shhi:nt - shlo, ncomp, 16), g(nt, dilo:q - 1, 16))
        allocate (h(nt, dilo:q - 1, -(q - 1):q - 1, ncomp))
        allocate (zc(nt, 6, m), dz(nt, 6, m), mloc(m, m))
        mloc = 0
        z1 = zlo; adone = alo - 1
        do while (z1 <= zhi)
            z2 = min(z1 + chunk - 1, zhi)
            a2 = min(z2, ahi)
            !$omp do schedule(dynamic, 1)
            do a = adone + 1, a2
                call pair_anchor(op, a, left, right, which, mode, lam, shhi, fx, g, &
                                 gb(:, :, :, :, modulo(a, nw)))
            end do
            !$omp end do
            adone = max(adone, a2)
            !$omp do schedule(dynamic, 1)
            do z = z1, z2
                call pair_row(op, z, mode, alo, ahi, nw, utab, gb, dx, h, zc, dz, &
                              mloc, sdiag, out)
            end do
            !$omp end do
            z1 = z2 + 1
        end do
        if (mode == 1) then
            !$omp critical
            mh = mh + mloc
            !$omp end critical
        end if
        !$omp end parallel
    end subroutine

    subroutine pair_anchor(op, a, left, right, which, mode, lam, shhi, fx, g, gslot)
        ! Pair sums of anchor row a: for every node with a target row j0 = a - oj,
        ! the leaf terms F of the targets of that row (fx), their theta pass
        ! g(s, di) = sum_mi wi(mi) wi(mi + di) F(s - oi - mi + 1), and the zeta
        ! projection gslot(:, di, n, :) += lam(n, node) g(:, di, :). Nodes go in
        ! blocks of size(fx, 3), one component at a time, so that its part of
        ! gslot stays in cache.
        type(toroidal_nystrom_t), intent(in) :: op
        integer, intent(in) :: a, which, mode, shhi
        real(dp), intent(in) :: left(:), right(:), lam(:, :)
        real(dp), intent(inout) :: fx(1 - shhi:, :, :), g(:, :, :)
        real(dp), intent(out) :: gslot(:, :, :, :)
        real(dp) :: lt(size(fx, 3), size(lam, 1))
        real(dp) :: x0(3), gs(6), gd(6), hs(21), hd(21), c, vs, u
        integer :: nt, np, q, node, j0, i0, k0, mi, mj, l, di, dilo, sh, comp, ncomp, i
        integer :: ndi, nbk, nv, b0, kk, nk
        integer, allocatable :: wt(:), wz(:), valid(:)
        nt = op%nt; np = op%np; q = op%q
        ncomp = size(gslot, 4); ndi = size(gslot, 2); dilo = q - ndi
        nbk = size(fx, 3)
        call wrap_tables(op, wt, wz)
        gslot = 0
        valid = pack([(node, node=1, size(op%wpol))], &
            a - op%oj >= 1 .and. a - op%oj <= np)
        nv = size(valid)
        do b0 = 1, nv, nbk
            do kk = 1, min(nbk, nv - b0 + 1)
                node = valid(b0 + kk - 1)
                j0 = a - op%oj(node)
                do i0 = 1, nt
                    k0 = i0 + (j0 - 1)*nt
                    x0 = op%xf(:, i0, j0)
                    if (mode == 1) then
                        call layer_hessian(x0 - op%pgeo(1:3, node, k0), &
                                           op%pgeo(4:6, node, k0), gs, gd, hs, hd)
                        vs = 0
                        do mj = 1, q
                            l = mod(wz(j0 + op%oj(node) + mj - 2) - 1, np)*nt
                            do mi = 1, q
                                vs = vs + op%wi(mi, node)*op%wj(mj, node)* &
                                     right(l + wt(i0 + op%oi(node) + mi - 2))
                            end do
                        end do
                        c = left(k0)*op%wpol(node)*vs
                        if (which == 1) then
                            fx(i0, :, kk) = c*psgn(1:ncomp)*hs(1:ncomp)
                        else
                            fx(i0, :, kk) = c*psgn(1:ncomp)*hd(1:ncomp)
                        end if
                    else
                        call layer_gradient(x0 - op%pgeo(1:3, node, k0), &
                                            op%pgeo(4:6, node, k0), gs, gd)
                        c = left(k0)*op%wpol(node)
                        if (which == 2) gs = gd
                        fx(i0, 1:3, kk) = -c*gs(1:3); fx(i0, 4:6, kk) = c*gs(4:6)
                    end if
                end do
                do i = lbound(fx, 1), ubound(fx, 1)
                    if (i >= 1 .and. i <= nt) cycle
                    fx(i, :, kk) = fx(modulo(i - 1, nt) + 1, :, kk)
                end do
            end do
            nk = min(nbk, nv - b0 + 1)
            do kk = 1, nk
                lt(kk, :) = lam(:, valid(b0 + kk - 1))
            end do
            do comp = 1, ncomp
                do kk = 1, nk
                    node = valid(b0 + kk - 1)
                    g(:, :, kk) = 0
                    do di = dilo, q - 1
                        do mi = max(1, 1 - di), min(q, q - di)
                            u = op%wi(mi, node)*op%wi(mi + di, node)
                            sh = op%oi(node) + mi - 1
                            g(:, di - dilo + 1, kk) = g(:, di - dilo + 1, kk) + &
                                                      u*fx(1 - sh:nt - sh, comp, kk)
                        end do
                    end do
                end do
                ! gslot(:, :, n, comp) += sum over the block of g lam(n, node)
                call dgemm('N', 'N', nt*ndi, size(lam, 1), nk, 1.0_dp, g, nt*ndi, &
                           lt, nbk, 1.0_dp, gslot(:, :, :, comp), nt*ndi)
            end do
        end do
    end subroutine

    subroutine pair_row(op, z, mode, alo, ahi, nw, utab, gb, dx, h, zc, dz, mloc, &
                        sdiag, out)
        ! Pair blocks of row z: h(:, di, dj, comp) = sum over the stencil rows mj
        ! and points n of utab(n, mj, dj) gb(anchor z - mj + 1), then applied to
        ! the rotated displacements dx (see polar_pairs).
        type(toroidal_nystrom_t), intent(in) :: op
        integer, intent(in) :: z, mode, alo, ahi, nw
        real(dp), intent(in) :: utab(:, :, -(op%q - 1):), gb(:, :, :, :, 0:)
        real(dp), intent(in) :: dx(1 - op%q:, :, :, :)
        real(dp), intent(inout) :: h(:, :, -(op%q - 1):, :), zc(:, :, :), dz(:, :, :)
        real(dp), intent(inout) :: mloc(:, :)
        real(dp), intent(in), optional :: sdiag(:, :)
        real(dp), intent(inout), optional :: out(:, :)
        real(dp) :: hv(op%nt), ut(size(utab, 1), 2*op%q - 1)
        integer :: nt, q, ncomp, ndi, dilo, comp, dj, mj, an, s, di, e, f, c, zr, base
        integer :: m, zlo
        nt = op%nt; q = op%q; m = size(dx, 3)
        ncomp = size(gb, 4); ndi = size(gb, 2); dilo = q - ndi
        ! dx rows start q - 1 below the lowest pair row alo
        zlo = alo - (q - 1)
        ! h(:, :, dj, comp) = sum over the stencil rows mj of gb(anchor z - mj + 1)
        ! times utab(:, mj, dj), which vanishes where mj + dj leaves the stencil
        h = 0
        do mj = 1, q
            an = z - mj + 1
            if (an < alo .or. an > ahi) cycle
            s = modulo(an, nw)
            ut = utab(:, mj, :)
            do comp = 1, ncomp
                call dgemm('N', 'N', nt*ndi, 2*q - 1, size(utab, 1), 1.0_dp, &
                           gb(:, :, :, comp, s), nt*ndi, ut, size(utab, 1), 1.0_dp, &
                           h(:, :, :, comp), nt*ndi)
            end do
        end do
        if (mode == 1) then
            if (z >= 1 .and. z <= op%np) then
                do comp = 1, ncomp
                    h(:, 1, 0, comp) = h(:, 1, 0, comp) + &
                                       psgn(comp)*sdiag(comp, (z - 1)*nt + 1:z*nt)
                end do
            end if
            zc = 0
            do comp = 1, ncomp
                e = pe(comp); f = pf(comp)
                do dj = -(q - 1), q - 1
                    do di = 0, q - 1
                        if (di == 0 .and. dj < 0) cycle
                        hv = h(:, di + 1, dj, comp)
                        if (di == 0 .and. dj == 0) hv = 0.5_dp*hv
                        do c = 1, m
                            zc(:, e, c) = zc(:, e, c) + &
                                          hv*dx(1 + di:nt + di, f, c, z + dj - zlo + 1)
                            if (e /= f) zc(:, f, c) = zc(:, f, c) + &
                                          hv*dx(1 + di:nt + di, e, c, z + dj - zlo + 1)
                        end do
                    end do
                end do
            end do
            dz = dx(1:nt, :, :, z - zlo + 1)
            call dgemm('T', 'N', m, m, 6*nt, 1.0_dp, dz, 6*nt, zc, 6*nt, 1.0_dp, &
                mloc, m)
        else
            zr = modulo(z - 1, op%np) + 1
            base = (zr - 1)*nt
            do comp = 1, ncomp
                do dj = -(q - 1), q - 1
                    do di = dilo, q - 1
                        hv = h(:, di - dilo + 1, dj, comp)
                        do c = 1, m
                            out(base + 1:base + nt, c) = out(base + 1:base + nt, c) + &
                                hv*dx(1 + di:nt + di, comp, c, z + dj - zlo + 1)
                        end do
                    end do
                end do
            end do
        end if
    end subroutine

    subroutine column_tangents(op, xdot, d, td, zd)
        ! d(1:3, :, c) = xdot(:, :, c) and d(4:6, :, c) the tangent of the area
        ! normal of period 0; td, zd the tangents of X_theta and X_zeta.
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: xdot(:, :, :)
        real(dp), allocatable, intent(out) :: d(:, :, :)
        real(dp), allocatable, intent(out), optional :: td(:, :, :), zd(:, :, :)
        real(dp), allocatable :: df(:, :, :), adot(:, :, :), tfd(:, :, :), zfd(:, :, :)
        integer :: k, m
        m = size(xdot, 3)
        allocate (d(6, op%n1, m))
        if (present(td)) allocate (td(3, op%n1, m))
        if (present(zd)) allocate (zd(3, op%n1, m))
        !$omp parallel do default(shared) private(k, df, adot, tfd, zfd) &
        !$omp schedule(dynamic, 1)
        do k = 1, m
            call full_turn_shape(op, xdot(:, :, k), df, adot, tfd, zfd)
            d(1:3, :, k) = xdot(:, :, k)
            d(4:6, :, k) = reshape(adot(:, :, 1:op%np), [3, op%n1])
            if (present(td)) td(:, :, k) = reshape(tfd, [3, op%n1])
            if (present(zd)) zd(:, :, k) = reshape(zfd, [3, op%n1])
        end do
        !$omp end parallel do
    end subroutine

    pure function period_rotations(nfp) result(rot)
        ! rot(:, :, p): rotation about z by 2 pi (p - 1)/nfp
        integer, intent(in) :: nfp
        real(dp) :: rot(3, 3, nfp), c, s
        integer :: p
        do p = 1, nfp
            c = cos(2*pi*(p - 1)/nfp); s = sin(2*pi*(p - 1)/nfp)
            rot(:, :, p) = reshape([c, s, 0.0_dp, -s, c, 0.0_dp, 0.0_dp, 0.0_dp, &
                                    1.0_dp], [3, 3])
        end do
    end function

    pure subroutine wrap_tables(op, wt, wz)
        ! wrapped theta and full-turn zeta indices of the polar stencils
        type(toroidal_nystrom_t), intent(in) :: op
        integer, allocatable, intent(out) :: wt(:), wz(:)
        integer :: lo, i
        lo = -(2*op%q + ceiling(op%r0) + 2)
        allocate (wt(lo:op%nt + 2*op%q + ceiling(op%r0) + 2))
        allocate (wz(lo:op%nz + 2*op%q + ceiling(op%r0) + 2))
        do i = lbound(wt, 1), ubound(wt, 1)
            wt(i) = modulo(i, op%nt) + 1
        end do
        do i = lbound(wz, 1), ubound(wz, 1)
            wz(i) = modulo(i, op%nz) + 1
        end do
    end subroutine

    integer function max_threads()
        !$ use omp_lib, only: omp_get_max_threads
        max_threads = 1
        !$ max_threads = omp_get_max_threads()
    end function

    pure subroutine layer_hessian(r, av, gs, gd, hs, hd)
        ! gradients and Hessians (packed, hp) of the single- and double-layer
        ! entries in (r, A); the A-A block of the double layer vanishes
        real(dp), intent(in) :: r(3), av(3)
        real(dp), intent(out) :: gs(6), gd(6), hs(21), hd(21)
        call nystrom_layer_entries_hessian(r(1), r(2), r(3), av(1), av(2), av(3), &
            gs(1), gs(2), gs(3), gs(4), gs(5), gs(6), hs(1), hs(2), hs(3), hs(4), &
            hs(5), hs(6), hs(7), hs(8), hs(9), hs(10), hs(11), hs(12), hs(13), hs(14), &
            hs(15), hs(16), hs(17), hs(18), hs(19), hs(20), hs(21), gd(1), gd(2), &
            gd(3), gd(4), gd(5), gd(6), hd(1), hd(2), hd(3), hd(4), hd(5), hd(6), &
            hd(7), hd(8), hd(9), hd(10), hd(11), hd(12), hd(13), hd(14), hd(15))
        hd(16:21) = 0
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
        ! tangents of the area normal and of the parameter tangents. The zeta
        ! tangent is the full-turn spectral derivative of the rotated
        ! displacement, as the build differentiates the surface: the period
        ! derivative of the co-rotating field differs from it where the
        ! rotation shifts a mode onto or past the full-turn Nyquist mode.
        type(toroidal_nystrom_t), intent(in) :: op
        real(dp), intent(in) :: xdot(:, :)
        real(dp), allocatable, intent(out) :: df(:, :, :), adot(:, :, :)
        real(dp), allocatable, intent(out), optional :: tfd(:, :, :), zfd(:, :, :)
        real(dp), allocatable :: v(:, :, :), td(:, :, :), zd(:, :, :)
        real(dp) :: c, s, rot(3, 3)
        integer :: p, i, j, k
        allocate (v(3, op%nt, op%np), td(3, op%nt, op%np), zd(3, op%nt, op%np))
        v = reshape(xdot, [3, op%nt, op%np])
        allocate (df(3, op%nt, op%nz), adot(3, op%nt, op%nz))
        df(:, :, 1:op%np) = v
        do p = 1, op%nfp - 1
            c = cos(2*pi*p/op%nfp); s = sin(2*pi*p/op%nfp)
            rot = reshape([c, s, 0.0_dp, -s, c, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
            do j = 1, op%np
                do i = 1, op%nt
                    df(:, i, p*op%np + j) = matmul(rot, v(:, i, j))
                end do
            end do
        end do
        do k = 1, 3
            td(k, :, :) = matmul(op%dt, v(k, :, :))
            zd(k, :, :) = transpose(matmul(op%dzf(1:op%np, :), transpose(df(k, :, :))))
        end do
        do j = 1, op%np
            do i = 1, op%nt
                adot(:, i, j) = op%orientation*(cross(td(:, i, j), op%zf(:, i, j)) + &
                                                cross(op%tf(:, i, j), zd(:, i, j)))
            end do
        end do
        do p = 1, op%nfp - 1
            c = cos(2*pi*p/op%nfp); s = sin(2*pi*p/op%nfp)
            rot = reshape([c, s, 0.0_dp, -s, c, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
            do j = 1, op%np
                do i = 1, op%nt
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

    pure real(dp) function gmres_tol(tol)
        real(dp), intent(in), optional :: tol
        gmres_tol = 1.0e-12_dp
        if (present(tol)) gmres_tol = tol
    end function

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
