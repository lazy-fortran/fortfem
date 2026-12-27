module fortfem_spline_derham
    !! Discrete de Rham complex of a C0 multipatch spline section, optionally
    !! extended by a periodic Fourier direction t
    !! (doc/design/multipatch_spline_spaces.md, de Rham complex).
    !!
    !! On each block with B-splines N_i of degree p and the Curry-Schoenberg
    !! derivative splines D_i = p/(t_(i+p+1) - t_(i+1)) N_(i+1,p-1), so that
    !! N_i' = D_(i-1) - D_i, the forms are N_i N_j (0), D_i N_j dxi1 and
    !! N_i D_j dxi2 (1), D_i D_j dxi1 dxi2 (2). Their degrees of freedom are
    !! the nodes, edges and faces of the control mesh; interface edges are
    !! shared with an orientation sign (edges run from the lower to the
    !! higher global node), so grad and curl are incidence matrices.
    !! Along t the nodal basis L_k is the trigonometric cardinal basis at
    !! t_k = (k - 1)/n and the edge basis H_k the trigonometric histopolation
    !! basis on [t_k, t_(k+1)], n = 2M + 1, with L_k' = H_(k-1) - H_k; or
    !! periodic splines N_k of degree q on n uniform elements with the
    !! derivative splines D_k = N_(k,q-1)/h, N_k' = D_(k-1) - D_k, whose
    !! degrees of freedom are the values at the Greville points t_k and the
    !! integrals over [t_k, t_k + h].
    !!
    !! 3D spaces and global order (section index fastest):
    !!   V0 = N x T, V1 = [E x T ; N x T'], V2 = [F x T ; E x T'],
    !!   V3 = F x T';
    !!   grad = [G x I ; I x Dt], curl = [[C x I, 0] ; [I x Dt, -G x I]],
    !!   div = [I x Dt, -C x I].
    !! Proxy components in the parametric frame (xi1, xi2, t): a 1-form has
    !! (a1, a2, a3), a 2-form b1 dxi2 dt + b2 dt dxi1 + b3 dxi1 dxi2; the
    !! E x T' degrees of freedom are b2 on xi1-edges and -b1 on xi2-edges.
    !! The projections use the geometric degrees of freedom at the Greville
    !! points (values, edge integrals, cell integrals), so d Pi = Pi d.
    use, intrinsic :: ieee_arithmetic, only: ieee_quiet_nan, ieee_value
    use fortfem_kinds, only: dp
    use fortfem_gll_line, only: gauss_rule
    use fortfem_element_to_csr, only: csr_matrix_t
    use fortfem_bspline_feec, only: evaluate_bspline_basis
    use fortfem_spline_space, only: spline_space_t, spline_greville
    use fortfem_spline_eval, only: spline_quadrature_t
    use fortfem_spline_toroidal, only: spline_toroidal_t, spline_toroidal_periodic, &
        spline_toroidal_values, spline_symmetry_t
    implicit none
    private

    type :: triplet_t
        integer :: count = 0
        integer, allocatable :: row(:), col(:)
        real(dp), allocatable :: val(:)
    contains
        procedure :: init => triplet_init
        procedure :: add => triplet_add
        procedure :: to_csr => triplet_to_csr
    end type triplet_t

    type :: block_ids_t
        integer, allocatable :: node(:, :), edge1(:, :), edge2(:, :), face(:, :)
        integer, allocatable :: sign1(:, :), sign2(:, :)
    end type block_ids_t

    type, public :: spline_derham_t
        integer :: degree = 0
        integer :: block_count = 0
        integer :: node_count = 0, edge_count = 0, face_count = 0
        integer :: plane_count = 1 ! n of the t direction, 1: section only
        logical :: toroidal = .false.
        integer :: dimension(0:3) = 0 ! dofs of V0..V3
        type(spline_space_t) :: space
        type(block_ids_t), allocatable :: ids(:)
        integer, allocatable :: edge_nodes(:, :) ! (2, section edge)
        type(csr_matrix_t) :: grad, curl, div ! section or 3D incidence
        !> t direction: 0 Fourier, q >= 2 periodic splines of degree q
        integer :: t_degree = 0
        real(dp), allocatable :: t_node(:) ! (nt) nodal dof points
        real(dp), allocatable :: t_nodal(:, :), t_edge(:, :) ! dof matrices
        real(dp), allocatable :: t_nodal_inverse(:, :), t_edge_inverse(:, :)
        type(spline_toroidal_t) :: t_n, t_d ! periodic splines (q, q - 1)
    end type spline_derham_t

    abstract interface
        subroutine derham_metric(block, xi, t, weight)
            !! Weight matrix of a mass matrix at (block, xi, t) for the
            !! parametric proxies, e.g. |J| G^-1 for 1-forms and G/|J| for
            !! 2-forms (G = J^T J), |J| for 0-forms and 1/|J| for 3-forms.
            import :: dp
            integer, intent(in) :: block
            real(dp), intent(in) :: xi(2), t
            real(dp), intent(out) :: weight(:, :)
        end subroutine derham_metric
        subroutine derham_jacobian(block, xi, t, jacobian)
            !! jacobian(:, j) = dx/dxi_j (and dx/dt as column 3 in 3D).
            import :: dp
            integer, intent(in) :: block
            real(dp), intent(in) :: xi(2), t
            real(dp), intent(out) :: jacobian(:, :)
        end subroutine derham_jacobian
        subroutine derham_field(block, xi, t, values)
            !! Parametric proxy components of the field at (block, xi, t).
            import :: dp
            integer, intent(in) :: block
            real(dp), intent(in) :: xi(2), t
            real(dp), intent(out) :: values(:)
        end subroutine derham_field
    end interface

    public :: derham_field
    public :: derham_metric
    public :: derham_jacobian
    public :: spline_derham_build
    public :: spline_derham_evaluate
    public :: spline_derham_project
    public :: spline_derham_t_basis
    public :: spline_derham_t_values
    public :: spline_derham_boundary_dofs
    public :: spline_derham_cell_basis
    public :: spline_derham_tree
    public :: spline_derham_harmonic
    public :: spline_derham_surface
    public :: spline_derham_mass
    public :: spline_derham_interpolation
    public :: spline_derham_symmetry

    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
    end interface

contains

    subroutine spline_derham_build(space, derham, status, toroidal_modes, &
            toroidal_degree, toroidal_elements)
        !! Complex of a C0 section space whose extraction is a signed
        !! injection; with toroidal_modes = M the t direction has 2M + 1
        !! Fourier nodes, with toroidal_degree = q (>= 2) and
        !! toroidal_elements = n periodic splines on n elements instead.
        !! Status 1: unsupported space (C1, periodic block, THB or
        !! constrained extraction) or t direction.
        type(spline_space_t), intent(in) :: space
        type(spline_derham_t), intent(out) :: derham
        integer, intent(out) :: status
        integer, intent(in), optional :: toroidal_modes
        integer, intent(in), optional :: toroidal_degree, toroidal_elements

        integer, allocatable :: head(:), next(:)
        type(triplet_t) :: tg, tc
        integer :: k, i, j, n1, n2, nn, ne, nf, e, nt

        status = 1
        if (space%block_count /= space%layout_block_count) return
        if (any(space%layout%periodic)) return
        do j = 1, space%broken_count
            if (space%broken_ptr(j + 1) - space%broken_ptr(j) /= 1) return
            if (abs(abs(space%broken_weight(space%broken_ptr(j))) - 1.0_dp) > 0.0_dp) &
                return
        end do
        derham%space = space
        derham%degree = space%degree
        derham%block_count = space%block_count
        nn = space%dof_count
        allocate(derham%ids(space%block_count), derham%edge_nodes(2, 64), head(nn), &
            next(64))
        head = 0
        ne = 0
        nf = 0
        call tg%init()
        call tc%init()
        do k = 1, space%block_count
            associate (blk => space%blocks(k), ids => derham%ids(k))
                n1 = blk%n(1)
                n2 = blk%n(2)
                allocate(ids%node(n1, n2), ids%edge1(n1 - 1, n2), ids%sign1(n1 - 1, n2), &
                    ids%edge2(n1, n2 - 1), ids%sign2(n1, n2 - 1), &
                    ids%face(n1 - 1, n2 - 1))
                do j = 1, n2
                    do i = 1, n1
                        ids%node(i, j) = space%broken_dof(space%broken_ptr(blk%offset + &
                            i + n1*(j - 1)))
                    end do
                end do
                do j = 1, n2
                    do i = 1, n1 - 1
                        call find_edge(ids%node(i, j), ids%node(i + 1, j), &
                            ids%edge1(i, j), ids%sign1(i, j))
                    end do
                end do
                do j = 1, n2 - 1
                    do i = 1, n1
                        call find_edge(ids%node(i, j), ids%node(i, j + 1), &
                            ids%edge2(i, j), ids%sign2(i, j))
                    end do
                end do
                do j = 1, n2 - 1
                    do i = 1, n1 - 1
                        nf = nf + 1
                        ids%face(i, j) = nf
                        ! curl: e2(i+1,j) - e2(i,j) - e1(i,j+1) + e1(i,j)
                        call tc%add(nf, ids%edge2(i + 1, j), real(ids%sign2(i + 1, j), dp))
                        call tc%add(nf, ids%edge2(i, j), -real(ids%sign2(i, j), dp))
                        call tc%add(nf, ids%edge1(i, j + 1), -real(ids%sign1(i, j + 1), dp))
                        call tc%add(nf, ids%edge1(i, j), real(ids%sign1(i, j), dp))
                    end do
                end do
            end associate
        end do
        do e = 1, ne
            call tg%add(e, derham%edge_nodes(1, e), -1.0_dp)
            call tg%add(e, derham%edge_nodes(2, e), 1.0_dp)
        end do
        derham%node_count = nn
        derham%edge_count = ne
        derham%face_count = nf
        nt = 1
        if (present(toroidal_modes)) then
            if (toroidal_modes < 0) return
            nt = 2*toroidal_modes + 1
            derham%toroidal = .true.
        else if (present(toroidal_degree) .and. present(toroidal_elements)) then
            if (toroidal_degree < 2 .or. toroidal_elements < toroidal_degree + 1) &
                return
            nt = toroidal_elements
            derham%toroidal = .true.
            derham%t_degree = toroidal_degree
        end if
        derham%plane_count = nt
        if (derham%toroidal) then
            call t_setup(derham, status)
            if (status /= 0) return
        end if
        if (.not. derham%toroidal) then
            derham%dimension = [nn, ne, nf, 0]
            call tg%to_csr(ne, derham%grad)
            call tc%to_csr(nf, derham%curl)
        else
            derham%dimension = [nn*nt, (ne + nn)*nt, (nf + ne)*nt, nf*nt]
            call build_toroidal(derham, tg, tc)
        end if
        derham%edge_nodes = derham%edge_nodes(:, :ne)
        status = 0

    contains

        subroutine find_edge(na, nb, edge, sgn)
            integer, intent(in) :: na, nb
            integer, intent(out) :: edge, sgn
            integer :: lo, hi, q
            integer, allocatable :: grown(:, :)
            integer, allocatable :: grown_next(:)

            lo = min(na, nb)
            hi = max(na, nb)
            sgn = merge(1, -1, na < nb)
            q = head(lo)
            do while (q /= 0)
                if (derham%edge_nodes(2, q) == hi) then
                    edge = q
                    return
                end if
                q = next(q)
            end do
            if (ne == size(next)) then
                allocate(grown(2, 2*ne), grown_next(2*ne))
                grown(:, :ne) = derham%edge_nodes(:, :ne)
                grown_next(:ne) = next(:ne)
                call move_alloc(grown, derham%edge_nodes)
                call move_alloc(grown_next, next)
            end if
            ne = ne + 1
            derham%edge_nodes(:, ne) = [lo, hi]
            next(ne) = head(lo)
            head(lo) = ne
            edge = ne
        end subroutine find_edge

    end subroutine spline_derham_build

    subroutine build_toroidal(derham, tg, tc)
        !! 3D incidence from the section incidence and the cyclic difference.
        type(spline_derham_t), intent(inout) :: derham
        type(triplet_t), intent(in) :: tg, tc

        type(triplet_t) :: g3, c3, d3
        integer :: nn, ne, nf, nt, k, q, kn

        nn = derham%node_count
        ne = derham%edge_count
        nf = derham%face_count
        nt = derham%plane_count
        call g3%init()
        call c3%init()
        call d3%init()
        do k = 1, nt
            kn = modulo(k, nt) + 1
            do q = 1, tg%count
                ! G x I: E x T rows
                call g3%add(tg%row(q) + ne*(k - 1), tg%col(q) + nn*(k - 1), tg%val(q))
                ! -G x I on the a_t block of the E x T' rows of curl
                call c3%add(nf*nt + tg%row(q) + ne*(k - 1), &
                    ne*nt + tg%col(q) + nn*(k - 1), -tg%val(q))
            end do
            do q = 1, nn
                ! I x Dt: N x T' rows, t-edge k from node k to k + 1
                call g3%add(ne*nt + q + nn*(k - 1), q + nn*(kn - 1), 1.0_dp)
                call g3%add(ne*nt + q + nn*(k - 1), q + nn*(k - 1), -1.0_dp)
            end do
            do q = 1, tc%count
                call c3%add(tc%row(q) + nf*(k - 1), tc%col(q) + ne*(k - 1), tc%val(q))
                call d3%add(tc%row(q) + nf*(k - 1), nf*nt + tc%col(q) + ne*(k - 1), &
                    -tc%val(q))
            end do
            do q = 1, ne
                call c3%add(nf*nt + q + ne*(k - 1), q + ne*(kn - 1), 1.0_dp)
                call c3%add(nf*nt + q + ne*(k - 1), q + ne*(k - 1), -1.0_dp)
            end do
            do q = 1, nf
                call d3%add(q + nf*(k - 1), q + nf*(kn - 1), 1.0_dp)
                call d3%add(q + nf*(k - 1), q + nf*(k - 1), -1.0_dp)
            end do
        end do
        call g3%to_csr(derham%dimension(1), derham%grad)
        call c3%to_csr(derham%dimension(2), derham%curl)
        call d3%to_csr(derham%dimension(3), derham%div)
    end subroutine build_toroidal

    subroutine spline_derham_tree(derham, tree, order, parent_edge, roots)
        !! Spanning forest of the graph of grad (V0 dofs as vertices, V1 dofs
        !! as edges) by breadth-first search: tree(e) marks tree edges. The
        !! remaining edges form the cotree. order lists the vertices in
        !! search order, parent_edge(v) is the tree edge to v (0 at roots).
        !! With roots (e.g. the boundary nodes of Dirichlet n x A data) the
        !! search starts from all of them at once, as one super-root: no tree
        !! edge joins two roots, and the tree has (vertices - roots) edges on
        !! a connected graph.
        type(spline_derham_t), intent(in) :: derham
        logical, allocatable, intent(out) :: tree(:)
        integer, allocatable, intent(out), optional :: order(:), parent_edge(:)
        integer, intent(in), optional :: roots(:)

        type(csr_matrix_t) :: incidence
        integer, allocatable :: queue(:), ends(:, :), parent(:)
        logical, allocatable :: seen(:)
        integer :: nv, ne, e, k, head, tail, v, root, w, r

        nv = derham%dimension(0)
        ne = derham%dimension(1)
        allocate(ends(2, ne))
        do e = 1, ne
            ends(:, e) = 0
            do k = derham%grad%rowptr(e), derham%grad%rowptr(e + 1) - 1
                if (derham%grad%val(k) < 0.0_dp) then
                    ends(1, e) = derham%grad%colidx(k)
                else
                    ends(2, e) = derham%grad%colidx(k)
                end if
            end do
        end do
        call node_edges(ends, nv, incidence)
        allocate(tree(ne), seen(nv), queue(nv), parent(nv))
        tree = .false.
        seen = .false.
        parent = 0
        tail = 0
        if (present(roots)) then
            do r = 1, size(roots)
                if (seen(roots(r))) cycle
                seen(roots(r)) = .true.
                tail = tail + 1
                queue(tail) = roots(r)
            end do
            head = 1
            call search()
        end if
        do root = 1, nv
            if (seen(root)) cycle
            seen(root) = .true.
            tail = tail + 1
            head = tail
            queue(tail) = root
            call search()
        end do
        if (present(order)) order = queue
        if (present(parent_edge)) parent_edge = parent

    contains

        subroutine search()
            do while (head <= tail)
                v = queue(head)
                head = head + 1
                do r = incidence%rowptr(v), incidence%rowptr(v + 1) - 1
                    e = incidence%colidx(r)
                    ! edges without two distinct ends (d_t = 0 for one t-node)
                    if (any(ends(:, e) == 0) .or. ends(1, e) == ends(2, e)) cycle
                    w = sum(ends(:, e)) - v
                    if (seen(w)) cycle
                    seen(w) = .true.
                    tree(e) = .true.
                    parent(w) = e
                    tail = tail + 1
                    queue(tail) = w
                end do
            end do
        end subroutine search

    end subroutine spline_derham_tree

    subroutine node_edges(ends, nv, incidence)
        !! Edges at each vertex (CSR, values unused).
        integer, intent(in) :: ends(:, :), nv
        type(csr_matrix_t), intent(out) :: incidence

        integer, allocatable :: next(:)
        integer :: e, j, v

        allocate(incidence%rowptr(nv + 1), next(nv + 1))
        incidence%rowptr = 0
        do e = 1, size(ends, 2)
            do j = 1, 2
                if (ends(j, e) == 0) cycle
                incidence%rowptr(ends(j, e) + 1) = incidence%rowptr(ends(j, e) + 1) + 1
            end do
        end do
        incidence%rowptr(1) = 1
        do v = 2, nv + 1
            incidence%rowptr(v) = incidence%rowptr(v) + incidence%rowptr(v - 1)
        end do
        allocate(incidence%colidx(2*size(ends, 2)))
        next = incidence%rowptr
        do e = 1, size(ends, 2)
            do j = 1, 2
                v = ends(j, e)
                if (v == 0) cycle
                incidence%colidx(next(v)) = e
                next(v) = next(v) + 1
            end do
        end do
        incidence%n = nv
    end subroutine node_edges

    subroutine spline_derham_harmonic(derham, harmonic, count)
        !! Representatives h(:, 1:count) of the first cohomology: closed
        !! 1-forms (curl h = 0 exactly) that are not gradients, one per
        !! independent loop of the domain. They vanish on the tree edges.
        !! Section: every cotree edge left over by a dual spanning tree of
        !! the faces (rooted at the outside) generates one class, completed
        !! leaf-first along the dual tree. 3D (section x circle): the
        !! section classes on every t-node plus the toroidal class (one on
        !! every t-edge).
        type(spline_derham_t), intent(in) :: derham
        real(dp), allocatable, intent(out) :: harmonic(:, :)
        integer, intent(out) :: count

        real(dp), allocatable :: section(:, :)
        integer :: ns, nn, ne, nt, k, j

        call section_harmonic(derham, section, ns)
        if (.not. derham%toroidal) then
            harmonic = section
            count = ns
            return
        end if
        nn = derham%node_count
        ne = derham%edge_count
        nt = derham%plane_count
        count = ns + 1
        allocate(harmonic(derham%dimension(1), count))
        harmonic = 0.0_dp
        do j = 1, ns
            do k = 1, nt
                harmonic(ne*(k - 1) + 1:ne*k, j) = section(:, j)
            end do
        end do
        harmonic(ne*nt + 1:ne*nt + nn*nt, count) = 1.0_dp
        call vanish_on_tree(derham, harmonic)
    end subroutine spline_derham_harmonic

    subroutine vanish_on_tree(derham, harmonic)
        !! h <- h - grad phi with phi integrated along the tree, so that h is
        !! zero on the tree edges (same class, still closed).
        type(spline_derham_t), intent(in) :: derham
        real(dp), intent(inout) :: harmonic(:, :)

        logical, allocatable :: tree(:)
        integer, allocatable :: order(:), parent(:)
        real(dp), allocatable :: phi(:), gphi(:)
        integer :: j, q, v, e, k, r

        call spline_derham_tree(derham, tree, order, parent)
        allocate(phi(derham%dimension(0)), gphi(derham%dimension(1)))
        do j = 1, size(harmonic, 2)
            phi = 0.0_dp
            do q = 1, size(order)
                v = order(q)
                e = parent(v)
                if (e == 0) cycle
                do k = derham%grad%rowptr(e), derham%grad%rowptr(e + 1) - 1
                    if (derham%grad%colidx(k) == v) r = k
                end do
                ! (grad phi)(e) = h(e): phi(v) from the other end of e
                phi(v) = 0.0_dp
                do k = derham%grad%rowptr(e), derham%grad%rowptr(e + 1) - 1
                    if (k /= r) phi(v) = phi(v) - derham%grad%val(k)* &
                        phi(derham%grad%colidx(k))
                end do
                phi(v) = (phi(v) + harmonic(e, j))/derham%grad%val(r)
            end do
            gphi = 0.0_dp
            do e = 1, derham%dimension(1)
                do k = derham%grad%rowptr(e), derham%grad%rowptr(e + 1) - 1
                    gphi(e) = gphi(e) + derham%grad%val(k)*phi(derham%grad%colidx(k))
                end do
            end do
            harmonic(:, j) = harmonic(:, j) - gphi
        end do
    end subroutine vanish_on_tree

    subroutine spline_derham_surface(derham, tag, edges, faces, surface_curl, &
            harmonic)
        !! Boundary surface of the 3D complex on the sides with the given tag
        !! (boundary curve x circle): its 1-form dofs `edges` and 2-form dofs
        !! `faces` (indices into V1 and V2), the surface curl (rows `faces`,
        !! columns `edges`, the restriction of curl) and two closed,
        !! non-exact surface 1-forms in V1 indexing: the toroidal loop (one on
        !! the boundary t-edges) and the poloidal loop (one on a cut edge of
        !! the boundary curve on every t-node). The poloidal class belongs to
        !! the boundary curve of the first tagged edge.
        type(spline_derham_t), intent(in) :: derham
        integer, intent(in) :: tag
        integer, allocatable, intent(out) :: edges(:), faces(:)
        type(csr_matrix_t), intent(out) :: surface_curl
        real(dp), allocatable, intent(out) :: harmonic(:, :)

        type(triplet_t) :: tc
        integer, allocatable :: column(:), nodes(:)
        integer :: r, k, ne, nt, cut, j

        call spline_derham_boundary_dofs(derham, tag, 1, edges)
        call spline_derham_boundary_dofs(derham, tag, 2, faces)
        allocate(column(derham%dimension(1)))
        column = 0
        column(edges) = [(j, j = 1, size(edges))]
        call tc%init()
        do r = 1, size(faces)
            do k = derham%curl%rowptr(faces(r)), derham%curl%rowptr(faces(r) + 1) - 1
                if (column(derham%curl%colidx(k)) /= 0) call tc%add(r, &
                    column(derham%curl%colidx(k)), derham%curl%val(k))
            end do
        end do
        call tc%to_csr(size(faces), surface_curl)
        ne = derham%edge_count
        nt = derham%plane_count
        allocate(harmonic(derham%dimension(1), 2))
        harmonic = 0.0_dp
        call spline_derham_boundary_dofs(derham, tag, 0, nodes)
        do j = 1, size(nodes)
            ! t-edge of node n at t-node k has index ne nt + n + nn (k - 1)
            harmonic(ne*nt + nodes(j), 1) = 1.0_dp
        end do
        cut = edges(1)
        do k = 1, nt
            harmonic(cut + ne*(k - 1), 2) = 1.0_dp
        end do
    end subroutine spline_derham_surface

    subroutine spline_derham_mass(derham, quad, form, metric, matrix, status, &
            points)
        !! Mass matrix of V_form, int proxy_i . W proxy_j dxi1 dxi2 (dt) over
        !! the parametric cells (reference measure, without the section map
        !! Jacobian), with the weight W from `metric`, the section quadrature
        !! `quad` and `points` Gauss points per t-interval (default 2 M + 2).
        type(spline_derham_t), intent(in) :: derham
        type(spline_quadrature_t), intent(in) :: quad
        integer, intent(in) :: form
        procedure(derham_metric) :: metric
        type(csr_matrix_t), intent(out) :: matrix
        integer, intent(out) :: status
        integer, intent(in), optional :: points

        type(triplet_t) :: tm
        real(dp), allocatable :: tx(:), tw(:), vals(:, :), w(:, :)
        real(dp), allocatable :: ev(:, :, :), nv(:, :, :), fv(:, :, :), m(:, :)
        integer, allocatable :: dofs(:), sgn(:), ed(:), es(:), nd(:), ns(:)
        integer, allocatable :: fd(:), fs(:)
        real(dp) :: lt(derham%plane_count, 2), ht(derham%plane_count, 2), wt, tt
        integer :: nt, nc, cell, q, j, kt, nq, ncomp, a, b, ne, nn, nf, point

        status = 1
        if (form < 0 .or. form > 3) return
        if (form == 3 .and. .not. derham%toroidal) return
        nt = derham%plane_count
        ne = derham%edge_count
        nn = derham%node_count
        nf = derham%face_count
        nq = 2*nt
        if (present(points)) nq = points
        if (derham%toroidal) then
            call gauss_rule(nq, tx, tw, status)
            if (status /= 0) return
            tx = 0.5_dp*(tx + 1.0_dp)/nt
            tw = 0.5_dp*tw/nt
        else
            tx = [0.0_dp]
            tw = [1.0_dp]
        end if
        ncomp = merge(3, merge(2, 1, form == 1), derham%toroidal .and. &
            (form == 1 .or. form == 2))
        call tm%init()
        allocate(w(ncomp, ncomp))
        do cell = 1, derham%space%cell_count
            call spline_derham_cell_basis(derham, quad, cell, 0, nv, nd, ns)
            call spline_derham_cell_basis(derham, quad, cell, 1, ev, ed, es)
            call spline_derham_cell_basis(derham, quad, cell, 2, fv, fd, fs)
            call local_dofs(dofs, sgn)
            nc = size(dofs)
            allocate(m(nc, nc), vals(ncomp, nc))
            m = 0.0_dp
            do q = 1, quad%points_per_cell
                point = quad%point_offset(cell) + q - 1
                do kt = 1, merge(nt, 1, derham%toroidal)
                    do j = 1, size(tx)
                        tt = (kt - 1)/real(nt, dp) + tx(j)
                        wt = reference_weight(cell, q)*tw(j)
                        if (derham%toroidal) call spline_derham_t_values(derham, tt, lt, &
                            ht)
                        call local_values(q, vals)
                        call metric(quad%block(point), quad%xi(:, point), tt, w)
                        m = m + wt*matmul(transpose(vals), matmul(w, vals))
                    end do
                end do
            end do
            do b = 1, nc
                do a = 1, nc
                    if (m(a, b) /= 0.0_dp) call tm%add(dofs(a), dofs(b), &
                        sgn(a)*sgn(b)*m(a, b))
                end do
            end do
            deallocate(m, vals)
        end do
        call tm%to_csr(derham%dimension(form), matrix)
        status = 0

    contains

        real(dp) function reference_weight(cell, q) result(w0)
            !! Gauss weight of point q of the cell in xi (no det DG).
            integer, intent(in) :: cell, q
            integer :: k, e(2), q1, q2, nq1

            k = derham%space%cell_block(cell)
            e = derham%space%cell_element(:, cell)
            nq1 = quad%points_per_direction
            q1 = modulo(q - 1, nq1) + 1
            q2 = (q - 1)/nq1 + 1
            w0 = (derham%space%blocks(k)%breaks1(e(1) + 1) - &
                derham%space%blocks(k)%breaks1(e(1)))* &
                (derham%space%blocks(k)%breaks2(e(2) + 1) - &
                derham%space%blocks(k)%breaks2(e(2)))*quad%t_weight(q1)*quad%t_weight(q2)
        end function reference_weight

        subroutine local_dofs(dofs, sgn)
            !! Global dofs and signs of the cell functions of V_form.
            integer, allocatable, intent(out) :: dofs(:), sgn(:)
            integer :: k

            allocate(dofs(0), sgn(0))
            do k = 1, nt
                select case (form)
                case (0)
                    dofs = [dofs, nd + nn*(k - 1)]
                    sgn = [sgn, ns]
                case (1)
                    dofs = [dofs, ed + ne*(k - 1)]
                    sgn = [sgn, es]
                case (2)
                    if (derham%toroidal) then
                        dofs = [dofs, fd + nf*(k - 1)]
                    else
                        dofs = [dofs, fd]
                    end if
                    sgn = [sgn, fs]
                case default
                    dofs = [dofs, fd + nf*(k - 1)]
                    sgn = [sgn, fs]
                end select
            end do
            if (derham%toroidal .and. form == 1) then
                do k = 1, nt
                    dofs = [dofs, ne*nt + nd + nn*(k - 1)]
                    sgn = [sgn, ns]
                end do
            end if
            if (derham%toroidal .and. form == 2) then
                do k = 1, nt
                    dofs = [dofs, nf*nt + ed + ne*(k - 1)]
                    sgn = [sgn, es]
                end do
            end if
        end subroutine local_dofs

        subroutine local_values(q, vals)
            !! Proxy components of the cell functions at point q (and t).
            integer, intent(in) :: q
            real(dp), intent(out) :: vals(:, :)
            integer :: k, n, s

            vals = 0.0_dp
            n = 0
            do k = 1, nt
                select case (form)
                case (0)
                    do s = 1, size(nd)
                        n = n + 1
                        vals(1, n) = nv(1, s, q)*merge(lt(k, 1), 1.0_dp, &
                            derham%toroidal)
                    end do
                case (1)
                    do s = 1, size(ed)
                        n = n + 1
                        vals(1:2, n) = ev(:, s, q)*merge(lt(k, 1), 1.0_dp, &
                            derham%toroidal)
                    end do
                case (2)
                    do s = 1, size(fd)
                        n = n + 1
                        vals(ncomp, n) = fv(1, s, q)*merge(lt(k, 1), 1.0_dp, &
                            derham%toroidal)
                    end do
                case default
                    do s = 1, size(fd)
                        n = n + 1
                        vals(1, n) = fv(1, s, q)*ht(k, 1)
                    end do
                end select
            end do
            if (derham%toroidal .and. form == 1) then
                do k = 1, nt
                    do s = 1, size(nd)
                        n = n + 1
                        vals(3, n) = nv(1, s, q)*ht(k, 1)
                    end do
                end do
            end if
            if (derham%toroidal .and. form == 2) then
                ! E x T': b2 on xi1-edges, -b1 on xi2-edges
                do k = 1, nt
                    do s = 1, size(ed)
                        n = n + 1
                        vals(2, n) = ev(1, s, q)*ht(k, 1)
                        vals(1, n) = -ev(2, s, q)*ht(k, 1)
                    end do
                end do
            end if
        end subroutine local_values

    end subroutine spline_derham_mass

    subroutine spline_derham_interpolation(derham, jacobian, interpolation, status, &
            tolerance)
        !! Interpolation of nodal vector splines into V1 for auxiliary-space
        !! (Hiptmair-Xu) preconditioners: column node + n0 (d - 1) holds the
        !! commuting projection of the 1-form of phi_node e_d (proxy
        !! J^T e_d phi_node), d = 1..dim over Cartesian components. Per block
        !! the inverses of the collocation and histopolation matrices are
        !! truncated at `tolerance` (default 1e-6) relative to their largest
        !! entry, so the matrix stays sparse. With fortsparse AMS, 1e-4 keeps
        !! the iteration counts within 0 to 5 of 1e-6 (torus and ring torus,
        !! three refinements) at about a third of the nonzeros.
        type(spline_derham_t), intent(in) :: derham
        procedure(derham_jacobian) :: jacobian
        type(csr_matrix_t), intent(out) :: interpolation
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tolerance

        type(triplet_t) :: tp
        real(dp), allocatable :: x(:), w(:), g1(:), g2(:), mn1(:, :), md1(:, :)
        real(dp), allocatable :: mn2(:, :), md2(:, :), in1(:, :), id1(:, :), in2(:, :)
        real(dp), allocatable :: id2(:, :), n1g(:, :), n2g(:, :), q1(:, :, :, :, :)
        real(dp), allocatable :: q2(:, :, :, :, :), q3(:, :, :, :), s(:, :), c(:, :)
        real(dp), allocatable :: nv(:), dv(:)
        integer, allocatable :: owner(:)
        real(dp) :: tol, tk, h, jac(3, 3), lt(derham%plane_count, 2)
        real(dp) :: ht(derham%plane_count, 2), y
        integer :: dimx, nn, ne, nt, n0, k, kt, n1, n2, a, b, d, i, j, l, row, col
        integer :: nq, seg, m, qq, il, kk, half
        integer, allocatable :: lset(:)
        real(dp), allocatable :: weights(:), c3(:, :, :), tn(:, :), tinv(:, :), tnode(:)

        status = 1
        tol = 1.0e-6_dp
        if (present(tolerance)) tol = tolerance
        dimx = merge(3, 2, derham%toroidal)
        nn = derham%node_count
        ne = derham%edge_count
        nt = derham%plane_count
        n0 = derham%dimension(0)
        h = 1.0_dp/nt
        nq = derham%degree + 3
        call gauss_rule(nq, x, w, status)
        if (status /= 0) return
        x = 0.5_dp*(x + 1.0_dp)
        w = 0.5_dp*w
        if (derham%toroidal) then
            tn = derham%t_nodal
            tinv = derham%t_nodal_inverse
            tnode = derham%t_node
        else
            tn = reshape([1.0_dp], [1, 1])
            tinv = tn
            tnode = [0.0_dp]
        end if
        allocate(owner(derham%dimension(1)))
        owner = 0
        call tp%init()
        do k = 1, derham%block_count
            associate (blk => derham%space%blocks(k), ids => derham%ids(k))
                n1 = blk%n(1)
                n2 = blk%n(2)
                allocate(g1(n1), g2(n2))
                call spline_greville(blk%knots1, derham%degree, g1)
                call spline_greville(blk%knots2, derham%degree, g2)
                call direction_matrices(blk%knots1, derham%degree, g1, x, w, mn1, md1)
                call direction_matrices(blk%knots2, derham%degree, g2, x, w, mn2, md2)
                in1 = truncated_inverse(mn1, tol)
                id1 = truncated_inverse(md1, tol)
                in2 = truncated_inverse(mn2, tol)
                id2 = truncated_inverse(md2, tol)
                n1g = mn1
                n2g = mn2
                do kt = 1, nt
                    ! planes whose nodal dof sees T_kt (only kt for Fourier)
                    lset = pack([(l, l = 1, nt)], abs(tn(:, kt)) > 0.0_dp)
                    allocate(q1(n1 - 1, n1, dimx, n2, size(lset)), &
                        q2(n2 - 1, n2, dimx, n1, size(lset)))
                    q1 = 0.0_dp
                    q2 = 0.0_dp
                    do il = 1, size(lset)
                        tk = tnode(lset(il))
                        do j = 1, n2
                            do i = 1, n1 - 1
                                call edge_rule(blk%breaks1, g1(i), g1(i + 1), seg)
                                do m = 1, seg
                                    do qq = 1, nq
                                        y = segment_point(blk%breaks1, g1(i), g1(i + 1), &
                                            m, x(qq))
                                        call direction_basis(blk%knots1, derham%degree, &
                                            y, nv, dv)
                                        call jacobian(k, [y, g2(j)], tk, &
                                            jac(:dimx, :dimx))
                                        do d = 1, dimx
                                            q1(i, :, d, j, il) = q1(i, :, d, j, il) + &
                                                segment_weight(blk%breaks1, g1(i), &
                                                g1(i + 1), m, w(qq))*nv*jac(d, 1)
                                        end do
                                    end do
                                end do
                            end do
                        end do
                        do i = 1, n1
                            do j = 1, n2 - 1
                                call edge_rule(blk%breaks2, g2(j), g2(j + 1), seg)
                                do m = 1, seg
                                    do qq = 1, nq
                                        y = segment_point(blk%breaks2, g2(j), g2(j + 1), &
                                            m, x(qq))
                                        call direction_basis(blk%knots2, derham%degree, &
                                            y, nv, dv)
                                        call jacobian(k, [g1(i), y], tk, &
                                            jac(:dimx, :dimx))
                                        do d = 1, dimx
                                            q2(j, :, d, i, il) = q2(j, :, d, i, il) + &
                                                segment_weight(blk%breaks2, g2(j), &
                                                g2(j + 1), m, w(qq))*nv*jac(d, 2)
                                        end do
                                    end do
                                end do
                            end do
                        end do
                    end do
                    if (derham%toroidal) then
                        ! t-edge integrals of T_kt over [t_l, t_l + h] (two halves)
                        allocate(q3(n1, n2, nt, dimx))
                        q3 = 0.0_dp
                        do l = 1, nt
                            do half = 0, 1
                                do qq = 1, nq
                                    y = tnode(l) + 0.5_dp*h*(half + x(qq))
                                    call spline_derham_t_values(derham, y, lt, ht)
                                    do j = 1, n2
                                        do i = 1, n1
                                            call jacobian(k, [g1(i), g2(j)], y, jac)
                                            q3(i, j, l, :) = q3(i, j, l, :) + &
                                                0.5_dp*h*w(qq)*lt(kt, 1)*jac(:, 3)
                                        end do
                                    end do
                                end do
                            end do
                        end do
                    end if
                    do d = 1, dimx
                        do b = 1, n2
                            do a = 1, n1
                                col = ids%node(a, b) + nn*(kt - 1) + n0*(d - 1)
                                do kk = 1, nt
                                    weights = [(tinv(kk, lset(il))*tn(lset(il), kt), &
                                        il = 1, size(lset))]
                                    if (all(weights == 0.0_dp)) cycle
                                    ! xi1-edges
                                    do il = 1, size(lset)
                                        s = q1(:, a, d, :, il)*spread(n2g(:, b), 1, &
                                            n1 - 1)
                                        if (il == 1) then
                                            c = weights(il)*matmul(id1, matmul(s, &
                                                transpose(in2)))
                                        else
                                            c = c + weights(il)*matmul(id1, matmul(s, &
                                                transpose(in2)))
                                        end if
                                    end do
                                    call emit(c, ids%edge1, ids%sign1, ne*(kk - 1))
                                    ! xi2-edges
                                    do il = 1, size(lset)
                                        s = transpose(q2(:, b, d, :, il))* &
                                            spread(n1g(:, a), 2, n2 - 1)
                                        if (il == 1) then
                                            c = weights(il)*matmul(in1, matmul(s, &
                                                transpose(id2)))
                                        else
                                            c = c + weights(il)*matmul(in1, matmul(s, &
                                                transpose(id2)))
                                        end if
                                    end do
                                    call emit(c, ids%edge2, ids%sign2, ne*(kk - 1))
                                end do
                                if (derham%toroidal) then
                                    allocate(c3(n1, n2, nt))
                                    do l = 1, nt
                                        s = spread(n1g(:, a), 2, n2)*spread(n2g(:, b), &
                                            1, n1)*q3(:, :, l, d)
                                        c3(:, :, l) = matmul(in1, matmul(s, &
                                            transpose(in2)))
                                    end do
                                    do kk = 1, nt
                                        c = 0.0_dp*c3(:, :, 1)
                                        do l = 1, nt
                                            c = c + derham%t_edge_inverse(kk, l)* &
                                                c3(:, :, l)
                                        end do
                                        call emit_nodes(c, ids%node, ne*nt + nn*(kk - 1))
                                    end do
                                    deallocate(c3)
                                end if
                            end do
                        end do
                    end do
                    deallocate(q1, q2)
                    if (allocated(q3)) deallocate(q3)
                end do
                deallocate(g1, g2)
            end associate
        end do
        call tp%to_csr(derham%dimension(1), interpolation)
        status = 0

    contains

        subroutine emit(c, id, sgn, offset)
            real(dp), intent(in) :: c(:, :)
            integer, intent(in) :: id(:, :), sgn(:, :), offset
            integer :: i0, j0, r

            do j0 = 1, size(c, 2)
                do i0 = 1, size(c, 1)
                    if (abs(c(i0, j0)) <= tol) cycle
                    r = offset + id(i0, j0)
                    if (owner(r) == 0) owner(r) = k
                    if (owner(r) /= k) cycle
                    call tp%add(r, col, sgn(i0, j0)*c(i0, j0))
                end do
            end do
        end subroutine emit

        subroutine emit_nodes(c, id, offset)
            real(dp), intent(in) :: c(:, :)
            integer, intent(in) :: id(:, :), offset
            integer :: i0, j0, r

            do j0 = 1, size(c, 2)
                do i0 = 1, size(c, 1)
                    if (abs(c(i0, j0)) <= tol) cycle
                    r = offset + id(i0, j0)
                    if (owner(r) == 0) owner(r) = k
                    if (owner(r) /= k) cycle
                    call tp%add(r, col, c(i0, j0))
                end do
            end do
        end subroutine emit_nodes

    end subroutine spline_derham_interpolation

    function truncated_inverse(a, tol) result(b)
        real(dp), intent(in) :: a(:, :), tol
        real(dp), allocatable :: b(:, :), m(:, :)
        integer, allocatable :: pivot(:)
        integer :: i, info

        m = a
        allocate(b(size(a, 1), size(a, 1)), pivot(size(a, 1)))
        b = 0.0_dp
        do i = 1, size(a, 1)
            b(i, i) = 1.0_dp
        end do
        call dgesv(size(a, 1), size(a, 1), m, size(a, 1), pivot, b, size(a, 1), info)
        if (info /= 0) b = no_number()
        if (tol > 0.0_dp) then
            where (abs(b) < tol*maxval(abs(b))) b = 0.0_dp
        end if
    end function truncated_inverse

    pure real(dp) function no_number()
        !! The solution of a singular system, which must not look like a result.
        no_number = ieee_value(1.0_dp, ieee_quiet_nan)
    end function no_number

    pure subroutine edge_rule(breaks, a, b, count)
        real(dp), intent(in) :: breaks(:), a, b
        integer, intent(out) :: count

        count = 1 + count_inside(breaks, a, b)
    end subroutine edge_rule

    pure integer function count_inside(breaks, a, b) result(n)
        real(dp), intent(in) :: breaks(:), a, b

        n = count(breaks > a .and. breaks < b)
    end function count_inside

    pure real(dp) function segment_point(breaks, a, b, m, x) result(y)
        !! Point x in [0, 1] of the m-th knot span piece of [a, b].
        real(dp), intent(in) :: breaks(:), a, b, x
        integer, intent(in) :: m
        real(dp) :: lo, hi

        call segment_ends(breaks, a, b, m, lo, hi)
        y = lo + (hi - lo)*x
    end function segment_point

    pure real(dp) function segment_weight(breaks, a, b, m, w) result(y)
        real(dp), intent(in) :: breaks(:), a, b, w
        integer, intent(in) :: m
        real(dp) :: lo, hi

        call segment_ends(breaks, a, b, m, lo, hi)
        y = (hi - lo)*w
    end function segment_weight

    pure subroutine segment_ends(breaks, a, b, m, lo, hi)
        real(dp), intent(in) :: breaks(:), a, b
        integer, intent(in) :: m
        real(dp), intent(out) :: lo, hi
        real(dp), allocatable :: cuts(:)

        cuts = [a, pack(breaks, breaks > a .and. breaks < b), b]
        lo = cuts(m)
        hi = cuts(m + 1)
    end subroutine segment_ends

    subroutine spline_derham_symmetry(derham, form, parity, sym, status)
        !! Stellarator symmetry of V_form under R: (s1, s2, t) -> (s1, -s2, -t)
        !! (t = 0 on the symmetric plane): c(x') = parity s_x c(x), x' the
        !! mirror dof of x and s_x the orientation sign of R on x (1 for
        !! nodes). Nodes are mirrored by their control points and t-nodes,
        !! edges, faces and cells through the incidence matrices, so grad,
        !! curl and div map a parity class into the class of the same
        !! parity. Stellarator-symmetric A and B have parity -1, gradients
        !! of even scalars +1. The reduced basis is orthonormal (expand,
        !! reduce and reduce_matrix of fortfem_spline_toroidal apply).
        !! Status 1: invalid form, 2: the complex is not symmetric.
        type(spline_derham_t), intent(in) :: derham
        integer, intent(in) :: form, parity
        type(spline_symmetry_t), intent(out) :: sym
        integer, intent(out) :: status

        integer, allocatable :: node_map(:), edge_map(:), face_map(:), cell_map(:)
        integer, allocatable :: map(:)
        real(dp), allocatable :: edge_sign(:), face_sign(:), cell_sign(:), sgn(:)
        real(dp), parameter :: half = sqrt(0.5_dp)
        integer :: n, i, j, r

        status = 1
        if (form < 0 .or. form > 3) return
        if (form == 3 .and. .not. derham%toroidal) return
        status = 2
        call mirror_nodes(derham, node_map, status)
        if (status /= 0) return
        status = 2
        call mirror_cells(derham%grad, node_map, edge_map, edge_sign)
        if (any(edge_map == 0)) return
        if (form >= 2) then
            call mirror_cells(derham%curl, edge_map, face_map, face_sign, edge_sign)
            if (any(face_map == 0)) return
        end if
        if (form == 3) then
            call mirror_cells(derham%div, face_map, cell_map, cell_sign, face_sign)
            if (any(cell_map == 0)) return
        end if
        select case (form)
        case (0)
            map = node_map
            allocate(sgn(size(map)))
            sgn = 1.0_dp
        case (1)
            map = edge_map
            sgn = edge_sign
        case (2)
            map = face_map
            sgn = face_sign
        case default
            map = cell_map
            sgn = cell_sign
        end select
        n = size(map)
        sym%full_count = n
        sym%mirror = map
        allocate(sym%reduced(n), sym%weight(n))
        sym%reduced = 0
        sym%weight = 0.0_dp
        r = 0
        do i = 1, n
            j = map(i)
            if (j < i) cycle
            if (j == i) then
                if (parity*sgn(i) < 0.0_dp) cycle
                r = r + 1
                sym%reduced(i) = r
                sym%weight(i) = 1.0_dp
            else
                r = r + 1
                sym%reduced(i) = r
                sym%weight(i) = half
                sym%reduced(j) = r
                sym%weight(j) = half*parity*sgn(i)
            end if
        end do
        sym%reduced_count = r
        status = 0
    end subroutine spline_derham_symmetry

    subroutine mirror_nodes(derham, node_map, status)
        !! V0 dof of the mirror image: section control point (s1, -s2) and
        !! t-node at -t (mod 1).
        type(spline_derham_t), intent(in) :: derham
        integer, allocatable, intent(out) :: node_map(:)
        integer, intent(out) :: status

        real(dp), allocatable :: point(:, :)
        integer, allocatable :: section(:), tmap(:)
        real(dp) :: scale, d
        integer :: nn, nt, i, j, k, b, l

        status = 2
        nn = derham%node_count
        nt = derham%plane_count
        allocate(point(2, nn), section(nn), tmap(nt))
        do b = 1, derham%space%broken_count
            point(:, derham%space%broken_dof(derham%space%broken_ptr(b))) = &
                derham%space%geometry(:, b)
        end do
        scale = 1.0e-9_dp*(maxval(abs(point)) + 1.0_dp)
        section = 0
        do i = 1, nn
            do j = 1, nn
                if (abs(point(1, j) - point(1, i)) <= scale .and. &
                    abs(point(2, j) + point(2, i)) <= scale) then
                    section(i) = j
                    exit
                end if
            end do
            if (section(i) == 0) return
        end do
        tmap = 1
        if (derham%toroidal) then
            do k = 1, nt
                tmap(k) = 0
                do l = 1, nt
                    d = modulo(derham%t_node(l) + derham%t_node(k) + 0.5_dp, 1.0_dp) - &
                        0.5_dp
                    if (abs(d) < 1.0e-12_dp) tmap(k) = l
                end do
                if (tmap(k) == 0) return
            end do
        end if
        allocate(node_map(nn*nt))
        do k = 1, nt
            do i = 1, nn
                node_map(i + nn*(k - 1)) = section(i) + nn*(tmap(k) - 1)
            end do
        end do
        status = 0
    end subroutine mirror_nodes

    subroutine mirror_cells(incidence, low_map, high_map, high_sign, low_sign)
        !! Mirror of the rows of an incidence matrix (cells by their boundary
        !! cells): high_map(r) is the row with the mirrored boundary set and
        !! high_sign(r) the orientation factor, from the first boundary entry.
        type(csr_matrix_t), intent(in) :: incidence
        integer, intent(in) :: low_map(:)
        integer, allocatable, intent(out) :: high_map(:)
        real(dp), allocatable, intent(out) :: high_sign(:)
        real(dp), intent(in), optional :: low_sign(:)

        type(csr_matrix_t) :: columns
        integer, allocatable :: next(:), image(:)
        real(dp), allocatable :: image_val(:)
        integer :: n, r, k, c, q, cand, kk, m
        logical :: same
        real(dp) :: s

        n = incidence%n
        ! rows containing each column
        allocate(columns%rowptr(size(low_map) + 1), next(size(low_map) + 1))
        columns%rowptr = 0
        do k = 1, size(incidence%colidx)
            columns%rowptr(incidence%colidx(k) + 1) = &
                columns%rowptr(incidence%colidx(k) + 1) + 1
        end do
        columns%rowptr(1) = 1
        do c = 2, size(low_map) + 1
            columns%rowptr(c) = columns%rowptr(c) + columns%rowptr(c - 1)
        end do
        allocate(columns%colidx(size(incidence%colidx)))
        next = columns%rowptr
        do r = 1, n
            do k = incidence%rowptr(r), incidence%rowptr(r + 1) - 1
                c = incidence%colidx(k)
                columns%colidx(next(c)) = r
                next(c) = next(c) + 1
            end do
        end do
        allocate(high_map(n), high_sign(n))
        high_map = 0
        high_sign = 0.0_dp
        do r = 1, n
            m = incidence%rowptr(r + 1) - incidence%rowptr(r)
            if (m == 0) cycle
            image = low_map(incidence%colidx(incidence%rowptr(r):incidence%rowptr(r + 1) &
                - 1))
            image_val = incidence%val(incidence%rowptr(r):incidence%rowptr(r + 1) - 1)
            if (present(low_sign)) image_val = image_val* &
                low_sign(incidence%colidx(incidence%rowptr(r):incidence%rowptr(r + 1) - 1))
            c = image(1)
            do q = columns%rowptr(c), columns%rowptr(c + 1) - 1
                cand = columns%colidx(q)
                if (incidence%rowptr(cand + 1) - incidence%rowptr(cand) /= m) cycle
                same = .true.
                s = 0.0_dp
                do kk = 1, m
                    k = findloc(incidence%colidx(incidence%rowptr(cand): &
                        incidence%rowptr(cand + 1) - 1), image(kk), 1)
                    if (k == 0) then
                        same = .false.
                        exit
                    end if
                    k = incidence%rowptr(cand) + k - 1
                    if (kk == 1) s = image_val(1)/incidence%val(k)
                    if (abs(image_val(kk) - s*incidence%val(k)) > 1.0e-12_dp) then
                        same = .false.
                        exit
                    end if
                end do
                if (.not. same) cycle
                high_map(r) = cand
                high_sign(r) = s
                exit
            end do
        end do
    end subroutine mirror_cells

    subroutine section_harmonic(derham, harmonic, count)
        type(spline_derham_t), intent(in) :: derham
        real(dp), allocatable, intent(out) :: harmonic(:, :)
        integer, intent(out) :: count

        type(spline_derham_t) :: plane
        type(csr_matrix_t) :: edge_faces
        logical, allocatable :: tree(:), dual(:), seen(:)
        integer, allocatable :: queue(:), parent_edge(:), free(:), face_ends(:, :)
        real(dp), allocatable :: value(:), sgn(:, :)
        integer :: ne, nf, e, k, f, g, head, tail, r, j, q, root
        real(dp) :: s

        plane = derham
        if (derham%toroidal) then
            call section_incidence(derham, plane)
        end if
        ne = plane%edge_count
        nf = plane%face_count
        call spline_derham_tree(plane, tree)
        ! faces at each cotree edge: dual vertices 1..nf, outside nf + 1
        allocate(face_ends(2, ne), sgn(2, ne))
        face_ends = nf + 1
        sgn = 0.0_dp
        do f = 1, nf
            do k = plane%curl%rowptr(f), plane%curl%rowptr(f + 1) - 1
                e = plane%curl%colidx(k)
                j = merge(1, 2, face_ends(1, e) == nf + 1 .and. sgn(1, e) == 0.0_dp)
                face_ends(j, e) = f
                sgn(j, e) = plane%curl%val(k)
            end do
        end do
        do e = 1, ne
            if (tree(e)) face_ends(:, e) = [nf + 2, nf + 2]
        end do
        call node_edges(min(face_ends, nf + 1), nf + 1, edge_faces)
        allocate(dual(ne), seen(nf + 1), queue(nf + 1), parent_edge(nf + 1))
        dual = .false.
        seen = .false.
        parent_edge = 0
        root = nf + 1
        seen(root) = .true.
        head = 1
        tail = 1
        queue(1) = root
        do while (head <= tail)
            f = queue(head)
            head = head + 1
            do r = edge_faces%rowptr(f), edge_faces%rowptr(f + 1) - 1
                e = edge_faces%colidx(r)
                if (tree(e)) cycle
                g = sum(face_ends(:, e)) - f
                if (seen(g)) cycle
                seen(g) = .true.
                dual(e) = .true.
                parent_edge(g) = e
                tail = tail + 1
                queue(tail) = g
            end do
        end do
        free = pack([(e, e = 1, ne)], .not. tree .and. .not. dual)
        count = size(free)
        allocate(harmonic(ne, count), value(ne))
        do j = 1, count
            value = 0.0_dp
            value(free(j)) = 1.0_dp
            do q = tail, 2, -1
                f = queue(q)
                e = parent_edge(f)
                s = 0.0_dp
                do k = plane%curl%rowptr(f), plane%curl%rowptr(f + 1) - 1
                    if (plane%curl%colidx(k) == e) then
                        r = k
                    else
                        s = s + plane%curl%val(k)*value(plane%curl%colidx(k))
                    end if
                end do
                value(e) = -s/plane%curl%val(r)
            end do
            harmonic(:, j) = value
        end do
    end subroutine section_harmonic

    subroutine section_incidence(derham, plane)
        !! Section complex of a 3D complex: the first E x N block of grad and
        !! the first F x E block of curl.
        type(spline_derham_t), intent(in) :: derham
        type(spline_derham_t), intent(inout) :: plane

        type(triplet_t) :: tg, tc
        integer :: r, k

        call tg%init()
        call tc%init()
        do r = 1, derham%edge_count
            do k = derham%grad%rowptr(r), derham%grad%rowptr(r + 1) - 1
                if (derham%grad%colidx(k) <= derham%node_count) &
                    call tg%add(r, derham%grad%colidx(k), derham%grad%val(k))
            end do
        end do
        do r = 1, derham%face_count
            do k = derham%curl%rowptr(r), derham%curl%rowptr(r + 1) - 1
                if (derham%curl%colidx(k) <= derham%edge_count) &
                    call tc%add(r, derham%curl%colidx(k), derham%curl%val(k))
            end do
        end do
        plane%toroidal = .false.
        plane%plane_count = 1
        plane%dimension = [derham%node_count, derham%edge_count, derham%face_count, 0]
        call tg%to_csr(derham%edge_count, plane%grad)
        call tc%to_csr(derham%face_count, plane%curl)
    end subroutine section_incidence

    subroutine spline_derham_cell_basis(derham, quad, cell, form, values, dofs, &
            signs)
        !! Section form basis on one cell at the quadrature points:
        !! values(comp, local, q) are parametric proxy components (form 0 and
        !! 2: one, form 1: two), dofs(local) the section degrees of freedom
        !! and signs(local) the orientation factors, so that a field with
        !! coefficients c has proxies sum_local signs c(dofs) values. In 3D
        !! multiply by spline_derham_t_basis along t.
        type(spline_derham_t), intent(in) :: derham
        type(spline_quadrature_t), intent(in) :: quad
        integer, intent(in) :: cell, form
        real(dp), allocatable, intent(out) :: values(:, :, :)
        integer, allocatable, intent(out) :: dofs(:), signs(:)

        real(dp), allocatable :: nv1(:), dv1(:), nv2(:), dv2(:)
        integer :: k, e1, e2, f1, f2, p, nq, q, a, b, i, j, n

        p = derham%degree
        k = derham%space%cell_block(cell)
        e1 = derham%space%cell_element(1, cell)
        e2 = derham%space%cell_element(2, cell)
        f1 = derham%space%blocks(k)%first1(e1)
        f2 = derham%space%blocks(k)%first2(e2)
        nq = quad%points_per_cell
        select case (form)
        case (0)
            allocate(values(1, (p + 1)**2, nq), dofs((p + 1)**2), signs((p + 1)**2))
        case (1)
            allocate(values(2, 2*p*(p + 1), nq), dofs(2*p*(p + 1)), &
                signs(2*p*(p + 1)))
        case default
            allocate(values(1, p*p, nq), dofs(p*p), signs(p*p))
        end select
        values = 0.0_dp
        signs = 1
        associate (ids => derham%ids(k))
            do q = 1, nq
                call block_basis(derham, k, quad%xi(:, quad%point_offset(cell) + q - 1), &
                    nv1, dv1, nv2, dv2)
                n = 0
                select case (form)
                case (0)
                    do b = 0, p
                        do a = 0, p
                            n = n + 1
                            i = f1 + a
                            j = f2 + b
                            values(1, n, q) = nv1(i)*nv2(j)
                            dofs(n) = ids%node(i, j)
                        end do
                    end do
                case (1)
                    do b = 0, p
                        do a = 0, p - 1
                            n = n + 1
                            i = f1 + a
                            j = f2 + b
                            values(1, n, q) = dv1(i)*nv2(j)
                            dofs(n) = ids%edge1(i, j)
                            signs(n) = ids%sign1(i, j)
                        end do
                    end do
                    do b = 0, p - 1
                        do a = 0, p
                            n = n + 1
                            i = f1 + a
                            j = f2 + b
                            values(2, n, q) = nv1(i)*dv2(j)
                            dofs(n) = ids%edge2(i, j)
                            signs(n) = ids%sign2(i, j)
                        end do
                    end do
                case default
                    do b = 0, p - 1
                        do a = 0, p - 1
                            n = n + 1
                            i = f1 + a
                            j = f2 + b
                            values(1, n, q) = dv1(i)*dv2(j)
                            dofs(n) = ids%face(i, j)
                        end do
                    end do
                end select
            end do
        end associate
    end subroutine spline_derham_cell_basis

    subroutine spline_derham_boundary_dofs(derham, tag, form, dofs)
        !! Degrees of freedom of V_form with a trace on the sides with the
        !! given layout tag: nodes (form 0), tangential edges and, in 3D,
        !! t-edges at the boundary nodes (form 1), boundary edges times
        !! t-intervals (form 2, 3D only: the normal flux). Sorted, unique.
        type(spline_derham_t), intent(in) :: derham
        integer, intent(in) :: tag, form
        integer, allocatable, intent(out) :: dofs(:)

        logical, allocatable :: bnode(:), bedge(:)
        integer :: k, s, n1, n2, i, j, kt, nn, ne, nf, nt

        nn = derham%node_count
        ne = derham%edge_count
        nf = derham%face_count
        nt = derham%plane_count
        allocate(bnode(nn), bedge(ne))
        bnode = .false.
        bedge = .false.
        do k = 1, derham%block_count
            associate (ids => derham%ids(k))
                n1 = size(ids%node, 1)
                n2 = size(ids%node, 2)
                do s = 1, 4
                    if (derham%space%layout%side_tag(s, k) /= tag) cycle
                    select case (s)
                    case (1, 3)
                        j = merge(1, n2, s == 1)
                        bnode(ids%node(:, j)) = .true.
                        bedge(ids%edge1(:, j)) = .true.
                    case default
                        i = merge(n1, 1, s == 2)
                        bnode(ids%node(i, :)) = .true.
                        bedge(ids%edge2(i, :)) = .true.
                    end select
                end do
            end associate
        end do
        allocate(dofs(0))
        select case (form)
        case (0)
            do kt = 1, nt
                dofs = [dofs, pack([(i + nn*(kt - 1), i = 1, nn)], bnode)]
            end do
        case (1)
            do kt = 1, nt
                dofs = [dofs, pack([(i + ne*(kt - 1), i = 1, ne)], bedge)]
            end do
            if (derham%toroidal) then
                do kt = 1, nt
                    dofs = [dofs, pack([(ne*nt + i + nn*(kt - 1), i = 1, nn)], bnode)]
                end do
            end if
        case (2)
            if (derham%toroidal) then
                do kt = 1, nt
                    dofs = [dofs, pack([(nf*nt + i + ne*(kt - 1), i = 1, ne)], bedge)]
                end do
            end if
        end select
    end subroutine spline_derham_boundary_dofs

    subroutine triplet_init(self)
        class(triplet_t), intent(inout) :: self

        self%count = 0
        allocate(self%row(256), self%col(256), self%val(256))
    end subroutine triplet_init

    subroutine triplet_add(self, r, c, v)
        class(triplet_t), intent(inout) :: self
        integer, intent(in) :: r, c
        real(dp), intent(in) :: v
        integer, allocatable :: gr(:), gc(:)
        real(dp), allocatable :: gv(:)

        if (self%count == size(self%row)) then
            allocate(gr(2*self%count), gc(2*self%count), gv(2*self%count))
            gr(:self%count) = self%row
            gc(:self%count) = self%col
            gv(:self%count) = self%val
            call move_alloc(gr, self%row)
            call move_alloc(gc, self%col)
            call move_alloc(gv, self%val)
        end if
        self%count = self%count + 1
        self%row(self%count) = r
        self%col(self%count) = c
        self%val(self%count) = v
    end subroutine triplet_add

    subroutine triplet_to_csr(self, nrow, matrix)
        !! Rows sorted by column, duplicates summed, zeros dropped.
        class(triplet_t), intent(in) :: self
        integer, intent(in) :: nrow
        type(csr_matrix_t), intent(out) :: matrix

        integer, allocatable :: ptr(:), next(:), col(:)
        real(dp), allocatable :: val(:)
        integer :: q, r, i, j, n, x
        real(dp) :: y

        allocate(ptr(nrow + 1), next(nrow + 1), col(self%count), val(self%count))
        ptr = 0
        do q = 1, self%count
            ptr(self%row(q) + 1) = ptr(self%row(q) + 1) + 1
        end do
        ptr(1) = 1
        do r = 2, nrow + 1
            ptr(r) = ptr(r) + ptr(r - 1)
        end do
        next = ptr
        do q = 1, self%count
            col(next(self%row(q))) = self%col(q)
            val(next(self%row(q))) = self%val(q)
            next(self%row(q)) = next(self%row(q)) + 1
        end do
        matrix%n = nrow
        allocate(matrix%rowptr(nrow + 1), matrix%colidx(self%count), &
            matrix%val(self%count))
        n = 0
        matrix%rowptr(1) = 1
        do r = 1, nrow
            do i = ptr(r) + 1, ptr(r + 1) - 1
                x = col(i)
                y = val(i)
                j = i - 1
                do while (j >= ptr(r))
                    if (col(j) <= x) exit
                    col(j + 1) = col(j)
                    val(j + 1) = val(j)
                    j = j - 1
                end do
                col(j + 1) = x
                val(j + 1) = y
            end do
            do i = ptr(r), ptr(r + 1) - 1
                if (n >= matrix%rowptr(r)) then
                    if (matrix%colidx(n) == col(i)) then
                        matrix%val(n) = matrix%val(n) + val(i)
                        cycle
                    end if
                end if
                n = n + 1
                matrix%colidx(n) = col(i)
                matrix%val(n) = val(i)
            end do
            ! drop entries that cancelled (one t-node: d_t = 0)
            j = matrix%rowptr(r)
            do i = matrix%rowptr(r), n
                if (matrix%val(i) == 0.0_dp) cycle
                matrix%colidx(j) = matrix%colidx(i)
                matrix%val(j) = matrix%val(i)
                j = j + 1
            end do
            n = j - 1
            matrix%rowptr(r + 1) = n + 1
        end do
        matrix%colidx = matrix%colidx(:n)
        matrix%val = matrix%val(:n)
    end subroutine triplet_to_csr

    subroutine t_setup(derham, status)
        !! Dof points and dof matrices of the t direction (identity for the
        !! Fourier cardinal bases).
        type(spline_derham_t), intent(inout) :: derham
        integer, intent(out) :: status

        real(dp), allocatable :: x(:), w(:), nodal(:, :), edge(:, :)
        real(dp) :: h, a, y
        integer :: nt, k, l, q, s

        nt = derham%plane_count
        h = 1.0_dp/nt
        allocate(derham%t_node(nt), derham%t_nodal(nt, nt), derham%t_edge(nt, nt), &
            nodal(nt, 2), edge(nt, 2))
        status = 0
        if (derham%t_degree == 0) then
            derham%t_node = [((k - 1)*h, k = 1, nt)]
            derham%t_nodal = 0.0_dp
            do k = 1, nt
                derham%t_nodal(k, k) = 1.0_dp
            end do
            derham%t_edge = derham%t_nodal
        else
            call spline_toroidal_periodic(derham%t_degree, nt, 1, derham%t_n, status)
            if (status /= 0) return
            call spline_toroidal_periodic(derham%t_degree - 1, nt, 1, derham%t_d, status)
            if (status /= 0) return
            derham%t_node = [(modulo(h*(k - 0.5_dp*(derham%t_degree + 1)), 1.0_dp), &
                k = 1, nt)]
            call gauss_rule(derham%t_degree + 2, x, w, status)
            if (status /= 0) return
            derham%t_edge = 0.0_dp
            do l = 1, nt
                call spline_derham_t_values(derham, derham%t_node(l), nodal, edge)
                derham%t_nodal(l, :) = nodal(:, 1)
                ! [t_l, t_l + h] crosses at most one element boundary
                a = derham%t_node(l)
                do s = 0, 1
                    do q = 1, size(x)
                        y = a + 0.5_dp*h*(s + 0.5_dp*(x(q) + 1.0_dp))
                        call spline_derham_t_values(derham, y, nodal, edge)
                        derham%t_edge(l, :) = derham%t_edge(l, :) + &
                            0.25_dp*h*w(q)*edge(:, 1)
                    end do
                end do
            end do
        end if
        derham%t_nodal_inverse = truncated_inverse(derham%t_nodal, 0.0_dp)
        derham%t_edge_inverse = truncated_inverse(derham%t_edge, 0.0_dp)
    end subroutine t_setup

    subroutine spline_derham_t_values(derham, t, nodal, edge)
        !! Nodal (T) and edge (T') bases of the t direction at t with their
        !! t-derivatives in column 2.
        type(spline_derham_t), intent(in) :: derham
        real(dp), intent(in) :: t
        real(dp), intent(out) :: nodal(:, :), edge(:, :)

        real(dp) :: values(derham%plane_count, 0:2)
        integer :: nt

        nt = derham%plane_count
        if (derham%t_degree == 0) then
            call spline_derham_t_basis(nt, t, nodal, edge)
            return
        end if
        call spline_toroidal_values(derham%t_n, t, values)
        nodal(:, 1:2) = values(:, 0:1)
        call spline_toroidal_values(derham%t_d, t, values)
        edge(:, 1:2) = values(:, 0:1)*nt
    end subroutine spline_derham_t_values

    subroutine spline_derham_t_basis(nt, t, nodal, edge)
        !! Trigonometric cardinal (nodal) and histopolation (edge) bases of
        !! nt = 2M + 1 points at t, with their t-derivatives in column 2.
        integer, intent(in) :: nt
        real(dp), intent(in) :: t
        real(dp), intent(out) :: nodal(nt, 2), edge(nt, 2)

        real(dp), parameter :: pi = acos(-1.0_dp)
        real(dp) :: h, x, c1, s1, ce1, se1, c, s, ce, se, tmp, rs(max(1, (nt - 1)/2))
        integer :: k, m, mm

        ! cos/sin of 2 pi m x by rotation from m = 1: two trigonometric
        ! evaluations per k instead of four per k and m; the 1/sinc weights
        ! do not depend on k
        h = 1.0_dp/nt
        mm = (nt - 1)/2
        do m = 1, mm
            rs(m) = (pi*m*h)/sin(pi*m*h)
        end do
        do k = 1, nt
            x = t - (k - 1)*h
            c1 = cos(2.0_dp*pi*x)
            s1 = sin(2.0_dp*pi*x)
            ce1 = cos(2.0_dp*pi*(x - 0.5_dp*h))
            se1 = sin(2.0_dp*pi*(x - 0.5_dp*h))
            c = 1.0_dp
            s = 0.0_dp
            ce = 1.0_dp
            se = 0.0_dp
            nodal(k, :) = [1.0_dp, 0.0_dp]
            edge(k, :) = [1.0_dp, 0.0_dp]
            do m = 1, mm
                tmp = c*c1 - s*s1
                s = s*c1 + c*s1
                c = tmp
                tmp = ce*ce1 - se*se1
                se = se*ce1 + ce*se1
                ce = tmp
                nodal(k, 1) = nodal(k, 1) + 2.0_dp*c
                nodal(k, 2) = nodal(k, 2) - 4.0_dp*pi*m*s
                edge(k, 1) = edge(k, 1) + 2.0_dp*ce*rs(m)
                edge(k, 2) = edge(k, 2) - 4.0_dp*pi*m*se*rs(m)
            end do
            nodal(k, :) = nodal(k, :)/nt
        end do
    end subroutine spline_derham_t_basis

    subroutine block_basis(derham, k, xi, nv1, dv1, nv2, dv2)
        !! N and D values of block k at xi (all functions).
        type(spline_derham_t), intent(in) :: derham
        integer, intent(in) :: k
        real(dp), intent(in) :: xi(2)
        real(dp), allocatable, intent(out) :: nv1(:), dv1(:), nv2(:), dv2(:)

        call direction_basis(derham%space%blocks(k)%knots1, derham%degree, xi(1), &
            nv1, dv1)
        call direction_basis(derham%space%blocks(k)%knots2, derham%degree, xi(2), &
            nv2, dv2)
    end subroutine block_basis

    subroutine direction_basis(knots, p, x, nv, dv)
        real(dp), intent(in) :: knots(:), x
        integer, intent(in) :: p
        real(dp), allocatable, intent(out) :: nv(:), dv(:)

        real(dp), allocatable :: derivative(:), lower(:)
        integer :: n, i, status

        n = size(knots) - p - 1
        call evaluate_bspline_basis(knots, p, x, nv, derivative, status)
        call evaluate_bspline_basis(knots(2:size(knots) - 1), p - 1, x, lower, &
            derivative, status)
        allocate(dv(n - 1))
        do i = 1, n - 1
            dv(i) = real(p, dp)/(knots(i + p + 1) - knots(i + 1))*lower(i)
        end do
    end subroutine direction_basis

    subroutine spline_derham_evaluate(derham, form, coef, block, xi, t, values)
        !! Parametric proxy components of a discrete form at (block, xi, t):
        !! form 0: 1, form 1: 2 (section) or 3, form 2: 1 (section) or 3,
        !! form 3: 1. t is ignored for a section complex.
        type(spline_derham_t), intent(in) :: derham
        integer, intent(in) :: form, block
        real(dp), intent(in) :: coef(:), xi(2), t
        real(dp), intent(out) :: values(:)

        real(dp), allocatable :: nv1(:), dv1(:), nv2(:), dv2(:)
        real(dp) :: lt(derham%plane_count, 2), ht(derham%plane_count, 2)
        integer :: nn, ne, nf, nt, k, i, j, off

        call block_basis(derham, block, xi, nv1, dv1, nv2, dv2)
        nn = derham%node_count
        ne = derham%edge_count
        nf = derham%face_count
        nt = derham%plane_count
        lt = 0.0_dp
        ht = 0.0_dp
        if (derham%toroidal) then
            call spline_derham_t_values(derham, t, lt, ht)
        else
            lt(1, 1) = 1.0_dp
        end if
        values = 0.0_dp
        associate (ids => derham%ids(block))
            do k = 1, nt
                select case (form)
                case (0)
                    do j = 1, size(nv2)
                        do i = 1, size(nv1)
                            values(1) = values(1) + coef(ids%node(i, j) + nn*(k - 1))* &
                                nv1(i)*nv2(j)*lt(k, 1)
                        end do
                    end do
                case (1)
                    do j = 1, size(nv2)
                        do i = 1, size(dv1)
                            values(1) = values(1) + ids%sign1(i, j)* &
                                coef(ids%edge1(i, j) + ne*(k - 1))*dv1(i)*nv2(j)*lt(k, 1)
                        end do
                    end do
                    do j = 1, size(dv2)
                        do i = 1, size(nv1)
                            values(2) = values(2) + ids%sign2(i, j)* &
                                coef(ids%edge2(i, j) + ne*(k - 1))*nv1(i)*dv2(j)*lt(k, 1)
                        end do
                    end do
                    if (derham%toroidal) then
                        off = ne*nt
                        do j = 1, size(nv2)
                            do i = 1, size(nv1)
                                values(3) = values(3) + coef(off + ids%node(i, j) + &
                                    nn*(k - 1))*nv1(i)*nv2(j)*ht(k, 1)
                            end do
                        end do
                    end if
                case (2)
                    if (derham%toroidal) then
                        do j = 1, size(dv2)
                            do i = 1, size(dv1)
                                values(3) = values(3) + coef(ids%face(i, j) + &
                                    nf*(k - 1))*dv1(i)*dv2(j)*lt(k, 1)
                            end do
                        end do
                        off = nf*nt
                        do j = 1, size(nv2)
                            do i = 1, size(dv1)
                                values(2) = values(2) + ids%sign1(i, j)*coef(off + &
                                    ids%edge1(i, j) + ne*(k - 1))*dv1(i)*nv2(j)*ht(k, 1)
                            end do
                        end do
                        do j = 1, size(dv2)
                            do i = 1, size(nv1)
                                values(1) = values(1) - ids%sign2(i, j)*coef(off + &
                                    ids%edge2(i, j) + ne*(k - 1))*nv1(i)*dv2(j)*ht(k, 1)
                            end do
                        end do
                    else
                        do j = 1, size(dv2)
                            do i = 1, size(dv1)
                                values(1) = values(1) + coef(ids%face(i, j))*dv1(i)*dv2(j)
                            end do
                        end do
                    end if
                case default
                    do j = 1, size(dv2)
                        do i = 1, size(dv1)
                            values(1) = values(1) + coef(ids%face(i, j) + nf*(k - 1))* &
                                dv1(i)*dv2(j)*ht(k, 1)
                        end do
                    end do
                end select
            end do
        end associate
    end subroutine spline_derham_evaluate

    subroutine spline_derham_project(derham, form, field, coef, status, points)
        !! Commuting projection of a field given by its parametric proxy
        !! components (derham_field) onto V_form, from point values, edge
        !! and cell integrals at the Greville points (Gauss rules with
        !! `points` nodes per knot span, default p + 3).
        type(spline_derham_t), intent(in) :: derham
        integer, intent(in) :: form
        procedure(derham_field) :: field
        real(dp), intent(out) :: coef(:)
        integer, intent(out) :: status
        integer, intent(in), optional :: points

        real(dp), allocatable :: x(:), w(:)
        integer :: nq, k, kt, nt

        status = 1
        if (form < 0 .or. form > 3) return
        if (.not. derham%toroidal .and. form == 3) return
        if (size(coef) /= derham%dimension(form)) return
        nq = derham%degree + 3
        if (present(points)) nq = points
        call gauss_rule(nq, x, w, status)
        if (status /= 0) return
        x = 0.5_dp*(x + 1.0_dp)
        w = 0.5_dp*w
        nt = derham%plane_count
        coef = 0.0_dp
        do k = 1, derham%block_count
            do kt = 1, nt
                call project_block(derham, k, kt, form, field, x, w, coef, status)
                if (status /= 0) return
            end do
        end do
        if (derham%toroidal .and. derham%t_degree > 0) then
            select case (form)
            case (0)
                call t_transform(coef, 0, derham%node_count, derham%t_nodal_inverse)
            case (1)
                call t_transform(coef, 0, derham%edge_count, derham%t_nodal_inverse)
                call t_transform(coef, derham%edge_count*nt, derham%node_count, &
                    derham%t_edge_inverse)
            case (2)
                call t_transform(coef, 0, derham%face_count, derham%t_nodal_inverse)
                call t_transform(coef, derham%face_count*nt, derham%edge_count, &
                    derham%t_edge_inverse)
            case default
                call t_transform(coef, 0, derham%face_count, derham%t_edge_inverse)
            end select
        end if
        status = 0
    end subroutine spline_derham_project

    subroutine project_block(derham, k, kt, form, field, x, w, coef, status)
        !! Block k, t node or interval kt: geometric degrees of freedom of
        !! every component, then the tensor solves with the collocation and
        !! histopolation matrices of the block.
        type(spline_derham_t), intent(in) :: derham
        integer, intent(in) :: k, kt, form
        procedure(derham_field) :: field
        real(dp), intent(in) :: x(:), w(:)
        real(dp), intent(inout) :: coef(:)
        integer, intent(out) :: status

        real(dp), allocatable :: g1(:), g2(:), mn1(:, :), md1(:, :), mn2(:, :), md2(:, :)
        real(dp), allocatable :: sigma(:, :)
        real(dp) :: tk, h
        integer :: n1, n2, nn, ne, nf, nt, ncomp

        associate (blk => derham%space%blocks(k), ids => derham%ids(k))
            n1 = blk%n(1)
            n2 = blk%n(2)
            allocate(g1(n1), g2(n2))
            call spline_greville(blk%knots1, derham%degree, g1)
            call spline_greville(blk%knots2, derham%degree, g2)
            call direction_matrices(blk%knots1, derham%degree, g1, x, w, mn1, md1)
            call direction_matrices(blk%knots2, derham%degree, g2, x, w, mn2, md2)
            nn = derham%node_count
            ne = derham%edge_count
            nf = derham%face_count
            nt = derham%plane_count
            h = 1.0_dp/nt
            tk = 0.0_dp
            if (derham%toroidal) tk = derham%t_node(kt)
            ncomp = 3
            status = 0
            select case (form)
            case (0)
                call dofs(1, .false., .false., .false., sigma)
                call solve2(mn1, mn2, sigma)
                call put(ids%node, sigma, (kt - 1)*nn)
            case (1)
                call dofs(1, .true., .false., .false., sigma)
                call solve2(md1, mn2, sigma)
                call put_signed(ids%edge1, ids%sign1, sigma, (kt - 1)*ne, 1.0_dp)
                call dofs(2, .false., .true., .false., sigma)
                call solve2(mn1, md2, sigma)
                call put_signed(ids%edge2, ids%sign2, sigma, (kt - 1)*ne, 1.0_dp)
                if (derham%toroidal) then
                    call dofs(3, .false., .false., .true., sigma)
                    call solve2(mn1, mn2, sigma)
                    call put(ids%node, sigma, ne*nt + (kt - 1)*nn)
                end if
            case (2)
                if (derham%toroidal) then
                    call dofs(3, .true., .true., .false., sigma)
                    call solve2(md1, md2, sigma)
                    call put(ids%face, sigma, (kt - 1)*nf)
                    call dofs(2, .true., .false., .true., sigma)
                    call solve2(md1, mn2, sigma)
                    call put_signed(ids%edge1, ids%sign1, sigma, nf*nt + (kt - 1)*ne, &
                        1.0_dp)
                    call dofs(1, .false., .true., .true., sigma)
                    call solve2(mn1, md2, sigma)
                    call put_signed(ids%edge2, ids%sign2, sigma, nf*nt + (kt - 1)*ne, &
                        -1.0_dp)
                else
                    call dofs(1, .true., .true., .false., sigma)
                    call solve2(md1, md2, sigma)
                    call put(ids%face, sigma, 0)
                end if
            case default
                call dofs(1, .true., .true., .true., sigma)
                call solve2(md1, md2, sigma)
                call put(ids%face, sigma, (kt - 1)*nf)
            end select
        end associate

    contains

        subroutine dofs(comp, int1, int2, int3, sigma)
            !! Values (or integrals over the Greville intervals in the flagged
            !! directions) of component comp.
            integer, intent(in) :: comp
            logical, intent(in) :: int1, int2, int3
            real(dp), allocatable, intent(out) :: sigma(:, :)

            real(dp), allocatable :: p1(:, :), p2(:, :), p3(:, :)
            real(dp) :: v(ncomp)
            integer :: i, j, a, b, c, m1, m2

            m1 = merge(n1 - 1, n1, int1)
            m2 = merge(n2 - 1, n2, int2)
            call nodes(g1, int1, p1)
            call nodes(g2, int2, p2)
            if (int3) then
                allocate(p3(2, size(x)))
                p3(1, :) = tk + h*x
                p3(2, :) = h*w
            else
                allocate(p3(2, 1))
                p3(:, 1) = [tk, 1.0_dp]
            end if
            allocate(sigma(m1, m2))
            sigma = 0.0_dp
            do j = 1, m2
                do i = 1, m1
                    do c = 1, size(p3, 2)
                        do b = 1, size(p2, 1)/2
                            do a = 1, size(p1, 1)/2
                                call field(k, [p1(2*a - 1, i), p2(2*b - 1, j)], p3(1, c), v)
                                sigma(i, j) = sigma(i, j) + p1(2*a, i)*p2(2*b, j)* &
                                    p3(2, c)*v(comp)
                            end do
                        end do
                    end do
                end do
            end do
        end subroutine dofs

        subroutine nodes(g, integrate, p)
            !! p(2a - 1, i), p(2a, i): points and weights of DOF i (one point
            !! of weight 1, or Gauss rules on the knot spans of [g_i, g_i+1]).
            real(dp), intent(in) :: g(:)
            logical, intent(in) :: integrate
            real(dp), allocatable, intent(out) :: p(:, :)

            real(dp), allocatable :: cuts(:), knots(:)
            integer :: i, s, q, nseg, maxseg

            if (.not. integrate) then
                allocate(p(2, size(g)))
                p(1, :) = g
                p(2, :) = 1.0_dp
                return
            end if
            knots = blk_breaks(g)
            maxseg = size(knots) + 1
            allocate(p(2*size(x)*maxseg, size(g) - 1))
            p = 0.0_dp
            do i = 1, size(g) - 1
                cuts = [g(i), pack(knots, knots > g(i) .and. knots < g(i + 1)), g(i + 1)]
                nseg = size(cuts) - 1
                do s = 1, nseg
                    do q = 1, size(x)
                        p(2*(q + size(x)*(s - 1)) - 1, i) = cuts(s) + &
                            (cuts(s + 1) - cuts(s))*x(q)
                        p(2*(q + size(x)*(s - 1)), i) = (cuts(s + 1) - cuts(s))*w(q)
                    end do
                end do
                ! unused slots keep weight 0 at point 0
                do q = 2*size(x)*nseg + 1, size(p, 1), 2
                    p(q, i) = g(i)
                end do
            end do
        end subroutine nodes

        function blk_breaks(g) result(b)
            real(dp), intent(in) :: g(:)
            real(dp), allocatable :: b(:)

            if (size(g) == n1) then
                b = derham%space%blocks(k)%breaks1
            else
                b = derham%space%blocks(k)%breaks2
            end if
        end function blk_breaks

        subroutine put(id, sigma, offset)
            integer, intent(in) :: id(:, :), offset
            real(dp), intent(in) :: sigma(:, :)

            coef(offset + reshape(id, [size(id)])) = reshape(sigma, [size(sigma)])
        end subroutine put

        subroutine put_signed(id, sgn, sigma, offset, factor)
            integer, intent(in) :: id(:, :), sgn(:, :), offset
            real(dp), intent(in) :: sigma(:, :), factor

            coef(offset + reshape(id, [size(id)])) = factor* &
                reshape(sigma*real(sgn, dp), [size(sigma)])
        end subroutine put_signed

    end subroutine project_block

    subroutine t_transform(coef, offset, nsection, inverse)
        !! coef(offset + s + nsection (k - 1)) <- sum_l inverse(k, l) coef(.., l).
        real(dp), intent(inout) :: coef(:)
        integer, intent(in) :: offset, nsection
        real(dp), intent(in) :: inverse(:, :)

        real(dp), allocatable :: x(:, :)
        integer :: nt

        nt = size(inverse, 1)
        x = reshape(coef(offset + 1:offset + nsection*nt), [nsection, nt])
        x = matmul(x, transpose(inverse))
        coef(offset + 1:offset + nsection*nt) = reshape(x, [nsection*nt])
    end subroutine t_transform

    subroutine solve2(a, b, sigma)
        !! sigma <- a^(-1) sigma b^(-T).
        real(dp), intent(in) :: a(:, :), b(:, :)
        real(dp), intent(inout) :: sigma(:, :)

        real(dp), allocatable :: m(:, :), r(:, :)
        integer, allocatable :: pivot(:)
        integer :: info

        m = a
        allocate(pivot(max(size(a, 1), size(b, 1))))
        call dgesv(size(a, 1), size(sigma, 2), m, size(a, 1), pivot, sigma, &
            size(a, 1), info)
        if (info /= 0) sigma = no_number()
        r = transpose(sigma)
        m = b
        call dgesv(size(b, 1), size(r, 2), m, size(b, 1), pivot, r, size(b, 1), info)
        if (info /= 0) r = no_number()
        sigma = transpose(r)
    end subroutine solve2

    subroutine direction_matrices(knots, p, g, x, w, mn, md)
        !! mn(k, i) = N_i(g_k); md(k, i) = int_{g_k}^{g_k+1} D_i.
        real(dp), intent(in) :: knots(:), g(:), x(:), w(:)
        integer, intent(in) :: p
        real(dp), allocatable, intent(out) :: mn(:, :), md(:, :)

        real(dp), allocatable :: nv(:), dv(:), cuts(:), breaks(:)
        integer :: n, k, s, q

        n = size(g)
        allocate(mn(n, n), md(n - 1, n - 1))
        breaks = knots(p + 1:size(knots) - p)
        md = 0.0_dp
        do k = 1, n
            call direction_basis(knots, p, g(k), nv, dv)
            mn(k, :) = nv
        end do
        do k = 1, n - 1
            cuts = [g(k), pack(breaks, breaks > g(k) .and. breaks < g(k + 1)), g(k + 1)]
            do s = 1, size(cuts) - 1
                do q = 1, size(x)
                    call direction_basis(knots, p, cuts(s) + (cuts(s + 1) - cuts(s))*x(q), &
                        nv, dv)
                    md(k, :) = md(k, :) + (cuts(s + 1) - cuts(s))*w(q)*dv
                end do
            end do
        end do
    end subroutine direction_matrices

end module fortfem_spline_derham
