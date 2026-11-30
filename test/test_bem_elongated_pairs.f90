module elongated_pair_geometry
    use fortfem_kinds, only: dp
    use fortfem_parametric_laplace_bem_3d, only: bem_surface_t
    implicit none
    type, extends(bem_surface_t) :: flat_pair_t
        real(dp) :: vertices(3, 3, 2)
    contains
        procedure :: evaluate
    end type
contains
    pure subroutine evaluate(self, panel, uv, x, a, b, status)
        class(flat_pair_t), intent(in) :: self
        integer, intent(in) :: panel
        real(dp), intent(in) :: uv(2)
        real(dp), intent(out) :: x(3), a(3), b(3)
        integer, intent(out) :: status
        status = 1
        x = 0; a = 0; b = 0
        if (panel < 1 .or. panel > 2) return
        a = self%vertices(:, 2, panel) - self%vertices(:, 1, panel)
        b = self%vertices(:, 3, panel) - self%vertices(:, 1, panel)
        x = self%vertices(:, 1, panel) + uv(1)*a + uv(2)*b
        status = 0
    end subroutine
end module

program test_bem_elongated_pairs
    !! Pair rules chosen from connectivity. A tilted isotropic vertex pair
    !! agrees with the generic fan rule at a tight tolerance, and at the
    !! default tolerances every pair against one panel converges on a torus
    !! with 48 poloidal and 6 toroidal edges (curved panels of aspect ~30).
    use check, only: check_condition, check_summary
    use fortfem_kinds, only: dp
    use fortfem_torus_surface_mesh, only: generate_torus_surface_mesh
    use fortfem_parametric_bem_high_order, only: bem_pair_options_t, &
        bem_pair_report_t, integrate_parametric_bem_p2_pair
    use parametric_bem_test_geometry, only: test_torus_t
    use elongated_pair_geometry, only: flat_pair_t
    implicit none
    type(flat_pair_t) :: pair
    type(test_torus_t) :: torus
    type(bem_pair_options_t) :: options, tight, generic
    type(bem_pair_report_t) :: report
    real(dp), allocatable :: vertices(:, :)
    real(dp) :: v(3, 3), k(3, 6), w(6, 6), c(3, 6)
    real(dp) :: vg(3, 3), kg(3, 6), wg(6, 6), cg(3, 6), difference
    integer :: status, generic_status, i, failed, degree
    integer, parameter :: pair_faces(3, 2) = reshape([1, 2, 3, 4, 1, 5], [3, 2])
    logical :: passed
    passed = .true.
    ! The common vertex is local 1 of the target and local 2 of the source.
    pair%vertices(:, :, 1) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
        1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp], [3, 3])
    pair%vertices(:, :, 2) = reshape([-1.0_dp, 0.0_dp, 0.3_dp, &
        0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, -1.0_dp, 0.5_dp], [3, 3])
    tight%relative_tolerance = 1.e-10_dp
    tight%absolute_tolerance = 1.e-14_dp
    tight%maximum_degree = 64
    tight%maximum_evaluations = 10000000000_8
    call integrate_parametric_bem_p2_pair(pair, 1, 2, tight, v, k, w, c, &
        report, status, faces=pair_faces)
    ! The generic fan converges only algebraically here, about as
    ! degree**-3.5, so degree 128 is the reference.
    generic%initial_degree = 124
    generic%maximum_degree = 128
    generic%relative_tolerance = 1
    generic%maximum_evaluations = 10000000000_8
    call integrate_parametric_bem_p2_pair(pair, 1, 2, generic, vg, kg, wg, cg, &
        report, generic_status)
    difference = max(maxval(abs(v - vg))/maxval(abs(vg)), &
        maxval(abs(k - kg))/maxval(abs(kg)), maxval(abs(w - wg))/maxval(abs(wg)), &
        maxval(abs(c - cg))/maxval(abs(cg)))
    write (*, '(a,2i3,es10.2)') 'vertex pair status, generic status, difference ', &
        status, generic_status, difference
    call record(status == 0 .and. generic_status == 0, 'both vertex-pair rules converge')
    call record(difference < 2.e-6_dp, 'vertex chart equals the generic rule')
    call generate_torus_surface_mesh(2._dp, .6_dp, 48, 6, vertices, &
        torus%faces, torus%parameters)
    failed = 0; degree = 0
    do i = 1, size(torus%faces, 2)
        call integrate_parametric_bem_p2_pair(torus, i, 1, options, v, k, w, c, &
            report, status, faces=torus%faces)
        if (status /= 0) failed = failed + 1
        degree = max(degree, report%maximum_degree_used)
    end do
    write (*, '(a,2i6)') 'torus 48x6 failed pairs, maximum degree ', failed, degree
    call record(failed == 0, 'all torus pairs against panel 1 converge')
    call check_summary('bem elongated pairs')
    if (.not. passed) error stop 1
contains
    subroutine record(ok, label)
        logical, intent(in) :: ok
        character(*), intent(in) :: label
        call check_condition(ok, label)
        passed = passed .and. ok
    end subroutine
end program
