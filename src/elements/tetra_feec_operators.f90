module fortfem_tetra_feec_operators
    use fortfem_kinds, only: dp
    use fortfem_tetra_lagrange_arbitrary_order, only: &
        evaluate_tetra_lagrange, initialize_tetra_lagrange, &
        tetra_lagrange_dof_count, tetra_lagrange_t
    use fortfem_tetra_nedelec_arbitrary_order, only: &
        evaluate_tetra_nedelec_first_kind, &
        initialize_tetra_nedelec_first_kind, tetra_nedelec_dof_count, &
        tetra_nedelec_first_kind_t
    use fortfem_tetra_nedelec_interpolation, only: &
        interpolate_sampled_physical_tetra_nedelec, &
        tetra_nedelec_interpolation_points
    use fortfem_tetra_rt_arbitrary_order, only: &
        initialize_tetra_rt, tetra_rt_dof_count, tetra_rt_t
    use fortfem_tetra_rt_interpolation, only: &
        interpolate_sampled_physical_tetra_rt, tetra_rt_interpolation_points
    use fortfem_tetra_vector_samples, only: tetra_vector_samples_t
    implicit none

    private

    real(dp), parameter :: REFERENCE(3, 4) = reshape([ &
        0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
        0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 4])

    public :: build_tetra_discrete_gradient
    public :: build_tetra_discrete_curl

contains

    ! The matrices interpolate each basis function's curl or gradient from
    ! samples at the reference interpolation points. On the reference
    ! tetrahedron the sampled interpolation's pull-back is the identity, and no
    ! closure is needed: Flang passes closures through stack trampolines, which
    ! macOS on arm64 cannot execute.

    subroutine build_tetra_discrete_curl(order, matrix, status)
        integer, intent(in) :: order
        real(dp), allocatable, intent(out) :: matrix(:, :)
        integer, intent(out) :: status

        type(tetra_nedelec_first_kind_t) :: nedelec_basis
        type(tetra_rt_t) :: rt_basis
        type(tetra_vector_samples_t) :: points, samples
        real(dp), allocatable :: dofs(:), face_curls(:, :, :, :), volume_curls(:, :, :)
        integer :: nedelec_dof_count, selected_dof, face, node

        status = 1
        if (order < 1) return
        call initialize_tetra_nedelec_first_kind( &
            order, nedelec_basis, status)
        if (status /= 0) return
        call initialize_tetra_rt(order - 1, rt_basis, status)
        if (status /= 0) return
        nedelec_dof_count = tetra_nedelec_dof_count(nedelec_basis)
        call tetra_rt_interpolation_points(rt_basis, REFERENCE, points, status)
        if (status /= 0) return
        allocate(face_curls(3, nedelec_dof_count, size(points%face, 2), size(points%face, 3)))
        allocate(volume_curls(3, nedelec_dof_count, size(points%volume, 2)))
        do face = 1, size(points%face, 3)
            do node = 1, size(points%face, 2)
                call nedelec_curls(points%face(:, node, face), face_curls(:, :, node, face))
            end do
        end do
        do node = 1, size(points%volume, 2)
            call nedelec_curls(points%volume(:, node), volume_curls(:, :, node))
        end do
        samples = points
        allocate(matrix(tetra_rt_dof_count(rt_basis), nedelec_dof_count))
        do selected_dof = 1, nedelec_dof_count
            samples%face = face_curls(:, selected_dof, :, :)
            samples%volume = volume_curls(:, selected_dof, :)
            call interpolate_sampled_physical_tetra_rt( &
                rt_basis, REFERENCE, samples, dofs, status)
            if (status /= 0) return
            matrix(:, selected_dof) = dofs
        end do
        status = 0

    contains

        subroutine nedelec_curls(point, curls)
            real(dp), intent(in) :: point(3)
            real(dp), intent(out) :: curls(:, :)

            real(dp) :: values(3, nedelec_dof_count)
            integer :: local_status

            call evaluate_tetra_nedelec_first_kind( &
                nedelec_basis, point, values, curls, local_status)
            if (local_status /= 0) curls = 0.0_dp
        end subroutine nedelec_curls

    end subroutine build_tetra_discrete_curl

    subroutine build_tetra_discrete_gradient(order, matrix, status)
        integer, intent(in) :: order
        real(dp), allocatable, intent(out) :: matrix(:, :)
        integer, intent(out) :: status

        type(tetra_lagrange_t) :: lagrange_basis
        type(tetra_nedelec_first_kind_t) :: nedelec_basis
        type(tetra_vector_samples_t) :: points, samples
        real(dp), allocatable :: dofs(:), edge_gradients(:, :, :, :), &
            face_gradients(:, :, :, :), volume_gradients(:, :, :)
        integer :: lagrange_dof_count, selected_dof, edge, face, node

        status = 1
        if (order < 1) return
        call initialize_tetra_lagrange(order, lagrange_basis, status)
        if (status /= 0) return
        call initialize_tetra_nedelec_first_kind( &
            order, nedelec_basis, status)
        if (status /= 0) return
        lagrange_dof_count = tetra_lagrange_dof_count(lagrange_basis)
        call tetra_nedelec_interpolation_points(nedelec_basis, REFERENCE, points, status)
        if (status /= 0) return
        allocate(edge_gradients(3, lagrange_dof_count, size(points%edge, 2), size(points%edge, 3)))
        allocate(face_gradients(3, lagrange_dof_count, size(points%face, 2), size(points%face, 3)))
        allocate(volume_gradients(3, lagrange_dof_count, size(points%volume, 2)))
        do edge = 1, size(points%edge, 3)
            do node = 1, size(points%edge, 2)
                call lagrange_gradients(points%edge(:, node, edge), edge_gradients(:, :, node, edge))
            end do
        end do
        do face = 1, size(points%face, 3)
            do node = 1, size(points%face, 2)
                call lagrange_gradients(points%face(:, node, face), face_gradients(:, :, node, face))
            end do
        end do
        do node = 1, size(points%volume, 2)
            call lagrange_gradients(points%volume(:, node), volume_gradients(:, :, node))
        end do
        samples = points
        allocate(matrix(tetra_nedelec_dof_count(nedelec_basis), lagrange_dof_count))
        do selected_dof = 1, lagrange_dof_count
            samples%edge = edge_gradients(:, selected_dof, :, :)
            samples%face = face_gradients(:, selected_dof, :, :)
            samples%volume = volume_gradients(:, selected_dof, :)
            call interpolate_sampled_physical_tetra_nedelec( &
                nedelec_basis, REFERENCE, samples, dofs, status)
            if (status /= 0) return
            matrix(:, selected_dof) = dofs
        end do
        status = 0

    contains

        subroutine lagrange_gradients(point, gradients)
            real(dp), intent(in) :: point(3)
            real(dp), intent(out) :: gradients(:, :)

            real(dp) :: values(lagrange_dof_count)
            integer :: local_status

            call evaluate_tetra_lagrange( &
                lagrange_basis, point, values, gradients, local_status)
            if (local_status /= 0) gradients = 0.0_dp
        end subroutine lagrange_gradients

    end subroutine build_tetra_discrete_gradient

end module fortfem_tetra_feec_operators
