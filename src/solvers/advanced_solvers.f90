module fortfem_advanced_solvers
    use fortfem_kinds, only: dp
    use fortfem_sparse_matrix, only: sparse_matrix_t, sparse_from_dense, spmv
    use fortfem_krylov_solvers, only: bicgstab_impl
    use fortfem_sparse_direct, only: sparse_direct_solve_csc
    use fortfem_incomplete_cholesky, only: &
        apply_incomplete_cholesky, build_incomplete_cholesky, &
        incomplete_cholesky_factor_t
    use fortfem_sparse_incomplete_cholesky, only: &
        apply_sparse_incomplete_cholesky, build_sparse_ichol, &
        build_sparse_ichol_row, &
        sparse_incomplete_cholesky_factor_t
    use fortfem_sparse_ilut, only: apply_sparse_ilut, build_sparse_ilut_row, &
        sparse_ilut_factor_t
    use fortsparse, only: fortsparse_status_t
    use fortnum_linalg, only: dense_solve
    use fortnum_krylov, only: KRYLOV_OK, real_gmres, real_linear_operator_t
    implicit none
    private

    ! Public types and interfaces
    public :: solver_options_t, solver_stats_t
    public :: solve, solve_sparse, solver_options
    public :: cg_solve, pcg_solve, bicgstab_solve, gmres_solve
    public :: cg_solve_jvp, cg_solve_vjp
    public :: pcg_solve_jvp, pcg_solve_vjp
    public :: bicgstab_solve_jvp, bicgstab_solve_vjp
    public :: gmres_solve_jvp, gmres_solve_vjp
    public :: jacobi_preconditioner, ilu_preconditioner, ichol_preconditioner
    public :: ichol_controlled_preconditioner

    ! Solver options type
    type :: solver_options_t
        character(len=32) :: method = "auto"
        real(dp) :: tolerance = 1.0e-6_dp
        integer :: max_iterations = 1000
        character(len=32) :: preconditioner = "none"
        character(len=32) :: tolerance_type = "relative"
        integer :: restart = 50
        logical :: parallel = .false.
        integer :: num_threads = 1
        integer :: verbosity = 0
        real(dp) :: drop_tolerance = 1.0e-4_dp ! For ILU
        integer :: fill_level = 0 ! For ILU
    end type solver_options_t

    ! Solver statistics type
    type :: solver_stats_t
        logical :: converged = .false.
        integer :: iterations = 0
        real(dp) :: final_residual = 0.0_dp
        real(dp) :: solve_time = 0.0_dp
        integer :: memory_usage = 0 ! In bytes
        character(len=32) :: method_used = ""
        integer :: restarts = 0
        real(dp) :: parallel_efficiency = 0.0_dp
        real(dp) :: condition_estimate = 0.0_dp
    end type solver_stats_t

    ! Preconditioner type
    type :: preconditioner_t
        character(len=32) :: type = "none"
        real(dp), allocatable :: diagonal(:) ! For Jacobi
        real(dp), allocatable :: L(:, :), U(:, :) ! For ILU
        integer, allocatable :: pivot(:) ! For ILU
        type(incomplete_cholesky_factor_t) :: ichol ! For IC(0)
        type(sparse_incomplete_cholesky_factor_t) :: sparse_ichol
        type(sparse_ilut_factor_t) :: sparse_ilut
    end type preconditioner_t


    ! Operators as objects instead of internal procedures: Flang passes those
    ! through stack trampolines, which macOS on arm64 cannot execute.
    type, extends(real_linear_operator_t) :: sparse_operator_t
        type(sparse_matrix_t), pointer :: a => null()
        !> Left preconditioner applied after A when associated.
        type(preconditioner_t), pointer :: m => null()
    contains
        procedure :: apply => apply_sparse_operator
    end type sparse_operator_t

    type, extends(real_linear_operator_t) :: dense_operator_t
        real(dp), pointer :: a(:, :) => null()
    contains
        procedure :: apply => apply_dense_operator
    end type dense_operator_t

    type, extends(real_linear_operator_t) :: preconditioner_operator_t
        type(preconditioner_t), pointer :: m => null()
    contains
        procedure :: apply => apply_preconditioner_operator
    end type preconditioner_operator_t

contains

    ! Main solver interface with automatic method selection
    subroutine solve(A, b, x, opts, stats)
        real(dp), intent(in) :: A(:, :), b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats

        real(dp) :: start_time, end_time
        integer :: n
        character(len=32) :: selected_method

        n = size(A, 1)
        call cpu_time(start_time)

        ! Automatic method selection
        if (trim(opts%method) == "auto") then
            selected_method = select_best_method(A, opts)
        else
            selected_method = opts%method
        end if

        stats%method_used = selected_method

        ! Dispatch to appropriate solver
        select case (trim(selected_method))
        case ("cg")
            call cg_solve(A, b, x, opts, stats)
        case ("pcg")
            call pcg_solve(A, b, x, opts, stats)
        case ("bicgstab")
            call bicgstab_solve(A, b, x, opts, stats)
        case ("gmres", "fgmres")
            call gmres_solve(A, b, x, opts, stats)
        case ("lapack_lu", "direct")
            call lapack_solve(A, b, x, opts, stats)
        case ("sparse_lu")
            call sparse_lu_solve(A, b, x, opts, stats)
        case ("fortsparse", "umfpack")
            call sparse_direct_solve(A, b, x, opts, stats)
        case default
            write (*, *) "Warning: Unknown solver method, using CG"
            call cg_solve(A, b, x, opts, stats)
        end select

        call cpu_time(end_time)
        stats%solve_time = end_time - start_time
        stats%memory_usage = estimate_memory_usage(n, selected_method)
    end subroutine solve

    subroutine solve_sparse(A_sparse, b, x, opts, stats)
        type(sparse_matrix_t), intent(in) :: A_sparse
        real(dp), intent(in) :: b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats

        type(solver_options_t) :: local_opts
        type(preconditioner_t) :: precond
        real(dp) :: start_time, end_time
        integer :: n

        n = A_sparse%nrow

        if (A_sparse%ncol /= n) then
            error stop "solve_sparse: only square matrices are supported"
        end if

        if (size(b) /= n .or. size(x) /= n) then
            error stop "solve_sparse: incompatible vector size"
        end if

        local_opts = opts

        if (trim(local_opts%method) == "auto") then
            local_opts%method = "pcg"
        end if

        if (trim(local_opts%preconditioner) /= "none") then
            call build_sparse_preconditioner(A_sparse, precond, &
                local_opts%preconditioner, local_opts)
        else
            precond%type = "none"
        end if

        call cpu_time(start_time)

        select case (trim(local_opts%method))
        case ("cg")
            call cg_solve_sparse_impl(A_sparse, b, x, local_opts, stats)
        case ("pcg")
            call pcg_solve_sparse_impl(A_sparse, b, x, local_opts, stats, &
                precond)
        case ("gmres")
            call gmres_solve_sparse_impl(A_sparse, b, x, local_opts, stats, &
                precond)
        case ("bicgstab")
            call bicgstab_solve_sparse_impl(A_sparse, b, x, local_opts, stats, &
                precond)
        case default
            local_opts%method = "pcg"
            call pcg_solve_sparse_impl(A_sparse, b, x, local_opts, stats, &
                precond)
        end select

        call cpu_time(end_time)

        stats%solve_time = end_time - start_time
        stats%memory_usage = estimate_sparse_memory_usage(A_sparse, &
            trim(stats%method_used))
    end subroutine solve_sparse

    subroutine cg_solve_sparse_impl(A_sparse, b, x, opts, stats)
        type(sparse_matrix_t), intent(in), target :: A_sparse
        real(dp), intent(in) :: b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats
        type(sparse_operator_t) :: operator

        operator%a => A_sparse
        call cg_solve_operator(operator, b, x, opts, stats)

    end subroutine cg_solve_sparse_impl

    subroutine pcg_solve_sparse_impl(A_sparse, b, x, opts, stats, precond)
        type(sparse_matrix_t), intent(in), target :: A_sparse
        real(dp), intent(in) :: b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats
        type(preconditioner_t), intent(in), target :: precond
        type(sparse_operator_t) :: operator
        type(preconditioner_operator_t) :: preconditioner

        operator%a => A_sparse
        preconditioner%m => precond
        call pcg_solve_operator(operator, preconditioner, b, x, opts, stats)

    end subroutine pcg_solve_sparse_impl

    subroutine gmres_solve_sparse_impl(A_sparse, b, x, opts, stats, precond)
        type(sparse_matrix_t), intent(in), target :: A_sparse
        real(dp), intent(in) :: b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats
        type(preconditioner_t), intent(in), target :: precond

        real(dp) :: tolerance
        real(dp), allocatable :: preconditioned_rhs(:)
        integer :: info, restart
        type(sparse_operator_t) :: operator

        tolerance = opts%tolerance
        if (trim(opts%tolerance_type) == "absolute") then
            tolerance = tolerance/max(norm2(b), 1.0_dp)
        end if
        restart = min(max(opts%restart, 1), opts%max_iterations)
        allocate(preconditioned_rhs(size(b)))
        call apply_preconditioner(precond, b, preconditioned_rhs)
        operator%a => A_sparse
        operator%m => precond
        call real_gmres( &
            operator, preconditioned_rhs, x, tolerance, &
            opts%max_iterations, restart, &
            info, stats%iterations, stats%final_residual)
        stats%converged = info == KRYLOV_OK
        stats%restarts = max(0, (stats%iterations - 1)/restart)
        stats%method_used = "gmres"
        deallocate(preconditioned_rhs)

    end subroutine gmres_solve_sparse_impl

    subroutine bicgstab_solve_sparse_impl( &
            A_sparse, b, x, opts, stats, precond)
        type(sparse_matrix_t), intent(in) :: A_sparse
        real(dp), intent(in) :: b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats
        type(preconditioner_t), intent(in) :: precond

        real(dp), allocatable :: r(:), r0(:), p(:), v(:), s(:), t(:)
        real(dp), allocatable :: p_preconditioned(:), s_preconditioned(:), Ax(:)
        real(dp) :: rho, rho_old, alpha, omega, beta, denominator
        real(dp) :: residual_norm, initial_norm, tolerance
        integer :: iteration, n

        n = size(x)
        allocate(r(n), r0(n), p(n), v(n), s(n), t(n), &
            p_preconditioned(n), s_preconditioned(n), Ax(n))
        call spmv(A_sparse, x, Ax)
        r = b - Ax
        r0 = r
        initial_norm = sqrt(dot_product(r, r))
        if (trim(opts%tolerance_type) == "absolute") then
            tolerance = opts%tolerance
        else
            tolerance = opts%tolerance*initial_norm
        end if
        residual_norm = initial_norm
        rho_old = 1.0_dp
        alpha = 1.0_dp
        omega = 1.0_dp
        p = 0.0_dp
        v = 0.0_dp
        stats%converged = residual_norm <= tolerance
        stats%iterations = 0

        do iteration = 1, opts%max_iterations
            if (stats%converged) exit
            rho = dot_product(r0, r)
            if (abs(rho) <= epsilon(1.0_dp)) exit
            if (iteration == 1) then
                p = r
            else
                if (abs(omega) <= epsilon(1.0_dp)) exit
                beta = (rho/rho_old)*(alpha/omega)
                p = r + beta*(p - omega*v)
            end if
            call apply_preconditioner(precond, p, p_preconditioned)
            call spmv(A_sparse, p_preconditioned, v)
            denominator = dot_product(r0, v)
            if (abs(denominator) <= epsilon(1.0_dp)) exit
            alpha = rho/denominator
            s = r - alpha*v
            residual_norm = sqrt(dot_product(s, s))
            if (residual_norm <= tolerance) then
                x = x + alpha*p_preconditioned
                stats%converged = .true.
                stats%iterations = iteration
                exit
            end if
            call apply_preconditioner(precond, s, s_preconditioned)
            call spmv(A_sparse, s_preconditioned, t)
            denominator = dot_product(t, t)
            if (abs(denominator) <= epsilon(1.0_dp)) exit
            omega = dot_product(t, s)/denominator
            if (abs(omega) <= epsilon(1.0_dp)) exit
            x = x + alpha*p_preconditioned + omega*s_preconditioned
            r = s - omega*t
            residual_norm = sqrt(dot_product(r, r))
            stats%iterations = iteration
            if (residual_norm <= tolerance) stats%converged = .true.
            rho_old = rho
        end do

        stats%final_residual = residual_norm
        stats%method_used = "bicgstab"
        deallocate(r, r0, p, v, s, t, p_preconditioned, s_preconditioned, Ax)

    end subroutine bicgstab_solve_sparse_impl

    ! Conjugate Gradient solver (dense interface)
    subroutine cg_solve(A, b, x, opts, stats)
        real(dp), intent(in), target :: A(:, :)
        real(dp), intent(in) :: b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats
        type(dense_operator_t) :: operator

        operator%a => A
        call cg_solve_operator(operator, b, x, opts, stats)

    end subroutine cg_solve

    subroutine cg_solve_jvp( &
            A, b, x, opts, A_dot, b_dot, x_dot, status)
        !! Implicit forward product for a converged SPD CG state.
        !!
        !! The iteration path and stopping branch are inactive.  The tangent
        !! solves A*x_dot = b_dot - A_dot*x with the same CG implementation,
        !! which avoids differentiating the finite-precision iteration history.
        real(dp), intent(in) :: A(:, :), b(:), x(:), A_dot(:, :), b_dot(:)
        type(solver_options_t), intent(in) :: opts
        real(dp), intent(out) :: x_dot(:)
        integer, intent(out) :: status

        real(dp), allocatable :: tangent_rhs(:)
        type(solver_stats_t) :: tangent_stats
        integer :: n

        x_dot = 0.0_dp
        status = 1
        n = size(x)
        if (.not. valid_linear_product_inputs( &
            A, b, x, A_dot, b_dot, x_dot, n)) return
        if (.not. valid_cg_matrix(A)) return
        if (opts%max_iterations < 1 .or. opts%tolerance <= 0.0_dp) return
        allocate(tangent_rhs(n))
        tangent_rhs = b_dot - matmul(A_dot, x)
        x_dot = 0.0_dp
        call cg_solve(A, tangent_rhs, x_dot, opts, tangent_stats)
        if (.not. tangent_stats%converged) then
            status = 2
            return
        end if
        status = 0
    end subroutine cg_solve_jvp

    subroutine cg_solve_vjp( &
            A, b, x, opts, x_bar, A_bar, b_bar, status)
        !! Implicit reverse product for a converged SPD CG state.
        !!
        !! The adjoint solves A^T*lambda = x_bar.  For x=A^{-1}b, the
        !! resulting real cotangents are b_bar=lambda and
        !! A_bar=-lambda*x^T.  The primal right-hand side is retained in the
        !! interface to make the converged-state contract explicit.
        real(dp), intent(in) :: A(:, :), b(:), x(:), x_bar(:)
        type(solver_options_t), intent(in) :: opts
        real(dp), intent(out) :: A_bar(:, :), b_bar(:)
        integer, intent(out) :: status

        real(dp), allocatable :: adjoint(:)
        type(solver_stats_t) :: adjoint_stats
        integer :: n

        A_bar = 0.0_dp
        b_bar = 0.0_dp
        status = 1
        n = size(x)
        if (size(A_bar, 1) /= n .or. size(A_bar, 2) /= n .or. &
            size(b_bar) /= n .or. size(x_bar) /= n) return
        if (size(A, 1) /= n .or. size(A, 2) /= n .or. size(b) /= n) return
        if (.not. valid_cg_matrix(A)) return
        if (opts%max_iterations < 1 .or. opts%tolerance <= 0.0_dp) return
        allocate(adjoint(n))
        adjoint = 0.0_dp
        call cg_solve(transpose(A), x_bar, adjoint, opts, adjoint_stats)
        if (.not. adjoint_stats%converged) then
            status = 2
            return
        end if
        b_bar = adjoint
        A_bar = -spread(adjoint, 2, n)*spread(x, 1, n)
        status = 0
    end subroutine cg_solve_vjp

    subroutine pcg_solve_jvp( &
            A, b, x, opts, A_dot, b_dot, x_dot, status)
        !! Implicit forward product for a converged SPD PCG state.
        !! The preconditioner and stopping branch are inactive; PCG solves the
        !! exact linearized state with the same preconditioner configuration.
        real(dp), intent(in) :: A(:, :), b(:), x(:), A_dot(:, :), b_dot(:)
        type(solver_options_t), intent(in) :: opts
        real(dp), intent(out) :: x_dot(:)
        integer, intent(out) :: status

        real(dp), allocatable :: tangent_rhs(:)
        type(solver_stats_t) :: tangent_stats
        integer :: n

        x_dot = 0.0_dp
        status = 1
        n = size(x)
        if (.not. valid_linear_product_inputs( &
            A, b, x, A_dot, b_dot, x_dot, n)) return
        if (.not. valid_cg_matrix(A)) return
        if (opts%max_iterations < 1 .or. opts%tolerance <= 0.0_dp) return
        allocate(tangent_rhs(n))
        tangent_rhs = b_dot - matmul(A_dot, x)
        x_dot = 0.0_dp
        call pcg_solve(A, tangent_rhs, x_dot, opts, tangent_stats)
        if (.not. tangent_stats%converged) then
            status = 2
            return
        end if
        status = 0
    end subroutine pcg_solve_jvp

    subroutine pcg_solve_vjp( &
            A, b, x, opts, x_bar, A_bar, b_bar, status)
        !! Implicit reverse product for a converged SPD PCG state.
        real(dp), intent(in) :: A(:, :), b(:), x(:), x_bar(:)
        type(solver_options_t), intent(in) :: opts
        real(dp), intent(out) :: A_bar(:, :), b_bar(:)
        integer, intent(out) :: status

        real(dp), allocatable :: adjoint(:)
        type(solver_stats_t) :: adjoint_stats
        integer :: n

        A_bar = 0.0_dp
        b_bar = 0.0_dp
        status = 1
        n = size(x)
        if (size(A_bar, 1) /= n .or. size(A_bar, 2) /= n .or. &
            size(b_bar) /= n .or. size(x_bar) /= n) return
        if (size(A, 1) /= n .or. size(A, 2) /= n .or. size(b) /= n) return
        if (.not. valid_cg_matrix(A)) return
        if (opts%max_iterations < 1 .or. opts%tolerance <= 0.0_dp) return
        allocate(adjoint(n))
        adjoint = 0.0_dp
        call pcg_solve(transpose(A), x_bar, adjoint, opts, adjoint_stats)
        if (.not. adjoint_stats%converged) then
            status = 2
            return
        end if
        b_bar = adjoint
        A_bar = -spread(adjoint, 2, n)*spread(x, 1, n)
        status = 0
    end subroutine pcg_solve_vjp

    subroutine bicgstab_solve_jvp( &
            A, b, x, opts, A_dot, b_dot, x_dot, status)
        !! Implicit forward product for a converged nonsymmetric BiCGSTAB state.
        !!
        !! The Krylov iteration and stopping branch are inactive.  The tangent
        !! solves A*x_dot = b_dot - A_dot*x with the same primal solver.
        real(dp), intent(in) :: A(:, :), b(:), x(:), A_dot(:, :), b_dot(:)
        type(solver_options_t), intent(in) :: opts
        real(dp), intent(out) :: x_dot(:)
        integer, intent(out) :: status

        real(dp), allocatable :: tangent_rhs(:)
        type(solver_stats_t) :: tangent_stats
        integer :: n

        x_dot = 0.0_dp
        status = 1
        n = size(x)
        if (.not. valid_linear_product_inputs( &
            A, b, x, A_dot, b_dot, x_dot, n)) return
        if (.not. valid_krylov_options(opts)) return
        allocate(tangent_rhs(n))
        tangent_rhs = b_dot - matmul(A_dot, x)
        call bicgstab_solve(A, tangent_rhs, x_dot, opts, tangent_stats)
        if (.not. tangent_stats%converged) then
            status = 2
            return
        end if
        status = 0
    end subroutine bicgstab_solve_jvp

    subroutine bicgstab_solve_vjp( &
            A, b, x, opts, x_bar, A_bar, b_bar, status)
        !! Implicit reverse product for a converged nonsymmetric BiCGSTAB state.
        !!
        !! The adjoint solves A^T*lambda = x_bar.  For x=A^{-1}b, the real
        !! cotangents are b_bar=lambda and A_bar=-lambda*x^T.
        real(dp), intent(in) :: A(:, :), b(:), x(:), x_bar(:)
        type(solver_options_t), intent(in) :: opts
        real(dp), intent(out) :: A_bar(:, :), b_bar(:)
        integer, intent(out) :: status

        real(dp), allocatable :: adjoint(:)
        type(solver_stats_t) :: adjoint_stats
        integer :: n

        A_bar = 0.0_dp
        b_bar = 0.0_dp
        status = 1
        n = size(x)
        if (size(A_bar, 1) /= n .or. size(A_bar, 2) /= n .or. &
            size(b_bar) /= n .or. size(x_bar) /= n) return
        if (size(A, 1) /= n .or. size(A, 2) /= n .or. size(b) /= n) return
        if (.not. valid_krylov_options(opts)) return
        allocate(adjoint(n))
        adjoint = 0.0_dp
        call bicgstab_solve(transpose(A), x_bar, adjoint, opts, adjoint_stats)
        if (.not. adjoint_stats%converged) then
            status = 2
            return
        end if
        b_bar = adjoint
        A_bar = -spread(adjoint, 2, n)*spread(x, 1, n)
        status = 0
    end subroutine bicgstab_solve_vjp

    subroutine gmres_solve_jvp( &
            A, b, x, opts, A_dot, b_dot, x_dot, status)
        !! Implicit forward product for a converged nonsymmetric GMRES state.
        !!
        !! The Krylov iteration and stopping branch are inactive.  The tangent
        !! solves A*x_dot = b_dot - A_dot*x with the same primal solver.
        real(dp), intent(in) :: A(:, :), b(:), x(:), A_dot(:, :), b_dot(:)
        type(solver_options_t), intent(in) :: opts
        real(dp), intent(out) :: x_dot(:)
        integer, intent(out) :: status

        real(dp), allocatable :: tangent_rhs(:)
        type(solver_stats_t) :: tangent_stats
        integer :: n

        x_dot = 0.0_dp
        status = 1
        n = size(x)
        if (.not. valid_linear_product_inputs( &
            A, b, x, A_dot, b_dot, x_dot, n)) return
        if (.not. valid_krylov_options(opts)) return
        allocate(tangent_rhs(n))
        tangent_rhs = b_dot - matmul(A_dot, x)
        call gmres_solve(A, tangent_rhs, x_dot, opts, tangent_stats)
        if (.not. tangent_stats%converged) then
            status = 2
            return
        end if
        status = 0
    end subroutine gmres_solve_jvp

    subroutine gmres_solve_vjp( &
            A, b, x, opts, x_bar, A_bar, b_bar, status)
        !! Implicit reverse product for a converged nonsymmetric GMRES state.
        !!
        !! The adjoint solves A^T*lambda = x_bar.  For x=A^{-1}b, the real
        !! cotangents are b_bar=lambda and A_bar=-lambda*x^T.
        real(dp), intent(in) :: A(:, :), b(:), x(:), x_bar(:)
        type(solver_options_t), intent(in) :: opts
        real(dp), intent(out) :: A_bar(:, :), b_bar(:)
        integer, intent(out) :: status

        real(dp), allocatable :: adjoint(:)
        type(solver_stats_t) :: adjoint_stats
        integer :: n

        A_bar = 0.0_dp
        b_bar = 0.0_dp
        status = 1
        n = size(x)
        if (size(A_bar, 1) /= n .or. size(A_bar, 2) /= n .or. &
            size(b_bar) /= n .or. size(x_bar) /= n) return
        if (size(A, 1) /= n .or. size(A, 2) /= n .or. size(b) /= n) return
        if (.not. valid_krylov_options(opts)) return
        allocate(adjoint(n))
        adjoint = 0.0_dp
        call gmres_solve(transpose(A), x_bar, adjoint, opts, adjoint_stats)
        if (.not. adjoint_stats%converged) then
            status = 2
            return
        end if
        b_bar = adjoint
        A_bar = -spread(adjoint, 2, n)*spread(x, 1, n)
        status = 0
    end subroutine gmres_solve_vjp

    pure logical function valid_linear_product_inputs( &
            A, b, x, A_dot, b_dot, x_dot, n) result(valid)
        real(dp), intent(in) :: A(:, :), b(:), x(:), A_dot(:, :), b_dot(:)
        real(dp), intent(in) :: x_dot(:)
        integer, intent(in) :: n

        valid = n > 0
        if (.not. valid) return
        if (size(A, 1) /= n .or. size(A, 2) /= n) then
            valid = .false.
            return
        end if
        if (size(b) /= n .or. size(x) /= n .or. size(b_dot) /= n .or. &
            size(x_dot) /= n) then
            valid = .false.
            return
        end if
        if (size(A_dot, 1) /= n .or. size(A_dot, 2) /= n) valid = .false.
    end function valid_linear_product_inputs

    pure logical function valid_krylov_options(opts) result(valid)
        type(solver_options_t), intent(in) :: opts

        valid = opts%max_iterations > 0 .and. opts%tolerance > 0.0_dp
        if (valid .and. trim(opts%method) /= "auto") then
            valid = trim(opts%method) == "bicgstab" .or. &
                trim(opts%method) == "gmres" .or. &
                trim(opts%method) == "fgmres"
        end if
        if (valid) valid = opts%restart > 0
    end function valid_krylov_options

    pure logical function valid_cg_matrix(A) result(valid)
        real(dp), intent(in) :: A(:, :)
        real(dp) :: scale
        integer :: index

        valid = size(A, 1) > 0 .and. size(A, 1) == size(A, 2)
        if (.not. valid) return
        scale = max(1.0_dp, maxval(abs(A)))
        if (maxval(abs(A - transpose(A))) > &
            256.0_dp*epsilon(1.0_dp)*scale) then
            valid = .false.
            return
        end if
        do index = 1, size(A, 1)
            if (A(index, index) <= 0.0_dp) then
                valid = .false.
                return
            end if
        end do
    end function valid_cg_matrix

    subroutine cg_solve_operator(matvec, b, x, opts, stats)
        class(real_linear_operator_t), intent(inout) :: matvec
        real(dp), intent(in) :: b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats

        real(dp), allocatable :: r(:), p(:), Ap(:), Ax(:)
        real(dp) :: rr_old, residual_norm, initial_norm, tolerance
        integer :: n

        n = size(x)
        allocate (r(n), p(n), Ap(n), Ax(n))

        call initialize_cg_state(matvec, b, x, r, p, Ap, Ax, rr_old, &
            initial_norm, residual_norm)
        tolerance = compute_solver_tolerance(initial_norm, opts)
        stats%converged = .false.
        stats%iterations = 0
        call cg_iteration_loop(matvec, opts, tolerance, r, p, Ap, x, rr_old, &
            residual_norm, stats)
        call finalize_solver_status(stats, residual_norm, tolerance)
        stats%method_used = "cg"

        deallocate (r, p, Ap, Ax)
    end subroutine cg_solve_operator

    subroutine initialize_cg_state(matvec, b, x, r, p, Ap, Ax, rr_old, &
            initial_norm, residual_norm)
        class(real_linear_operator_t), intent(inout) :: matvec
        real(dp), intent(in) :: b(:)
        real(dp), intent(inout) :: x(:)
        real(dp), intent(out) :: r(:), p(:), Ap(:), Ax(:)
        real(dp), intent(out) :: rr_old, initial_norm, residual_norm

        call matvec%apply(x, Ax)
        r = b - Ax
        p = r
        rr_old = dot_product(r, r)
        initial_norm = sqrt(rr_old)
        residual_norm = initial_norm
    end subroutine initialize_cg_state

    subroutine cg_iteration_loop(matvec, opts, tolerance, r, p, Ap, x, &
            rr_old, residual_norm, stats)
        class(real_linear_operator_t), intent(inout) :: matvec
        type(solver_options_t), intent(in) :: opts
        real(dp), intent(in) :: tolerance
        real(dp), intent(inout) :: r(:), p(:), Ap(:), x(:)
        real(dp), intent(inout) :: rr_old, residual_norm
        type(solver_stats_t), intent(inout) :: stats

        real(dp) :: alpha, beta, rr_new, pAp
        integer :: iter

        do iter = 1, opts%max_iterations
            call matvec%apply(p, Ap)
            pAp = dot_product(p, Ap)

            if (abs(pAp) < 1.0e-14_dp) then
                stats%iterations = iter - 1
                exit
            end if

            alpha = rr_old/pAp
            x = x + alpha*p
            r = r - alpha*Ap

            rr_new = dot_product(r, r)
            residual_norm = sqrt(rr_new)

            if (opts%verbosity > 0) then
                write (*, '(A,I4,A,E12.5)') "CG iter ", iter, " residual: ", &
                    residual_norm
            end if

            if (residual_norm <= tolerance) then
                stats%converged = .true.
                stats%iterations = iter
                exit
            end if

            beta = rr_new/rr_old
            p = r + beta*p

            rr_old = rr_new
            stats%iterations = iter
        end do
    end subroutine cg_iteration_loop

    ! Preconditioned Conjugate Gradient solver (dense interface)
    subroutine pcg_solve(A, b, x, opts, stats)
        real(dp), intent(in), target :: A(:, :)
        real(dp), intent(in) :: b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats

        type(preconditioner_t), target :: precond
        type(dense_operator_t) :: operator
        type(preconditioner_operator_t) :: preconditioner

        call build_preconditioner(A, precond, opts%preconditioner, opts)

        operator%a => A
        preconditioner%m => precond
        call pcg_solve_operator(operator, preconditioner, b, x, &
            opts, stats)

    end subroutine pcg_solve

    subroutine pcg_solve_operator(matvec, apply_precond, b, x, opts, stats)
        class(real_linear_operator_t), intent(inout) :: matvec
        class(real_linear_operator_t), intent(inout) :: apply_precond
        real(dp), intent(in) :: b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats

        real(dp), allocatable :: r(:), z(:), p(:), Ap(:), Ax(:)
        real(dp) :: rz_old, residual_norm, initial_norm, tolerance
        integer :: n

        n = size(x)
        allocate (r(n), z(n), p(n), Ap(n), Ax(n))

        call initialize_pcg_state(matvec, apply_precond, b, x, r, z, p, Ap, &
            Ax, rz_old, initial_norm, residual_norm)
        tolerance = compute_solver_tolerance(initial_norm, opts)
        stats%converged = .false.
        stats%iterations = 0
        call pcg_iteration_loop(matvec, apply_precond, opts, tolerance, r, z, &
            p, Ap, x, rz_old, residual_norm, stats)
        call finalize_solver_status(stats, residual_norm, tolerance)
        stats%method_used = "pcg"

        deallocate (r, z, p, Ap, Ax)
    end subroutine pcg_solve_operator

    subroutine initialize_pcg_state(matvec, apply_precond, b, x, r, z, p, Ap, &
            Ax, rz_old, initial_norm, residual_norm)
        class(real_linear_operator_t), intent(inout) :: matvec
        class(real_linear_operator_t), intent(inout) :: apply_precond
        real(dp), intent(in) :: b(:)
        real(dp), intent(inout) :: x(:)
        real(dp), intent(out) :: r(:), z(:), p(:), Ap(:), Ax(:)
        real(dp), intent(out) :: rz_old, initial_norm, residual_norm
        real(dp) :: rr

        call matvec%apply(x, Ax)
        r = b - Ax
        rr = dot_product(r, r)
        initial_norm = sqrt(rr)
        residual_norm = initial_norm

        call apply_precond%apply(r, z)
        p = z
        rz_old = dot_product(r, z)
    end subroutine initialize_pcg_state

    subroutine pcg_iteration_loop(matvec, apply_precond, opts, tolerance, r, &
            z, p, Ap, x, rz_old, residual_norm, stats)
        class(real_linear_operator_t), intent(inout) :: matvec
        class(real_linear_operator_t), intent(inout) :: apply_precond
        type(solver_options_t), intent(in) :: opts
        real(dp), intent(in) :: tolerance
        real(dp), intent(inout) :: r(:), z(:), p(:), Ap(:), x(:)
        real(dp), intent(inout) :: rz_old, residual_norm
        type(solver_stats_t), intent(inout) :: stats

        real(dp) :: alpha, beta, rz_new, pAp
        integer :: iter

        do iter = 1, opts%max_iterations
            call matvec%apply(p, Ap)
            pAp = dot_product(p, Ap)

            ! A positive p.Ap remains usable at small residual/RHS scales.
            ! An absolute cutoff breaks scale invariance before convergence.
            if (pAp <= 0.0_dp) then
                exit
            end if

            alpha = rz_old/pAp
            x = x + alpha*p
            r = r - alpha*Ap

            residual_norm = sqrt(dot_product(r, r))

            if (opts%verbosity > 0) then
                write (*, '(A,I4,A,E12.5)') "PCG iter ", iter, " residual: ", &
                    residual_norm
            end if

            if (residual_norm <= tolerance) then
                stats%converged = .true.
                stats%iterations = iter
                exit
            end if

            call apply_precond%apply(r, z)
            rz_new = dot_product(r, z)
            beta = rz_new/rz_old
            p = z + beta*p
            rz_old = rz_new
            stats%iterations = iter
        end do
    end subroutine pcg_iteration_loop

    ! BiCGSTAB solver for non-symmetric systems
    subroutine bicgstab_solve(A, b, x, opts, stats)
        real(dp), intent(in) :: A(:, :), b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats

        type(preconditioner_t) :: precond
        logical :: use_precond

        ! The legacy BiCGSTAB kernel accepts only the ILU L/U contract.
        ! Keep SPD-only Jacobi/ICHOL options on CG/PCG and fall back to the
        ! unpreconditioned kernel here rather than passing unallocated factors.
        use_precond = trim(opts%preconditioner) == "ilu"
        if (trim(opts%preconditioner) /= "none" .and. &
            .not. use_precond .and. opts%verbosity > 0) then
            write (*, *) "BiCGSTAB: unsupported preconditioner; using none"
        end if

        if (use_precond) then
            call build_preconditioner(A, precond, opts%preconditioner, opts)
            call bicgstab_impl(A, b, x, precond%diagonal, precond%L, precond%U, &
                use_precond, opts%tolerance, opts%max_iterations, &
                opts%tolerance_type, opts%verbosity, stats%converged, &
                stats%iterations, stats%final_residual)
        else
            call bicgstab_impl(A, b, x, use_precond=.false., tol=opts%tolerance, &
                max_iter=opts%max_iterations, &
                tol_type=opts%tolerance_type, &
                verbosity=opts%verbosity, converged=stats%converged, &
                iterations=stats%iterations, &
                final_resid=stats%final_residual)
        end if

        stats%method_used = "bicgstab"
    end subroutine bicgstab_solve

    ! GMRES solver with restart
    subroutine gmres_solve(A, b, x, opts, stats)
        real(dp), intent(in), target :: A(:, :)
        real(dp), intent(in) :: b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats

        real(dp) :: tolerance
        integer :: info, restart
        type(dense_operator_t) :: operator

        tolerance = opts%tolerance
        if (trim(opts%tolerance_type) == "absolute") then
            tolerance = tolerance/max(norm2(b), 1.0_dp)
        end if
        restart = min(max(opts%restart, 1), opts%max_iterations)
        operator%a => A
        call real_gmres( &
            operator, b, x, tolerance, opts%max_iterations, restart, &
            info, stats%iterations, stats%final_residual)
        stats%converged = info == KRYLOV_OK
        stats%restarts = max(0, (stats%iterations - 1)/restart)

        stats%method_used = "gmres"
    end subroutine gmres_solve

    ! Direct solver using LAPACK
    subroutine lapack_solve(A, b, x, opts, stats)
        real(dp), intent(in) :: A(:, :), b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats

        integer :: info

        call dense_solve(A, b, x, info)

        stats%converged = (info == 0)
        stats%iterations = 1

        if (stats%converged) then
            stats%final_residual = sqrt(sum((matmul(A, x) - b)**2))
        else
            stats%final_residual = huge(1.0_dp)
        end if

        stats%method_used = "lapack_lu"
    end subroutine lapack_solve

    ! Sparse LU solver entry using dense LU factors
    subroutine sparse_lu_solve(A, b, x, opts, stats)
        real(dp), intent(in) :: A(:, :), b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats

        call lapack_solve(A, b, x, opts, stats)
        stats%method_used = "sparse_lu"
    end subroutine sparse_lu_solve

    subroutine sparse_direct_solve(A, b, x, opts, stats)
        real(dp), intent(in) :: A(:, :), b(:)
        real(dp), intent(inout) :: x(:)
        type(solver_options_t), intent(in) :: opts
        type(solver_stats_t), intent(out) :: stats

        type(sparse_matrix_t) :: A_sparse
        real(dp) :: residual_norm
        integer :: n, status

        n = size(A, 1)

        call sparse_from_dense(A, A_sparse)
        call sparse_direct_solve_csc( &
            n, A_sparse%col_ptr, A_sparse%row_idx, A_sparse%val, &
            b, x, status)

        stats%converged = (status == 0)
        stats%iterations = 1

        if (stats%converged) then
            residual_norm = sqrt(sum((matmul(A, x) - b)**2))
        else
            residual_norm = huge(1.0_dp)
        end if

        stats%final_residual = residual_norm
        stats%method_used = "fortsparse"

    end subroutine sparse_direct_solve

    pure function compute_solver_tolerance(initial_norm, opts) result(tolerance)
        real(dp), intent(in) :: initial_norm
        type(solver_options_t), intent(in) :: opts
        real(dp) :: tolerance

        if (trim(opts%tolerance_type) == "absolute") then
            tolerance = opts%tolerance
        else
            tolerance = opts%tolerance*initial_norm
        end if
    end function compute_solver_tolerance

    subroutine finalize_solver_status(stats, residual_norm, tolerance)
        type(solver_stats_t), intent(inout) :: stats
        real(dp), intent(in) :: residual_norm, tolerance

        if (.not. stats%converged) then
            if (residual_norm <= tolerance) then
                stats%converged = .true.
            end if
        end if

        stats%final_residual = residual_norm
    end subroutine finalize_solver_status

    ! Preconditioner construction
    subroutine build_preconditioner(A, precond, precond_type, opts)
        real(dp), intent(in) :: A(:, :)
        type(preconditioner_t), intent(out) :: precond
        character(len=*), intent(in) :: precond_type
        type(solver_options_t), intent(in) :: opts

        integer :: n, i

        n = size(A, 1)
        precond%type = precond_type

        select case (trim(precond_type))
        case ("jacobi")
            allocate (precond%diagonal(n))
            do i = 1, n
                if (abs(A(i, i)) > 1.0e-14_dp) then
                    precond%diagonal(i) = 1.0_dp/A(i, i)
                else
                    precond%diagonal(i) = 1.0_dp
                end if
            end do

        case ("ilu")
            call build_ilu_preconditioner(A, precond, opts)

        case ("ichol", "ic", "ic0", "ichol_controlled")
            call build_incomplete_cholesky(A, precond%ichol, i)
            if (i /= 0) precond%type = "none"

        case default
            ! No preconditioning
            precond%type = "none"
        end select
    end subroutine build_preconditioner

    subroutine build_sparse_preconditioner(A_sparse, precond, precond_type, &
            opts)
        type(sparse_matrix_t), intent(in) :: A_sparse
        type(preconditioner_t), intent(out) :: precond
        character(len=*), intent(in) :: precond_type
        type(solver_options_t), intent(in) :: opts

        integer :: n, i, k
        real(dp) :: a_ii
        type(fortsparse_status_t) :: sparse_status

        n = A_sparse%nrow
        precond%type = precond_type

        select case (trim(precond_type))
        case ("jacobi")
            allocate (precond%diagonal(n))
            do i = 1, n
                a_ii = 0.0_dp
                do k = A_sparse%col_ptr(i), A_sparse%col_ptr(i + 1) - 1
                    if (A_sparse%row_idx(k) == i) then
                        a_ii = A_sparse%val(k)
                        exit
                    end if
                end do
                if (abs(a_ii) > 1.0e-14_dp) then
                    precond%diagonal(i) = 1.0_dp/a_ii
                else
                    precond%diagonal(i) = 1.0_dp
                end if
            end do

        case ("ichol_controlled", "sparse_ichol")
            call build_sparse_ichol(A_sparse, opts%drop_tolerance, &
                opts%fill_level, precond%sparse_ichol, sparse_status)
            if (sparse_status%code /= 0) precond%type = "none"

        case ("ichol", "ic", "ic0")
            call build_sparse_ichol(A_sparse, opts%drop_tolerance, &
                opts%fill_level, precond%sparse_ichol, sparse_status)
            if (sparse_status%code /= 0) then
                precond%type = "none"
            else
                precond%type = "sparse_ichol"
            end if

        case ("ichol_row")
            call build_sparse_ichol_row(A_sparse, opts%drop_tolerance, &
                opts%fill_level, precond%sparse_ichol, sparse_status)
            if (sparse_status%code /= 0) then
                precond%type = "none"
            else
                precond%type = "sparse_ichol"
            end if

        case ("sparse_ilut", "ilut", "ilu")
            call build_sparse_ilut_row(A_sparse, opts%drop_tolerance, &
                opts%fill_level, precond%sparse_ilut, sparse_status)
            if (sparse_status%code /= 0) then
                precond%type = "none"
            else
                precond%type = "sparse_ilut"
            end if

        case default
            precond%type = "none"
        end select
    end subroutine build_sparse_preconditioner

    ! Apply preconditioner: solve M * z = r
    subroutine apply_preconditioner(precond, r, z)
        type(preconditioner_t), intent(in) :: precond
        real(dp), intent(in) :: r(:)
        real(dp), intent(out) :: z(:)

        integer :: n, i, status
        real(dp), allocatable :: z_ichol(:)
        real(dp), allocatable :: z_sparse_ichol(:)
        real(dp), allocatable :: z_sparse_ilut(:)
        type(fortsparse_status_t) :: sparse_status

        n = size(r)

        select case (trim(precond%type))
        case ("jacobi")
            do i = 1, n
                z(i) = precond%diagonal(i)*r(i)
            end do

        case ("ilu")
            call solve_ilu(precond, r, z)

        case ("ichol_controlled", "sparse_ichol")
            call apply_sparse_incomplete_cholesky( &
                precond%sparse_ichol, r, z_sparse_ichol, sparse_status)
            if (sparse_status%code == 0) then
                z = z_sparse_ichol
            else
                z = r
            end if

        case ("sparse_ilut", "ilut")
            call apply_sparse_ilut(precond%sparse_ilut, r, z_sparse_ilut, &
                sparse_status)
            if (sparse_status%code == 0) then
                z = z_sparse_ilut
            else
                z = r
            end if

        case ("ichol", "ic", "ic0")
            call apply_incomplete_cholesky(precond%ichol, r, z_ichol, status)
            if (status == 0) then
                z = z_ichol
            else
                z = r
            end if

        case default
            z = r ! Identity preconditioner
        end select
    end subroutine apply_preconditioner

    ! Build ILU preconditioner
    subroutine build_ilu_preconditioner(A, precond, opts)
        real(dp), intent(in) :: A(:, :)
        type(preconditioner_t), intent(out) :: precond
        type(solver_options_t), intent(in) :: opts

        integer :: n

        n = size(A, 1)
        call initialize_ilu_structure(A, precond, n)
        call factorize_ilu(precond, n, opts)
    end subroutine build_ilu_preconditioner

    subroutine initialize_ilu_structure(A, precond, n)
        real(dp), intent(in) :: A(:, :)
        type(preconditioner_t), intent(inout) :: precond
        integer, intent(in) :: n

        integer :: i, j

        allocate (precond%L(n, n), precond%U(n, n))

        precond%L = 0.0_dp
        precond%U = 0.0_dp

        do i = 1, n
            do j = 1, n
                if (abs(A(i, j)) > 1.0e-14_dp) then
                    if (i > j) then
                        precond%L(i, j) = A(i, j)
                    else
                        precond%U(i, j) = A(i, j)
                    end if
                end if
            end do
            precond%L(i, i) = 1.0_dp
        end do
    end subroutine initialize_ilu_structure

    subroutine factorize_ilu(precond, n, opts)
        type(preconditioner_t), intent(inout) :: precond
        integer, intent(in) :: n
        type(solver_options_t), intent(in) :: opts

        integer :: i, j, k
        real(dp) :: factor

        do k = 1, n - 1
            if (abs(precond%U(k, k)) < 1.0e-14_dp) then
                if (opts%verbosity > 0) then
                    write (*, *) "ILU warning: near-zero pivot at ", k
                end if
                precond%U(k, k) = sign(1.0e-12_dp, precond%U(k, k))
            end if

            do i = k + 1, n
                if (abs(precond%L(i, k)) > 1.0e-14_dp) then
                    factor = precond%L(i, k)/precond%U(k, k)
                    precond%L(i, k) = factor

                    do j = k + 1, n
                        if (abs(precond%U(i, j)) > 1.0e-14_dp .or. &
                            abs(precond%U(k, j)) > 1.0e-14_dp) then
                            precond%U(i, j) = precond%U(i, j) - &
                                factor*precond%U(k, j)
                        end if
                    end do
                end if
            end do
        end do

        if (abs(precond%U(n, n)) < 1.0e-14_dp) then
            if (opts%verbosity > 0) then
                write (*, *) "ILU warning: near-zero pivot at ", n
            end if
            precond%U(n, n) = sign(1.0e-12_dp, precond%U(n, n))
        end if
    end subroutine factorize_ilu

    ! Solve ILU system: (L*U) * z = r
    subroutine solve_ilu(precond, r, z)
        type(preconditioner_t), intent(in) :: precond
        real(dp), intent(in) :: r(:)
        real(dp), intent(out) :: z(:)

        real(dp), allocatable :: y(:)
        integer :: n, i, j

        n = size(r)
        allocate (y(n))

        ! Forward solve: L * y = r
        do i = 1, n
            y(i) = r(i)
            do j = 1, i - 1
                y(i) = y(i) - precond%L(i, j)*y(j)
            end do
        end do

        ! Backward solve: U * z = y
        do i = n, 1, -1
            z(i) = y(i)
            do j = i + 1, n
                z(i) = z(i) - precond%U(i, j)*z(j)
            end do
            z(i) = z(i)/precond%U(i, i)
        end do

        deallocate (y)
    end subroutine solve_ilu

    ! Method selection heuristics
    function select_best_method(A, opts) result(method)
        real(dp), intent(in) :: A(:, :)
        type(solver_options_t), intent(in) :: opts
        character(len=32) :: method

        integer :: n
        logical :: is_symmetric
        real(dp) :: density

        n = size(A, 1)
        is_symmetric = check_symmetry(A)
        density = count(abs(A) > 1.0e-14_dp)/real(n*n, dp)

        ! Selection heuristics
        if (n <= 500) then
            method = "lapack_lu"
        else if (n <= 5000 .and. density > 0.1_dp) then
            method = "sparse_lu"
        else if (is_symmetric) then
            method = "pcg"
        else
            method = "bicgstab"
        end if
    end function select_best_method

    ! Helper functions
    function check_symmetry(A) result(is_symmetric)
        real(dp), intent(in) :: A(:, :)
        logical :: is_symmetric
        integer :: i, j, n
        real(dp) :: tol = 1.0e-12_dp

        n = size(A, 1)
        is_symmetric = .true.

        do i = 1, n
            do j = i + 1, n
                if (abs(A(i, j) - A(j, i)) > tol*max(abs(A(i, j)), abs(A(j, i)))) then
                    is_symmetric = .false.
                    return
                end if
            end do
        end do
    end function check_symmetry

    function estimate_memory_usage(n, method) result(memory_bytes)
        integer, intent(in) :: n
        character(len=*), intent(in) :: method
        integer :: memory_bytes

        select case (trim(method))
        case ("lapack_lu", "direct")
            memory_bytes = n*n*8 ! Dense storage
        case ("cg", "pcg", "bicgstab", "gmres")
            memory_bytes = n*8*10 ! Several vectors
        case default
            memory_bytes = n*8*5 ! Conservative estimate
        end select
    end function estimate_memory_usage

    function estimate_sparse_memory_usage(A_sparse, method) result(memory_bytes)
        type(sparse_matrix_t), intent(in) :: A_sparse
        character(len=*), intent(in) :: method
        integer :: memory_bytes
        integer :: n, nnz

        n = A_sparse%nrow
        nnz = A_sparse%nnz

        select case (trim(method))
        case ("lapack_lu", "direct")
            memory_bytes = n*n*8
        case ("cg", "pcg", "bicgstab", "gmres")
            memory_bytes = nnz*8 + n*8*10
        case default
            memory_bytes = nnz*8 + n*8*5
        end select
    end function estimate_sparse_memory_usage

    ! Constructor function for solver options
    function solver_options(method, tolerance, max_iterations, preconditioner, &
            tolerance_type, restart, parallel, num_threads, &
            verbosity, drop_tolerance, fill_level) result(opts)
        character(len=*), intent(in), optional :: method, preconditioner, tolerance_type
        real(dp), intent(in), optional :: tolerance, drop_tolerance
        integer, intent(in), optional :: max_iterations, restart, num_threads, &
            verbosity, fill_level
        logical, intent(in), optional :: parallel
        type(solver_options_t) :: opts

        ! Set defaults
        opts%method = "auto"
        opts%tolerance = 1.0e-6_dp
        opts%max_iterations = 1000
        opts%preconditioner = "none"
        opts%tolerance_type = "relative"
        opts%restart = 50
        opts%parallel = .false.
        opts%num_threads = 1
        opts%verbosity = 0
        opts%drop_tolerance = 1.0e-4_dp
        opts%fill_level = 0

        ! Override with provided values
        if (present(method)) opts%method = method
        if (present(tolerance)) opts%tolerance = tolerance
        if (present(max_iterations)) opts%max_iterations = max_iterations
        if (present(preconditioner)) opts%preconditioner = preconditioner
        if (present(tolerance_type)) opts%tolerance_type = tolerance_type
        if (present(restart)) opts%restart = restart
        if (present(parallel)) opts%parallel = parallel
        if (present(num_threads)) opts%num_threads = num_threads
        if (present(verbosity)) opts%verbosity = verbosity
        if (present(drop_tolerance)) opts%drop_tolerance = drop_tolerance
        if (present(fill_level)) opts%fill_level = fill_level
    end function solver_options

    ! Specific solver interfaces

    function jacobi_preconditioner() result(precond_name)
        character(len=32) :: precond_name
        precond_name = "jacobi"
    end function jacobi_preconditioner

    function ilu_preconditioner(drop_tol, fill_level) result(precond_name)
        real(dp), intent(in), optional :: drop_tol
        integer, intent(in), optional :: fill_level
        character(len=32) :: precond_name
        precond_name = "ilu"
    end function ilu_preconditioner

    function ichol_preconditioner() result(precond_name)
        character(len=32) :: precond_name
        precond_name = "ichol"
    end function ichol_preconditioner

    function ichol_controlled_preconditioner() result(precond_name)
        character(len=32) :: precond_name
        precond_name = "ichol_controlled"
    end function ichol_controlled_preconditioner


    subroutine apply_sparse_operator(self, input, output)
        class(sparse_operator_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        real(dp) :: raw(size(input))

        if (associated(self%m)) then
            call spmv(self%a, input, raw)
            call apply_preconditioner(self%m, raw, output)
        else
            call spmv(self%a, input, output)
        end if
    end subroutine apply_sparse_operator

    subroutine apply_dense_operator(self, input, output)
        class(dense_operator_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)

        output = matmul(self%a, input)
    end subroutine apply_dense_operator

    subroutine apply_preconditioner_operator(self, input, output)
        class(preconditioner_operator_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)

        call apply_preconditioner(self%m, input, output)
    end subroutine apply_preconditioner_operator

end module fortfem_advanced_solvers
