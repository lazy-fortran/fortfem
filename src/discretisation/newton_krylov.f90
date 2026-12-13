module fortfem_newton_krylov
    ! Inexact Newton-Krylov driver for nonlinear systems F(u) = 0 that are only
    ! available through callbacks: residual, linearisation at an iterate,
    ! Jacobian action and preconditioner action. Right-preconditioned flexible
    ! GMRES(m) from fortnum, Eisenstat-Walker forcing (choice 2) and a
    ! backtracking line search on ||F||. Physics-free; operators are supplied by
    ! the extension.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_krylov, only: real_fgmres, real_linear_operator_t, KRYLOV_OK, &
                              KRYLOV_MAX_ITERATIONS, KRYLOV_BREAKDOWN, &
                              KRYLOV_STAGNATION
    implicit none
    private
    public :: nonlinear_system_t, newton_options_t, newton_info_t
    public :: newton_krylov_solve, NEWTON_PHASES

    integer, parameter :: NEWTON_PHASES = 5
    integer, parameter :: PHASE_RESIDUAL = 1, PHASE_LINEARISE = 2, &
                          PHASE_JACOBIAN = 3, PHASE_PRECONDITION = 4, &
                          PHASE_KRYLOV = 5

    type, abstract :: nonlinear_system_t
    contains
        procedure(residual_interface), deferred :: residual
        procedure(linearise_interface), deferred :: linearise
        procedure(apply_interface), deferred :: jacobian
        procedure(apply_interface), deferred :: precondition
    end type

    abstract interface
        subroutine residual_interface(this, u, r, status)
            import nonlinear_system_t, dp
            class(nonlinear_system_t), intent(inout) :: this
            real(dp), intent(in) :: u(:)
            real(dp), intent(out) :: r(:)
            integer, intent(out) :: status
        end subroutine
        subroutine linearise_interface(this, u, status)
            import nonlinear_system_t, dp
            class(nonlinear_system_t), intent(inout) :: this
            real(dp), intent(in) :: u(:)
            integer, intent(out) :: status
        end subroutine
        subroutine apply_interface(this, v, w, status)
            import nonlinear_system_t, dp
            class(nonlinear_system_t), intent(inout) :: this
            real(dp), intent(in) :: v(:)
            real(dp), intent(out) :: w(:)
            integer, intent(out) :: status
        end subroutine
    end interface

    type :: newton_options_t
        real(dp) :: rtol = 1.e-10_dp ! stop when ||F|| <= max(atol, rtol*||F0||)
        real(dp) :: atol = 0.0_dp
        integer :: max_newton = 50
        integer :: restart = 30 ! GMRES restart length
        integer :: max_krylov = 300 ! Krylov iterations per Newton step
        real(dp) :: eta0 = 0.5_dp ! initial forcing term
        real(dp) :: eta_max = 0.9_dp
        real(dp) :: ew_gamma = 0.9_dp
        real(dp) :: ew_alpha = 2.0_dp
        logical :: constant_forcing = .false. ! use eta0 at every step
        real(dp) :: armijo = 1.e-4_dp
        real(dp) :: lambda_min = 1.e-4_dp
        integer :: max_backtracks = 20
    end type

    type :: newton_info_t
        ! status: 0 converged, 1 invalid input, 2 Newton limit, 3 line search
        ! failure, 4 callback error, 5 non-finite residual or Krylov breakdown
        integer :: status = 1, newton = 0, krylov = 0, residuals = 0
        integer :: jacobians = 0, preconditioners = 0, backtracks = 0
        real(dp) :: initial = huge(1.0_dp), residual = huge(1.0_dp)
        real(dp) :: time(NEWTON_PHASES) = 0 ! residual, linearise, J, M, Krylov rest
        real(dp) :: total = 0
        real(dp), allocatable :: history(:), forcing(:)
        integer, allocatable :: krylov_history(:)
    end type

    ! Jacobian or preconditioner action handed to FGMRES. An object instead of
    ! an internal procedure: Flang passes those through stack trampolines,
    ! which macOS on arm64 cannot execute.
    type, extends(real_linear_operator_t) :: newton_action_t
        class(nonlinear_system_t), pointer :: system => null()
        type(newton_info_t), pointer :: info => null()
        logical :: precondition = .false.
        logical :: failed = .false.
    contains
        procedure :: apply => newton_action_apply
    end type newton_action_t

contains

    function wall() result(t)
        real(dp) :: t
        integer(int64) :: count, rate
        call system_clock(count, rate)
        t = real(count, dp)/real(rate, dp)
    end function

    function pdot(a, b) result(s)
        real(dp), intent(in) :: a(:), b(:)
        real(dp) :: s
        integer :: i
        s = 0
        !$omp parallel do schedule(static) reduction(+:s)
        do i = 1, size(a)
            s = s + a(i)*b(i)
        end do
        !$omp end parallel do
    end function

    function pnorm(a) result(s)
        real(dp), intent(in) :: a(:)
        real(dp) :: s
        s = sqrt(pdot(a, a))
    end function

    subroutine call_residual(system, u, r, info, status)
        class(nonlinear_system_t), intent(inout) :: system
        real(dp), intent(in) :: u(:)
        real(dp), intent(out) :: r(:)
        type(newton_info_t), intent(inout) :: info
        integer, intent(out) :: status
        real(dp) :: t0
        t0 = wall()
        call system%residual(u, r, status)
        info%time(PHASE_RESIDUAL) = info%time(PHASE_RESIDUAL) + wall() - t0
        info%residuals = info%residuals + 1
    end subroutine

    subroutine krylov_solve(system, b, x, tol, options, info, iterations, status)
        ! Solve J x = b with right preconditioning, x0 = 0, to ||b - J x|| <= tol
        ! through fortnum's flexible GMRES. Its tolerance is relative to
        ! max(||b||, 1), hence the rescaling. Running out of iterations or a
        ! stagnating restart cycle are not errors for an inexact Newton step.
        class(nonlinear_system_t), intent(inout), target :: system
        real(dp), intent(in) :: b(:), tol
        real(dp), intent(out) :: x(:)
        type(newton_options_t), intent(in) :: options
        type(newton_info_t), intent(inout), target :: info
        integer, intent(out) :: iterations, status
        real(dp) :: bnorm, resid, t1
        integer :: restart, krylov_info
        logical :: callback_failed
        type(newton_action_t) :: jacobian_action, preconditioner_action
        t1 = wall()
        jacobian_action%system => system
        jacobian_action%info => info
        preconditioner_action = jacobian_action
        preconditioner_action%precondition = .true.
        x = 0
        bnorm = pnorm(b)
        restart = min(max(1, options%restart), max(1, options%max_krylov))
        call real_fgmres(jacobian_action, preconditioner_action, b, x, &
                         tol/max(bnorm, 1.0_dp), max(1, options%max_krylov), &
                         restart, krylov_info, iterations, resid)
        callback_failed = jacobian_action%failed .or. preconditioner_action%failed
        select case (krylov_info)
        case (KRYLOV_OK, KRYLOV_MAX_ITERATIONS, KRYLOV_STAGNATION)
            status = 0
        case (KRYLOV_BREAKDOWN)
            status = 5
        case default
            status = 1
        end select
        if (callback_failed) status = 4
        info%time(PHASE_KRYLOV) = info%time(PHASE_KRYLOV) + wall() - t1
    end subroutine

    subroutine newton_action_apply(self, input, output)
        class(newton_action_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        real(dp) :: t0
        integer :: callback_status
        t0 = wall()
        if (self%precondition) then
            call self%system%precondition(input, output, callback_status)
            self%info%time(PHASE_PRECONDITION) = &
                self%info%time(PHASE_PRECONDITION) + wall() - t0
            self%info%preconditioners = self%info%preconditioners + 1
        else
            call self%system%jacobian(input, output, callback_status)
            self%info%time(PHASE_JACOBIAN) = self%info%time(PHASE_JACOBIAN) + wall() - t0
            self%info%jacobians = self%info%jacobians + 1
        end if
        if (callback_status /= 0) then
            self%failed = .true.
            output = 0
        end if
    end subroutine

    subroutine newton_krylov_solve(system, u, options, info)
        class(nonlinear_system_t), intent(inout) :: system
        real(dp), intent(inout) :: u(:)
        type(newton_options_t), intent(in) :: options
        type(newton_info_t), intent(out) :: info
        real(dp), allocatable :: f(:), d(:), trial(:), ftrial(:), rhs(:)
        real(dp) :: fnorm, target, eta, eta_previous, lambda, ftrial_norm, &
                    previous_norm, t_start, t0, safeguard, lambda_next, phase_sum
        integer :: n, status, its, k
        t_start = wall()
        n = size(u)
        allocate (info%history(0:options%max_newton), &
                  info%forcing(options%max_newton), &
                  info%krylov_history(options%max_newton))
        info%history = 0; info%forcing = 0; info%krylov_history = 0
        if (n < 1 .or. options%rtol < 0 .or. options%atol < 0) return
        allocate (f(n), d(n), trial(n), ftrial(n), rhs(n))
        call call_residual(system, u, f, info, status)
        if (status /= 0) then
            info%status = 4
            return
        end if
        fnorm = pnorm(f)
        if (.not. ieee_is_finite(fnorm)) then
            info%status = 5
            return
        end if
        info%initial = fnorm
        info%residual = fnorm
        info%history(0) = fnorm
        target = max(options%atol, options%rtol*fnorm)
        eta = min(options%eta0, options%eta_max)
        eta_previous = eta
        previous_norm = fnorm
        info%status = 2
        do k = 1, options%max_newton
            if (fnorm <= target) then
                info%status = 0
                exit
            end if
            t0 = wall()
            call system%linearise(u, status)
            info%time(PHASE_LINEARISE) = info%time(PHASE_LINEARISE) + wall() - t0
            if (status /= 0) then
                info%status = 4
                exit
            end if
            if (k > 1 .and. .not. options%constant_forcing) then
                ! Eisenstat-Walker choice 2 with the standard safeguards.
                eta = options%ew_gamma*(fnorm/previous_norm)**options%ew_alpha
                safeguard = options%ew_gamma*eta_previous**options%ew_alpha
                if (safeguard > 0.1_dp) eta = max(eta, safeguard)
                eta = min(eta, options%eta_max)
            end if
            ! Do not oversolve beyond the nonlinear target.
            eta = max(eta, 0.5_dp*target/fnorm)
            eta = min(eta, options%eta_max)
            info%forcing(k) = eta
            rhs = -f
            call krylov_solve(system, rhs, d, eta*fnorm, options, info, its, status)
            info%krylov = info%krylov + its
            info%krylov_history(k) = its
            if (status /= 0) then
                info%status = status
                exit
            end if
            lambda = 1
            do
                trial = u + lambda*d
                call call_residual(system, trial, ftrial, info, status)
                if (status /= 0) then
                    ftrial_norm = huge(1.0_dp)
                else
                    ftrial_norm = pnorm(ftrial)
                    if (.not. ieee_is_finite(ftrial_norm)) ftrial_norm = huge(1.0_dp)
                end if
                if (ftrial_norm <= (1 - options%armijo*lambda*(1 - eta))*fnorm) exit
                if (lambda <= options%lambda_min) exit
                info%backtracks = info%backtracks + 1
                ! Safeguarded parabolic model of ||F(u + lambda d)||^2.
                lambda_next = 0.5_dp*lambda
                if (ftrial_norm < huge(1.0_dp)) then
                    lambda_next = lambda**2*fnorm**2/(ftrial_norm**2 - &
                                                      fnorm**2 + 2*lambda*fnorm**2)
                end if
                lambda = min(0.5_dp*lambda, max(0.1_dp*lambda, lambda_next))
            end do
            if (ftrial_norm > (1 - options%armijo*lambda*(1 - eta))*fnorm) then
                info%status = 3
                exit
            end if
            u = trial
            f = ftrial
            previous_norm = fnorm
            fnorm = ftrial_norm
            eta_previous = eta
            info%newton = k
            info%history(k) = fnorm
            info%residual = fnorm
        end do
        if (info%status == 2 .and. fnorm <= target) info%status = 0
        info%total = wall() - t_start
        ! Krylov time excludes the separately recorded operator phases.
        phase_sum = info%time(PHASE_JACOBIAN) + info%time(PHASE_PRECONDITION)
        info%time(PHASE_KRYLOV) = max(0.0_dp, info%time(PHASE_KRYLOV) - phase_sum)
    end subroutine
end module fortfem_newton_krylov
