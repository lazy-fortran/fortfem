program fortfem_toroidal_nystrom_hessian_bench
    !! Wall time of the toroidal Nystrom build, operator_jvp_many and the
    !! transposed and second-order shape products along m displacements.
    !! Arguments: nt np nfp m (default 24 27 3 64).
    use fortfem_kinds, only: dp
    use omp_lib, only: omp_get_wtime, omp_get_max_threads
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_operator_jvp_many, toroidal_nystrom_operator_hessian_many, &
        toroidal_nystrom_operator_jvp_transpose_many, TNYS_OK
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    type(toroidal_nystrom_t) :: op
    real(dp), allocatable :: x(:, :), xd(:, :, :), v(:), w(:), sv(:, :), kw(:, :)
    real(dp), allocatable :: hs(:, :), hk(:, :)
    real(dp) :: t0, tb, tj, tt, th, t, p, r, z
    character(len=16) :: arg
    integer :: nt, np, nfp, m, n1, k, c, st
    nt = 24; np = 27; nfp = 3; m = 64
    if (command_argument_count() >= 4) then
        call get_command_argument(1, arg); read (arg, *) nt
        call get_command_argument(2, arg); read (arg, *) np
        call get_command_argument(3, arg); read (arg, *) nfp
        call get_command_argument(4, arg); read (arg, *) m
    end if
    n1 = nt*np
    allocate (x(3, n1), xd(3, n1, m), v(n1), w(n1), sv(n1, m), kw(n1, m))
    allocate (hs(m, m), hk(m, m))
    do k = 1, n1
        t = 2*pi*mod(k - 1, nt)/nt; p = 2*pi*((k - 1)/nt)/(np*nfp)
        r = 4 + cos(t) + 0.3_dp*cos(t - nfp*p); z = sin(t) - 0.3_dp*sin(t - nfp*p)
        x(:, k) = [r*cos(p), r*sin(p), z]
        v(k) = cos(3*t) + 0.3_dp*sin(nfp*p); w(k) = sin(2*t - nfp*p)
        do c = 1, m
            r = cos(c*t + (c/4)*nfp*p)/c
            xd(:, k, c) = [r*cos(p), r*sin(p), sin(c*t - (c/3)*nfp*p)/c]
        end do
    end do
    t0 = omp_get_wtime()
    call toroidal_nystrom_build(op, x, nt, np, nfp, st)
    tb = omp_get_wtime() - t0
    if (st /= TNYS_OK) error stop 'build'
    t0 = omp_get_wtime()
    call toroidal_nystrom_operator_jvp_many(op, xd, v, w, sv, kw, st)
    tj = omp_get_wtime() - t0
    if (st /= TNYS_OK) error stop 'jvp many'
    t0 = omp_get_wtime()
    call toroidal_nystrom_operator_jvp_transpose_many(op, xd, v, w, sv, kw, st)
    tt = omp_get_wtime() - t0
    if (st /= TNYS_OK) error stop 'jvp transpose many'
    t0 = omp_get_wtime()
    call toroidal_nystrom_operator_hessian_many(op, xd, v, w, v, w, hs, hk, st)
    th = omp_get_wtime() - t0
    if (st /= TNYS_OK) error stop 'hessian many'
    print '(a,3i5,a,i5,a,i3)', 'grid', nt, np, nfp, '  m', m, '  threads', &
        omp_get_max_threads()
    print '(a,f9.3)', 'build (s)                      ', tb
    print '(a,f9.3)', 'operator_jvp_many (s)          ', tj
    print '(a,f9.3)', 'operator_jvp_transpose_many (s)', tt
    print '(a,f9.3)', 'operator_hessian_many (s)      ', th
end program
