program gen_toroidal_mode_nystrom_products
    ! Pointwise leaves of the toroidal-mode Nystrom matrices of
    ! fortfem_toroidal_mode_nystrom with their gradients and Hessians in the
    ! curve data they depend on (exact shape derivatives of the assembled
    ! matrices).
    !
    ! Pair (i /= j), target x = (xr, xz), source y = (yr, yz), tangent
    ! (tr, tz) = dX/dtheta at y, ori the orientation sign:
    !     t = |x - y|^2/(4 xr yr),  w = 1/(2 pi sqrt(xr yr)),
    !     c = w p(t),  G_n = w q(t),  q(t) = Q_{n-1/2}(1 + 2 t),
    !     jn = (R l n)_y = ori yr (tz, -tr),  jac = yr sqrt(tr^2 + tz^2),
    !     s = (-kr c/2 + hh (G_n + lg c)) jac,
    !     d = (-kr/2 + hh lg) grad_y c . jn + hh grad_y G_n . jn,
    ! with the Kress weight kr, lg = ln(4 sin^2((theta_i - theta_j)/2))/2 and
    ! hh = 2 pi/nt. The functions p and q of t enter as their Taylor
    ! polynomials of degree 3 about t0 with the coefficients p0..p3, q0..q3
    ! (t derivatives); evaluated at t = t0 the derivatives up to third order
    ! in the positions are those of p and q themselves.
    !
    ! Self entry (i = j), at the point (xr, xz) with tangent (tr, tz) and
    ! second derivative (sr, sz) = d^2X/dtheta^2: c = 1/(2 pi xr), the
    ! analytic part s0 = c (ln(2 xr) p0 + r0) of G_n (p0, r0 the split
    ! pieces at t = 0), its source gradient (c/(2 xr)) (p0 - ln(2 xr) p0 - r0)
    ! along R, grad_y c = (-c/(2 xr), 0), n = ori (tz, -tr)/l and
    ! curv = -(X'' . n)/(2 l^2):
    !     s = (-kr c/2 + hh (s0 - c ln l)) xr l,
    !     d = (-kr ad/2 + hh (-c curv + n . grad_y s0 - ad ln l)) xr l,
    ! ad = n . grad_y c.
    use fortsym_expr, only: expr_t, sym, operator(+), operator(-), &
                            operator(*), operator(/), operator(**), sqrt, log, pi_expr
    use fortsym_diff, only: diff
    use fortsym_kernel, only: kernel_spec_t, emit_kernel, KERNEL_SUBROUTINE
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_engine, only: engine_result_t, VERDICT_TRUE
    use fortsym_string, only: chars, str, str_t
    use fortfem_codegen_provenance, only: generated_path, fortsym_revision
    implicit none
    type(native_engine_t) :: engine
    type(engine_result_t) :: identity
    type(expr_t) :: pi, x(6), t, dt, pt, qt, w, c, g, jn(2), jac, s, d, gc(2), gg(2)
    type(expr_t) :: kr, lg, hh, ori, t0, p(0:3), q(0:3), r0
    type(expr_t) :: y(5), l, cs, s0, nrm(2), curv, ad, ds0r, ss, dd
    type(str_t) :: pos(6), pair_const(12), self_pos(5), self_const(5)
    integer :: k, unit
    engine = make_native_engine()
    pi = pi_expr()

    pos = [str('xr'), str('xz'), str('yr'), str('yz'), str('tr'), str('tz')]
    do k = 1, 6
        x(k) = sym(chars(pos(k)))
    end do
    pair_const = [str('t0'), str('p0'), str('p1'), str('p2'), str('p3'), str('q0'), &
                  str('q1'), str('q2'), str('q3'), str('kr'), str('lg'), str('hh')]
    t0 = sym('t0')
    do k = 0, 3
        p(k) = sym(chars(pair_const(2 + k)))
        q(k) = sym(chars(pair_const(6 + k)))
    end do
    kr = sym('kr'); lg = sym('lg'); hh = sym('hh'); ori = sym('ori')
    t = ((x(3) - x(1))**2 + (x(4) - x(2))**2)/(4*x(1)*x(3))
    dt = t - t0
    pt = p(0) + p(1)*dt + p(2)*dt**2/2 + p(3)*dt**3/6
    qt = q(0) + q(1)*dt + q(2)*dt**2/2 + q(3)*dt**3/6
    w = 1/(2*pi*sqrt(x(1)*x(3)))
    c = w*pt
    g = w*qt
    jn = [ori*x(3)*x(6), -ori*x(3)*x(5)]
    jac = x(3)*sqrt(x(5)**2 + x(6)**2)
    gc = [diff(c, x(3)), diff(c, x(4))]
    gg = [diff(g, x(3)), diff(g, x(4))]
    s = (-kr*c/2 + hh*(g + lg*c))*jac
    d = (-kr/2 + hh*lg)*(gc(1)*jn(1) + gc(2)*jn(2)) + hh*(gg(1)*jn(1) + gg(2)*jn(2))
    ! d jac is (R l) n_y . grad_y of the single-layer entry less the
    ! derivative of the area element jac itself
    call prove(d*jac - (diff(s, x(3))*jn(1) + diff(s, x(4))*jn(2)) &
               + (-kr*c/2 + hh*(g + lg*c))*sqrt(x(5)**2 + x(6)**2)*jn(1), &
               'pair double layer = normal derivative of single layer')

    self_pos = [str('xr'), str('tr'), str('tz'), str('sr'), str('sz')]
    do k = 1, 5
        y(k) = sym(chars(self_pos(k)))
    end do
    self_const = [str('p0'), str('r0'), str('kr'), str('hh'), str('ori')]
    r0 = sym('r0')
    l = sqrt(y(2)**2 + y(3)**2)
    cs = 1/(2*pi*y(1))
    s0 = cs*(log(2*y(1))*p(0) + r0)
    ds0r = cs/(2*y(1))*(p(0) - log(2*y(1))*p(0) - r0)
    nrm = [ori*y(3)/l, -ori*y(2)/l]
    curv = -(y(4)*nrm(1) + y(5)*nrm(2))/(2*l**2)
    ad = -nrm(1)*cs/(2*y(1))
    ss = (-kr*cs/2 + hh*(s0 - cs*log(l)))*y(1)*l
    dd = (-kr*ad/2 + hh*(-cs*curv + nrm(1)*ds0r - ad*log(l)))*y(1)*l

    open (newunit=unit, file=generated_path('fortfem_toroidal_mode_nystrom_products.f90'), &
          status='replace', action='write')
    call emit_hessian('tm_nystrom_pair_entries', pos, x, &
                      [pair_const, str('ori')], [s, d], [str('s'), str('d')])
    call emit_hessian('tm_nystrom_self_entries', self_pos, y, self_const, [ss, dd], &
                      [str('s'), str('d')])
    close (unit)
    write (*, '(a)') 'Toroidal-mode Nystrom symbolic identities PASS'
contains
    subroutine prove(e, label)
        type(expr_t), intent(in) :: e
        character(*), intent(in) :: label
        identity = engine%zero_test(e)
        if (identity%verdict /= VERDICT_TRUE) then
            write (*, '(a)') label
            error stop 'toroidal-mode Nystrom identity'
        end if
    end subroutine
    subroutine emit_hessian(name, args, variables, constants, roots, outputs)
        ! Values, gradients <out>_g(k) and Hessians <out>_h(k) (upper
        ! triangle, column by column, k = j(j-1)/2 + i for i <= j) in the
        ! active args; the constants are passive inputs.
        character(*), intent(in) :: name
        type(str_t), intent(in) :: args(:), constants(:), outputs(:)
        type(expr_t), intent(in) :: variables(:), roots(:)
        type(kernel_spec_t) :: spec
        type(expr_t), allocatable :: all(:)
        type(str_t), allocatable :: names(:)
        type(expr_t) :: first
        character(:), allocatable :: code
        character(len=16) :: tag
        integer :: o, i, j, nv, m
        nv = size(variables)
        allocate (all(size(roots)*(1 + nv + nv*(nv + 1)/2)))
        allocate (names(size(all)))
        m = 0
        do o = 1, size(roots)
            m = m + 1
            all(m) = roots(o)
            names(m) = outputs(o)
            do j = 1, nv
                first = diff(roots(o), variables(j))
                m = m + 1
                all(m) = first
                write (tag, '(a,i0)') '_g', j
                names(m) = str(chars(outputs(o))//trim(tag))
            end do
            do j = 1, nv
                first = diff(roots(o), variables(j))
                do i = 1, j
                    m = m + 1
                    all(m) = diff(first, variables(i))
                    write (tag, '(a,i0)') '_h', j*(j - 1)/2 + i
                    names(m) = str(chars(outputs(o))//trim(tag))
                end do
            end do
        end do
        spec%name = str(name)
        spec%module_name = str('fortfem_generated_'//name)
        spec%generator = str('gen_toroidal_mode_nystrom_products')
        spec%generator_revision = str(fortsym_revision())
        spec%regenerate_command = str('cd tools/codegen && ./generate.sh')
        spec%mode = KERNEL_SUBROUTINE
        spec%pure_procedure = .true.
        spec%args = [args, constants]
        spec%outputs = names
        code = chars(emit_kernel(all, spec))
        write (unit, '(a)') code(:len(code) - 1)
    end subroutine
end program
