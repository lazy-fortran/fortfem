program gen_toroidal_nystrom_products
    ! Pointwise leaves of the Nystrom Laplace layer potentials on toroidal
    ! surfaces: the free-space kernel and its normal derivative at the source,
    ! the partition of unity of the singular patch, the layer entries per
    ! unit parameter area in terms of r = x - y and the area normal A =
    ! dX/dtheta x dX/dzeta with their exact tangents (shape derivative), and
    ! the surface gradient from the tangents and the parameter derivatives.
    use fortsym_expr, only: expr_t, sym, operator(+), operator(-), &
                            operator(*), operator(/), operator(**), sqrt, exp, pi_expr
    use fortsym_diff, only: diff
    use fortsym_kernel, only: kernel_spec_t, emit_kernel, KERNEL_SUBROUTINE
    use fortsym_products, only: jvp
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_engine, only: engine_result_t, VERDICT_TRUE
    use fortsym_string, only: chars, str, str_t
    use fortfem_codegen_provenance, only: generated_path, fortsym_revision
    implicit none
    type(native_engine_t) :: engine
    type(engine_result_t) :: identity
    type(expr_t) :: v(6), rr, g, dg, lap, rho, eta, pi, aa, se, de, av(6)
    type(expr_t) :: w(8), gtt, gtz, gzz, det, at, az, grad(3)
    type(str_t) :: names(6), anames(6), gnames(8)
    integer :: i, unit
    engine = make_native_engine()
    pi = pi_expr()
    ! r = x - y (target minus source), n the unit normal at the source y.
    names = [str('rx'), str('ry'), str('rz'), str('nx'), str('ny'), str('nz')]
    do i = 1, 6
        v(i) = sym(chars(names(i)))
    end do
    rr = v(1)**2 + v(2)**2 + v(3)**2
    g = 1/(4*pi*sqrt(rr))
    ! dG/dn_y = -grad_x G . n = (r . n)/(4 pi |r|^3)
    dg = (v(1)*v(4) + v(2)*v(5) + v(3)*v(6))/(4*pi*rr*sqrt(rr))
    lap = diff(diff(g, v(1)), v(1)) + diff(diff(g, v(2)), v(2)) + &
          diff(diff(g, v(3)), v(3))
    call prove(rr*rr*rr*lap, 'Laplace kernel harmonic')
    call prove((dg + diff(g, v(1))*v(4) + diff(g, v(2))*v(5) + &
                diff(g, v(3))*v(6))*rr*sqrt(rr), 'double-layer kernel')
    rho = sym('rho')
    ! eta(rho) = exp(-36 rho^8): 1 to order rho^8 at the target, below
    ! machine epsilon at the patch edge rho = 1.
    eta = exp(-36*rho**8)
    ! entries per unit parameter area: s = |A| G(r), d = (r . A)/(4 pi |r|^3)
    anames = [str('rx'), str('ry'), str('rz'), str('ax'), str('ay'), str('az')]
    do i = 1, 6
        av(i) = sym(chars(anames(i)))
    end do
    aa = sqrt(av(4)**2 + av(5)**2 + av(6)**2)
    se = aa/(4*pi*sqrt(rr))
    de = (av(1)*av(4) + av(2)*av(5) + av(3)*av(6))/(4*pi*rr*sqrt(rr))
    call prove(se - aa*g, 'single-layer entry')
    ! surface gradient: grad_s u = a_t X_t + a_z X_z with the inverse metric
    gnames = [str('tx'), str('ty'), str('tz'), str('zx'), str('zy'), str('zz'), &
              str('ut'), str('uz')]
    do i = 1, 8
        w(i) = sym(chars(gnames(i)))
    end do
    gtt = w(1)**2 + w(2)**2 + w(3)**2
    gtz = w(1)*w(4) + w(2)*w(5) + w(3)*w(6)
    gzz = w(4)**2 + w(5)**2 + w(6)**2
    det = gtt*gzz - gtz*gtz
    at = (gzz*w(7) - gtz*w(8))/det
    az = (gtt*w(8) - gtz*w(7))/det
    do i = 1, 3
        grad(i) = at*w(i) + az*w(i + 3)
    end do
    ! the gradient reproduces the parameter derivatives along both tangents,
    ! stated on the numerators of a_t and a_z (polynomial identities)
    call prove((gzz*w(7) - gtz*w(8))*gtt + (gtt*w(8) - gtz*w(7))*gtz - det*w(7), &
               'surface gradient along X_theta')
    call prove((gzz*w(7) - gtz*w(8))*gtz + (gtt*w(8) - gtz*w(7))*gzz - det*w(8), &
               'surface gradient along X_zeta')
    open (newunit=unit, file=generated_path('fortfem_toroidal_nystrom_products.f90'), &
          status='replace', action='write')
    call emit('nystrom_laplace_kernels', names, [g, dg], [str('g'), str('dg')])
    call emit('nystrom_partition_of_unity', [str('rho')], [eta], [str('eta')])
    call emit('nystrom_layer_entries', anames, [se, de], [str('s'), str('d')])
    call emit_jvp('nystrom_layer_entries', anames, av, [se, de], [str('s'), str('d')])
    call emit_gradient('nystrom_layer_entries', anames, av, [se, de], [str('s'), str('d')])
    call emit('nystrom_surface_gradient_point', gnames, grad, &
              [str('gx'), str('gy'), str('gz')])
    call emit_jvp('nystrom_surface_gradient_point', gnames, w, grad, &
                  [str('gx'), str('gy'), str('gz')])
    close (unit)
    write (*, '(a)') 'Toroidal Nystrom symbolic identities PASS'
contains
    subroutine prove(e, label)
        type(expr_t), intent(in) :: e
        character(*), intent(in) :: label
        identity = engine%zero_test(e)
        if (identity%verdict /= VERDICT_TRUE) then
            write (*, '(a)') label
            error stop 'toroidal Nystrom identity'
        end if
    end subroutine
    subroutine emit(name, args, roots, outputs)
        character(*), intent(in) :: name
        type(str_t), intent(in) :: args(:), outputs(:)
        type(expr_t), intent(in) :: roots(:)
        type(kernel_spec_t) :: spec
        character(:), allocatable :: code
        spec%name = str(name)
        spec%module_name = str('fortfem_generated_'//name)
        spec%generator = str('gen_toroidal_nystrom_products')
        spec%generator_revision = str(fortsym_revision())
        spec%regenerate_command = str('cd tools/codegen && ./generate.sh')
        spec%mode = KERNEL_SUBROUTINE
        spec%pure_procedure = .true.
        spec%args = args
        spec%outputs = outputs
        code = chars(emit_kernel(roots, spec))
        write (unit, '(a)') code(:len(code) - 1)
    end subroutine
    subroutine emit_jvp(name, args, variables, roots, outputs)
        ! Tangent of the leaf: inputs args and their directions args_dot,
        ! outputs outputs_dot.
        character(*), intent(in) :: name
        type(str_t), intent(in) :: args(:), outputs(:)
        type(expr_t), intent(in) :: variables(:), roots(:)
        type(kernel_spec_t) :: spec
        type(expr_t) :: directions(size(variables)), derivatives(size(roots))
        type(str_t) :: dot_args(size(args)), dot_outputs(size(outputs))
        character(:), allocatable :: code
        integer :: k
        do k = 1, size(args)
            dot_args(k) = str(chars(args(k))//'_dot')
            directions(k) = sym(chars(dot_args(k)))
        end do
        do k = 1, size(outputs)
            dot_outputs(k) = str(chars(outputs(k))//'_dot')
        end do
        derivatives = jvp(roots, variables, directions)
        spec%name = str(name//'_jvp')
        spec%module_name = str('fortfem_generated_'//name//'_jvp')
        spec%generator = str('gen_toroidal_nystrom_products')
        spec%generator_revision = str(fortsym_revision())
        spec%regenerate_command = str('cd tools/codegen && ./generate.sh')
        spec%mode = KERNEL_SUBROUTINE
        spec%pure_procedure = .true.
        spec%args = [args, dot_args]
        spec%outputs = dot_outputs
        code = chars(emit_kernel(derivatives, spec))
        write (unit, '(a)') code(:len(code) - 1)
    end subroutine
    subroutine emit_gradient(name, args, variables, roots, outputs)
        ! Gradient of the leaf: outputs <output>_<arg> = d output / d arg, so
        ! that tangents along many directions become one matrix product; its
        ! contraction with symbolic directions is proved equal to the tangent.
        character(*), intent(in) :: name
        type(str_t), intent(in) :: args(:), outputs(:)
        type(expr_t), intent(in) :: variables(:), roots(:)
        type(kernel_spec_t) :: spec
        type(expr_t) :: directions(size(variables)), tangent(size(roots))
        type(expr_t) :: derivatives(size(roots)*size(variables)), contraction
        type(str_t) :: names(size(roots)*size(variables))
        character(:), allocatable :: code
        integer :: k, l
        do k = 1, size(args)
            directions(k) = sym(chars(args(k))//'_dot')
        end do
        tangent = jvp(roots, variables, directions)
        do l = 1, size(roots)
            contraction = tangent(l)
            do k = 1, size(variables)
                derivatives(k + (l - 1)*size(variables)) = diff(roots(l), variables(k))
                names(k + (l - 1)*size(variables)) = &
                    str(chars(outputs(l))//'_'//chars(args(k)))
                contraction = contraction - &
                              derivatives(k + (l - 1)*size(variables))*directions(k)
            end do
            call prove(contraction, name//' gradient against its tangent')
        end do
        spec%name = str(name//'_gradient')
        spec%module_name = str('fortfem_generated_'//name//'_gradient')
        spec%generator = str('gen_toroidal_nystrom_products')
        spec%generator_revision = str(fortsym_revision())
        spec%regenerate_command = str('cd tools/codegen && ./generate.sh')
        spec%mode = KERNEL_SUBROUTINE
        spec%pure_procedure = .true.
        spec%args = args
        spec%outputs = names
        code = chars(emit_kernel(derivatives, spec))
        write (unit, '(a)') code(:len(code) - 1)
    end subroutine
end program
