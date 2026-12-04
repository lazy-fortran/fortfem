program gen_toroidal_nystrom_products
    ! Pointwise leaves of the Nystrom Laplace layer potentials on toroidal
    ! surfaces: the free-space kernel and its normal derivative at the source,
    ! and the partition of unity of the singular patch.
    use fortsym_expr, only: expr_t, sym, operator(+), operator(-), &
                            operator(*), operator(/), operator(**), sqrt, exp, pi_expr
    use fortsym_diff, only: diff
    use fortsym_kernel, only: kernel_spec_t, emit_kernel, KERNEL_SUBROUTINE
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_engine, only: engine_result_t, VERDICT_TRUE
    use fortsym_string, only: chars, str, str_t
    use fortfem_codegen_provenance, only: generated_path, fortsym_revision
    implicit none
    type(native_engine_t) :: engine
    type(engine_result_t) :: identity
    type(expr_t) :: v(6), rr, g, dg, lap, rho, eta, pi
    type(str_t) :: names(6)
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
    open (newunit=unit, file=generated_path('fortfem_toroidal_nystrom_products.f90'), &
          status='replace', action='write')
    call emit('nystrom_laplace_kernels', names, [g, dg], [str('g'), str('dg')])
    call emit('nystrom_partition_of_unity', [str('rho')], [eta], [str('eta')])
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
end program
