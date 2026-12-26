program curved_acoustic_ntd
    use fortfem_boundary, only: &
        apply_curved_acoustic_displacement_ntd_2d, &
        circular_helmholtz_dtn_eigenvalue, &
        solve_elasticity_curved_acoustic_ntd_p1
    use fortfem_kinds, only: dp
    use fortplot, only: figure, legend, plot, savefig, set_yscale, title, &
        xlabel, ylabel
    use fortstd_status, only: status_t
    use fortstd_system, only: folder_create
    implicit none

    type(status_t) :: folder_status

    integer, parameter :: mesh_sizes(4) = [12, 24, 48, 96]
    character(*), parameter :: output_directory = &
        "output/example/curved_acoustic_ntd"
    real(dp) :: elastic_errors(size(mesh_sizes)), errors(size(mesh_sizes))
    real(dp) :: mesh_widths(size(mesh_sizes))
    real(dp), allocatable :: angle(:), elastic_angle(:), elastic_x(:)
    complex(dp), allocatable :: exact(:), pressure(:)
    integer :: mesh

    call folder_create(output_directory, folder_status, parents=.true.)
    if (.not. folder_status%ok()) error stop folder_status%message
    do mesh = 1, size(mesh_sizes)
        call solve_circle_mode( &
            mesh_sizes(mesh), angle, pressure, exact, errors(mesh))
        call solve_rigid_translation( &
            mesh_sizes(mesh), elastic_angle, elastic_x, elastic_errors(mesh))
        mesh_widths(mesh) = 2.0_dp*acos(-1.0_dp)/real(mesh_sizes(mesh), dp)
    end do

    call figure(figsize=[8.0_dp, 5.0_dp])
    call plot(angle, real(exact, dp), label="analytical Hankel mode", &
        linestyle="-")
    call plot(angle, real(pressure, dp), label="polygonal BEM NtD", &
        linestyle="--")
    call xlabel("boundary angle")
    call ylabel("Re(p)")
    call title("Curved acoustic displacement-to-pressure map")
    call legend()
    call savefig(output_directory//"/curved_acoustic_pressure.png")

    call figure(figsize=[8.0_dp, 5.0_dp])
    call plot(mesh_widths, errors, label="relative boundary L2 error")
    call set_yscale("log")
    call xlabel("angular panel width")
    call ylabel("relative error")
    call title("Curved acoustic NtD convergence")
    call legend()
    call savefig(output_directory//"/curved_acoustic_convergence.png")

    call figure(figsize=[8.0_dp, 5.0_dp])
    call plot(elastic_angle, elastic_x, label="coupled FEM-BEM", &
        linestyle="--")
    call plot(elastic_angle, 0.0_dp*elastic_angle + 1.0_dp, &
        label="exact rigid translation", linestyle="-")
    call xlabel("boundary angle")
    call ylabel("Re(u_x)")
    call title("Monolithic curved elastic-acoustic coupling")
    call legend()
    call savefig(output_directory//"/curved_elastic_displacement.png")

    call figure(figsize=[8.0_dp, 5.0_dp])
    call plot(mesh_widths, elastic_errors, &
        label="coupled displacement error")
    call set_yscale("log")
    call xlabel("angular panel width")
    call ylabel("RMS displacement error")
    call title("Curved elastic-acoustic convergence")
    call legend()
    call savefig(output_directory//"/curved_elastic_convergence.png")

contains

    subroutine solve_circle_mode( &
            panel_count, angles, numerical, analytical, relative_error)
        integer, intent(in) :: panel_count
        real(dp), allocatable, intent(out) :: angles(:)
        complex(dp), allocatable, intent(out) :: numerical(:), analytical(:)
        real(dp), intent(out) :: relative_error

        real(dp), parameter :: angular_frequency = 2.3_dp
        real(dp), parameter :: density = 1.7_dp
        real(dp), parameter :: radius = 0.8_dp
        real(dp), parameter :: wavenumber = 1.4_dp
        complex(dp), allocatable :: displacement(:)
        integer, allocatable :: panel_nodes(:, :)
        real(dp), allocatable :: panel_end(:, :), panel_start(:, :)
        complex(dp) :: dtn_eigenvalue, pressure_amplitude
        real(dp) :: midpoint_angle, pi
        integer :: panel, status

        allocate(angles(panel_count), numerical(panel_count))
        allocate(analytical(panel_count), displacement(panel_count))
        allocate(panel_nodes(2, panel_count))
        allocate(panel_start(2, panel_count), panel_end(2, panel_count))
        pi = acos(-1.0_dp)
        do panel = 1, panel_count
            angles(panel) = 2.0_dp*pi*real(panel - 1, dp)/ &
                real(panel_count, dp)
            panel_start(1, panel) = radius*cos(angles(panel))
            panel_start(2, panel) = radius*sin(angles(panel))
            panel_end(1, panel) = radius*cos( &
                2.0_dp*pi*real(panel, dp)/real(panel_count, dp))
            panel_end(2, panel) = radius*sin( &
                2.0_dp*pi*real(panel, dp)/real(panel_count, dp))
            panel_nodes(1, panel) = panel
            panel_nodes(2, panel) = modulo(panel, panel_count) + 1
            midpoint_angle = angles(panel) + pi/real(panel_count, dp)
            displacement(panel) = exp(cmplx(0.0_dp, midpoint_angle, dp))
        end do

        call circular_helmholtz_dtn_eigenvalue( &
            1, wavenumber, radius, dtn_eigenvalue, status)
        if (status /= 0) error stop "analytical circular DtN failed"
        pressure_amplitude = density*angular_frequency**2/dtn_eigenvalue
        analytical = pressure_amplitude*exp(cmplx(0.0_dp, angles, dp))
        call apply_curved_acoustic_displacement_ntd_2d( &
            panel_start, panel_end, panel_nodes, wavenumber, density, &
            angular_frequency, 16, displacement, numerical, status)
        if (status /= 0) error stop "curved acoustic NtD solve failed"
        relative_error = sqrt( &
            sum(abs(numerical - analytical)**2)/sum(abs(analytical)**2))
    end subroutine solve_circle_mode

    subroutine solve_rigid_translation( &
            panel_count, angles, displacement_x, relative_error)
        integer, intent(in) :: panel_count
        real(dp), allocatable, intent(out) :: angles(:), displacement_x(:)
        real(dp), intent(out) :: relative_error

        real(dp), parameter :: omega = 1.1_dp
        real(dp), parameter :: fluid_density = 1.7_dp
        real(dp), parameter :: poisson_ratio = 0.25_dp
        real(dp), parameter :: radius = 0.8_dp
        real(dp), parameter :: solid_density = 2.0_dp
        real(dp), parameter :: sound_speed = omega/1.4_dp
        ! FortFEM uses exp(-i omega t), so loss is Im(E) < 0.
        complex(dp), parameter :: young_modulus = (10.0_dp, -0.2_dp)
        complex(dp), allocatable :: dirichlet_values(:), incident_pressure(:)
        complex(dp), allocatable :: load(:), solution(:)
        integer, allocatable :: dirichlet_dofs(:), interface_nodes(:)
        integer, allocatable :: panel_nodes(:, :), triangles(:, :)
        real(dp), allocatable :: vertices(:, :)
        complex(dp) :: dtn_eigenvalue, pressure_amplitude
        real(dp) :: area, determinant, length, normal(2), pi
        integer :: component, first, node, panel, second, status

        allocate(vertices(2, panel_count + 1), triangles(3, panel_count))
        allocate(interface_nodes(panel_count), panel_nodes(2, panel_count))
        allocate(angles(panel_count), displacement_x(panel_count))
        vertices(:, 1) = 0.0_dp
        pi = acos(-1.0_dp)
        do panel = 1, panel_count
            angles(panel) = 2.0_dp*pi*real(panel - 1, dp)/ &
                real(panel_count, dp)
            vertices(1, panel + 1) = radius*cos(angles(panel))
            vertices(2, panel + 1) = radius*sin(angles(panel))
            interface_nodes(panel) = panel + 1
            panel_nodes(1, panel) = panel
            panel_nodes(2, panel) = modulo(panel, panel_count) + 1
            triangles(:, panel) = [ &
                1, panel + 1, modulo(panel, panel_count) + 2]
        end do

        allocate(load(2*(panel_count + 1)), solution(2*(panel_count + 1)))
        load = (0.0_dp, 0.0_dp)
        do panel = 1, panel_count
            determinant = (vertices(1, triangles(2, panel)) - &
                vertices(1, 1))*(vertices(2, triangles(3, panel)) - &
                vertices(2, 1)) - &
                (vertices(1, triangles(3, panel)) - vertices(1, 1))* &
                (vertices(2, triangles(2, panel)) - vertices(2, 1))
            area = 0.5_dp*abs(determinant)
            do node = 1, 3
                load(2*triangles(node, panel) - 1) = &
                    load(2*triangles(node, panel) - 1) - &
                    solid_density*omega**2*area/3.0_dp
            end do
        end do

        call circular_helmholtz_dtn_eigenvalue( &
            1, omega/sound_speed, radius, dtn_eigenvalue, status)
        if (status /= 0) error stop "analytical elastic DtN failed"
        pressure_amplitude = fluid_density*omega**2/dtn_eigenvalue
        do panel = 1, panel_count
            length = norm2( &
                vertices(:, interface_nodes(panel_nodes(2, panel))) - &
                vertices(:, interface_nodes(panel_nodes(1, panel))))
            normal = [ &
                vertices(2, interface_nodes(panel_nodes(2, panel))) - &
                vertices(2, interface_nodes(panel_nodes(1, panel))), &
                vertices(1, interface_nodes(panel_nodes(1, panel))) - &
                vertices(1, interface_nodes(panel_nodes(2, panel)))]/length
            do first = 1, 2
                do second = 1, 2
                    do component = 1, 2
                        node = 2*interface_nodes( &
                            panel_nodes(first, panel)) - 2 + component
                        load(node) = load(node) + normal(component)*length* &
                            merge(2.0_dp, 1.0_dp, first == second)/6.0_dp* &
                            pressure_amplitude*cos(angles( &
                            panel_nodes(second, panel)))
                    end do
                end do
            end do
        end do

        allocate(incident_pressure(panel_count))
        incident_pressure = (0.0_dp, 0.0_dp)
        allocate(dirichlet_dofs(0), dirichlet_values(0))
        call solve_elasticity_curved_acoustic_ntd_p1( &
            vertices, triangles, interface_nodes, panel_nodes, omega, &
            sound_speed, fluid_density, young_modulus, poisson_ratio, &
            solid_density, load, incident_pressure, dirichlet_dofs, &
            dirichlet_values, solution, status)
        if (status /= 0) error stop "curved elastic-acoustic solve failed"
        relative_error = 0.0_dp
        do node = 1, panel_count + 1
            relative_error = relative_error + &
                abs(solution(2*node - 1) - 1.0_dp)**2 + &
                abs(solution(2*node))**2
        end do
        relative_error = sqrt(relative_error/real(panel_count + 1, dp))
        do node = 1, panel_count
            displacement_x(node) = real( &
                solution(2*interface_nodes(node) - 1), dp)
        end do
    end subroutine solve_rigid_translation

end program curved_acoustic_ntd
