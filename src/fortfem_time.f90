module fortfem_time
    !! Structure-preserving time steps.
    !!
    !! Covers implicit-midpoint steps of mixed wave systems, the symplectic-map
    !! defect and dissipative Cayley steps. Re-exports the implementing modules
    !! and does not depend on `fortfem_api`.
    use fortfem_mixed_wave_time, only: &
        advance_mixed_wave_midpoint, &
        assemble_mixed_wave_midpoint_map, &
        advance_mixed_wave_midpoint_jvp, &
        advance_mixed_wave_midpoint_vjp, &
        advance_mixed_wave_symplectic_euler, &
        advance_mixed_wave_symplectic_euler_jvp, &
        advance_mixed_wave_symplectic_euler_vjp, &
        advance_mixed_wave_strang, &
        advance_mixed_wave_strang_jvp, &
        advance_mixed_wave_strang_vjp
    use fortfem_symplectic_map_defect, only: &
        assemble_symplectic_map_defect, &
        assemble_symplectic_map_defect_jvp, &
        assemble_symplectic_map_defect_vjp
    use fortfem_dissipative_cayley, only: &
        advance_dissipative_cayley, &
        advance_dissipative_cayley_jvp, &
        advance_dissipative_cayley_vjp
    use fortfem_assembly_bspline_2d, only: &
        advance_bspline_jorek_poloidal_flux_midpoint_steps
    use fortfem_mixed_wave_wall_time, only: &
        advance_mixed_wave_wall_midpoint, &
        advance_mixed_wave_wall_midpoint_jvp, &
        advance_mixed_wave_wall_midpoint_vjp, &
        evaluate_mixed_wave_wall_energy_balance
    use fortfem_mixed_wave_energy_ledger, only: &
        evaluate_mixed_wave_energy_helicity_port_ledger, &
        evaluate_mixed_wave_energy_helicity_port_ledger_jvp, &
        evaluate_mixed_wave_energy_helicity_port_ledger_vjp
    use fortfem_continuation_event, only: &
        CONTINUATION_EVENT_NEAR_ZERO, CONTINUATION_EVENT_SIGN_CROSSING, &
        classify_continuation_event
    implicit none
    private

    public :: advance_dissipative_cayley
    public :: advance_dissipative_cayley_jvp
    public :: advance_dissipative_cayley_vjp
    public :: advance_mixed_wave_midpoint
    public :: assemble_mixed_wave_midpoint_map
    public :: advance_mixed_wave_midpoint_jvp
    public :: advance_mixed_wave_midpoint_vjp
    public :: advance_mixed_wave_strang
    public :: advance_mixed_wave_strang_jvp
    public :: advance_mixed_wave_strang_vjp
    public :: advance_mixed_wave_symplectic_euler
    public :: advance_mixed_wave_symplectic_euler_jvp
    public :: advance_mixed_wave_symplectic_euler_vjp
    public :: advance_bspline_jorek_poloidal_flux_midpoint_steps
    public :: advance_mixed_wave_wall_midpoint
    public :: advance_mixed_wave_wall_midpoint_jvp
    public :: advance_mixed_wave_wall_midpoint_vjp
    public :: assemble_symplectic_map_defect
    public :: assemble_symplectic_map_defect_jvp
    public :: assemble_symplectic_map_defect_vjp
    public :: evaluate_mixed_wave_wall_energy_balance
    public :: evaluate_mixed_wave_energy_helicity_port_ledger
    public :: evaluate_mixed_wave_energy_helicity_port_ledger_jvp
    public :: evaluate_mixed_wave_energy_helicity_port_ledger_vjp
    public :: CONTINUATION_EVENT_NEAR_ZERO
    public :: CONTINUATION_EVENT_SIGN_CROSSING
    public :: classify_continuation_event

end module fortfem_time
