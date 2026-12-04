#!/usr/bin/env bash
set -euo pipefail

codegen_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repository_dir=$(cd "$codegen_dir/../.." && pwd)
generated_dir=${FORTFEM_CODEGEN_OUTPUT_DIR:-"$repository_dir/src/generated"}
export FORTFEM_CODEGEN_OUTPUT_DIR="$generated_dir"
# Consumer-side lab benchmark kernels stay out of the library source tree.
lab_generated_dir=${FORTFEM_LAB_CODEGEN_OUTPUT_DIR:-"$repository_dir/benchmark/lab/neq1/generated"}
mkdir -p "$lab_generated_dir"
export FORTFEM_LAB_CODEGEN_OUTPUT_DIR="$lab_generated_dir"
test_generated_dir=${FORTFEM_TEST_CODEGEN_OUTPUT_DIR:-"$repository_dir/test/generated"}
mkdir -p "$test_generated_dir"
export FORTFEM_TEST_CODEGEN_OUTPUT_DIR="$test_generated_dir"
fortsym_override=false
if [[ -n "${FORTSYM_DIR:-}" ]]; then
    fortsym_dir=$FORTSYM_DIR
    fortsym_override=true
else
    fortsym_dir="$codegen_dir/../../../fortsym"
fi
if [[ ! -d "$fortsym_dir" ]]; then
    echo "FortSym checkout does not exist: $fortsym_dir" >&2
    exit 1
fi
fortsym_dir=$(cd "$fortsym_dir" && pwd)
export FORTSYM_DIR="$fortsym_dir"

# FPM dependency paths are declared in the manifest, so an explicit FortSym
# worktree is built from a small, disposable mirror of this codegen project.
# The mirror keeps the checked-in relative dependency unchanged and points its
# expected sibling path at the selected clean, pinned worktree.
build_codegen_dir="$codegen_dir"
codegen_workspace=
cleanup() {
    if [[ -n "$codegen_workspace" ]]; then
        rm -rf "$codegen_workspace"
    fi
}
trap cleanup EXIT

if [[ "$fortsym_override" == true ]]; then
    workspace_parent="$repository_dir/build/codegen-workspaces"
    mkdir -p "$workspace_parent"
    codegen_workspace=$(mktemp -d "$workspace_parent/fortsym-override.XXXXXX")
    staged_lazy_fortran="$codegen_workspace/lazy-fortran"
    build_codegen_dir="$staged_lazy_fortran/fortfem/tools/codegen"
    mkdir -p "$build_codegen_dir"
    cp -R "$codegen_dir/app" "$codegen_dir/src" "$build_codegen_dir/"
    cp "$codegen_dir/fpm.toml" "$codegen_dir/fortsym.lock" \
        "$build_codegen_dir/"
    ln -s "$fortsym_dir" "$staged_lazy_fortran/fortsym"
fi

# The generator builds FortSym and many independent Fortran applications.
# Host-wide parallelism can exhaust memory on CI runners and make the
# provenance check fail with a compiler segfault.  Keep an explicit caller
# setting, but use a bounded default for reproducible generation.
export FO_JOBS="${FO_JOBS:-2}"

# Fo is the normal code-generation runner.  Some hosted runners have
# exhibited a front-end SIGSEGV while starting `fo build` for this dependency
# graph; FPM provides an equivalent deterministic fallback for CI without
# changing the generated kernels.
codegen_runner=${FORTFEM_CODEGEN_RUNNER:-fo}
if [[ "$codegen_runner" != "fo" && "$codegen_runner" != "fpm" ]]; then
    echo "unsupported FORTFEM_CODEGEN_RUNNER=$codegen_runner" >&2
    exit 2
fi

run_codegen() {
    local target=$1
    if [[ "$codegen_runner" == "fpm" ]]; then
        fpm run --target "$target" --profile release
    else
        fo exec --no-build "$target"
    fi
}

"$codegen_dir/check_fortsym_revision.sh"
cd "$build_codegen_dir"
if [[ "$codegen_runner" == "fpm" ]]; then
    fpm build --profile release
else
    fo build
fi
run_codegen gen_tensor_metric_products
run_codegen gen_anisotropic_pollution_products
run_codegen gen_element_precision_products
run_codegen gen_reference_basis_products
run_codegen gen_verified_rt0_products
run_codegen gen_verified_bernstein_products
run_codegen gen_triangle_level_geometry
run_codegen gen_polynomial_candidate_jets
run_codegen gen_triangle_feec_tables
run_codegen gen_interval_bernstein_jets
run_codegen gen_tetra_piola_products
run_codegen gen_affine_map_products
run_codegen gen_triangle_piola_products
run_codegen gen_tetra_whitney_products
run_codegen gen_equilibrated_flux_3d_products
run_codegen gen_tetra_nedelec_candidates
run_codegen gen_tetra_modal_vector_identities
run_codegen gen_tetra_rt_candidates
run_codegen gen_tetra_rt_coefficients
run_codegen gen_tetra_face_moment_transforms
run_codegen gen_tetra_nedelec_coefficients
run_codegen gen_toroidal_coordinates
run_codegen gen_torus_curved_panel_products
run_codegen gen_toroidal_poisson_products
run_codegen gen_meridian_hcurl_equilibration_products
run_codegen gen_sphere_curved_panel_products
run_codegen gen_interoperability_oracles
run_codegen gen_tetra_h1_oracle
run_codegen gen_magnetic_curvilinear_coefficients
run_codegen gen_nurbs_geometry_products
run_codegen gen_bspline_h1_geometry_products
run_codegen gen_cartesian_pml_products
run_codegen gen_p1_elasticity_products
run_codegen gen_scalar_helmholtz_products
run_codegen gen_elastic_acoustic_coupling_products
run_codegen gen_planar_acoustic_dtn_products
run_codegen gen_planar_helmholtz_dtn_products
run_codegen gen_surface_triangle_geometry_products
run_codegen gen_laplace_bem_kernel_products
run_codegen gen_gs_single_layer_shape_products
run_codegen gen_toroidal_sheet_current_products
run_codegen gen_toroidal_sheet_trapezoid_products
run_codegen gen_helmholtz_bem_kernel_products
run_codegen gen_laplace_singular_edge_products
run_codegen gen_helmholtz_bem_smooth_products
run_codegen gen_fci_parallel_products
run_codegen gen_fci_power_flux_products
run_codegen gen_fci_quartic_lagrange
run_codegen gen_fci_quintic_lagrange
run_codegen gen_fci_sextic_lagrange
run_codegen gen_surface_integral_products
run_codegen gen_surface_shape_objective_products
run_codegen gen_tensor_power_split_products
run_codegen gen_fci_quadrilateral_area_products
run_codegen gen_fci_curved_quadrilateral_area_products
run_codegen gen_fci_polygon_edge_area_products
run_codegen gen_fci_quadratic_bezier_edge_area_products
run_codegen gen_fci_cubic_bezier_edge_area_products
run_codegen gen_fci_quartic_bezier_edge_area_products
run_codegen gen_fci_quintic_bezier_edge_area_products
run_codegen gen_fci_sextic_bezier_edge_area_products
run_codegen gen_fci_septic_bezier_edge_area_products
run_codegen gen_fci_octic_bezier_edge_area_products
run_codegen gen_fci_nonic_bezier_edge_area_products
run_codegen gen_fci_decic_bezier_edge_area_products
run_codegen gen_fci_hendecic_bezier_edge_area_products
run_codegen gen_cgl_pressure_tensor_products
run_codegen gen_cgl_pressure_divergence_products
run_codegen gen_fci_support_volume_products
run_codegen gen_field_aligned_flux_products
run_codegen gen_field_aligned_hall_products
run_codegen gen_lab_grad_shafranov_source_products
run_codegen gen_block_graph_products
run_codegen gen_force_balance_products
run_codegen gen_regularized_surface_current_products
run_codegen gen_lagrange_product_jets
run_codegen gen_equilibrated_flux_products
run_codegen gen_equilibrated_nonconforming_products
run_codegen gen_hcurl_bound_products
run_codegen gen_meridian_fourier_equilibration_products
run_codegen gen_meridian_bspline_products

run_codegen gen_bem_synthetic_surface
run_codegen gen_bem_high_order_products
run_codegen gen_parametric_bem_products
run_codegen gen_tensor_fem_bem_products
run_codegen gen_harmonic_field_products
run_codegen gen_exterior_harmonic_products
run_codegen gen_toroidal_nystrom_products
run_codegen gen_toroidal_mode_nystrom_products
run_codegen gen_harmonic_disc_products
run_codegen gen_lab_problems

cd "$repository_dir"
fo fmt "$generated_dir/fortfem_mapped_oscillation_products.f90"
fo fmt "$generated_dir/fortfem_tetra_face_moment_transforms.f90"
fo fmt "$generated_dir/fortfem_tetra_modal_vector_identities.f90"
fo fmt "$generated_dir/fortfem_tetra_modal_component_curls_jvp.f90"
fo fmt "$generated_dir/fortfem_tetra_modal_radial_products.f90"
fo fmt "$generated_dir/fortfem_tetra_modal_radial_products_jvp.f90"
fo fmt "$generated_dir/fortfem_tetra_nedelec_coefficients.f90"
fo fmt "$generated_dir"/fortfem_tetra_rt_candidates_degree_*.f90
fo fmt "$generated_dir/fortfem_tetra_rt_coefficients.f90"
fo fmt "$generated_dir/fortfem_toroidal_coordinates.f90"
fo fmt "$generated_dir/fortfem_torus_curved_panel_products.f90"
fo fmt "$generated_dir/fortfem_toroidal_poisson_products.f90"
fo fmt "$generated_dir/fortfem_meridian_hcurl_equilibration_products.f90"
fo fmt "$generated_dir/fortfem_meridian_fourier_equilibration_products.f90"
fo fmt "$generated_dir/fortfem_meridian_bspline_products.f90"
fo fmt "$test_generated_dir/fortfem_meridian_bspline_manufactured.f90"
fo fmt "$generated_dir/fortfem_sphere_curved_panel_products.f90"
fo fmt "$generated_dir/fortfem_interoperability_oracles.f90"
fo fmt "$generated_dir/fortfem_tetra_h1_oracle.f90"
fo fmt "$generated_dir/fortfem_magnetic_curvilinear_coefficients_2d.f90"
fo fmt "$generated_dir/fortfem_nurbs_geometry_products.f90"
fo fmt "$generated_dir/fortfem_bspline_h1_geometry_products.f90"
fo fmt "$generated_dir/fortfem_cartesian_pml_products.f90"
fo fmt "$generated_dir/fortfem_p1_elasticity_products.f90"
fo fmt "$generated_dir/fortfem_scalar_helmholtz_products.f90"
fo fmt "$generated_dir/fortfem_elastic_acoustic_coupling_products.f90"
fo fmt "$generated_dir/fortfem_planar_acoustic_dtn_products.f90"
fo fmt "$generated_dir/fortfem_planar_helmholtz_dtn_products.f90"
fo fmt "$generated_dir/fortfem_surface_triangle_geometry_products.f90"
fo fmt "$generated_dir/fortfem_laplace_bem_kernel_products.f90"
fo fmt "$generated_dir/fortfem_helmholtz_bem_kernel_products.f90"
fo fmt "$generated_dir/fortfem_laplace_singular_edge_products.f90"
fo fmt "$generated_dir/fortfem_helmholtz_bem_smooth_products.f90"
fo fmt "$generated_dir/fortfem_fci_parallel_products.f90"
fo fmt "$test_generated_dir/fortfem_anisotropic_pollution_products.f90"
fo fmt "$generated_dir/fortfem_fci_power_flux_products.f90"
fo fmt "$generated_dir/fortfem_fci_quartic_lagrange.f90"
fo fmt "$generated_dir/fortfem_fci_quintic_lagrange.f90"
fo fmt "$generated_dir/fortfem_fci_sextic_lagrange.f90"
fo fmt "$generated_dir/fortfem_surface_integral_products.f90"
fo fmt "$generated_dir/fortfem_surface_shape_objective_products.f90"
fo fmt "$generated_dir/fortfem_tensor_power_split_products.f90"
fo fmt "$generated_dir/fortfem_fci_quadrilateral_area_products.f90"
fo fmt "$generated_dir/fortfem_fci_curved_quadrilateral_area_products.f90"
fo fmt "$generated_dir/fortfem_fci_polygon_edge_area_products.f90"
fo fmt "$generated_dir/fortfem_fci_quadratic_bezier_edge_area_products.f90"
fo fmt "$generated_dir/fortfem_fci_cubic_bezier_edge_area_products.f90"
fo fmt "$generated_dir/fortfem_fci_quartic_bezier_edge_area_products.f90"
fo fmt "$generated_dir/fortfem_fci_quintic_bezier_edge_area_products.f90"
fo fmt "$generated_dir/fortfem_fci_sextic_bezier_edge_area_products.f90"
fo fmt "$generated_dir/fortfem_fci_septic_bezier_edge_area_products.f90"
fo fmt "$generated_dir/fortfem_fci_octic_bezier_edge_area_products.f90"
fo fmt "$generated_dir/fortfem_fci_nonic_bezier_edge_area_products.f90"
fo fmt "$generated_dir/fortfem_fci_decic_bezier_edge_area_products.f90"
fo fmt "$generated_dir/fortfem_fci_hendecic_bezier_edge_area_products.f90"
fo fmt "$generated_dir/fortfem_cgl_pressure_tensor_products.f90"
fo fmt "$generated_dir/fortfem_cgl_pressure_divergence_products.f90"
fo fmt "$generated_dir/fortfem_fci_support_volume_products.f90"
fo fmt "$generated_dir/fortfem_field_aligned_flux_products.f90"
fo fmt "$generated_dir/fortfem_field_aligned_hall_products.f90"
fo fmt "$generated_dir/fortfem_block_graph_products.f90"
fo fmt "$generated_dir/fortfem_force_balance_products.f90"
fo fmt "$generated_dir/fortfem_regularized_surface_current_products.f90"
fo fmt "$generated_dir/fortfem_harmonic_disc_products.f90"

fo fmt "$generated_dir/fortfem_reference_basis_products.f90"
fo fmt "$generated_dir/fortfem_reference_scalar_intervals.f90"
fo fmt "$generated_dir/fortfem_triangle_level_geometry.f90"
fo fmt "$generated_dir/fortfem_lagrange_product_jets.f90"
fo fmt "$generated_dir/fortfem_equilibrated_flux_products.f90"

fo fmt "$generated_dir/fortfem_tetra_whitney_products.f90"
fo fmt "$generated_dir/fortfem_equilibrated_flux_3d_products.f90"

fo fmt "$generated_dir/fortfem_triangle_piola_products.f90"
fo fmt "$generated_dir/fortfem_triangle_covariant_primal.inc"
fo fmt "$generated_dir/fortfem_triangle_contravariant_primal.inc"
fo fmt "$generated_dir/fortfem_triangle_covariant_jvp.inc"
fo fmt "$generated_dir/fortfem_triangle_contravariant_jvp.inc"

fo fmt "$generated_dir/fortfem_affine_map_products.f90"
fo fmt "$generated_dir/fortfem_triangle_geometry.inc"
fo fmt "$generated_dir/fortfem_triangle_geometry_jvp.inc"
fo fmt "$generated_dir/fortfem_triangle_geometry_vjp.inc"
fo fmt "$generated_dir/fortfem_tetra_geometry.inc"
fo fmt "$generated_dir/fortfem_tetra_geometry_jvp.inc"
fo fmt "$generated_dir/fortfem_tetra_geometry_vjp.inc"

fo fmt "$generated_dir/fortfem_tetra_covariant.inc"
fo fmt "$generated_dir/fortfem_tetra_covariant_jvp.inc"
fo fmt "$generated_dir/fortfem_tetra_covariant_vjp.inc"
fo fmt "$generated_dir/fortfem_tetra_contravariant.inc"
fo fmt "$generated_dir/fortfem_tetra_contravariant_jvp.inc"
fo fmt "$generated_dir/fortfem_tetra_contravariant_vjp.inc"

fo fmt "$generated_dir/fortfem_polynomial_candidate_jets.f90"
fo fmt "$generated_dir/fortfem_power_multiply.inc"

fo fmt "$generated_dir/fortfem_monomial_jet3_order2.inc"
fo fmt "$generated_dir/fortfem_monomial_jet3_order1.inc"
fo fmt "$generated_dir/fortfem_monomial_jet2_order2.inc"
fo fmt "$generated_dir/fortfem_monomial_jet2_order1.inc"
fo fmt "$generated_dir/fortfem_cached_power_jet.inc"
fo fmt "$generated_dir/fortfem_triangle_candidate3_order2.inc"
fo fmt "$generated_dir/fortfem_triangle_candidate3_order1.inc"
fo fmt "$generated_dir/fortfem_triangle_candidate2_order2.inc"
fo fmt "$generated_dir/fortfem_triangle_candidate2_order1.inc"
fo fmt "$generated_dir/fortfem_triangle_candidate1_order2.inc"
fo fmt "$generated_dir/fortfem_triangle_candidate1_order1.inc"

for component in 1 2 3; do
    for order in 1 2; do
        fo fmt "$generated_dir/fortfem_tetra_component${component}_order${order}.inc"
    done
done

