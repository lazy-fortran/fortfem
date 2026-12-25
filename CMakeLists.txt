cmake_minimum_required(VERSION 3.22)

project(fortfem VERSION 0.1.0 LANGUAGES C Fortran)

# Generated kernels are INCLUDEd by bare name: flang -E continues INCLUDE lines
# longer than 72 columns and cannot compile its own output (llvm/llvm-project#252014).
include_directories(src/generated)

# gfortran < 13 mis-optimizes an allocatable left-hand side of `x = matmul(...)`
# at -O1 and above: the inlined matmul does not reallocate x and writes past
# the heap block (minimal reproducer: gfortran 12.2 -O2, valgrind). Calling the
# library matmul avoids it; newer compilers are not affected.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU"
   AND CMAKE_Fortran_COMPILER_VERSION VERSION_LESS 13)
    add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-finline-matmul-limit=0>)
endif()

include(FetchContent)
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

option(FORTFEM_FETCH_DEPENDENCIES
    "Fetch pinned dependencies when targets are not already available" ON)
option(FORTFEM_BUILD_TESTING "Build focused C API and sparse adapter tests"
    ${PROJECT_IS_TOP_LEVEL})
option(FORTFEM_NATIVE_SPARSE_ONLY
    "Build with project-owned sparse solvers and no external sparse libraries" ON)
option(FORTFEM_ENABLE_ENZYME
    "Enable optional Flang/Enzyme element-kernel tournaments" OFF)
option(FORTFEM_ENZYME_REQUIRED
    "Fail configuration when the optional Enzyme toolchain is unavailable" OFF)
option(FORTFEM_TRIANGLE_COMPAT_ONLY
    "Build only the dependency-free triangle_compat mesher library" OFF)
option(FORTFEM_WITH_PLOT
    "Build the FortPlot-based plotting library fortfem::plot" ON)

# Consumers get fortfem's tests only on request: -DFORTFEM_BUILD_TESTING=ON plus
# include(CTest) in the consumer.
if(PROJECT_IS_TOP_LEVEL)
    include(CTest)
endif()
if(FORTFEM_BUILD_TESTING AND NOT BUILD_TESTING)
    message(STATUS "FORTFEM_BUILD_TESTING is ON, but BUILD_TESTING is OFF; "
        "fortfem tests will not be built.")
    set(FORTFEM_BUILD_TESTING OFF)
endif()
if(FORTFEM_BUILD_TESTING)
    enable_testing()
endif()

set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_Fortran_STANDARD 2018)
set(CMAKE_Fortran_STANDARD_REQUIRED ON)

file(GLOB FORTFEM_TRIANGLE_COMPAT_SOURCES CONFIGURE_DEPENDS
    src/triangle_compat/*.f90)
add_library(fortfem_triangle_compat ${FORTFEM_TRIANGLE_COMPAT_SOURCES})
add_library(fortfem::triangle_compat ALIAS fortfem_triangle_compat)
set_target_properties(fortfem_triangle_compat PROPERTIES
    EXPORT_NAME triangle_compat
    Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/triangle_compat_modules")
target_include_directories(fortfem_triangle_compat PUBLIC
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/triangle_compat_modules>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/fortfem>)
# The predicates take their product error terms from fma; contracting the
# remaining a*b + c would still move the fast-path values that the Triangle
# oracle reproduces bit for bit.
if(CMAKE_Fortran_COMPILER_ID MATCHES "^(GNU|LLVMFlang|Flang)$")
    target_compile_options(fortfem_triangle_compat PRIVATE -ffp-contract=off)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "^Intel")
    target_compile_options(fortfem_triangle_compat PRIVATE -fp-model=precise)
endif()

if(FORTFEM_TRIANGLE_COMPAT_ONLY)
    return()
endif()

option(FORTFEM_ELEMENT_KERNELS_ONLY
    "Build the dependency-free batched element and CSR interface only" OFF)
option(FORTFEM_ENABLE_CUDA "Build batched CUDA element kernels" OFF)
set(FORTFEM_CUDA_ARCHITECTURES "" CACHE STRING "Explicit CUDA architecture list")
find_package(OpenMP REQUIRED COMPONENTS Fortran)
add_library(fortfem_element_kernels STATIC
    src/utils/kinds.f90
    src/generated/fortfem_element_precision_products.f90
    src/assembly/element_batch.f90
    src/assembly/element_to_csr.f90)
add_library(fortfem::element_kernels ALIAS fortfem_element_kernels)
set_target_properties(fortfem_element_kernels PROPERTIES
    Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/element_modules")
target_include_directories(fortfem_element_kernels PUBLIC
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/element_modules>
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>)
target_link_libraries(fortfem_element_kernels PUBLIC OpenMP::OpenMP_Fortran)
if(FORTFEM_BUILD_TESTING)
    add_library(fortfem_test_check STATIC test/check.f90)
    set_target_properties(fortfem_test_check PROPERTIES
        Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/test_modules")
    target_include_directories(fortfem_test_check PUBLIC
        "${PROJECT_BINARY_DIR}/test_modules")
    add_executable(test_element_precision_batch
        test/test_element_precision_batch.f90)
    target_link_libraries(test_element_precision_batch PRIVATE
        fortfem_element_kernels fortfem_test_check)
    add_test(NAME fortfem_element_precision_batch
        COMMAND test_element_precision_batch)
    set_tests_properties(fortfem_element_precision_batch PROPERTIES
        LABELS "element;fast" ENVIRONMENT "OMP_NUM_THREADS=4")
endif()
# The laboratory line contract is also available in the dependency-free build.
add_library(fortfem_tensor_lines STATIC
    src/generated/fortfem_lagrange_product_jets.f90
    src/discretisation/tensor_line_tables.f90
    src/discretisation/gll_line.f90
    src/discretisation/tensor_mesh.f90
    src/discretisation/tensor_contractions.f90)
set_target_properties(fortfem_tensor_lines PROPERTIES
    Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/tensor_modules")
target_include_directories(fortfem_tensor_lines PUBLIC
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/tensor_modules>)
target_link_libraries(fortfem_tensor_lines PUBLIC OpenMP::OpenMP_Fortran)
if(FORTFEM_BUILD_TESTING)
    add_executable(test_lab_gll_line test/test_lab_gll_line.f90)
    target_link_libraries(test_lab_gll_line PRIVATE
        fortfem_tensor_lines fortfem_test_check)
    add_test(NAME test_lab_gll_line COMMAND test_lab_gll_line)
    add_executable(test_lab_tensor_mesh test/test_lab_tensor_mesh.f90)
    target_link_libraries(test_lab_tensor_mesh PRIVATE fortfem_tensor_lines)
    add_test(NAME test_lab_tensor_mesh COMMAND test_lab_tensor_mesh)
    set_tests_properties(test_lab_gll_line PROPERTIES
        LABELS "lab;fast" ENVIRONMENT "OMP_NUM_THREADS=4")
endif()
add_library(fortfem_tensor_operator STATIC
    src/generated/fortfem_tensor_metric_products.f90
    src/discretisation/line_mesh.f90
    src/discretisation/tensor_operator.f90
    src/discretisation/tensor_mesh_tools.f90
    src/discretisation/tensor_mesh_gmsh.f90
    src/discretisation/island_quad_mesh.f90
    src/discretisation/tensor_seam.f90)
set_target_properties(fortfem_tensor_operator PROPERTIES
    Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/tensor_modules")
target_include_directories(fortfem_tensor_operator PUBLIC
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/tensor_modules>)
target_link_libraries(fortfem_tensor_operator PUBLIC
    fortfem_tensor_lines fortfem_element_kernels)
if(FORTFEM_BUILD_TESTING)
    add_executable(test_lab_tensor_apply test/test_lab_tensor_apply.f90)
    target_link_libraries(test_lab_tensor_apply PRIVATE fortfem_tensor_operator)
    add_test(NAME test_lab_tensor_apply COMMAND test_lab_tensor_apply)
    set_tests_properties(test_lab_tensor_apply PROPERTIES
        LABELS "lab;fast" ENVIRONMENT "OMP_NUM_THREADS=4")
    add_executable(test_lab_unstructured_mesh test/test_lab_unstructured_mesh.f90)
    target_link_libraries(test_lab_unstructured_mesh PRIVATE fortfem_tensor_operator)
    add_test(NAME test_lab_unstructured_mesh COMMAND test_lab_unstructured_mesh
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})
    set_tests_properties(test_lab_unstructured_mesh PROPERTIES
        LABELS "lab;fast" ENVIRONMENT "OMP_NUM_THREADS=4")
endif()
option(FORTFEM_BUILD_BENCHMARKS "Build element scaling benchmark" OFF)
if(FORTFEM_BUILD_BENCHMARKS)
    add_executable(fortfem_element_precision_scaling
        benchmark/fortfem_element_precision_scaling.f90)
    target_link_libraries(fortfem_element_precision_scaling PRIVATE
        fortfem_element_kernels)
endif()
if(FORTFEM_ENABLE_CUDA)
    if(NOT FORTFEM_CUDA_ARCHITECTURES)
        message(FATAL_ERROR "FORTFEM_CUDA_ARCHITECTURES must be explicit")
    endif()
    set(CMAKE_CUDA_ARCHITECTURES ${FORTFEM_CUDA_ARCHITECTURES})
    enable_language(CUDA)
    add_library(fortfem_element_cuda STATIC src/cuda/element_batch.cu)
    target_include_directories(fortfem_element_cuda PUBLIC include
        PRIVATE src/generated)
    set_target_properties(fortfem_element_cuda PROPERTIES
        CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
    if(FORTFEM_BUILD_TESTING)
        add_executable(test_element_precision_cuda
            test/test_element_precision_cuda.cu)
        target_link_libraries(test_element_precision_cuda PRIVATE
            fortfem_element_cuda)
        add_test(NAME fortfem_element_precision_cuda
            COMMAND test_element_precision_cuda)
        set_tests_properties(fortfem_element_precision_cuda PROPERTIES
            LABELS "element;cuda" SKIP_RETURN_CODE 77)
    endif()
endif()
if(FORTFEM_ELEMENT_KERNELS_ONLY)
    return()
endif()

# The public Fortran API needs the same FortNum and FortSparse providers as
# fpm. Declare them before FortSparse, whose standalone build otherwise
# supplies its own pin.
if(NOT TARGET fortnum)
    if(NOT FORTFEM_FETCH_DEPENDENCIES)
        message(FATAL_ERROR
            "fortnum target is required when dependency fetching is disabled")
    endif()
    # A default only: a FORTNUM_BUILD_TESTING set by the user is kept.
    if(NOT DEFINED FORTNUM_BUILD_TESTING)
        set(FORTNUM_BUILD_TESTING OFF)
    endif()
    FetchContent_Declare(fortnum
        GIT_REPOSITORY https://github.com/lazy-fortran/fortnum.git
        GIT_TAG 489a7a40d4e7e6b2d6b1b74356b6bf03b2799719
        GIT_SHALLOW FALSE)
    FetchContent_MakeAvailable(fortnum)
endif()

# BLAS and LAPACK are fortnum's under their standard names (fortnum_lapack77);
# a consumer that defines LAPACK::LAPACK first keeps its own.
if(NOT TARGET LAPACK::LAPACK)
    add_library(LAPACK::LAPACK INTERFACE IMPORTED GLOBAL)
    set_target_properties(LAPACK::LAPACK PROPERTIES
        INTERFACE_LINK_LIBRARIES fortnum_lapack77)
endif()
if(NOT TARGET BLAS::BLAS)
    add_library(BLAS::BLAS INTERFACE IMPORTED GLOBAL)
    set_target_properties(BLAS::BLAS PROPERTIES
        INTERFACE_LINK_LIBRARIES fortnum_lapack77)
endif()

if(NOT TARGET fortsparse)
    if(NOT FORTFEM_FETCH_DEPENDENCIES)
        message(FATAL_ERROR
            "fortsparse target is required when dependency fetching is disabled")
    endif()
    # Normal variables, which fortsparse's option() takes up without a cache
    # entry. The native-only switches are enforced; the rest are defaults.
    if(FORTFEM_NATIVE_SPARSE_ONLY)
        set(FORTSPARSE_ENABLE_SUPERLU OFF)
        set(FORTSPARSE_ENABLE_UMFPACK_IPC OFF)
        set(FORTSPARSE_ENABLE_MUMPS OFF)
        set(FORTSPARSE_ENABLE_NATIVE_CUDA OFF)
    endif()
    if(NOT DEFINED FORTSPARSE_BUILD_TESTING)
        set(FORTSPARSE_BUILD_TESTING OFF)
    endif()
    if(NOT DEFINED FORTSPARSE_INSTALL_HELPER)
        set(FORTSPARSE_INSTALL_HELPER OFF)
    endif()
    if(NOT DEFINED FORTSPARSE_USE_SYSTEM_DEPS)
        set(FORTSPARSE_USE_SYSTEM_DEPS ON)
    endif()
    FetchContent_Declare(fortsparse
        GIT_REPOSITORY https://github.com/lazy-fortran/fortsparse.git
        GIT_TAG c7827d9205307d8875d7e0c473899ae59d185a42
        GIT_SHALLOW FALSE)
    FetchContent_MakeAvailable(fortsparse)
endif()

# Only fortfem::plot needs FortPlot.
if(FORTFEM_WITH_PLOT AND NOT TARGET fortplot)
    if(NOT FORTFEM_FETCH_DEPENDENCIES)
        message(FATAL_ERROR
            "fortplot target is required when dependency fetching is disabled")
    endif()
    FetchContent_Declare(fortplot
        GIT_REPOSITORY https://github.com/lazy-fortran/fortplot.git
        GIT_TAG 676ef2ab31ac24376250150c3496bfe7a8fe1416
        GIT_SHALLOW FALSE)
    FetchContent_MakeAvailable(fortplot)
endif()

# The full public Fortran library: every module fpm builds from src/ except
# the FortPlot-based plotting modules, which form fortfem::plot, so a consumer
# that does `find_package(fortfem)` (or FetchContent) and links fortfem::api or
# fortfem::boundary sees the same modules as an fpm build. CMake resolves the
# intra-target Fortran MODULE dependencies.
file(GLOB_RECURSE FORTFEM_API_SOURCES CONFIGURE_DEPENDS src/*.f90)
list(FILTER FORTFEM_API_SOURCES EXCLUDE REGEX "/src/triangle_compat/")
list(FILTER FORTFEM_API_SOURCES EXCLUDE REGEX
    "/src/(fortfem_api_plot|fortfem_api_plot_mesh|fortfem_plot)\\.f90$")
set(FORTFEM_PLOT_SOURCES
    src/fortfem_api_plot_mesh.f90
    src/fortfem_api_plot.f90
    src/fortfem_plot.f90)
add_library(fortfem_api STATIC ${FORTFEM_API_SOURCES})
add_library(fortfem::api ALIAS fortfem_api)
add_library(fortfem::boundary ALIAS fortfem_api)
set_target_properties(fortfem_api PROPERTIES
    EXPORT_NAME api
    Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/api_modules")
target_include_directories(fortfem_api PUBLIC
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/api_modules>
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/fortfem>)
target_link_libraries(fortfem_api PUBLIC
    OpenMP::OpenMP_Fortran fortnum fortsparse LAPACK::LAPACK
    fortfem_triangle_compat)

if(FORTFEM_WITH_PLOT)
    add_library(fortfem_plot STATIC ${FORTFEM_PLOT_SOURCES})
    add_library(fortfem::plot ALIAS fortfem_plot)
    set_target_properties(fortfem_plot PROPERTIES
        EXPORT_NAME plot
        Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/plot_modules")
    target_include_directories(fortfem_plot PUBLIC
        $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/plot_modules>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/fortfem>)
    target_link_libraries(fortfem_plot PUBLIC fortfem_api fortplot)
endif()

set(FORTFEM_CAPI_SOURCES
    src/generated/fortfem_reference_basis_products.f90
    src/assembly/assembly_mixed_2d.f90
    src/assembly/assembly_nedelec_2d.f90
    src/basis/basis_edge_2d.f90
    src/basis/basis_rt_2d.f90
    src/bindings/fortfem_capi_mesh.f90
    src/bindings/fortfem_capi_solver.f90
    src/boundary/boundary_types.f90
    src/interpolation/nedelec_field_2d.f90
    src/interpolation/rt_field_2d.f90
    src/mesh/mesh_2d.f90
    src/mesh/mesh_extension_2d.f90
    src/mesh/triangle_io.f90
    src/quadrature/gauss_quadrature_2d.f90
    src/solvers/fortfem_sparse_direct.f90
    src/topology/tree_cotree_gauge.f90
    src/triangulation/bowyer_watson.f90
    src/triangulation/constrained_delaunay.f90
    src/triangulation/delaunay_types.f90
    src/triangulation/geometric_predicates.f90
    src/triangulation/mesh_refinement.f90
    src/triangulation/point_location.f90
    src/triangulation/robust_predicates.f90
    src/triangulation/triangulation_fortran.f90
    src/triangulation/triangulator.f90
    src/utils/kinds.f90)

add_library(fortfem_capi SHARED ${FORTFEM_CAPI_SOURCES})
add_library(fortfem::capi ALIAS fortfem_capi)

set_target_properties(fortfem_capi PROPERTIES
    EXPORT_NAME capi
    OUTPUT_NAME fortfem
    Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/modules")
target_include_directories(fortfem_capi
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    PRIVATE "${PROJECT_BINARY_DIR}/modules")
target_link_libraries(fortfem_capi PRIVATE fortsparse)

add_library(fortfem_tensor_solver STATIC src/discretisation/tensor_solver.f90)
set_target_properties(fortfem_tensor_solver PROPERTIES
    Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/tensor_modules")
# Public: tensor_solver's module file refers to fortfem_sparse_direct, and Flang
# reads every module a module file refers to.
target_include_directories(fortfem_tensor_solver PUBLIC
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/tensor_modules>
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/modules>)
target_link_libraries(fortfem_tensor_solver PUBLIC
    fortfem_tensor_operator fortfem_capi fortsparse)
if(FORTFEM_BUILD_TESTING)
    add_executable(test_lab_tensor_solver test/test_lab_tensor_solver.f90)
    target_link_libraries(test_lab_tensor_solver PRIVATE fortfem_tensor_solver)
    add_test(NAME test_lab_tensor_solver COMMAND test_lab_tensor_solver)
    set_tests_properties(test_lab_tensor_solver PROPERTIES
        LABELS "lab" ENVIRONMENT "OMP_NUM_THREADS=4")
endif()

if(FORTFEM_BUILD_TESTING)
    add_executable(test_lab_tensor_setup_threads test/test_lab_tensor_setup_threads.f90)
    target_link_libraries(test_lab_tensor_setup_threads PRIVATE fortfem_tensor_solver
        OpenMP::OpenMP_Fortran)
    add_test(NAME test_lab_tensor_setup_threads COMMAND test_lab_tensor_setup_threads)
    set_tests_properties(test_lab_tensor_setup_threads PROPERTIES LABELS "lab")
endif()

if(FORTFEM_BUILD_TESTING)
    add_library(lab_tensor_mms_ladder STATIC test/lab_tensor_mms_ladder.f90)
    target_link_libraries(lab_tensor_mms_ladder PUBLIC fortfem_tensor_solver)
    add_executable(test_lab_tensor_mms test/test_lab_tensor_mms.f90)
    target_link_libraries(test_lab_tensor_mms PRIVATE lab_tensor_mms_ladder)
    add_test(NAME test_lab_tensor_mms COMMAND test_lab_tensor_mms)
    set_tests_properties(test_lab_tensor_mms PROPERTIES
        LABELS "lab;convergence" ENVIRONMENT "OMP_NUM_THREADS=4")
    add_executable(test_lab_tensor_mms_slow test/test_lab_tensor_mms_slow.f90)
    target_link_libraries(test_lab_tensor_mms_slow PRIVATE lab_tensor_mms_ladder)
    add_test(NAME test_lab_tensor_mms_slow COMMAND test_lab_tensor_mms_slow)
    set_tests_properties(test_lab_tensor_mms_slow PROPERTIES
        LABELS "lab;convergence;slow" ENVIRONMENT "OMP_NUM_THREADS=4")
    add_library(lab_tensor_seam_cases STATIC test/lab_tensor_seam_cases.f90)
    target_link_libraries(lab_tensor_seam_cases PUBLIC fortfem_tensor_solver)
    add_executable(test_lab_tensor_seam test/test_lab_tensor_seam.f90)
    target_link_libraries(test_lab_tensor_seam PRIVATE lab_tensor_seam_cases)
    add_test(NAME test_lab_tensor_seam COMMAND test_lab_tensor_seam)
    set_tests_properties(test_lab_tensor_seam PROPERTIES
        LABELS "lab;convergence" ENVIRONMENT "OMP_NUM_THREADS=4")
    add_executable(test_lab_tensor_seam_slow test/test_lab_tensor_seam_slow.f90)
    target_link_libraries(test_lab_tensor_seam_slow PRIVATE lab_tensor_seam_cases)
    add_test(NAME test_lab_tensor_seam_slow COMMAND test_lab_tensor_seam_slow)
    set_tests_properties(test_lab_tensor_seam_slow PROPERTIES
        LABELS "lab;convergence;slow" ENVIRONMENT "OMP_NUM_THREADS=4")
    add_executable(test_lab_tensor_seam_reproduction_slow test/test_lab_tensor_seam_reproduction_slow.f90)
    target_link_libraries(test_lab_tensor_seam_reproduction_slow PRIVATE lab_tensor_seam_cases)
    add_test(NAME test_lab_tensor_seam_reproduction_slow COMMAND test_lab_tensor_seam_reproduction_slow)
    set_tests_properties(test_lab_tensor_seam_reproduction_slow PROPERTIES
        LABELS "lab;convergence;slow" ENVIRONMENT "OMP_NUM_THREADS=4")
    add_executable(test_lab_tensor_seam_rates_slow test/test_lab_tensor_seam_rates_slow.f90)
    target_link_libraries(test_lab_tensor_seam_rates_slow PRIVATE lab_tensor_seam_cases)
    add_test(NAME test_lab_tensor_seam_rates_slow COMMAND test_lab_tensor_seam_rates_slow)
    set_tests_properties(test_lab_tensor_seam_rates_slow PROPERTIES
        LABELS "lab;convergence;slow" ENVIRONMENT "OMP_NUM_THREADS=4")
    add_executable(test_lab_tensor_seam_torus_slow
        test/test_lab_tensor_seam_torus_slow.f90)
    target_link_libraries(test_lab_tensor_seam_torus_slow PRIVATE lab_tensor_seam_cases)
    add_test(NAME test_lab_tensor_seam_torus_slow COMMAND test_lab_tensor_seam_torus_slow)
    set_tests_properties(test_lab_tensor_seam_torus_slow PROPERTIES
        LABELS "lab;convergence;slow" ENVIRONMENT "OMP_NUM_THREADS=4")
endif()
# Nonlinear lab layer: Newton-Krylov driver, quadrature-point field access
# and point location/evaluation on tensor meshes.
add_library(fortfem_tensor_nonlinear STATIC
    src/discretisation/newton_krylov.f90
    src/discretisation/tensor_pointwise.f90
    src/discretisation/tensor_points.f90)
set_target_properties(fortfem_tensor_nonlinear PROPERTIES
    Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/tensor_modules")
target_include_directories(fortfem_tensor_nonlinear PUBLIC
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/tensor_modules>)
target_link_libraries(fortfem_tensor_nonlinear PUBLIC
    fortfem_tensor_operator fortnum)
# The FGMRES callbacks are internal procedures; heap trampolines (GCC 14+) keep
# the stack non-executable, as in fortnum itself.
include(CheckFortranCompilerFlag)
check_fortran_compiler_flag("-ftrampoline-impl=heap" FORTFEM_HAVE_HEAP_TRAMPOLINES)
if(FORTFEM_HAVE_HEAP_TRAMPOLINES)
    target_compile_options(fortfem_tensor_nonlinear PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-ftrampoline-impl=heap>)
endif()
if(FORTFEM_BUILD_TESTING)
    add_executable(test_lab_newton_krylov
        test/test_lab_newton_krylov.f90
        src/generated/fortfem_nurbs_geometry_products.f90
        src/elements/bspline_feec.f90
        src/discretisation/bspline_lines.f90)
    target_link_libraries(test_lab_newton_krylov PRIVATE
        fortfem_tensor_nonlinear fortfem_tensor_solver)
    add_test(NAME test_lab_newton_krylov COMMAND test_lab_newton_krylov)
    set_tests_properties(test_lab_newton_krylov PROPERTIES
        LABELS "lab" ENVIRONMENT "OMP_NUM_THREADS=4")
endif()
# NEQ1 Grad-Shafranov consumer (physics stays in benchmark/lab/neq1).
if(FORTFEM_BUILD_TESTING OR FORTFEM_BUILD_BENCHMARKS)
add_library(fortfem_lab_gs STATIC
    benchmark/lab/neq1/generated/fortfem_lab_gs_source_products.f90
    benchmark/lab/neq1/gs_equilibrium.f90)
set_target_properties(fortfem_lab_gs PROPERTIES
    Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/lab_gs_modules")
target_include_directories(fortfem_lab_gs PUBLIC
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/lab_gs_modules>)
target_link_libraries(fortfem_lab_gs PUBLIC
    fortfem_tensor_nonlinear fortfem_tensor_solver)
endif()
if(FORTFEM_BUILD_TESTING)
    add_executable(test_lab_grad_shafranov
        benchmark/lab/neq1/test_lab_grad_shafranov.f90)
    target_link_libraries(test_lab_grad_shafranov PRIVATE fortfem_lab_gs)
    add_test(NAME test_lab_grad_shafranov COMMAND test_lab_grad_shafranov
        ${PROJECT_SOURCE_DIR}/benchmark/lab/neq1/solovev_iter.nml)
    set_tests_properties(test_lab_grad_shafranov PROPERTIES
        LABELS "lab" ENVIRONMENT "OMP_NUM_THREADS=4")
endif()
if(FORTFEM_BUILD_BENCHMARKS)
    add_executable(fortfem_lab_mf1 benchmark/lab/mf1/tensor_benchmark.f90)
    target_link_libraries(fortfem_lab_mf1 PRIVATE fortfem_tensor_solver)
    add_executable(fortfem_lab_setup1 benchmark/lab/setup1/tensor_setup_scaling.f90)
    target_link_libraries(fortfem_lab_setup1 PRIVATE fortfem_tensor_solver
        OpenMP::OpenMP_Fortran)
    add_executable(fortfem_lab_neq1 benchmark/lab/neq1/gs_benchmark.f90)
    target_link_libraries(fortfem_lab_neq1 PRIVATE fortfem_lab_gs)
endif()
if(FORTFEM_BUILD_BENCHMARKS OR FORTFEM_BUILD_TESTING)
    add_executable(fortfem_lab_uns1_island benchmark/lab/uns1/island_diffusion.f90)
    target_link_libraries(fortfem_lab_uns1_island PRIVATE fortfem_tensor_solver)
    target_include_directories(fortfem_lab_uns1_island PRIVATE
        "${PROJECT_BINARY_DIR}/modules")
endif()
if(FORTFEM_BUILD_TESTING)
    add_test(NAME lab_uns1_island_check COMMAND fortfem_lab_uns1_island check)
    add_test(NAME lab_uns1_island_smoke
        COMMAND fortfem_lab_uns1_island island 1 2 1e6 amg)
    add_test(NAME lab_uns1_island_direct
        COMMAND fortfem_lab_uns1_island island 1 2 1e6 direct)
    set_tests_properties(lab_uns1_island_check lab_uns1_island_smoke
        lab_uns1_island_direct PROPERTIES
        LABELS "lab;fast" ENVIRONMENT "OMP_NUM_THREADS=4")
endif()

install(TARGETS fortfem_capi fortfem_triangle_compat
    EXPORT fortfemTargets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
# The full API library links the fetched FortNum and FortSparse targets, and
# fortfem_plot also FortPlot; a package export would have to export those too,
# so consumers use them through add_subdirectory/FetchContent or installed
# static libraries.
install(TARGETS fortfem_api
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(FILES include/fortfem.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(DIRECTORY "${PROJECT_BINARY_DIR}/api_modules/"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/fortfem"
    FILES_MATCHING PATTERN "*.mod")
if(FORTFEM_WITH_PLOT)
    install(TARGETS fortfem_plot
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
    install(DIRECTORY "${PROJECT_BINARY_DIR}/plot_modules/"
        DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/fortfem"
        FILES_MATCHING PATTERN "*.mod")
endif()

configure_package_config_file(
    cmake/fortfemConfig.cmake.in
    "${PROJECT_BINARY_DIR}/fortfemConfig.cmake"
    INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/fortfem")
write_basic_package_version_file(
    "${PROJECT_BINARY_DIR}/fortfemConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion)
install(FILES
    "${PROJECT_BINARY_DIR}/fortfemConfig.cmake"
    "${PROJECT_BINARY_DIR}/fortfemConfigVersion.cmake"
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/fortfem")
install(EXPORT fortfemTargets
    FILE fortfemTargets.cmake
    NAMESPACE fortfem::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/fortfem)

if(FORTFEM_ENABLE_ENZYME)
    # Reuse FortNum's tested Flang -> LLVM IR -> Enzyme -> Flang pipeline.
    # Fetching the pinned source does not build FortNum; only its generic CMake
    # fixture support is included.
    FetchContent_Declare(fortnum_enzyme_support
        GIT_REPOSITORY https://github.com/lazy-fortran/fortnum.git
        GIT_TAG 489a7a40d4e7e6b2d6b1b74356b6bf03b2799719
        GIT_SHALLOW FALSE
        SOURCE_SUBDIR cmake/enzyme-support)
    FetchContent_MakeAvailable(fortnum_enzyme_support)
    set(FORTNUM_ENABLE_ENZYME ON)
    set(FORTNUM_ENZYME_REQUIRED ${FORTFEM_ENZYME_REQUIRED})
    include("${fortnum_enzyme_support_SOURCE_DIR}/cmake/FortnumEnzyme.cmake")
    include(
        "${fortnum_enzyme_support_SOURCE_DIR}/cmake/FortnumAddEnzymeTest.cmake")
    enable_testing()
    fortnum_add_enzyme_test(
        NAME fortfem_enzyme_h1_geometry_products
        SOURCES
            src/generated/fortfem_bspline_h1_geometry_products.f90
            cmake/enzyme/h1_geometry_products.f90
        MODE forward
        OPT_LEVEL O2)
endif()

if(FORTFEM_BUILD_TESTING)
    foreach(test_name IN ITEMS sparse_direct_backend sparse_constrained_derivatives
            sparse_direct_derivatives sparse_direct_complex_derivatives
            capi_solver)
        add_executable(test_${test_name} test/test_${test_name}.f90)
        target_include_directories(test_${test_name} PRIVATE
            "${PROJECT_BINARY_DIR}/modules")
        target_link_libraries(test_${test_name} PRIVATE
            fortfem_capi fortfem_test_check fortsparse)
        add_test(NAME fortfem_${test_name} COMMAND test_${test_name})
        set_tests_properties(fortfem_${test_name} PROPERTIES
            LABELS "sparse;fast" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    endforeach()
    # Consumer smoke: the boundary facade must be linkable and usable from
    # this CMake build, as it is from fpm.
    add_executable(test_cmake_boundary_consumer
        test/test_cmake_boundary_consumer.f90)
    target_link_libraries(test_cmake_boundary_consumer PRIVATE
        fortfem::boundary fortfem_test_check)
    add_test(NAME fortfem_cmake_boundary_consumer
        COMMAND test_cmake_boundary_consumer)
    set_tests_properties(fortfem_cmake_boundary_consumer PROPERTIES
        LABELS "api;fast" ENVIRONMENT "OMP_NUM_THREADS=1")
    include(cmake/FortfemMeridianTests.cmake)
    include(cmake/FortfemFciTests.cmake)
endif()
