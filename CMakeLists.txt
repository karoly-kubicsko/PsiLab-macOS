cmake_minimum_required(VERSION 3.16)
project(PsiLab LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

# Keep floating-point arithmetic identical to the reference (no fused multiply-add).
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  add_compile_options(-ffp-contract=off -Wall -Wextra)
endif()

# 28.0 (B9, OI-38/OI-39): sanitizer builds (GCC or Clang), for the weekly sanitizer jobs of backend.yml:
#   -DPSILAB_SANITIZE=address,undefined   AddressSanitizer and UndefinedBehaviorSanitizer (the whole ctest suite)
#   -DPSILAB_SANITIZE=thread              ThreadSanitizer (the multithreaded tests)
# Every target is built with the flags; an undefined-behaviour report stops the program (no recovery), so a
# finding fails its test. Empty (the default): no sanitizer. Use a separate build folder and
# CMAKE_BUILD_TYPE=RelWithDebInfo for readable reports.
set(PSILAB_SANITIZE "" CACHE STRING "Sanitizers: empty, address,undefined, or thread")
if(PSILAB_SANITIZE)
  if(NOT CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    message(FATAL_ERROR "PSILAB_SANITIZE needs GCC or Clang")
  endif()
  string(REPLACE "," ";" psilab_sanitizers "${PSILAB_SANITIZE}")
  foreach(s IN LISTS psilab_sanitizers)
    if(NOT s MATCHES "^(address|undefined|thread)$")
      message(FATAL_ERROR "PSILAB_SANITIZE: unknown sanitizer '${s}' (address, undefined, thread)")
    endif()
  endforeach()
  if("thread" IN_LIST psilab_sanitizers AND "address" IN_LIST psilab_sanitizers)
    message(FATAL_ERROR "PSILAB_SANITIZE: thread cannot be combined with address")
  endif()
  string(REPLACE ";" "," psilab_sanitize_flag "${psilab_sanitizers}")
  add_compile_options(-fsanitize=${psilab_sanitize_flag} -fno-omit-frame-pointer -g)
  add_link_options(-fsanitize=${psilab_sanitize_flag})
  if("undefined" IN_LIST psilab_sanitizers)
    add_compile_options(-fno-sanitize-recover=all)
    add_link_options(-fno-sanitize-recover=all)
  endif()
  message(STATUS "Sanitizers: ${psilab_sanitize_flag}")
endif()

find_package(Threads REQUIRED)

add_library(psilab_core STATIC
  backend/src/linalg.cpp
  backend/src/integrals.cpp
  backend/src/report.cpp
  backend/src/scf.cpp
  backend/src/fci.cpp
  backend/src/molecule.cpp
  backend/src/structure_file.cpp
  backend/src/basis.cpp
  backend/src/gto_integrals.cpp
  backend/src/gto_derivatives.cpp
  backend/src/ecp.cpp
  backend/src/rhf_derivatives.cpp
  backend/src/tensor.cpp
  backend/src/correlated_gradient.cpp
  backend/src/correlated_hessian.cpp
  backend/src/cc_hessian.cpp
  backend/src/cc_gradient.cpp
  backend/src/gradient.cpp
  backend/src/internal_coordinates.cpp
  backend/src/optimizer.cpp
  backend/src/constants.cpp
  backend/src/frequencies.cpp
  backend/src/symmetry.cpp
  backend/src/orbitals.cpp
  backend/src/hydrogen.cpp
  backend/src/h2plus.cpp
  backend/src/hessian.cpp
  backend/src/output.cpp
  backend/src/jobs.cpp
  backend/src/rhf.cpp
  backend/src/scf_open.cpp
  backend/src/scf_open_derivatives.cpp
  backend/src/scf_open_hessian.cpp
  backend/src/scf_stability.cpp
  backend/src/orbital_hessian.cpp
  backend/src/scf_convergence.cpp
  backend/src/scf_qc.cpp
  backend/src/so_engine.cpp
  backend/src/so_methods.cpp
  backend/src/string_methods.cpp
  backend/src/method_choice.cpp
  backend/src/string_vectors.cpp
  backend/src/so_derivatives.cpp
  backend/src/uhf_correlated.cpp
  backend/src/open_shell_correlated.cpp
  backend/src/molecular.cpp
  backend/src/gemm.cpp
  backend/src/accelerators.cpp
  backend/src/mo_integrals.cpp
  backend/src/mp2_energy.cpp
  backend/src/ci.cpp
  backend/src/full_ci.cpp
  backend/src/csf_ci.cpp
  backend/src/csf_densities.cpp
  backend/src/abelian_symmetry.cpp
  backend/src/cc_general.cpp
  backend/src/cc_closed_shell.cpp
  backend/src/cc_estimate.cpp
  backend/src/job.cpp
  backend/src/calculation.cpp
  backend/src/cvrqd.cpp
  backend/src/nuclear_motion.cpp
  backend/src/api.cpp
  backend/src/helpers.cpp)
target_include_directories(psilab_core PUBLIC backend/include)
target_include_directories(psilab_core PRIVATE third_party)
target_link_libraries(psilab_core PUBLIC Threads::Threads ${CMAKE_DL_LIBS})
# Basis-set files (Gaussian94, from basissetexchange.org): the source tree is the default
# location for builds that are not installed; installed programs use <prefix>/share/psilab/basis.
target_compile_definitions(psilab_core PRIVATE PSILAB_DEFAULT_BASIS_DIR="${CMAKE_CURRENT_SOURCE_DIR}/basis")

# macOS: matrix products through Apple's Accelerate (BLAS), as in the app; much faster than the
# portable blocked GEMM (about 5 GFlop/s) for coupled cluster, Full-CI and the integral
# transformations. -DPSILAB_USE_ACCELERATE=OFF keeps the portable GEMM (the Linux code path).
if(APPLE)
  option(PSILAB_USE_ACCELERATE "Use Apple's Accelerate for matrix products" ON)
  if(PSILAB_USE_ACCELERATE)
    find_library(ACCELERATE_FRAMEWORK Accelerate)
    if(NOT ACCELERATE_FRAMEWORK)
      message(FATAL_ERROR "Accelerate.framework not found; configure with -DPSILAB_USE_ACCELERATE=OFF")
    endif()
    target_compile_definitions(psilab_core PRIVATE PSILAB_USE_ACCELERATE=1)
    target_link_libraries(psilab_core PUBLIC "${ACCELERATE_FRAMEWORK}")
    message(STATUS "Matrix products: Apple Accelerate (${ACCELERATE_FRAMEWORK})")
  else()
    message(STATUS "Matrix products: portable blocked GEMM")
  endif()
endif()

add_executable(psilab_json_cli backend/cli/main.cpp)
target_link_libraries(psilab_json_cli PRIVATE psilab_core)
set_target_properties(psilab_json_cli PROPERTIES OUTPUT_NAME psilab-json)

# ΨLab for the terminal (Linux, macOS): plain-text input file -> plain-text output file.
add_library(psilab_text STATIC backend/cli/psilab_text.cpp)
target_include_directories(psilab_text PUBLIC backend/cli)
target_link_libraries(psilab_text PUBLIC psilab_core)

add_executable(psilab backend/cli/psilab.cpp)
target_link_libraries(psilab PRIVATE psilab_text)
# "cmake --install build" puts psilab into <prefix>/bin (default /usr/local/bin), so it runs as "psilab".
install(TARGETS psilab RUNTIME DESTINATION bin)
install(DIRECTORY basis/ DESTINATION share/psilab/basis FILES_MATCHING PATTERN "*.gbs" PATTERN "*.md")

enable_testing()
add_executable(psilab_core_tests backend/tests/test_psilab_core.cpp)
target_link_libraries(psilab_core_tests PRIVATE psilab_core)
target_include_directories(psilab_core_tests PRIVATE third_party)
target_compile_definitions(psilab_core_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_core_tests COMMAND psilab_core_tests)
# 28.0 (WP2): the R-05 checks run N2, H2 and LiH in STO-3G
set_tests_properties(psilab_core_tests PROPERTIES ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis")
# ΨLab 3.0: basis sets, integrals, RHF (against PySCF and published HF limits), API.
add_executable(psilab_rhf_tests backend/tests/test_rhf.cpp)
target_link_libraries(psilab_rhf_tests PRIVATE psilab_core)
target_include_directories(psilab_rhf_tests PRIVATE third_party)
target_compile_definitions(psilab_rhf_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_rhf_tests COMMAND psilab_rhf_tests)
set_tests_properties(psilab_rhf_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 3600)
add_executable(psilab_fci_tests backend/tests/test_fci.cpp)
target_link_libraries(psilab_fci_tests PRIVATE psilab_core)
target_include_directories(psilab_fci_tests PRIVATE third_party)
target_compile_definitions(psilab_fci_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_fci_tests COMMAND psilab_fci_tests)
set_tests_properties(psilab_fci_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 7200)
# 29.0: the larger cases of the lowest states (HCN+; derivatives of CO+, CO and BN). Label long, see psilab_so_long_tests.
add_test(NAME psilab_fci_long_tests COMMAND psilab_fci_tests long)
set_tests_properties(psilab_fci_long_tests PROPERTIES LABELS long
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 7200)
# 29.0: Full-CI in configuration state functions, separately for every irreducible representation
add_executable(psilab_csf_tests backend/tests/test_csf.cpp)
target_link_libraries(psilab_csf_tests PRIVATE psilab_core)
target_include_directories(psilab_csf_tests PRIVATE third_party)
target_compile_definitions(psilab_csf_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_csf_tests COMMAND psilab_csf_tests)
set_tests_properties(psilab_csf_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 3600)
# H2O/6-31G (every representation) and LiH up to aug-cc-pCVTZ. Label long, see psilab_so_long_tests.
add_test(NAME psilab_csf_long_tests COMMAND psilab_csf_tests long)
set_tests_properties(psilab_csf_long_tests PROPERTIES LABELS long
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 7200)
# ΨLab 4.0: coupled cluster (brute-force references, PySCF, Full-CI).
add_executable(psilab_cc_tests backend/tests/test_cc.cpp)
target_link_libraries(psilab_cc_tests PRIVATE psilab_core)
target_include_directories(psilab_cc_tests PRIVATE third_party)
target_compile_definitions(psilab_cc_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_cc_tests COMMAND psilab_cc_tests)
set_tests_properties(psilab_cc_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 3600)
add_test(NAME cli_smoke COMMAND psilab_json_cli --print 1)
add_test(NAME cli_json COMMAND psilab_json_cli --json --n 2)
add_test(NAME cli_invalid COMMAND psilab_json_cli --R -1)
set_tests_properties(cli_invalid PROPERTIES WILL_FAIL TRUE)

add_executable(psilab_tests backend/tests/test_psilab.cpp)
target_link_libraries(psilab_tests PRIVATE psilab_text)
add_test(NAME psilab_tests COMMAND psilab_tests)
# 28.0 (review of 27.0, R-32): the example tests compare key values of their output files with
# backend/tests/data/example_values.txt (27.0: only the exit status)
set(PSILAB_EXAMPLE_VALUES -DVALUES=${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data/example_values.txt
    -P ${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/example_values.cmake)
add_test(NAME psilab_example
  COMMAND ${CMAKE_COMMAND} "-DARGS=$<TARGET_FILE:psilab>|${CMAKE_CURRENT_SOURCE_DIR}/examples/heh.inp|${CMAKE_CURRENT_BINARY_DIR}/heh.out"
          -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/heh.out -DNAME=heh ${PSILAB_EXAMPLE_VALUES})
# 28.0 (B9, OI-40): with scf_convergence=tight (orbital gradient 1e-9), so that the kinetic energy can be compared
# to 2e-8 E_h (default threshold 1e-7: 1e-7 E_h); examples/h2o.inp itself is unchanged
add_test(NAME psilab_example_h2o
  COMMAND ${CMAKE_COMMAND} "-DARGS=$<TARGET_FILE:psilab>|${CMAKE_CURRENT_SOURCE_DIR}/examples/h2o.inp|${CMAKE_CURRENT_BINARY_DIR}/h2o.out|scf_convergence=tight"
          -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/h2o.out -DNAME=h2o ${PSILAB_EXAMPLE_VALUES})
# 22.0: a nuclear-motion input file (the vibrational levels of H2(16)O)
add_test(NAME psilab_example_nuclear
  COMMAND ${CMAKE_COMMAND} "-DARGS=$<TARGET_FILE:psilab>|${CMAKE_CURRENT_SOURCE_DIR}/examples/water-levels.inp|${CMAKE_CURRENT_BINARY_DIR}/water-levels.out"
          -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/water-levels.out -DNAME=nuclear ${PSILAB_EXAMPLE_VALUES})
# 29.0: Full-CI of CO+ in UHF orbitals from an XYZ file and the command line (28.0: an excited state, -110.8113629716 E_h)
add_test(NAME psilab_example_fci_uhf
  COMMAND ${CMAKE_COMMAND} "-DARGS=$<TARGET_FILE:psilab>|${CMAKE_CURRENT_SOURCE_DIR}/examples/carbon-monoxide.xyz|charge=1|multiplicity=2|basis=STO-3G|method=FCI|reference=UHF"
          -DNAME=fci-uhf ${PSILAB_EXAMPLE_VALUES})
# 29.0: the help names every basis set of the library (cc-pVXZ and cc-pCVXZ were missing since 16.0)
add_test(NAME psilab_help_basis_sets
  COMMAND ${CMAKE_COMMAND} "-DPSILAB=$<TARGET_FILE:psilab>" -P ${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/cli_help.cmake)
add_test(NAME psilab_missing_input COMMAND psilab does-not-exist.inp)
set_tests_properties(psilab_missing_input PROPERTIES WILL_FAIL TRUE)
# 28.0 (WP2, R-24): a directory as input (27.0: an uncaught std::ios_base::failure, exit status 134),
# and an output file that cannot be written (27.0: found after the calculation, reported twice)
set(PSILAB_CLI_STATUS ${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/cli_status.cmake)
add_test(NAME psilab_directory_input
  COMMAND ${CMAKE_COMMAND} "-DARGS=$<TARGET_FILE:psilab>|wp2-directory.inp" -DEXPECT=2
          "-DERROR_REGEX=error: cannot read wp2-directory.inp: it is a directory" -DMKDIR=wp2-directory.inp -P ${PSILAB_CLI_STATUS})
add_test(NAME psilab_estimate_directory_input
  COMMAND ${CMAKE_COMMAND} "-DARGS=$<TARGET_FILE:psilab>|--estimate|wp2-directory.inp" -DEXPECT=2
          "-DERROR_REGEX=error: cannot read wp2-directory.inp: it is a directory" -DMKDIR=wp2-directory.inp -P ${PSILAB_CLI_STATUS})
add_test(NAME psilab_directory_structure_file
  COMMAND ${CMAKE_COMMAND} "-DARGS=$<TARGET_FILE:psilab>|wp2-directory.xyz" -DEXPECT=2
          "-DERROR_REGEX=cannot read .*wp2-directory.xyz: it is a directory" -DMKDIR=wp2-directory.xyz -P ${PSILAB_CLI_STATUS})
add_test(NAME cli_directory_input
  COMMAND ${CMAKE_COMMAND} "-DARGS=$<TARGET_FILE:psilab_json_cli>|--input|wp2-directory.json" -DEXPECT=2
          "-DERROR_REGEX=error: cannot read wp2-directory.json: it is a directory" -DMKDIR=wp2-directory.json -P ${PSILAB_CLI_STATUS})
add_test(NAME psilab_unwritable_output
  COMMAND ${CMAKE_COMMAND} "-DARGS=$<TARGET_FILE:psilab>|${CMAKE_CURRENT_SOURCE_DIR}/examples/h2o.inp|wp2-no-such-directory/h2o.out"
          -DEXPECT=2 "-DERROR_REGEX=error: cannot write wp2-no-such-directory/h2o.out" -DONCE=1 -DNO_OUTPUT=1 -P ${PSILAB_CLI_STATUS})
add_test(NAME psilab_unwritable_output_nuclear
  COMMAND ${CMAKE_COMMAND} "-DARGS=$<TARGET_FILE:psilab>|${CMAKE_CURRENT_SOURCE_DIR}/examples/water-radau-small.inp|wp2-no-such-directory/w.out"
          -DEXPECT=2 "-DERROR_REGEX=error: cannot write wp2-no-such-directory/w.out" -DONCE=1 -DNO_OUTPUT=1 -P ${PSILAB_CLI_STATUS})
set_tests_properties(psilab_unwritable_output psilab_unwritable_output_nuclear PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis")
# 28.0 (B9, OI-40): scf_convergence on the command line; a value other than normal or tight is refused
add_test(NAME psilab_scf_convergence_invalid
  COMMAND ${CMAKE_COMMAND} "-DARGS=$<TARGET_FILE:psilab>|--estimate|${CMAKE_CURRENT_SOURCE_DIR}/examples/h2o.inp|scf_convergence=loose"
          -DEXPECT=2 "-DERROR_REGEX=scf_convergence must be normal or tight" -DONCE=1 -DNO_OUTPUT=1 -P ${PSILAB_CLI_STATUS})
# ΨLab 5.0: derivative integrals, RHF gradient and Hessian (finite differences, PySCF).
add_executable(psilab_gradient_tests backend/tests/test_gradients.cpp)
target_link_libraries(psilab_gradient_tests PRIVATE psilab_core)
target_include_directories(psilab_gradient_tests PRIVATE third_party)
target_compile_definitions(psilab_gradient_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_gradient_tests COMMAND psilab_gradient_tests)
set_tests_properties(psilab_gradient_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 7200)
# ΨLab 5.0: correlated gradients (CCSD, CCSD(T), Full-CI; numerical fallbacks).
add_executable(psilab_correlated_gradient_tests backend/tests/test_correlated_gradients.cpp)
target_link_libraries(psilab_correlated_gradient_tests PRIVATE psilab_core)
target_include_directories(psilab_correlated_gradient_tests PRIVATE third_party)
target_compile_definitions(psilab_correlated_gradient_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_correlated_gradient_tests COMMAND psilab_correlated_gradient_tests)
set_tests_properties(psilab_correlated_gradient_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 7200)
# ΨLab 5.0: geometry optimisation in redundant internal coordinates.
add_executable(psilab_optimizer_tests backend/tests/test_optimizer.cpp)
target_link_libraries(psilab_optimizer_tests PRIVATE psilab_core)
target_include_directories(psilab_optimizer_tests PRIVATE third_party)
target_compile_definitions(psilab_optimizer_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_optimizer_tests COMMAND psilab_optimizer_tests)
set_tests_properties(psilab_optimizer_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 7200)
# ΨLab 7.0: relaxed potential-energy-surface scans (torsions, frozen coordinates).
add_executable(psilab_scan_tests backend/tests/test_scan.cpp)
target_link_libraries(psilab_scan_tests PRIVATE psilab_core)
target_include_directories(psilab_scan_tests PRIVATE third_party)
target_compile_definitions(psilab_scan_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_scan_tests COMMAND psilab_scan_tests)
set_tests_properties(psilab_scan_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 7200)
# ΨLab 20.0: nuclear motion (CVRQD surfaces, DVR Hamiltonian, eigensolvers, C API).
add_executable(psilab_nuclear_motion_tests backend/tests/test_nuclear_motion.cpp)
target_link_libraries(psilab_nuclear_motion_tests PRIVATE psilab_core)
target_include_directories(psilab_nuclear_motion_tests PRIVATE third_party)
add_test(NAME psilab_nuclear_motion_tests COMMAND psilab_nuclear_motion_tests)
set_tests_properties(psilab_nuclear_motion_tests PROPERTIES TIMEOUT 1800)
# ΨLab 7.0: H2O2 and NH3 (geometry, energies, gradients, optimisation, symmetry, scans).
add_executable(psilab_molecule_tests backend/tests/test_molecules.cpp)
target_link_libraries(psilab_molecule_tests PRIVATE psilab_core)
target_include_directories(psilab_molecule_tests PRIVATE third_party)
target_compile_definitions(psilab_molecule_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_molecule_tests COMMAND psilab_molecule_tests)
set_tests_properties(psilab_molecule_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 7200)
# ΨLab 7.0: transition-state optimisation (P-RFO, Bofill, CalcFC, CalcAll, eigenvalue test).
add_executable(psilab_ts_tests backend/tests/test_ts.cpp)
target_link_libraries(psilab_ts_tests PRIVATE psilab_core)
target_include_directories(psilab_ts_tests PRIVATE third_party)
target_compile_definitions(psilab_ts_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_ts_tests COMMAND psilab_ts_tests)
set_tests_properties(psilab_ts_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 7200)
# ΨLab 7.0: molecular orbitals (values against PySCF, natural orbitals, isosurfaces, C API).
add_executable(psilab_orbital_tests backend/tests/test_orbitals.cpp)
target_link_libraries(psilab_orbital_tests PRIVATE psilab_core)
target_include_directories(psilab_orbital_tests PRIVATE third_party)
target_compile_definitions(psilab_orbital_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_orbital_tests COMMAND psilab_orbital_tests)
set_tests_properties(psilab_orbital_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 3600)
# ΨLab 25.0: the analytic hydrogen atom (the eigenfunctions up to n = 3, normalisation,
# orthogonality, isosurfaces up to n = 10, C API).
add_executable(psilab_hydrogen_tests backend/tests/test_hydrogen.cpp)
target_link_libraries(psilab_hydrogen_tests PRIVATE psilab_core)
add_test(NAME psilab_hydrogen_tests COMMAND psilab_hydrogen_tests)
# ΨLab 27.0: the hydrogen molecule ion solved exactly in prolate spheroidal coordinates (energies of
# Madsen and Peek, the minimum of Scott et al., the limits R -> 0 and R -> infinity, normalisation,
# the minimal-basis LCAO energies, isosurfaces, the C API).
add_executable(psilab_h2plus_tests backend/tests/test_h2plus.cpp)
target_link_libraries(psilab_h2plus_tests PRIVATE psilab_core)
target_include_directories(psilab_h2plus_tests PRIVATE third_party)
add_test(NAME psilab_h2plus_tests COMMAND psilab_h2plus_tests)
# ΨLab 5.0: harmonic frequencies, IR intensities, thermochemistry.
add_executable(psilab_frequency_tests backend/tests/test_frequencies.cpp)
target_link_libraries(psilab_frequency_tests PRIVATE psilab_core)
target_include_directories(psilab_frequency_tests PRIVATE third_party)
target_compile_definitions(psilab_frequency_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_frequency_tests COMMAND psilab_frequency_tests)
set_tests_properties(psilab_frequency_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 7200)

# ΨLab 5.0 job types, output file and C API (streaming, cancellation, refusals)
add_executable(psilab_job_tests backend/tests/test_jobs.cpp)
target_link_libraries(psilab_job_tests PRIVATE psilab_core)
target_include_directories(psilab_job_tests PRIVATE third_party)
target_compile_definitions(psilab_job_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_job_tests COMMAND psilab_job_tests)
set_tests_properties(psilab_job_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 7200)

# ΨLab 9.0: custom molecules (structure files, any closed-shell molecule H-Kr, general point
# groups, Cartesian numerical derivatives) against PySCF.
add_executable(psilab_custom_tests backend/tests/test_custom.cpp)
target_link_libraries(psilab_custom_tests PRIVATE psilab_core)
target_include_directories(psilab_custom_tests PRIVATE third_party)
target_compile_definitions(psilab_custom_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_custom_tests COMMAND psilab_custom_tests)
set_tests_properties(psilab_custom_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 3600)

# ΨLab 10.0: analytic Hessians of the correlated methods (general framework, Full-CI, CCSD, CCSD(T)).
add_executable(psilab_correlated_hessian_tests backend/tests/test_correlated_hessian.cpp)
target_link_libraries(psilab_correlated_hessian_tests PRIVATE psilab_core)
target_include_directories(psilab_correlated_hessian_tests PRIVATE third_party)
add_test(NAME psilab_correlated_hessian_tests COMMAND psilab_correlated_hessian_tests)
set_tests_properties(psilab_correlated_hessian_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 3600)

# ΨLab 14.0: the Pople 6-31G (Cartesian d, 6D) and 6-311G families and the def2 sets against
# PySCF (energies, gradients, Hessians, orbitals), Cartesian shells, the library and its names.
add_executable(psilab_basis_tests backend/tests/test_basis_sets.cpp)
target_link_libraries(psilab_basis_tests PRIVATE psilab_core)
target_include_directories(psilab_basis_tests PRIVATE third_party)
target_compile_definitions(psilab_basis_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_basis_tests COMMAND psilab_basis_tests)
set_tests_properties(psilab_basis_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 3600)
# ΨLab 29.0: the sextuple-zeta sets (i functions) and the MP2 energies with little memory against PySCF.
add_executable(psilab_sextuple_tests backend/tests/test_sextuple.cpp)
target_link_libraries(psilab_sextuple_tests PRIVATE psilab_core)
target_include_directories(psilab_sextuple_tests PRIVATE third_party)
target_compile_definitions(psilab_sextuple_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_sextuple_tests COMMAND psilab_sextuple_tests)
set_tests_properties(psilab_sextuple_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 3600)
# The larger cases (H2O, N2, HCl, core-valence sets). Label long, see psilab_so_long_tests.
add_test(NAME psilab_sextuple_long_tests COMMAND psilab_sextuple_tests long)
set_tests_properties(psilab_sextuple_long_tests PROPERTIES LABELS long
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 18000)
# ΨLab 15.0: MPn, CI, QCI and CC on RHF and UHF references (brute-force references), derivatives.
add_executable(psilab_so_tests backend/tests/test_so_methods.cpp backend/tests/test_string_methods.cpp)
target_link_libraries(psilab_so_tests PRIVATE psilab_core)
target_include_directories(psilab_so_tests PRIVATE third_party)
target_compile_definitions(psilab_so_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_so_tests COMMAND psilab_so_tests)
set_tests_properties(psilab_so_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 3600)
# 28.0 (B9, OI-35): the quadruples of LiH/6-31G (CISDTQ, CCSDTQ, QCISDTQ; LONG_TIME_NOTE). Label long: the
# push and pull-request jobs run ctest -LE long, the weekly job rhf-full runs ctest -L long.
add_test(NAME psilab_so_long_tests COMMAND psilab_so_tests long)
set_tests_properties(psilab_so_long_tests PROPERTIES LABELS long
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 7200)
# ΨLab 29.0: the string-based methods (MP6, five- and six-fold excitations), the choice between the two codes and the
# Hessian from energies: groups of the same program (test_string_methods.cpp).
add_test(NAME psilab_string_tests COMMAND psilab_so_tests strings)
set_tests_properties(psilab_string_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 3600)
add_test(NAME psilab_string_long_tests COMMAND psilab_so_tests strings-long)
set_tests_properties(psilab_string_long_tests PROPERTIES LABELS long
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 7200)

# ΨLab 28.0 (review of 27.0, R-16): SCF stability analysis (RHF, UHF, ROHF; check, follow, off) against
# PySCF, its warnings in the output file, the result and the JSON, and the jobs that run it.
add_executable(psilab_stability_tests backend/tests/test_scf_stability.cpp)
target_link_libraries(psilab_stability_tests PRIVATE psilab_text)
target_include_directories(psilab_stability_tests PRIVATE third_party)
target_compile_definitions(psilab_stability_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_stability_tests COMMAND psilab_stability_tests)
set_tests_properties(psilab_stability_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 1800)

# ΨLab 29.0: EDIIS + DIIS, the quadratically convergent SCF, the switch to it and their settings, against PySCF.
add_executable(psilab_scf_tests backend/tests/test_scf_convergence.cpp)
target_link_libraries(psilab_scf_tests PRIVATE psilab_text)
target_include_directories(psilab_scf_tests PRIVATE third_party)
target_compile_definitions(psilab_scf_tests PRIVATE
  PSILAB_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/backend/tests/data")
add_test(NAME psilab_scf_tests COMMAND psilab_scf_tests)
set_tests_properties(psilab_scf_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 1800)
# the survey of 743 calculations with every algorithm. Label long, see psilab_so_long_tests.
add_test(NAME psilab_scf_long_tests COMMAND psilab_scf_tests long)
set_tests_properties(psilab_scf_long_tests PROPERTIES LABELS long
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 7200)

# ΨLab 28.0 (review of 27.0, R-26): coupled-cluster jobs at the same time through the C API (a UCCSD
# energy and two CCSD optimisations with 1 and 3 threads); the concurrent results must equal the
# sequential ones. Built with -fsanitize=thread it showed the data race on the thread count of the
# tensor products (g_threads, 27.0) and shows none since 28.0.
add_executable(psilab_concurrent_jobs_tests backend/tests/test_concurrent_jobs.cpp)
target_link_libraries(psilab_concurrent_jobs_tests PRIVATE psilab_core)
target_include_directories(psilab_concurrent_jobs_tests PRIVATE third_party)
add_test(NAME psilab_concurrent_jobs_tests COMMAND psilab_concurrent_jobs_tests)
set_tests_properties(psilab_concurrent_jobs_tests PROPERTIES
  ENVIRONMENT "PSILAB_BASIS_DIR=${CMAKE_CURRENT_SOURCE_DIR}/basis" TIMEOUT 600)

# 28.0 (B9, OI-38): under a sanitizer the tests run 2-10 x longer (ASan + UBSan, local, 4 cores: molecule
# 6075 s, correlated Hessian 2924 s, the energies of psilab_so_tests more than 2 h): every test gets 6 h, the
# limit of a GitHub job
if(PSILAB_SANITIZE)
  get_property(psilab_all_tests DIRECTORY PROPERTY TESTS)
  set_tests_properties(${psilab_all_tests} PROPERTIES TIMEOUT 21600)
endif()
