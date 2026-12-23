cmake_minimum_required(VERSION 3.20)
project(dynsyslab_native VERSION 0.15.1 LANGUAGES CXX)
include(${CMAKE_CURRENT_LIST_DIR}/cmake/TestPrograms.cmake)
dynsyslab_plain_links()

include(CTest)
option(DYNSYSLAB_BUILD_PYTHON "Build optional Python bindings" OFF)
option(DYNSYSLAB_BUILD_CLI "Build the small core diagnostic CLI" ON)
option(DYNSYSLAB_BUILD_TESTS "Build native-core tests" ON)
option(DYNSYSLAB_BUILD_SHARED_MODULES "Build versioned native DLL modules" ON)
option(DYNSYSLAB_ENABLE_ARCHIVE_IO "Build NPZ/LZMA archive compatibility" OFF)
option(DYNSYSLAB_ENABLE_LINALG "Build Eigen-backed scientific methods" OFF)
option(DYNSYSLAB_ENABLE_SUNDIALS "Build the SUNDIALS BDF backend" OFF)
option(DYNSYSLAB_ENABLE_SQLITE "Build the durable native job store" OFF)
option(DYNSYSLAB_WITH_MPI "Build the MPI halo exchange for partitioned PDE solves" OFF)
set(DYNSYSLAB_EIGEN_COMPILE_JOBS 3 CACHE STRING
  "Maximum concurrent Eigen-heavy compiler processes")

if(MSVC)
  # STL values cross module boundaries, so every DLL shares one CRT heap.
  # Packaging installs the redistributable runtime beside the executables.
  set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL")
endif()
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
endif()

set(DYNSYSLAB_LIBRARY_KIND STATIC)
if(DYNSYSLAB_BUILD_SHARED_MODULES)
  set(DYNSYSLAB_LIBRARY_KIND SHARED)
endif()

function(dynsyslab_module target)
  target_include_directories(${target} PUBLIC include)
  target_compile_features(${target} PUBLIC cxx_std_17)
  set_target_properties(${target} PROPERTIES POSITION_INDEPENDENT_CODE ON)
  if(DYNSYSLAB_BUILD_SHARED_MODULES AND WIN32)
    set_target_properties(${target} PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
  endif()
  if(WIN32)
    target_compile_definitions(${target} PUBLIC WIN32_LEAN_AND_MEAN NOMINMAX)
  endif()
  if(MSVC)
    target_compile_options(${target} PRIVATE /W4 /permissive- /EHsc /utf-8 /MP4 /bigobj)
  else()
    target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
  endif()
endfunction()

function(dynsyslab_eigen_module target)
  dynsyslab_module(${target})
  target_link_libraries(${target} PRIVATE Eigen3::Eigen)
  target_precompile_headers(${target} PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/src/EigenPch.hpp")
  set_property(TARGET ${target} PROPERTY JOB_POOL_COMPILE dynsyslab_eigen_compile)
endfunction()

# Build identity recorded in archives and data packs (one translation unit, set at configure).
find_package(Git QUIET)
set(DYNSYSLAB_GIT_COMMIT "unknown")
set(DYNSYSLAB_GIT_MODIFIED 0)
if(GIT_FOUND)
  execute_process(COMMAND "${GIT_EXECUTABLE}" rev-parse HEAD WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    OUTPUT_VARIABLE _commit OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET RESULT_VARIABLE _commit_result)
  if(_commit_result EQUAL 0)
    set(DYNSYSLAB_GIT_COMMIT "${_commit}")
    execute_process(COMMAND "${GIT_EXECUTABLE}" status --porcelain --untracked-files=no WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
      OUTPUT_VARIABLE _status OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(_status)
      set(DYNSYSLAB_GIT_MODIFIED 1)
    endif()
  endif()
endif()
set_property(SOURCE src/BuildInfo.cpp APPEND PROPERTY COMPILE_DEFINITIONS
  "DYNSYSLAB_SOURCE_COMMIT=\"${DYNSYSLAB_GIT_COMMIT}\"" "DYNSYSLAB_SOURCE_MODIFIED=${DYNSYSLAB_GIT_MODIFIED}"
  "DYNSYSLAB_COMPILER_ID=\"${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}\"" "DYNSYSLAB_BUILD_TYPE=\"$<CONFIG>\"")

add_library(dynsyslab_foundation ${DYNSYSLAB_LIBRARY_KIND}
  src/Models.cpp src/Execution.cpp src/Progress.cpp src/SignalMetrics.cpp src/Npy.cpp src/Json.cpp src/Text.cpp src/FileDigest.cpp src/BuildInfo.cpp src/PortableNormal.cpp src/CurveDistribution.cpp src/OutputPath.cpp
  src/LegacyCsv.cpp src/LegacyCsvImport.cpp
  src/TimeSeriesRecord.cpp src/DataObject.cpp src/Spectrum.cpp src/SpectrumParts.cpp src/Pseudospectrum.cpp src/SpectralRegions.cpp
  src/TimeSeries.cpp src/DelaySampling.cpp src/TimeSeriesOperations.cpp src/Fourier.cpp src/DiscreteFourier.cpp src/Extrema.cpp src/SectionSampling.cpp src/SweepResults.cpp src/SweepPack.cpp src/OrbitLabels.cpp src/SweepOrbitLabels.cpp src/SweepColourData.cpp src/SidecarPack.cpp src/SweepOrbitAlignment.cpp src/ErgodicPartition.cpp src/SweepErgodic.cpp src/SpectrumComparison.cpp src/NumericalDifferentiation.cpp src/NumericalDifferentiationSmoothers.cpp src/FiniteDifferenceStencils.cpp src/TimeSeriesArchive.cpp
  src/Extension.cpp src/ExtensionModels.cpp src/ODE.cpp src/Integrator.cpp src/IntegratorThreads.cpp src/ControllerCallLog.cpp src/IntegratorExplicit.cpp src/IntegratorRadau.cpp src/DimensionalSystem.cpp src/DelayRollout.cpp src/KnownInput.cpp src/InputAffineSensor.cpp src/Hierarchy.cpp
  src/AnalyticExpression.cpp src/AnalyticExpressionText.cpp src/TaylorTape.cpp src/TaylorPeriodMap.cpp src/PeriodMapStatistics.cpp src/ExpressionFunctions.cpp src/VanDerPolCycle.cpp src/EllipticIntegrals.cpp src/PolynomialRoots.cpp src/FunctionExpansion.cpp src/ProductExpansionKernel.cpp src/ExpressionTerms.cpp src/ExpansionDictionary.cpp src/ObservableExpressions.cpp src/OscillatorObservables.cpp src/BasisFunctions.cpp
  src/SpecialFunctions.cpp src/Lauricella.cpp src/QuarticOrbit.cpp src/AnalyticSolution.cpp src/AnalyticHistories.cpp src/PeriodicAnalysis.cpp src/TorusAnalysis.cpp src/CoefficientShift.cpp
  src/AnalyticQuadrature.cpp src/AnalyticDoublePendulum.cpp src/AnalyticModelLimits.cpp src/AnalyticKuramoto.cpp
  src/NeuralKnowledge.cpp src/CoupledKnowledge.cpp src/BubbleKnowledge.cpp
  src/AnalyticHenonHeiles.cpp src/AnalyticOscillators.cpp src/AnalyticRPE.cpp src/AnalyticOtherSystems.cpp
  src/SystemsHarmonic.cpp src/ResearchPapers.cpp src/ResearchPapersExtra.cpp src/ResearchPapersOscillators.cpp src/DynamicalKnowledge.cpp src/SystemCatalog.cpp src/RpeDynamicalKnowledge.cpp src/DoublePendulumKnowledge.cpp
  src/Hankel.cpp src/PathSimplification.cpp src/ObservableDerivative.cpp src/Observable.cpp src/ObservableRepresentation.cpp src/FunctionDomain.cpp src/DomainGrid.cpp src/LaplaceAverage.cpp src/GridFieldArchive.cpp src/RiemannSurface.cpp src/RecordedArchive.cpp src/TimeGridArchive.cpp src/ArchiveCompression.cpp src/System.cpp src/SystemSupport.cpp src/SystemLabels.cpp src/ArchivedDriver.cpp src/Targets.cpp
  src/TrainingDomain.cpp
  src/SystemsBasic.cpp src/SystemsTriangular.cpp src/SystemsMultiwell.cpp src/SystemsIntegrable.cpp src/AnalyticIntegrable.cpp src/AnalyticCelestial.cpp src/SystemsToda.cpp src/AnalyticToda.cpp src/Toda.cpp src/SystemsMechanical.cpp src/SystemsBiological.cpp
  src/SystemsBubble.cpp src/SystemsRPE.cpp src/SystemsRPEBaseline.cpp src/SystemsMarmottant.cpp src/AcousticReceiver.cpp
  src/SystemsReddySzeri.cpp src/SystemsLiu.cpp src/LiuShapeModes.cpp)
dynsyslab_module(dynsyslab_foundation)
# The system catalogue (known eigenfunctions as data, native/catalog/systems/*.json), embedded.
file(GLOB DYNSYSLAB_CATALOG_FILES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/catalog/systems/*.json")
set(DYNSYSLAB_CATALOG_SOURCE "${CMAKE_CURRENT_BINARY_DIR}/generated/SystemCatalogData.cpp")
add_custom_command(OUTPUT "${DYNSYSLAB_CATALOG_SOURCE}"
  COMMAND "${CMAKE_COMMAND}" "-DOUT=${DYNSYSLAB_CATALOG_SOURCE}" "-DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/catalog/systems"
          -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/EmbedCatalog.cmake"
  DEPENDS ${DYNSYSLAB_CATALOG_FILES} "${CMAKE_CURRENT_SOURCE_DIR}/cmake/EmbedCatalog.cmake"
  COMMENT "Embedding the system catalogue")
target_sources(dynsyslab_foundation PRIVATE "${DYNSYSLAB_CATALOG_SOURCE}")
# The default settings (resources/settings) are read from their files when a program runs; this copy serves a program that
# has no files beside it (core/Settings.hpp).
set(DYNSYSLAB_SETTINGS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../resources/settings")
file(GLOB_RECURSE DYNSYSLAB_SETTINGS_FILES CONFIGURE_DEPENDS "${DYNSYSLAB_SETTINGS_DIR}/*.json")
set(DYNSYSLAB_SETTINGS_SOURCE "${CMAKE_CURRENT_BINARY_DIR}/generated/SettingsData.cpp")
add_custom_command(OUTPUT "${DYNSYSLAB_SETTINGS_SOURCE}"
  COMMAND "${CMAKE_COMMAND}" "-DOUT=${DYNSYSLAB_SETTINGS_SOURCE}" "-DSOURCE_DIR=${DYNSYSLAB_SETTINGS_DIR}"
          -DFUNCTION=embeddedSettingsTexts -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/EmbedCatalog.cmake"
  DEPENDS ${DYNSYSLAB_SETTINGS_FILES} "${CMAKE_CURRENT_SOURCE_DIR}/cmake/EmbedCatalog.cmake"
  COMMENT "Embedding the default settings")
target_sources(dynsyslab_foundation PRIVATE "${DYNSYSLAB_SETTINGS_SOURCE}" src/Settings.cpp src/SystemSettings.cpp src/BifurcationMarks.cpp)
find_package(boost_math CONFIG REQUIRED)
find_package(boost_multiprecision CONFIG REQUIRED)
target_link_libraries(dynsyslab_foundation PRIVATE Boost::math)

# Exact geometric analysis is independent of integration, fitting, and archives.
add_library(dynsyslab_math ${DYNSYSLAB_LIBRARY_KIND}
  src/math/Arithmetic.cpp src/math/Topology.cpp src/math/HarmonicAnalysis.cpp src/math/AnalyticFourier.cpp src/math/KeplerFourier.cpp src/math/PeriodicSnapshots.cpp src/math/InvariantProjection.cpp src/math/DiscreteCycles.cpp src/math/CyclicCocycle.cpp
  src/math/DirectScattering.cpp src/math/ReflectionlessScattering.cpp src/math/ScatteringQuery.cpp
  src/math/Resonance.cpp src/math/Distributions.cpp src/math/SpectralFilters.cpp src/math/PeriodicAtlas.cpp src/math/PeriodicChart.cpp src/math/PeriodicClock.cpp src/math/TorusFourier.cpp src/math/PhaseCoverFourier.cpp src/math/TorusClock.cpp src/math/Perturbation.cpp src/math/HamiltonianPerturbation.cpp src/math/TorusQuery.cpp src/math/Query.cpp
  src/math/OrbitIntegrator.cpp src/math/OrbitFamily.cpp src/math/DampedOrbit.cpp src/math/MelnikovTools.cpp src/math/OrbitGramian.cpp src/math/OrbitQuery.cpp
  src/math/EigenvalueLattice.cpp src/math/ShellPacket.cpp src/math/ReebGraph.cpp src/math/SpectralDiagnosticsQuery.cpp
  src/math/ResolventLinearAlgebra.cpp src/math/LaplaceTransform.cpp src/math/KoopmanResolvent.cpp src/math/GeneralizedLaplace.cpp
  src/math/KoopmanFrequencyResponse.cpp src/math/ShellResolvent.cpp src/math/FrequencyGramian.cpp src/math/ResolventQuery.cpp
  src/math/ResolventLeastSquares.cpp src/math/DiscreteResolvent.cpp src/math/PronyIdentification.cpp src/math/ForcedResponseEstimation.cpp
  src/math/IsochronDecomposition.cpp src/math/HarmonicContinuation.cpp src/math/ContractionCheck.cpp src/math/ResolventDataQuery.cpp)
dynsyslab_module(dynsyslab_math)
target_link_libraries(dynsyslab_math PUBLIC dynsyslab_foundation PRIVATE Boost::multiprecision Boost::math)

add_library(dynsyslab_lie ${DYNSYSLAB_LIBRARY_KIND}
  src/lie/Polynomial.cpp src/lie/Closure.cpp src/lie/Structure.cpp src/lie/Query.cpp src/lie/Bounds.cpp
  src/lie/InverseRadius.cpp src/lie/SinusoidalMechanics.cpp)
dynsyslab_module(dynsyslab_lie)
target_link_libraries(dynsyslab_lie PUBLIC dynsyslab_foundation PRIVATE Boost::multiprecision)
if(BUILD_TESTING AND DYNSYSLAB_BUILD_TESTS)
  dynsyslab_tests_begin()
  add_executable(dynsyslab_orbit_labels_tests tests/orbit_labels_tests.cpp)
  target_link_libraries(dynsyslab_orbit_labels_tests PRIVATE dynsyslab_foundation)
  add_test(NAME dynsyslab_orbit_labels_tests COMMAND dynsyslab_orbit_labels_tests)
  add_executable(dynsyslab_curve_distribution_tests tests/curve_distribution_tests.cpp)
  target_link_libraries(dynsyslab_curve_distribution_tests PRIVATE dynsyslab_foundation)
  add_test(NAME dynsyslab_curve_distribution_tests COMMAND dynsyslab_curve_distribution_tests)
  add_executable(dynsyslab_riemann_surface_tests tests/riemann_surface_tests.cpp)
  target_link_libraries(dynsyslab_riemann_surface_tests PRIVATE dynsyslab_foundation)
  add_test(NAME dynsyslab_riemann_surface_tests COMMAND dynsyslab_riemann_surface_tests)
  add_executable(dynsyslab_expression_functions_tests tests/expression_functions_tests.cpp)
  target_link_libraries(dynsyslab_expression_functions_tests PRIVATE dynsyslab_foundation)
  add_test(NAME dynsyslab_expression_functions_tests COMMAND dynsyslab_expression_functions_tests)
  add_executable(dynsyslab_known_input_tests tests/known_input_tests.cpp)
  target_link_libraries(dynsyslab_known_input_tests PRIVATE dynsyslab_foundation)
  add_test(NAME dynsyslab_known_input_tests COMMAND dynsyslab_known_input_tests)
  add_executable(dynsyslab_integrable_system_tests tests/integrable_system_tests.cpp)
  add_executable(dynsyslab_toda_tests tests/toda_tests.cpp)
  target_link_libraries(dynsyslab_toda_tests PRIVATE dynsyslab_foundation)
  add_test(NAME dynsyslab_toda_tests COMMAND dynsyslab_toda_tests)
  add_executable(dynsyslab_resolvent_tools_tests tests/resolvent_tools_tests.cpp)
  target_link_libraries(dynsyslab_resolvent_tools_tests PRIVATE dynsyslab_math)
  add_test(NAME dynsyslab_resolvent_tools_tests COMMAND dynsyslab_resolvent_tools_tests)
  add_executable(dynsyslab_resolvent_data_tests tests/resolvent_data_tests.cpp)
  target_link_libraries(dynsyslab_resolvent_data_tests PRIVATE dynsyslab_math)
  add_test(NAME dynsyslab_resolvent_data_tests COMMAND dynsyslab_resolvent_data_tests)
  add_executable(dynsyslab_orbit_tools_tests tests/orbit_tools_tests.cpp)
  target_link_libraries(dynsyslab_orbit_tools_tests PRIVATE dynsyslab_math)
  add_test(NAME dynsyslab_orbit_tools_tests COMMAND dynsyslab_orbit_tools_tests)
  add_executable(dynsyslab_spectral_diagnostics_tests tests/spectral_diagnostics_tests.cpp)
  target_link_libraries(dynsyslab_spectral_diagnostics_tests PRIVATE dynsyslab_math)
  add_test(NAME dynsyslab_spectral_diagnostics_tests COMMAND dynsyslab_spectral_diagnostics_tests)
  add_executable(dynsyslab_torus_analysis_tests tests/torus_analysis_tests.cpp)
  add_executable(dynsyslab_inverse_scattering_tests tests/inverse_scattering_tests.cpp)
  target_link_libraries(dynsyslab_inverse_scattering_tests PRIVATE dynsyslab_math)
  add_test(NAME dynsyslab_inverse_scattering_tests COMMAND dynsyslab_inverse_scattering_tests)
  target_link_libraries(dynsyslab_torus_analysis_tests PRIVATE dynsyslab_math)
  add_test(NAME dynsyslab_torus_analysis_tests COMMAND dynsyslab_torus_analysis_tests)
  target_link_libraries(dynsyslab_integrable_system_tests PRIVATE dynsyslab_foundation)
  add_test(NAME dynsyslab_integrable_system_tests COMMAND dynsyslab_integrable_system_tests)
  add_executable(dynsyslab_math_tests tests/math_tests.cpp)
  add_executable(dynsyslab_torus_clock_tests tests/torus_clock_tests.cpp)
  target_link_libraries(dynsyslab_torus_clock_tests PRIVATE dynsyslab_math)
  add_test(NAME dynsyslab_torus_clock_tests COMMAND dynsyslab_torus_clock_tests)
  add_executable(dynsyslab_discrete_cycle_tests tests/discrete_cycle_tests.cpp)
  target_link_libraries(dynsyslab_discrete_cycle_tests PRIVATE dynsyslab_math)
  add_test(NAME dynsyslab_discrete_cycle_tests COMMAND dynsyslab_discrete_cycle_tests)
  target_link_libraries(dynsyslab_math_tests PRIVATE dynsyslab_math)
  add_test(NAME dynsyslab_math_tests COMMAND dynsyslab_math_tests)
  add_executable(dynsyslab_spectral_filter_tests tests/spectral_filter_tests.cpp)
  add_executable(dynsyslab_periodic_clock_tests tests/periodic_clock_tests.cpp)
  target_link_libraries(dynsyslab_periodic_clock_tests PRIVATE dynsyslab_math)
  add_test(NAME dynsyslab_periodic_clock_tests COMMAND dynsyslab_periodic_clock_tests)
  target_link_libraries(dynsyslab_spectral_filter_tests PRIVATE dynsyslab_math)
  add_test(NAME dynsyslab_spectral_filter_tests COMMAND dynsyslab_spectral_filter_tests)
  add_executable(dynsyslab_multiwell_system_tests tests/multiwell_system_tests.cpp)
  target_link_libraries(dynsyslab_multiwell_system_tests PRIVATE dynsyslab_foundation)
  add_test(NAME dynsyslab_multiwell_system_tests COMMAND dynsyslab_multiwell_system_tests)
  add_executable(dynsyslab_lie_tests tests/lie_tests.cpp)
  target_link_libraries(dynsyslab_lie_tests PRIVATE dynsyslab_lie)
  add_test(NAME dynsyslab_lie_tests COMMAND dynsyslab_lie_tests)
  add_executable(dynsyslab_sinusoidal_closure_tests tests/sinusoidal_closure_tests.cpp)
  target_link_libraries(dynsyslab_sinusoidal_closure_tests PRIVATE dynsyslab_lie)
  add_test(NAME dynsyslab_sinusoidal_closure_tests COMMAND dynsyslab_sinusoidal_closure_tests)
endif()

dynsyslab_tests_end()
add_library(dynsyslab_delay ${DYNSYSLAB_LIBRARY_KIND} src/Delay.cpp
  src/AnalyticDelay.cpp src/DelayExponential.cpp src/DelayResearch.cpp)
dynsyslab_module(dynsyslab_delay)
target_link_libraries(dynsyslab_delay PUBLIC dynsyslab_foundation PRIVATE Boost::math Boost::multiprecision)

add_library(dynsyslab_lattice ${DYNSYSLAB_LIBRARY_KIND} src/Lattice.cpp src/LatticeResearch.cpp)
dynsyslab_module(dynsyslab_lattice)
target_link_libraries(dynsyslab_lattice PUBLIC dynsyslab_foundation)

# One-dimensional maps and their library systems (core/IntervalMaps.hpp, IntervalMapSystems.hpp): docs/architecture/INTERVAL_MAPS.md
add_library(dynsyslab_maps ${DYNSYSLAB_LIBRARY_KIND} src/IntervalMaps.cpp src/IntervalMapCatalogue.cpp src/IntervalMapSystems.cpp src/DiscreteMaps.cpp src/DiscreteMapSystems.cpp)
dynsyslab_module(dynsyslab_maps)
target_link_libraries(dynsyslab_maps PUBLIC dynsyslab_foundation)

add_library(dynsyslab_pde ${DYNSYSLAB_LIBRARY_KIND} src/PDE.cpp src/PDEAdaptive.cpp src/PDEParallel.cpp src/AnalyticHeat.cpp src/HeatResearch.cpp
  src/PDEHaloExchange.cpp src/PDEAdaptivePartition.cpp)
dynsyslab_module(dynsyslab_pde)
target_link_libraries(dynsyslab_pde PUBLIC dynsyslab_foundation)
if(DYNSYSLAB_WITH_MPI)
  find_package(MPI REQUIRED COMPONENTS CXX)
  target_sources(dynsyslab_pde PRIVATE src/PDEHaloExchangeMpi.cpp)
  target_link_libraries(dynsyslab_pde PUBLIC MPI::MPI_CXX)
else()
  target_sources(dynsyslab_pde PRIVATE src/PDEHaloExchangeNoMpi.cpp)
endif()

if(DYNSYSLAB_ENABLE_ARCHIVE_IO)
  find_package(LibArchive REQUIRED)
  if(MSVC AND DEFINED VCPKG_INSTALLED_DIR AND DEFINED VCPKG_TARGET_TRIPLET)
    set(_dsl_archive_root "${VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}")
    set_property(TARGET LibArchive::LibArchive PROPERTY IMPORTED_CONFIGURATIONS
      "DEBUG;RELEASE;RELWITHDEBINFO;MINSIZEREL")
    set_target_properties(LibArchive::LibArchive PROPERTIES
      IMPORTED_LOCATION_DEBUG "${_dsl_archive_root}/debug/lib/archive.lib"
      IMPORTED_LOCATION_RELEASE "${_dsl_archive_root}/lib/archive.lib"
      IMPORTED_LOCATION_RELWITHDEBINFO "${_dsl_archive_root}/lib/archive.lib"
      IMPORTED_LOCATION_MINSIZEREL "${_dsl_archive_root}/lib/archive.lib")
    unset(_dsl_archive_root)
  endif()
  target_sources(dynsyslab_foundation PRIVATE src/Npz.cpp)
  target_link_libraries(dynsyslab_foundation PUBLIC LibArchive::LibArchive)
  target_compile_definitions(dynsyslab_foundation PUBLIC DYNSYSLAB_ARCHIVE_IO=1)
else()
  target_sources(dynsyslab_foundation PRIVATE src/NpzUnavailable.cpp)
endif()

if(DYNSYSLAB_ENABLE_SUNDIALS)
  find_package(SUNDIALS CONFIG REQUIRED)
  target_sources(dynsyslab_foundation PRIVATE src/IntegratorSundials.cpp)
  if(TARGET SUNDIALS::cvode_shared)
    target_link_libraries(dynsyslab_foundation PUBLIC SUNDIALS::cvode_shared
      SUNDIALS::nvecserial_shared SUNDIALS::sunmatrixdense_shared
      SUNDIALS::sunlinsoldense_shared)
  else()
    target_link_libraries(dynsyslab_foundation PUBLIC SUNDIALS::cvode_static
      SUNDIALS::nvecserial_static SUNDIALS::sunmatrixdense_static
      SUNDIALS::sunlinsoldense_static)
  endif()
  target_compile_definitions(dynsyslab_foundation PUBLIC DYNSYSLAB_SUNDIALS=1)
else()
  target_sources(dynsyslab_foundation PRIVATE src/IntegratorSundialsUnavailable.cpp)
endif()

add_library(dynsyslab_eigenfunctions ${DYNSYSLAB_LIBRARY_KIND}
  src/SpectrumArchive.cpp
  src/ExpansionProjection.cpp src/FunctionInterpolation.cpp src/ScatteredInterpolants.cpp src/SpectralDictionary.cpp src/KoopmanCompressionSerialization.cpp src/EigenfunctionFit.cpp src/PolynomialBasis.cpp src/KnownEigenfunctions.cpp src/EigenfunctionLibrary.cpp src/PowerSeries.cpp src/TwistedExpansion.cpp src/EquilibriumSeries.cpp src/ComplexContinuation.cpp
  src/PolynomialEigenfunctionConstruction.cpp)
dynsyslab_module(dynsyslab_eigenfunctions)
target_link_libraries(dynsyslab_eigenfunctions PUBLIC dynsyslab_foundation)

if(DYNSYSLAB_ENABLE_LINALG)
  find_package(Eigen3 CONFIG REQUIRED)
  if(NOT DYNSYSLAB_EIGEN_COMPILE_JOBS MATCHES "^[1-9][0-9]*$")
    message(FATAL_ERROR "DYNSYSLAB_EIGEN_COMPILE_JOBS must be a positive integer")
  endif()
  set_property(GLOBAL APPEND PROPERTY JOB_POOLS
    dynsyslab_eigen_compile=${DYNSYSLAB_EIGEN_COMPILE_JOBS})

  # The numerics are three modules, each under the Windows limit of 65535 exported symbols per DLL (LNK1189):
  # dynsyslab_numerics_core (dense linear algebra), dynsyslab_linear_systems (the classical linear-systems kernels) and
  # dynsyslab_cascade (below). dynsyslab_numerics names the first two together, so dependents link one target.
  add_library(dynsyslab_numerics_core ${DYNSYSLAB_LIBRARY_KIND}
    src/EigenNumericsSvd.cpp src/EigenNumericsLeastSquaresReal.cpp src/EigenNumericsStreamingQr.cpp
    src/EigenNumericsLeastSquaresComplex.cpp src/NonlinearLeastSquares.cpp
    src/EigenNumericsNormalEquations.cpp
    src/EigenNumericsNullspace.cpp src/EigenNumericsComplexSpectrum.cpp
    src/EigenNumericsEigen.cpp src/EigenNumericsControl.cpp
    src/EigenNumericsControlFinite.cpp
    src/EigenNumericsMatrixFunctions.cpp src/EigenNumericsDiscreteGramian.cpp src/EigenNumericsHermitian.cpp
    src/EigenNumericsProductReal.cpp src/EigenNumericsProductComplex.cpp
    # The state-space model and the one Lyapunov/Stein solver, which the Gramians above also use.
    src/EigenNumericsStateSpace.cpp)
  dynsyslab_eigen_module(dynsyslab_numerics_core)
  target_link_libraries(dynsyslab_numerics_core PUBLIC dynsyslab_maps)
  add_library(dynsyslab_linear_systems ${DYNSYSLAB_LIBRARY_KIND}
    # Classical linear-systems kernels (core/StateSpace.hpp, BalancedTruncation.hpp,
    # SystemStructure.hpp, ControlDesign.hpp, SystemNorms.hpp): docs/architecture/LINEAR_SYSTEMS_TOOLKIT.md
    src/EigenNumericsStateSpaceSimulation.cpp
    src/EigenNumericsBalancedTruncation.cpp src/EigenNumericsSystemStructure.cpp
    src/EigenNumericsControlDesign.cpp src/EigenNumericsSystemNorms.cpp src/LoopMargins.cpp src/FrequencyResponseFit.cpp src/LoopAnalysis.cpp
    src/TransferFunction.cpp)
  dynsyslab_eigen_module(dynsyslab_linear_systems)
  target_link_libraries(dynsyslab_linear_systems PUBLIC dynsyslab_numerics_core)
  add_library(dynsyslab_numerics INTERFACE)
  target_link_libraries(dynsyslab_numerics INTERFACE dynsyslab_numerics_core dynsyslab_linear_systems)
  target_link_libraries(dynsyslab_eigenfunctions PRIVATE dynsyslab_numerics)  # equilibrium series
  # Period maps, cascades, renormalization and the validated certificates (core/MapCascade.hpp, ForcedPeriodicOrbits.hpp,
  # FamilyCertificate.hpp, CertifiedJets.hpp, ...).
  add_library(dynsyslab_cascade ${DYNSYSLAB_LIBRARY_KIND}
    src/MapCascade.cpp src/MapFamilyStep.cpp src/RenormalizationModes.cpp src/HalfPeriodMap.cpp src/HomoclinicTangency.cpp
    src/ForcedPeriodicOrbits.cpp src/ForcedCycleFields.cpp src/ForcedOrbitShooting.cpp src/TorusSections.cpp src/OrbitBranches.cpp src/AttractorGraph.cpp src/DiagramCascades.cpp src/FlipCascade.cpp src/FlipCascadeSupport.cpp src/FlipLattice.cpp src/FlipSlopes.cpp src/CascadeAnalysis.cpp
    src/CoveringRelations.cpp src/CrossedForm.cpp src/HorseshoeSearch.cpp
    src/ComplexTaylorModel.cpp src/ComplexPeriodMap.cpp src/ComplexRenormalization.cpp src/ForwardChart.cpp src/ForwardChartSlab.cpp src/ForwardChartCritical.cpp src/FamilyCertificate.cpp src/FamilyCritical.cpp src/FamilyDefect.cpp src/FamilySlab.cpp
    src/ValidatedOscillator.cpp src/CascadeCertificate.cpp src/CascadeGraph.cpp src/CascadeIsolation.cpp src/UniversalAmplitudes.cpp src/UniversalJets.cpp src/CertifiedRenormalization.cpp src/certify/FixedPointCache.cpp src/CertifiedCone.cpp src/CertifiedConeSecond.cpp src/CertifiedJets.cpp src/CertifiedManifold.cpp src/CertifiedClassM.cpp src/ClassMLanding.cpp src/ClassMBoundPeriod.cpp src/RenormalizationSpectrum.cpp src/RenormalizationClasses.cpp src/RenormalizationCollocation.cpp src/CertifiedFlips.cpp src/CertifiedBranch.cpp src/CertifiedSaddle.cpp src/CertifiedSaddleBox.cpp
    src/BubbleTwist.cpp src/MorseSmaleBlocks.cpp src/MorseSmaleGraph.cpp src/MorseSmaleSlices.cpp src/MorseSmaleCenter.cpp src/MorseSmaleMovingSink.cpp src/OuterCoverGraph.cpp src/OuterCoverBounds.cpp src/OuterCoverIterate.cpp src/HalfPeriodCover.cpp src/SlicedCover.cpp src/SlicedCoverFrames.cpp
    src/FeigenbaumFixedPoint.cpp src/ForcedRenormalization.cpp
    src/StroboscopicEnsemble.cpp src/ErgodicQuotientEmbedding.cpp src/IntervalTransfer.cpp src/IntervalEntropy.cpp src/OrbitStatistics.cpp
    src/IntervalJet.cpp src/OscillatorJets.cpp src/FlipCurveSystem.cpp src/FlipCurveAffine.cpp src/CertifiedFlipCurves.cpp src/FlipCurveCover.cpp
    src/FourierModel.cpp src/HillFlipNumerics.cpp src/HillFlipProof.cpp)
  dynsyslab_eigen_module(dynsyslab_cascade)
  target_link_libraries(dynsyslab_cascade PUBLIC dynsyslab_maps dynsyslab_numerics)
  # Teaching figures and the predicted bifurcation diagram (core/TeachingGallery.hpp, BifurcationPrediction.hpp):
  # docs/architecture/TEACHING_GALLERY.md. Its own module for the same export limit.
  add_library(dynsyslab_gallery ${DYNSYSLAB_LIBRARY_KIND}
    src/gallery/TeachingGallery.cpp src/gallery/GalleryGeneral.cpp src/gallery/GalleryMaps.cpp
    src/gallery/GalleryRenormalization.cpp src/gallery/GalleryPlanar.cpp src/gallery/GalleryKoopman.cpp
    src/gallery/GalleryAlgebraic.cpp
    src/gallery/GalleryPrediction.cpp src/BifurcationPrediction.cpp)
  dynsyslab_eigen_module(dynsyslab_gallery)
  target_link_libraries(dynsyslab_gallery PUBLIC dynsyslab_cascade)
  # Attractor and periodic-orbit census of period maps, band merges with Lyapunov exponents (docs/architecture/ORBIT_CENSUS.md).
  # Its own module, for the Windows limit of 65535 exported symbols per DLL.
  add_library(dynsyslab_orbit_census ${DYNSYSLAB_LIBRARY_KIND}
    src/AttractorCensus.cpp src/PeriodicOrbitCensus.cpp src/StableWindows.cpp src/BandMergeLyapunov.cpp
    src/BifurcationCurves.cpp src/ParameterAtlas.cpp)
  dynsyslab_module(dynsyslab_orbit_census)
  target_link_libraries(dynsyslab_orbit_census PUBLIC dynsyslab_cascade)
  # Transfer operators on chosen function spaces (core/TransferOperator.hpp): docs/architecture/TRANSFER_OPERATORS.md.
  # Its own module, for the same export limit.
  add_library(dynsyslab_transfer ${DYNSYSLAB_LIBRARY_KIND}
    src/TransferMaps.cpp src/TransferSpectrum.cpp src/TransferGalerkin.cpp src/TransferUlam.cpp src/CycleExpansion.cpp)
  dynsyslab_eigen_module(dynsyslab_transfer)
  target_link_libraries(dynsyslab_transfer PUBLIC dynsyslab_maps dynsyslab_cascade)
  # Poincare return maps and cascades of autonomous flows (core/PoincareCascade.hpp): docs/architecture/POINCARE_CASCADES.md.
  # Its own module for the same export limit.
  add_library(dynsyslab_poincare ${DYNSYSLAB_LIBRARY_KIND} src/PoincareReturnMap.cpp src/PoincareCascade.cpp)
  dynsyslab_module(dynsyslab_poincare)
  target_link_libraries(dynsyslab_poincare PUBLIC dynsyslab_maps dynsyslab_cascade)
  # Certificate covers, design and the Huberman-Rudnick constants (core/CertificateCover.hpp, CertificateDesign.hpp,
  # FamilyItems.hpp, HrConstants.hpp): docs/architecture/CERTIFICATE_COVER.md. Its own module for the same DLL limit.
  add_library(dynsyslab_certify ${DYNSYSLAB_LIBRARY_KIND}
    src/CertificateCover.cpp src/ForwardChartOracle.cpp src/FamilyDesign.cpp src/FamilyItems.cpp src/HrConstants.cpp
    src/LevelFrames.cpp src/LevelFrameAnalysis.cpp src/PlanarBox.cpp src/Q2Constants.cpp src/UniversalSpectrum.cpp
    src/quotient/KoenigsMap.cpp src/quotient/KoenigsDisc.cpp src/quotient/GalerkinMatrix.cpp src/quotient/ApproximatePair.cpp
    src/quotient/RadiiPolynomial.cpp src/quotient/QuotientSpectrum.cpp src/certify/WideFixedPoint.cpp)
  dynsyslab_module(dynsyslab_certify)
  target_link_libraries(dynsyslab_certify PUBLIC dynsyslab_maps dynsyslab_cascade dynsyslab_connection PRIVATE Boost::multiprecision)
  if(BUILD_TESTING AND DYNSYSLAB_BUILD_TESTS)
    dynsyslab_tests_begin()
    foreach(item forced_periodic_orbits torus_sections orbit_branches stable_windows bifurcation_marks attractor_graph josephson_bias ergodic_partition interval_ergodic_theory)
      add_executable(dynsyslab_${item}_tests tests/${item}_tests.cpp)
      target_link_libraries(dynsyslab_${item}_tests PRIVATE dynsyslab_foundation dynsyslab_cascade dynsyslab_orbit_census)
      add_test(NAME dynsyslab_${item}_tests COMMAND dynsyslab_${item}_tests)
    endforeach()
    add_executable(dynsyslab_sweep_colour_data_tests tests/sweep_colour_data_tests.cpp)
    target_link_libraries(dynsyslab_sweep_colour_data_tests PRIVATE dynsyslab_foundation)
    add_test(NAME dynsyslab_sweep_colour_data_tests COMMAND dynsyslab_sweep_colour_data_tests)
    add_executable(dynsyslab_certificate_cover_tests tests/certificate_cover_tests.cpp)
    target_link_libraries(dynsyslab_certificate_cover_tests PRIVATE dynsyslab_foundation dynsyslab_certify)
    add_test(NAME dynsyslab_certificate_cover_tests COMMAND dynsyslab_certificate_cover_tests)
    add_executable(dynsyslab_level_frames_tests tests/level_frames_tests.cpp)
    target_link_libraries(dynsyslab_level_frames_tests PRIVATE dynsyslab_foundation dynsyslab_certify)
    add_test(NAME dynsyslab_level_frames_tests COMMAND dynsyslab_level_frames_tests)
    add_executable(dynsyslab_hr_constants_tests tests/hr_constants_tests.cpp)
    target_link_libraries(dynsyslab_hr_constants_tests PRIVATE dynsyslab_foundation dynsyslab_certify)
    add_test(NAME dynsyslab_hr_constants_tests COMMAND dynsyslab_hr_constants_tests)
    add_executable(dynsyslab_planar_box_tests tests/planar_box_tests.cpp)
    target_link_libraries(dynsyslab_planar_box_tests PRIVATE dynsyslab_foundation dynsyslab_certify)
    add_test(NAME dynsyslab_planar_box_tests COMMAND dynsyslab_planar_box_tests)
    add_executable(dynsyslab_quotient_spectrum_tests tests/quotient_spectrum_tests.cpp)
    target_link_libraries(dynsyslab_quotient_spectrum_tests PRIVATE dynsyslab_foundation dynsyslab_certify Boost::multiprecision)
    add_executable(dynsyslab_wide_fixed_point_tests tests/wide_fixed_point_tests.cpp)
    target_link_libraries(dynsyslab_wide_fixed_point_tests PRIVATE dynsyslab_foundation dynsyslab_certify Boost::multiprecision)
    add_test(NAME dynsyslab_wide_fixed_point_tests COMMAND dynsyslab_wide_fixed_point_tests)
    set_tests_properties(dynsyslab_wide_fixed_point_tests PROPERTIES TIMEOUT 3600)
    add_test(NAME dynsyslab_quotient_spectrum_tests COMMAND dynsyslab_quotient_spectrum_tests)
    set_tests_properties(dynsyslab_quotient_spectrum_tests PROPERTIES TIMEOUT 3600)
    add_executable(dynsyslab_q2_constants_tests tests/q2_constants_tests.cpp)
    target_link_libraries(dynsyslab_q2_constants_tests PRIVATE dynsyslab_foundation dynsyslab_certify)
    add_test(NAME dynsyslab_q2_constants_tests COMMAND dynsyslab_q2_constants_tests)
    add_executable(dynsyslab_transfer_operator_tests tests/transfer_operator_tests.cpp)
    target_link_libraries(dynsyslab_transfer_operator_tests PRIVATE dynsyslab_foundation dynsyslab_transfer)
    add_test(NAME dynsyslab_transfer_operator_tests COMMAND dynsyslab_transfer_operator_tests)
    add_executable(dynsyslab_poincare_cascade_tests tests/poincare_cascade_tests.cpp)
    target_link_libraries(dynsyslab_poincare_cascade_tests PRIVATE dynsyslab_foundation dynsyslab_poincare)
    add_test(NAME dynsyslab_poincare_cascade_tests COMMAND dynsyslab_poincare_cascade_tests)
    add_executable(dynsyslab_covering_relations_tests tests/covering_relations_tests.cpp)
    target_link_libraries(dynsyslab_covering_relations_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_covering_relations_tests COMMAND dynsyslab_covering_relations_tests)
    add_executable(dynsyslab_crossed_form_failfast_tests tests/crossed_form_failfast_tests.cpp)
    target_link_libraries(dynsyslab_crossed_form_failfast_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_crossed_form_failfast_tests COMMAND dynsyslab_crossed_form_failfast_tests)
    add_executable(dynsyslab_progress_tests tests/progress_tests.cpp)
    target_link_libraries(dynsyslab_progress_tests PRIVATE dynsyslab_foundation)
    add_test(NAME dynsyslab_progress_tests COMMAND dynsyslab_progress_tests)
    add_executable(dynsyslab_map_renormalization_tests tests/map_renormalization_tests.cpp)
    target_link_libraries(dynsyslab_map_renormalization_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_map_renormalization_tests COMMAND dynsyslab_map_renormalization_tests)
    add_executable(dynsyslab_period_map_statistics_tests tests/period_map_statistics_tests.cpp)
    target_link_libraries(dynsyslab_period_map_statistics_tests PRIVATE dynsyslab_foundation dynsyslab_orbit_census)
    add_test(NAME dynsyslab_period_map_statistics_tests COMMAND dynsyslab_period_map_statistics_tests)
    set_tests_properties(dynsyslab_period_map_statistics_tests PROPERTIES TIMEOUT 300)
    add_executable(dynsyslab_cascade_crossover_tests tests/cascade_crossover_tests.cpp)
    target_link_libraries(dynsyslab_cascade_crossover_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_cascade_crossover_tests COMMAND dynsyslab_cascade_crossover_tests)
    add_executable(dynsyslab_homoclinic_tangency_tests tests/homoclinic_tangency_tests.cpp)
    target_link_libraries(dynsyslab_homoclinic_tangency_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_homoclinic_tangency_tests COMMAND dynsyslab_homoclinic_tangency_tests)
    add_executable(dynsyslab_teaching_gallery_tests tests/teaching_gallery_tests.cpp)
    target_link_libraries(dynsyslab_teaching_gallery_tests PRIVATE dynsyslab_foundation dynsyslab_gallery)
    add_test(NAME dynsyslab_teaching_gallery_tests COMMAND dynsyslab_teaching_gallery_tests)
    add_executable(dynsyslab_validated_oscillator_tests tests/validated_oscillator_tests.cpp)
    target_link_libraries(dynsyslab_validated_oscillator_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_validated_oscillator_tests COMMAND dynsyslab_validated_oscillator_tests)
    add_executable(dynsyslab_complex_period_map_tests tests/complex_period_map_tests.cpp)
    target_link_libraries(dynsyslab_complex_period_map_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_complex_period_map_tests COMMAND dynsyslab_complex_period_map_tests)
    add_executable(dynsyslab_forward_chart_tests tests/forward_chart_tests.cpp)
    target_link_libraries(dynsyslab_forward_chart_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_forward_chart_tests COMMAND dynsyslab_forward_chart_tests)
    add_executable(dynsyslab_family_certificate_tests tests/family_certificate_tests.cpp)
    target_link_libraries(dynsyslab_family_certificate_tests PRIVATE dynsyslab_foundation dynsyslab_cascade dynsyslab_certify)
    add_test(NAME dynsyslab_family_certificate_tests COMMAND dynsyslab_family_certificate_tests)
    add_executable(dynsyslab_cascade_certificate_tests tests/cascade_certificate_tests.cpp)
    target_link_libraries(dynsyslab_cascade_certificate_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_cascade_certificate_tests COMMAND dynsyslab_cascade_certificate_tests)
    set_tests_properties(dynsyslab_cascade_certificate_tests PROPERTIES TIMEOUT 3600)
    add_executable(dynsyslab_certified_jets_tests tests/certified_jets_tests.cpp)
    target_link_libraries(dynsyslab_certified_jets_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_certified_jets_tests COMMAND dynsyslab_certified_jets_tests)
    add_executable(dynsyslab_class_m_tests tests/class_m_tests.cpp)
    target_link_libraries(dynsyslab_class_m_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_class_m_tests COMMAND dynsyslab_class_m_tests)
    set_tests_properties(dynsyslab_class_m_tests PROPERTIES TIMEOUT 1800)
    add_executable(dynsyslab_certified_cone_tests tests/certified_cone_tests.cpp)
    target_link_libraries(dynsyslab_certified_cone_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    # Provenance of the cone-rate output (research/pendulum-atlas/hr_constants/cone_rates.out): the SHA-256 of a manifest of
    # the SHA-256 of every source file the cone certificate depends on, fixed at configure (a change to one of them
    # reconfigures). The test prints it with the build commit; tools/hr/emit_hr_constants.py recomputes it.
    set(DYNSYSLAB_CONE_SOURCES src/CertifiedCone.cpp src/CertifiedConeSecond.cpp src/certify/ConeInternals.hpp
        src/certify/Certificates.hpp src/certify/PairSeries.hpp src/certify/BallSeries.hpp src/certify/BallAlgebra.hpp
        src/certify/DDInterval.hpp src/certify/RenormalizationBall.hpp src/certify/FixedPointCertificate.hpp
        include/dynsyslab/numerics/Interval.hpp include/dynsyslab/numerics/DoubleDouble.hpp)
    set(_cone_manifest "")
    foreach(_f IN LISTS DYNSYSLAB_CONE_SOURCES)
      file(SHA256 "${CMAKE_CURRENT_SOURCE_DIR}/${_f}" _h)
      string(APPEND _cone_manifest "${_f} ${_h}\n")
      set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/${_f}")
    endforeach()
    string(SHA256 DYNSYSLAB_CONE_SOURCE_SHA256 "${_cone_manifest}")
    string(REPLACE ";" "," _cone_files "${DYNSYSLAB_CONE_SOURCES}")
    target_compile_definitions(dynsyslab_certified_cone_tests PRIVATE
      "DYNSYSLAB_CONE_SOURCE_SHA256=\"${DYNSYSLAB_CONE_SOURCE_SHA256}\"" "DYNSYSLAB_CONE_SOURCE_FILES=\"${_cone_files}\"")
    add_test(NAME dynsyslab_certified_cone_tests COMMAND dynsyslab_certified_cone_tests)
    add_executable(dynsyslab_fixed_point_cache_tests tests/fixed_point_cache_tests.cpp)
    target_link_libraries(dynsyslab_fixed_point_cache_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_fixed_point_cache_tests COMMAND dynsyslab_fixed_point_cache_tests)
    add_executable(dynsyslab_stroboscopic_ensemble_tests tests/stroboscopic_ensemble_tests.cpp)
    target_link_libraries(dynsyslab_stroboscopic_ensemble_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_stroboscopic_ensemble_tests COMMAND dynsyslab_stroboscopic_ensemble_tests)
    add_executable(dynsyslab_flip_curve_tests tests/flip_curve_tests.cpp)
    target_link_libraries(dynsyslab_flip_curve_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_flip_curve_tests COMMAND dynsyslab_flip_curve_tests)
    add_executable(dynsyslab_certified_saddle_tests tests/certified_saddle_tests.cpp)
    target_link_libraries(dynsyslab_certified_saddle_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_certified_saddle_tests COMMAND dynsyslab_certified_saddle_tests)
    add_executable(dynsyslab_bubble_twist_tests tests/bubble_twist_tests.cpp)
    target_link_libraries(dynsyslab_bubble_twist_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_bubble_twist_tests COMMAND dynsyslab_bubble_twist_tests)
    add_executable(dynsyslab_morse_smale_tests tests/morse_smale_tests.cpp)
    target_link_libraries(dynsyslab_morse_smale_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_morse_smale_tests COMMAND dynsyslab_morse_smale_tests)
    add_executable(dynsyslab_outer_cover_tests tests/outer_cover_tests.cpp)
    target_link_libraries(dynsyslab_outer_cover_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_outer_cover_tests COMMAND dynsyslab_outer_cover_tests)
    add_executable(dynsyslab_half_period_cover_tests tests/half_period_cover_tests.cpp)
    target_link_libraries(dynsyslab_half_period_cover_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_half_period_cover_tests COMMAND dynsyslab_half_period_cover_tests)
    add_executable(dynsyslab_sliced_cover_tests tests/sliced_cover_tests.cpp)
    target_link_libraries(dynsyslab_sliced_cover_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_sliced_cover_tests COMMAND dynsyslab_sliced_cover_tests)
    add_executable(dynsyslab_renormalization_tests tests/renormalization_tests.cpp)
    target_link_libraries(dynsyslab_renormalization_tests PRIVATE dynsyslab_foundation dynsyslab_cascade)
    add_test(NAME dynsyslab_renormalization_tests COMMAND dynsyslab_renormalization_tests)
  endif()
  # The global connection between the area-preserving and the dissipative period-doubling fixed points (conjecture C1):
  # bivariate ball arithmetic and planar renormalization of any Jacobian. docs/architecture/GLOBAL_CONNECTION.md
  dynsyslab_tests_end()
  add_library(dynsyslab_connection ${DYNSYSLAB_LIBRARY_KIND}
    src/connection/BiBall.cpp src/connection/BiBallCompose.cpp src/connection/PlanarRenormalization.cpp
    src/connection/PlanarFixedPoint.cpp src/connection/PlanarCertificate.cpp
    src/connection/PlanarSpectrum.cpp src/connection/GlobalConnection.cpp src/connection/PlanarConnection.cpp
    src/connection/ConnectionShooting.cpp src/connection/SpectralCount.cpp
    src/connection/ConservativeCertificate.cpp src/connection/RenormalizationSecond.cpp
    src/connection/ProjectionCoefficient.cpp)
  dynsyslab_eigen_module(dynsyslab_connection)
  target_link_libraries(dynsyslab_connection PUBLIC dynsyslab_foundation)
  if(BUILD_TESTING AND DYNSYSLAB_BUILD_TESTS)
    dynsyslab_tests_begin()
    add_executable(dynsyslab_universal_spectrum_tests tests/universal_spectrum_tests.cpp)
    target_link_libraries(dynsyslab_universal_spectrum_tests PRIVATE dynsyslab_certify)
    add_test(NAME dynsyslab_universal_spectrum_tests COMMAND dynsyslab_universal_spectrum_tests)
    add_executable(dynsyslab_connection_tests tests/connection_tests.cpp tests/connection_explore.cpp)
    target_link_libraries(dynsyslab_connection_tests PRIVATE dynsyslab_connection)
    add_test(NAME dynsyslab_connection_tests COMMAND dynsyslab_connection_tests)
  endif()
  # Rigorous enclosure of the renormalized iterates R^k F of 3-D Henon-like maps (NDIM section 6, item 3; n-variable ball
  # arithmetic and the split-free step of NDIM 3.1). docs/architecture/RK_ENCLOSURE.md
  dynsyslab_tests_end()
  add_library(dynsyslab_ndim ${DYNSYSLAB_LIBRARY_KIND}
    src/ndim/PolyBall.cpp src/ndim/PolyBallCompose.cpp src/ndim/RkFloat.cpp src/ndim/RkStep.cpp src/ndim/RkDiagnostics.cpp)
  dynsyslab_eigen_module(dynsyslab_ndim)
  target_link_libraries(dynsyslab_ndim PUBLIC dynsyslab_foundation)
  if(BUILD_TESTING AND DYNSYSLAB_BUILD_TESTS)
    dynsyslab_tests_begin()
    add_executable(dynsyslab_ndim_enclosure_tests tests/ndim_enclosure_tests.cpp)
    target_link_libraries(dynsyslab_ndim_enclosure_tests PRIVATE dynsyslab_ndim)
    add_test(NAME dynsyslab_ndim_enclosure_tests COMMAND dynsyslab_ndim_enclosure_tests)
    add_executable(dynsyslab_ndim_route_a_dd tests/ndim_route_a_dd.cpp)   # experiment, not a test
  endif()
  # The criticality ladder: g_z for z = 2, 4, 6, their unstable spectra, the crossover connections and the tricritical
  # crossover scaling (core/criticality/CriticalityLadder.hpp). docs/architecture/CRITICALITY_LADDER.md
  dynsyslab_tests_end()
  add_library(dynsyslab_criticality ${DYNSYSLAB_LIBRARY_KIND}
    src/criticality/LadderSupport.cpp src/criticality/LadderChebyshev.cpp src/criticality/CriticalFixedPoint.cpp src/criticality/CriticalConnection.cpp
    src/criticality/CrossoverFamilies.cpp src/criticality/KneadingCertificate.cpp)
  dynsyslab_eigen_module(dynsyslab_criticality)
  target_link_libraries(dynsyslab_criticality PUBLIC dynsyslab_cascade dynsyslab_connection)
  if(BUILD_TESTING AND DYNSYSLAB_BUILD_TESTS)
    dynsyslab_tests_begin()
    add_executable(dynsyslab_criticality_ladder_tests tests/criticality_ladder_tests.cpp)
    target_link_libraries(dynsyslab_criticality_ladder_tests PRIVATE dynsyslab_foundation dynsyslab_criticality)
    add_test(NAME dynsyslab_criticality_ladder_tests COMMAND dynsyslab_criticality_ladder_tests)
  endif()
  target_compile_definitions(dynsyslab_eigenfunctions PRIVATE DYNSYSLAB_EIGENFUNCTIONS_NUMERICS=1)
  target_link_libraries(dynsyslab_math PRIVATE dynsyslab_numerics)
  target_compile_definitions(dynsyslab_math PRIVATE DYNSYSLAB_MATH_NUMERICS=1)
  if(BUILD_TESTING AND DYNSYSLAB_BUILD_TESTS)
    dynsyslab_tests_begin()
    target_compile_definitions(dynsyslab_resolvent_tools_tests PRIVATE DYNSYSLAB_MATH_NUMERICS=1)
  endif()
  dynsyslab_tests_end()
  add_library(dynsyslab_control_certificates ${DYNSYSLAB_LIBRARY_KIND}
    src/DenseSdp.cpp src/BilinearKrom.cpp src/ResidualSector.cpp src/SupportedResidualSector.cpp src/CertifiedDesign.cpp
    src/math/ControlCertificateQuery.cpp)
  dynsyslab_eigen_module(dynsyslab_control_certificates)
  target_link_libraries(dynsyslab_control_certificates PUBLIC dynsyslab_foundation)
  target_link_libraries(dynsyslab_math PRIVATE dynsyslab_control_certificates)
  target_compile_definitions(dynsyslab_math PRIVATE DYNSYSLAB_MATH_CONTROL_CERTIFICATES=1)
  if(BUILD_TESTING AND DYNSYSLAB_BUILD_TESTS)
    dynsyslab_tests_begin()
    add_executable(dynsyslab_control_certificate_tests tests/control_certificate_tests.cpp)
    target_link_libraries(dynsyslab_control_certificate_tests PRIVATE dynsyslab_control_certificates)
    add_test(NAME dynsyslab_control_certificate_tests COMMAND dynsyslab_control_certificate_tests)
  endif()

  dynsyslab_tests_end()
  add_library(dynsyslab_phase_space ${DYNSYSLAB_LIBRARY_KIND}
    src/PhaseSpace.cpp src/PhaseKnowledge.cpp src/PhaseFlow.cpp src/PhaseFixedPoints.cpp
    src/PhaseManifolds.cpp src/PhasePeriodicOrbits.cpp src/PhasePoincare.cpp
    src/PhaseBifurcation.cpp src/PhaseBifurcationEvents.cpp src/PhaseForcingClock.cpp
    src/PhaseForcedOrbits.cpp src/PhaseForcedManifolds.cpp
    src/PhaseSurfaces.cpp src/PhaseSurfaceGeometry.cpp src/PhaseSurfaceShooting.cpp
    src/PhaseSurfaceGrowth.cpp src/PhaseSurfaceValidation.cpp
    src/PlaneStructures.cpp)
  dynsyslab_module(dynsyslab_phase_space)
  target_link_libraries(dynsyslab_phase_space PUBLIC dynsyslab_foundation PRIVATE dynsyslab_numerics)

  add_library(dynsyslab_identification ${DYNSYSLAB_LIBRARY_KIND}
    src/SINDy.cpp src/SindyLibrary.cpp src/SindyEigenvalues.cpp src/SindyEigenfunctionFit.cpp src/SindyDynamics.cpp src/SindyDynamicsIntegration.cpp src/ForecastScore.cpp src/DynamicsLibrary.cpp src/ModelLibraries.cpp src/RunInvariant.cpp
    src/BoundaryEigenfunctions.cpp src/PrincipalEigenfunctions.cpp src/EigenvalueOptimization.cpp
    src/FieldModelCore.cpp src/CompactRadialField.cpp src/LocalTangentField.cpp src/PairedPhaseField.cpp
    src/StructuredFields.cpp src/WaveformFit.cpp src/FieldCalibration.cpp src/ReferenceLearning.cpp)
  dynsyslab_module(dynsyslab_identification)
  target_link_libraries(dynsyslab_identification PUBLIC dynsyslab_eigenfunctions
    PRIVATE dynsyslab_numerics)

  # Lagrangian coherent structures and spectral submanifolds: docs/architecture/LCS_AND_SSM.md
  add_library(dynsyslab_invariant_geometry ${DYNSYSLAB_LIBRARY_KIND}
    src/FiniteTimeLyapunov.cpp src/LcsExtraction.cpp src/SsmParameterization.cpp src/SsmLearning.cpp)
  dynsyslab_module(dynsyslab_invariant_geometry)
  target_link_libraries(dynsyslab_invariant_geometry PUBLIC dynsyslab_foundation
    PRIVATE dynsyslab_eigenfunctions dynsyslab_numerics)
else()
  add_library(dynsyslab_identification ${DYNSYSLAB_LIBRARY_KIND}
    src/SINDyUnavailable.cpp src/SindyEigenfunctionFit.cpp)
  dynsyslab_module(dynsyslab_identification)
  target_link_libraries(dynsyslab_identification PUBLIC dynsyslab_eigenfunctions)
endif()

add_library(dynsyslab_koopman ${DYNSYSLAB_LIBRARY_KIND}
  src/KROM.cpp src/ControlDefaults.cpp src/EstimatorDefaults.cpp src/KoopmanModel.cpp src/KoopmanModelConstruction.cpp src/KoopmanValidation.cpp src/KoopmanDifferential.cpp
  src/KoopmanDatasets.cpp src/KoopmanInspection.cpp
  src/KoopmanModelEigenfunctions.cpp src/KoopmanModelTransforms.cpp src/KoopmanModelSplit.cpp src/HankelRepresentations.cpp
  src/ScientificCompatibility.cpp)
dynsyslab_module(dynsyslab_koopman)
target_link_libraries(dynsyslab_koopman PUBLIC dynsyslab_foundation dynsyslab_eigenfunctions)
if(NOT DYNSYSLAB_ENABLE_LINALG)
  target_sources(dynsyslab_koopman PRIVATE src/SpectralUnavailable.cpp)
endif()
if(DYNSYSLAB_ENABLE_ARCHIVE_IO)
  target_sources(dynsyslab_koopman PRIVATE src/KoopmanArchive.cpp src/KromArchiveParts.cpp src/KromSpectralParts.cpp src/HankelBasis.cpp
    src/ControlMapArchive.cpp src/KoopmanInputMaps.cpp src/KoopmanBinding.cpp
    src/KromSpectralObservables.cpp)
endif()

if(DYNSYSLAB_ENABLE_LINALG)
  add_library(dynsyslab_spectral ${DYNSYSLAB_LIBRARY_KIND}
    src/Spectral.cpp src/EnsembleFloquet.cpp src/DmdControl.cpp src/DmdControlEigenfunctions.cpp src/EdmdControl.cpp
    src/KoopmanSpectralFit.cpp src/KoopmanBandCount.cpp src/KoopmanResiduals.cpp src/KoopmanMeasures.cpp src/KoopmanStochastic.cpp src/KoopmanRkhs.cpp
      src/KoopmanDictionaryFit.cpp src/PeriodicSpectralComparison.cpp src/PeriodicDelayForecast.cpp src/PeriodicPacketFeatures.cpp)
  dynsyslab_module(dynsyslab_spectral)
  target_link_libraries(dynsyslab_spectral PUBLIC
    dynsyslab_foundation dynsyslab_koopman PRIVATE dynsyslab_numerics dynsyslab_math)
  if(DYNSYSLAB_ENABLE_ARCHIVE_IO)
    target_sources(dynsyslab_spectral PRIVATE src/EdmdControlArchive.cpp)
  endif()

  add_library(dynsyslab_decomposition ${DYNSYSLAB_LIBRARY_KIND}
    src/Decomposition.cpp)
  dynsyslab_module(dynsyslab_decomposition)
  target_link_libraries(dynsyslab_decomposition PUBLIC dynsyslab_foundation
    PRIVATE dynsyslab_numerics)

  add_library(dynsyslab_observation ${DYNSYSLAB_LIBRARY_KIND}
    src/HankelOperator.cpp src/PathCrossings.cpp src/HistoryProjection.cpp src/FrozenHistoryTransform.cpp src/CoordinateTransform.cpp src/CoordinateMaps.cpp src/OrbitGeometry.cpp
    src/ReceiverArray.cpp src/NeighborReadout.cpp src/TangentReadout.cpp src/DelayDiagnostics.cpp src/AffineDynamics.cpp src/TrajectoryAudit.cpp
    src/CoordinateClosure.cpp src/jet/GlobalJetClosure.cpp src/jet/JetDecision.cpp)
  dynsyslab_eigen_module(dynsyslab_observation)
  target_link_libraries(dynsyslab_observation PUBLIC dynsyslab_foundation
    PRIVATE dynsyslab_numerics Boost::multiprecision ${CMAKE_DL_LIBS})
  if(DYNSYSLAB_ENABLE_ARCHIVE_IO)
    target_sources(dynsyslab_observation PRIVATE src/HistoryObservationArchive.cpp)
  endif()

  add_library(dynsyslab_history_koopman ${DYNSYSLAB_LIBRARY_KIND}
    src/HistoryKoopman.cpp src/HistoryInputRegression.cpp)
  dynsyslab_eigen_module(dynsyslab_history_koopman)
  target_link_libraries(dynsyslab_history_koopman PUBLIC
    dynsyslab_koopman dynsyslab_observation PRIVATE dynsyslab_numerics)

  add_library(dynsyslab_reconstruction ${DYNSYSLAB_LIBRARY_KIND}
    src/Reconstruction.cpp src/ReconstructionQuality.cpp)
  dynsyslab_module(dynsyslab_reconstruction)
  target_link_libraries(dynsyslab_reconstruction PUBLIC dynsyslab_koopman
    PRIVATE dynsyslab_numerics)

  add_library(dynsyslab_pca ${DYNSYSLAB_LIBRARY_KIND} src/PCA.cpp)
  dynsyslab_module(dynsyslab_pca)
  target_link_libraries(dynsyslab_pca PUBLIC dynsyslab_spectral)

  add_library(dynsyslab_linalg SHARED src/LinalgCApi.cpp)
  target_include_directories(dynsyslab_linalg PUBLIC include)
  target_compile_features(dynsyslab_linalg PUBLIC cxx_std_17)
  target_compile_definitions(dynsyslab_linalg PRIVATE DYNSYSLAB_LINALG_BUILD=1)
  target_link_libraries(dynsyslab_linalg PRIVATE dynsyslab_numerics)
  if(MSVC)
    target_compile_options(dynsyslab_linalg PRIVATE /W4 /permissive- /EHsc /utf-8)
  endif()
  add_library(dynsyslab_control_maps ${DYNSYSLAB_LIBRARY_KIND}
    src/ControlRegression.cpp src/ControlMapError.cpp src/SymmetricPulseControlMap.cpp src/PathSampling.cpp src/ControlMapAudit.cpp src/ControlGeometry.cpp)
  dynsyslab_module(dynsyslab_control_maps)
  target_link_libraries(dynsyslab_control_maps PUBLIC dynsyslab_koopman
    PRIVATE dynsyslab_numerics)

  add_library(dynsyslab_control_screening ${DYNSYSLAB_LIBRARY_KIND}
    src/KromScreening.cpp)
  dynsyslab_module(dynsyslab_control_screening)
  target_link_libraries(dynsyslab_control_screening PUBLIC
    dynsyslab_koopman dynsyslab_spectral)

  add_library(dynsyslab_linear_analysis ${DYNSYSLAB_LIBRARY_KIND}
    src/Observability.cpp src/ObservabilityParticipation.cpp src/ModalObservability.cpp src/Pbh.cpp src/Controllability.cpp src/KoopmanLinearAnalysis.cpp
    src/SystemStructure.cpp src/KoopmanStateSpace.cpp src/EmpiricalObservability.cpp
    src/EigenfunctionObservability.cpp src/KromDifferentialAnalysis.cpp src/KromLocalControlAnalysis.cpp)
  dynsyslab_module(dynsyslab_linear_analysis)
  # The toolkit's dense kernels live in dynsyslab_numerics; their core headers are
  # part of this module's API, so numerics is a public dependency.
  target_link_libraries(dynsyslab_linear_analysis PUBLIC dynsyslab_koopman dynsyslab_numerics)

  # Feedback design and runtime: estimation (KLQE) and control (KLQR, classical)
  # in one module. Gains come from ControlDesign in dynsyslab_linear_analysis;
  # the estimator/controller split lives in the workflow job format and factories.
  add_library(dynsyslab_control ${DYNSYSLAB_LIBRARY_KIND}
    src/Estimation.cpp src/EstimationRuntime.cpp src/EstimationSelection.cpp src/EstimationRealization.cpp
    src/ReducedOrderEstimation.cpp src/EnsembleBayes.cpp src/PeriodicEstimation.cpp src/PeriodicIdentification.cpp src/PeriodicFeatureIdentification.cpp src/PeriodicTransport.cpp src/ShootingIdentification.cpp src/SequentialShooting.cpp src/OnlineShooting.cpp
    src/LQR.cpp src/KoopmanMovingGain.cpp src/MovingRiccati.cpp src/KoopmanFrozenFeedback.cpp src/IoDelayModel.cpp src/IoDelayTracker.cpp src/ClassicalControl.cpp src/ReducedOrderControl.cpp src/KoopmanBilinearBridge.cpp
    src/LinearObserver.cpp src/PodGalerkin.cpp src/EigenfunctionProducts.cpp src/EigenfunctionMeasures.cpp
    src/EigenfunctionRefit.cpp src/ControlMapPath.cpp src/TrackingPrediction.cpp src/TrackingBound.cpp src/OnePairCertificate.cpp src/LinearizedCertificate.cpp)
  dynsyslab_module(dynsyslab_control)
  target_link_libraries(dynsyslab_control PUBLIC
    dynsyslab_koopman dynsyslab_linear_analysis dynsyslab_math dynsyslab_control_certificates PRIVATE dynsyslab_identification dynsyslab_numerics)
  if(BUILD_TESTING AND DYNSYSLAB_BUILD_TESTS)
    dynsyslab_tests_begin()
    add_executable(dynsyslab_control_estimation_core_tests tests/control_estimation_core_tests.cpp)
    target_link_libraries(dynsyslab_control_estimation_core_tests PRIVATE dynsyslab_control
      dynsyslab_control_maps dynsyslab_reconstruction)
    add_test(NAME dynsyslab_control_estimation_core_tests COMMAND dynsyslab_control_estimation_core_tests)
    add_executable(dynsyslab_tracking_prediction_tests tests/tracking_prediction_tests.cpp)
    target_link_libraries(dynsyslab_tracking_prediction_tests PRIVATE dynsyslab_control)
    add_test(NAME dynsyslab_tracking_prediction_tests COMMAND dynsyslab_tracking_prediction_tests)
    add_executable(dynsyslab_linearized_certificate_tests tests/linearized_certificate_tests.cpp)
    target_link_libraries(dynsyslab_linearized_certificate_tests PRIVATE dynsyslab_control)
    add_test(NAME dynsyslab_linearized_certificate_tests COMMAND dynsyslab_linearized_certificate_tests)
    add_executable(dynsyslab_moving_riccati_tests tests/moving_riccati_tests.cpp)
    target_link_libraries(dynsyslab_moving_riccati_tests PRIVATE dynsyslab_control)
    add_test(NAME dynsyslab_moving_riccati_tests COMMAND dynsyslab_moving_riccati_tests)
    add_executable(dynsyslab_io_delay_model_tests tests/io_delay_model_tests.cpp)
    target_link_libraries(dynsyslab_io_delay_model_tests PRIVATE dynsyslab_control)
    add_test(NAME dynsyslab_io_delay_model_tests COMMAND dynsyslab_io_delay_model_tests)
    add_executable(dynsyslab_periodic_transport_tests tests/periodic_transport_tests.cpp)
    target_link_libraries(dynsyslab_periodic_transport_tests PRIVATE dynsyslab_control)
    add_test(NAME dynsyslab_periodic_transport_tests COMMAND dynsyslab_periodic_transport_tests)
    add_executable(dynsyslab_shooting_identification_tests tests/shooting_identification_tests.cpp)
    target_link_libraries(dynsyslab_shooting_identification_tests PRIVATE dynsyslab_control)
    add_test(NAME dynsyslab_shooting_identification_tests COMMAND dynsyslab_shooting_identification_tests)
    add_executable(dynsyslab_sequential_shooting_tests tests/sequential_shooting_tests.cpp)
    target_link_libraries(dynsyslab_sequential_shooting_tests PRIVATE dynsyslab_control)
    add_test(NAME dynsyslab_sequential_shooting_tests COMMAND dynsyslab_sequential_shooting_tests)
    add_executable(dynsyslab_online_shooting_tests tests/online_shooting_tests.cpp)
    target_link_libraries(dynsyslab_online_shooting_tests PRIVATE dynsyslab_control)
    add_test(NAME dynsyslab_online_shooting_tests COMMAND dynsyslab_online_shooting_tests)
    add_executable(dynsyslab_periodic_estimation_tests tests/periodic_estimation_tests.cpp)
    add_executable(dynsyslab_periodic_feature_tests tests/periodic_feature_tests.cpp)
    target_link_libraries(dynsyslab_periodic_feature_tests PRIVATE dynsyslab_control dynsyslab_spectral dynsyslab_math dynsyslab_numerics)
    add_test(NAME dynsyslab_periodic_feature_tests COMMAND dynsyslab_periodic_feature_tests)
    target_link_libraries(dynsyslab_periodic_estimation_tests PRIVATE dynsyslab_control)
    add_test(NAME dynsyslab_periodic_estimation_tests COMMAND dynsyslab_periodic_estimation_tests)
  endif()
endif()

if(DYNSYSLAB_ENABLE_SQLITE)
  find_package(unofficial-sqlite3 CONFIG REQUIRED)
  set_source_files_properties(src/SweepPack.cpp PROPERTIES COMPILE_DEFINITIONS DYNSYSLAB_SWEEP_PACK)
  target_link_libraries(dynsyslab_foundation PRIVATE unofficial::sqlite3::sqlite3)
  dynsyslab_tests_end()
  add_library(dynsyslab_operations ${DYNSYSLAB_LIBRARY_KIND}
    src/JobStore.cpp src/JobScheduling.cpp src/JobStoreRemote.cpp src/CampaignRegistry.cpp src/SweepPointIndex.cpp src/SweepProblem.cpp src/SweepPackWriter.cpp src/SweepQueueAudit.cpp src/ArchiveAudit.cpp src/ArchiveDeduplication.cpp
    src/JobReadiness.cpp src/JobArrayControl.cpp
    src/ArchiveAuditReport.cpp src/ArchiveMaintenance.cpp src/StorageLocations.cpp src/ArchiveLinks.cpp src/CampaignCatalog.cpp
    src/ArchiveIndex.cpp src/ArchiveCatalogSnapshot.cpp)
  dynsyslab_module(dynsyslab_operations)
  target_link_libraries(dynsyslab_operations PUBLIC dynsyslab_foundation
    unofficial::sqlite3::sqlite3)
  target_compile_definitions(dynsyslab_operations PUBLIC DYNSYSLAB_SQLITE=1)
endif()

add_library(dynsyslab_core INTERFACE)
target_link_libraries(dynsyslab_core INTERFACE dynsyslab_foundation dynsyslab_delay
  dynsyslab_lattice dynsyslab_maps dynsyslab_pde dynsyslab_koopman dynsyslab_identification)
if(TARGET dynsyslab_control_maps)
  target_link_libraries(dynsyslab_core INTERFACE dynsyslab_control_maps dynsyslab_control_screening)
endif()
if(TARGET dynsyslab_cascade)   # period maps and cascades, part of the numerics before the DLL export limit split them off
  target_link_libraries(dynsyslab_core INTERFACE dynsyslab_cascade)
endif()
if(TARGET dynsyslab_phase_space)
  target_link_libraries(dynsyslab_core INTERFACE dynsyslab_phase_space)
endif()
if(TARGET dynsyslab_invariant_geometry)
  target_link_libraries(dynsyslab_core INTERFACE dynsyslab_invariant_geometry)
endif()
if(TARGET dynsyslab_eigenfunctions)
  target_link_libraries(dynsyslab_core INTERFACE dynsyslab_eigenfunctions)
endif()
if(TARGET dynsyslab_spectral)
  target_link_libraries(dynsyslab_core INTERFACE dynsyslab_spectral)
endif()
if(TARGET dynsyslab_decomposition)
  target_link_libraries(dynsyslab_core INTERFACE dynsyslab_decomposition)
endif()
if(TARGET dynsyslab_history_koopman)
  target_link_libraries(dynsyslab_core INTERFACE dynsyslab_history_koopman)
endif()
if(TARGET dynsyslab_reconstruction)
  target_link_libraries(dynsyslab_core INTERFACE dynsyslab_reconstruction)
endif()
if(TARGET dynsyslab_pca)
  target_link_libraries(dynsyslab_core INTERFACE dynsyslab_pca)
endif()
if(TARGET dynsyslab_control)
  target_link_libraries(dynsyslab_core INTERFACE dynsyslab_control)
endif()

add_library(dynsyslab_c_api SHARED src/CApi.cpp)
target_include_directories(dynsyslab_c_api PUBLIC include)
target_compile_features(dynsyslab_c_api PUBLIC cxx_std_17)
target_compile_definitions(dynsyslab_c_api PRIVATE DYNSYSLAB_C_API_BUILD=1)
target_link_libraries(dynsyslab_c_api PRIVATE dynsyslab_foundation dynsyslab_delay
  dynsyslab_lattice dynsyslab_pde)
if(MSVC)
  target_compile_options(dynsyslab_c_api PRIVATE /W4 /permissive- /EHsc /utf-8)
endif()
if(DYNSYSLAB_ENABLE_LINALG AND DYNSYSLAB_ENABLE_ARCHIVE_IO)
    add_executable(dynsyslab_echo_input_experiment
      tools/echo_input/Main.cpp tools/echo_input/Experiment.cpp tools/echo_input/Refine.cpp
      tools/echo_input/EigenfunctionSweep.cpp)
    target_link_libraries(dynsyslab_echo_input_experiment PRIVATE dynsyslab_core)
endif()
if(DYNSYSLAB_BUILD_CLI)
  add_executable(dynsyslab_native_cli tools/main.cpp)
  target_link_libraries(dynsyslab_native_cli PRIVATE dynsyslab_core)
endif()

if(BUILD_TESTING AND DYNSYSLAB_BUILD_TESTS)
  dynsyslab_tests_begin()
  include(cmake/Tests.cmake)
endif()

if(DYNSYSLAB_BUILD_PYTHON)
  find_package(Python COMPONENTS Interpreter Development.Module REQUIRED)
  find_package(pybind11 CONFIG REQUIRED)
  pybind11_add_module(_dynsyslab_native MODULE src/bindings.cpp)
  target_link_libraries(_dynsyslab_native PRIVATE dynsyslab_core)
  target_compile_features(_dynsyslab_native PRIVATE cxx_std_17)
  install(TARGETS _dynsyslab_native LIBRARY DESTINATION . RUNTIME DESTINATION .)
endif()

set(_dsl_modules dynsyslab_foundation dynsyslab_delay dynsyslab_lattice dynsyslab_maps dynsyslab_pde
  dynsyslab_koopman dynsyslab_c_api dynsyslab_identification dynsyslab_lie dynsyslab_math)
if(TARGET dynsyslab_eigenfunctions)
  list(APPEND _dsl_modules dynsyslab_eigenfunctions)
endif()
if(TARGET dynsyslab_phase_space)
  list(APPEND _dsl_modules dynsyslab_phase_space)
endif()
if(TARGET dynsyslab_numerics)
  list(APPEND _dsl_modules dynsyslab_numerics_core dynsyslab_linear_systems dynsyslab_cascade dynsyslab_gallery)
endif()
if(TARGET dynsyslab_orbit_census)
  list(APPEND _dsl_modules dynsyslab_orbit_census)
endif()
if(TARGET dynsyslab_spectral)
  list(APPEND _dsl_modules dynsyslab_spectral)
endif()
if(TARGET dynsyslab_decomposition)
  list(APPEND _dsl_modules dynsyslab_decomposition)
endif()
if(TARGET dynsyslab_history_koopman)
  list(APPEND _dsl_modules dynsyslab_history_koopman dynsyslab_observation)
endif()
if(TARGET dynsyslab_reconstruction)
  list(APPEND _dsl_modules dynsyslab_reconstruction)
endif()
if(TARGET dynsyslab_pca)
  list(APPEND _dsl_modules dynsyslab_pca)
endif()
if(TARGET dynsyslab_control)
  list(APPEND _dsl_modules dynsyslab_control)
endif()
if(TARGET dynsyslab_control_maps)
  list(APPEND _dsl_modules dynsyslab_control_maps)
endif()
if(TARGET dynsyslab_control_screening)
  list(APPEND _dsl_modules dynsyslab_control_screening)
endif()
if(TARGET dynsyslab_linalg)
  list(APPEND _dsl_modules dynsyslab_linalg)
endif()
if(TARGET dynsyslab_operations)
  list(APPEND _dsl_modules dynsyslab_operations)
endif()
if(TARGET dynsyslab_linear_analysis)
  list(APPEND _dsl_modules dynsyslab_linear_analysis)
endif()
foreach(_dsl_module dynsyslab_invariant_geometry dynsyslab_control_certificates dynsyslab_transfer dynsyslab_poincare dynsyslab_certify dynsyslab_connection dynsyslab_criticality)
  if(TARGET ${_dsl_module})
    list(APPEND _dsl_modules ${_dsl_module})
  endif()
endforeach()
install(TARGETS ${_dsl_modules} ARCHIVE DESTINATION lib LIBRARY DESTINATION bin
  RUNTIME DESTINATION bin)
install(DIRECTORY include/ DESTINATION include)
install(FILES ../cmake/DynSysLabExtensions.cmake DESTINATION lib/cmake/DynSysLab)
if(TARGET dynsyslab_native_cli)
  install(TARGETS dynsyslab_native_cli RUNTIME DESTINATION bin)
endif()
