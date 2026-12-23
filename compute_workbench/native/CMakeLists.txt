cmake_minimum_required(VERSION 3.20)
project(dynsyslab_compute VERSION 0.1.0 LANGUAGES CXX)
include(${CMAKE_CURRENT_LIST_DIR}/../../native/cmake/TestPrograms.cmake)

if(MSVC)
  set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL")
endif()
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

include(CTest)
option(DYNSYSLAB_COMPUTE_BUILD_TESTS "Build native compute service tests" ON)
option(DYNSYSLAB_COMPUTE_BUILD_CLI "Build the standalone native workflow CLI" ON)

if(NOT TARGET dynsyslab_core)
  set(DYNSYSLAB_BUILD_PYTHON OFF CACHE BOOL "" FORCE)
  set(DYNSYSLAB_BUILD_CLI OFF CACHE BOOL "" FORCE)
  set(DYNSYSLAB_BUILD_TESTS OFF CACHE BOOL "" FORCE)
  set(DYNSYSLAB_ENABLE_ARCHIVE_IO ON CACHE BOOL "" FORCE)
  set(DYNSYSLAB_ENABLE_LINALG ON CACHE BOOL "" FORCE)
  set(DYNSYSLAB_ENABLE_SUNDIALS ON CACHE BOOL "" FORCE)
  set(DYNSYSLAB_ENABLE_SQLITE ON CACHE BOOL "" FORCE)
  set(DYNSYSLAB_BUILD_SHARED_MODULES ON CACHE BOOL "" FORCE)
  add_subdirectory(../../native ${CMAKE_CURRENT_BINARY_DIR}/core)
endif()
if(NOT TARGET dynsyslab_workflow)
  add_subdirectory(../../workflow/native ${CMAKE_CURRENT_BINARY_DIR}/workflow)
endif()
if(NOT TARGET dynsyslab_ui_support)
  add_subdirectory(../../native_ui ${CMAKE_CURRENT_BINARY_DIR}/ui-support)
endif()

if(DYNSYSLAB_COMPUTE_BUILD_CLI)
add_executable(dynsyslab_cli src/Cli.cpp src/CliArguments.cpp src/CliRuntimePaths.cpp
  src/CliQuickstart.cpp src/CliViewerFigures.cpp src/CliResources.cpp
  src/CliHub.cpp src/CliMcp.cpp src/CliProcess.cpp src/CliAgentSetup.cpp src/CliUsage.cpp src/CliArchiveTools.cpp src/CliArchive.cpp src/CliExperimentReport.cpp src/CliQueue.cpp src/CliSweep.cpp src/CliRemote.cpp src/CliRemoteJobs.cpp
  src/CliDataPack.cpp src/CliScheduler.cpp src/CliSchedulerHelp.cpp)
  target_link_libraries(dynsyslab_cli PRIVATE dynsyslab_queue dynsyslab_remote dynsyslab_math)
  target_compile_features(dynsyslab_cli PRIVATE cxx_std_17)
  if(MSVC)
    target_compile_options(dynsyslab_cli PRIVATE /W4 /permissive- /EHsc /utf-8)
  endif()
endif()
set_target_properties(dynsyslab_cli PROPERTIES OUTPUT_NAME "dynsyslab-cli")

# The system library (descriptions, references, sections) is data in resources/system-library, read at run time.
set(system_library_source "${CMAKE_CURRENT_SOURCE_DIR}/../../resources/system-library")

add_executable(dynsyslab_compute WIN32
  src/main.cpp src/Registry.cpp src/Backend.cpp src/LiveSolvePublisher.cpp src/PanelCommon.cpp src/InlineValueControl.cpp
  src/SolverPanel.cpp src/SolverPanelLayout.cpp src/SolverPageChrome.cpp
  src/SolverPanelState.cpp src/SolverPanelSummary.cpp src/SystemSpectrum.cpp
  src/SolverPanelController.cpp src/SolverExecutionPane.cpp
  src/JobCampaign.cpp
  src/ScientificParameterGrid.cpp src/ScientificParameterFormatting.cpp
  src/WaveformPreview.cpp src/InlineSettings.cpp src/SolverPanelControl.cpp src/EstimatorPage.cpp src/EstimatorWork.cpp src/SolverPanelTarget.cpp
  src/SolverPanelClusters.cpp src/SystemTray.cpp src/ClusterToolStrip.cpp src/WorkbenchClusterCheck.cpp src/WorkbenchTrayCheck.cpp
  src/TargetEditor.cpp src/TargetPicture.cpp src/SolveJobModel.cpp
  src/SolveJobPane.cpp src/SolveContextPanel.cpp src/WorkbenchSolveJobs.cpp
  src/SystemParameterDialog.cpp src/SystemLibraryPanel.cpp src/SystemLibraryIcons.cpp
  src/SystemLibraryDetails.cpp src/SystemLibraryEntries.cpp src/SystemLibraryLayout.cpp
  src/SystemLibraryArticle.cpp src/SystemLibraryStore.cpp
  src/SettingsMerge.cpp
  src/KoopmanPipelineDialog.cpp src/CampaignDialog.cpp
  src/InitialConditionDialog.cpp src/ControllerSettingsDialog.cpp src/KoopmanSettingsPane.cpp src/InputMapPane.cpp
  src/LegacyImportDialog.cpp
  src/KromControlSearchDialog.cpp
  src/LatticeInitialConditionDialog.cpp
  src/KromTrainingDialog.cpp
  src/QueueDialog.cpp src/ArchiveToolsDialog.cpp
  src/KromExtractionDialog.cpp
  src/ControlRegressionDialog.cpp
  src/KromValidationDialog.cpp
  src/BoundaryEigenfunctionDialog.cpp
  src/EigenvalueOptimizationDialog.cpp
  src/EstimationDialog.cpp
  src/DecompositionDialog.cpp
  src/DmdControlDialog.cpp src/SpectralKoopmanDialog.cpp
  src/PostprocessPanel.cpp src/Workbench.cpp src/WorkbenchArguments.cpp
  src/WorkbenchCheck.cpp src/WorkbenchControlCheck.cpp src/WorkbenchEstimatorCheck.cpp src/WorkbenchChrome.cpp src/ActionIcons.cpp
  src/WorkbenchLayout.cpp src/WorkbenchPages.cpp src/AssistantAgent.cpp src/AssistantTranscript.cpp src/AssistantWindow.cpp
  src/AssistantBar.cpp src/AssistantDevices.cpp src/AssistantReader.cpp)
if(WIN32)
  target_sources(dynsyslab_compute PRIVATE
    ../../native_ui/windows/DynSysLabAppIcon.rc
    assets/system-library/SystemLibraryArt.rc)
endif()
set_target_properties(dynsyslab_compute PROPERTIES OUTPUT_NAME "DynSysLab")

target_include_directories(dynsyslab_compute PRIVATE include src)
target_link_libraries(dynsyslab_compute PRIVATE dynsyslab_workflow dynsyslab_queue
  dynsyslab_viewer_workbench)
if(WIN32)
  target_link_libraries(dynsyslab_compute PRIVATE comdlg32 ole32)
endif()
if(MSVC)
  target_compile_options(dynsyslab_compute PRIVATE /W4 /permissive- /EHsc /utf-8)
else()
  target_compile_options(dynsyslab_compute PRIVATE -Wall -Wextra -Wpedantic)
endif()

install(TARGETS dynsyslab_cli dynsyslab_compute RUNTIME DESTINATION bin)

# Generic remote jobs (docs/architecture/REMOTE_JOBS.md): loopback coordinator and worker running a real analytic query.
if(BUILD_TESTING AND DYNSYSLAB_BUILD_TESTS)
  dynsyslab_tests_begin()
  add_executable(dynsyslab_remote_job_tests ../../workflow/native/tests/remote_job_tests.cpp)
  target_include_directories(dynsyslab_remote_job_tests PRIVATE ../../workflow/native/src)
  target_link_libraries(dynsyslab_remote_job_tests PRIVATE dynsyslab_remote)
  target_compile_features(dynsyslab_remote_job_tests PRIVATE cxx_std_17)
  add_dependencies(dynsyslab_remote_job_tests dynsyslab_cli)
  add_test(NAME dynsyslab_remote_job_tests COMMAND dynsyslab_remote_job_tests $<TARGET_FILE:dynsyslab_cli>)
  set_tests_properties(dynsyslab_remote_job_tests PROPERTIES LABELS "native;workflow;queue;remote" TIMEOUT 300)
endif()

if(BUILD_TESTING AND DYNSYSLAB_COMPUTE_BUILD_TESTS)
  dynsyslab_tests_begin()
  add_executable(dynsyslab_cli_runtime_paths_tests tests/cli_runtime_paths_tests.cpp src/CliRuntimePaths.cpp)
  target_link_libraries(dynsyslab_cli_runtime_paths_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_cli_runtime_paths_tests COMMAND dynsyslab_cli_runtime_paths_tests)
  add_executable(dynsyslab_native_solve_archive_names_tests tests/native_solve_archive_names_tests.cpp)
  target_link_libraries(dynsyslab_native_solve_archive_names_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_native_solve_archive_names_tests COMMAND dynsyslab_native_solve_archive_names_tests)
  add_executable(dynsyslab_native_solve_tests tests/native_solve_tests.cpp tests/native_solve_controller_tests.cpp)
  target_link_libraries(dynsyslab_native_solve_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_native_solve_tests COMMAND dynsyslab_native_solve_tests)
  add_executable(dynsyslab_krom_control_search_tests
    tests/krom_control_search_tests.cpp)
  target_link_libraries(dynsyslab_krom_control_search_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_krom_control_search_tests
    COMMAND dynsyslab_krom_control_search_tests)
  set_tests_properties(dynsyslab_krom_control_search_tests PROPERTIES
    LABELS "native;workflow;ui;klqr;campaign" TIMEOUT 30)
  add_executable(dynsyslab_system_library_layout_tests
    tests/system_library_layout_tests.cpp src/SystemLibraryLayout.cpp src/SystemLibraryEntries.cpp src/SystemLibraryStore.cpp)
  target_link_libraries(dynsyslab_system_library_layout_tests PRIVATE dynsyslab_foundation)
  target_compile_definitions(dynsyslab_system_library_layout_tests PRIVATE
    DYNSYSLAB_SYSTEM_LIBRARY_SOURCE="${system_library_source}")
  target_compile_features(dynsyslab_system_library_layout_tests PRIVATE cxx_std_17)
  if(MSVC)
    target_compile_options(dynsyslab_system_library_layout_tests PRIVATE /W4 /permissive- /EHsc /utf-8)
  endif()
  add_test(NAME dynsyslab_system_library_layout_tests COMMAND dynsyslab_system_library_layout_tests)
  set_tests_properties(dynsyslab_system_library_layout_tests PROPERTIES LABELS "native;ui;solver")
  add_executable(dynsyslab_system_library_article_tests
    tests/system_library_article_tests.cpp src/SystemLibraryArticle.cpp src/SystemLibraryStore.cpp
    ../../viewer/native/src/MathText.cpp ../../viewer/native/src/TexMath.cpp)
  target_link_libraries(dynsyslab_system_library_article_tests PRIVATE dynsyslab_foundation)
  target_compile_definitions(dynsyslab_system_library_article_tests PRIVATE
    DYNSYSLAB_SYSTEM_LIBRARY_SOURCE="${system_library_source}")
  target_include_directories(dynsyslab_system_library_article_tests PRIVATE src ../../viewer/native/include)
  target_compile_features(dynsyslab_system_library_article_tests PRIVATE cxx_std_17)
  if(MSVC)
    target_compile_options(dynsyslab_system_library_article_tests PRIVATE /W4 /permissive- /EHsc /utf-8)
  endif()
  add_test(NAME dynsyslab_system_library_article_tests COMMAND dynsyslab_system_library_article_tests)
  set_tests_properties(dynsyslab_system_library_article_tests PROPERTIES LABELS "native;ui;solver")
  add_executable(dynsyslab_solve_job_model_tests
    tests/solve_job_model_tests.cpp src/SolveJobModel.cpp)
  target_include_directories(dynsyslab_solve_job_model_tests PRIVATE include)
  target_link_libraries(dynsyslab_solve_job_model_tests PRIVATE dynsyslab_workflow dynsyslab_ui_support)
  target_compile_features(dynsyslab_solve_job_model_tests PRIVATE cxx_std_17)
  add_test(NAME dynsyslab_solve_job_model_tests
    COMMAND dynsyslab_solve_job_model_tests)
  set_tests_properties(dynsyslab_solve_job_model_tests PROPERTIES
    LABELS "native;ui;solver;hierarchy")
  add_executable(dynsyslab_inline_settings_tests tests/inline_settings_tests.cpp src/InlineSettings.cpp src/PanelCommon.cpp)
  target_include_directories(dynsyslab_inline_settings_tests PRIVATE include)
  target_link_libraries(dynsyslab_inline_settings_tests PRIVATE dynsyslab_ui_support)
  target_compile_features(dynsyslab_inline_settings_tests PRIVATE cxx_std_17)
  add_test(NAME dynsyslab_inline_settings_tests COMMAND dynsyslab_inline_settings_tests)
  set_tests_properties(dynsyslab_inline_settings_tests PROPERTIES LABELS "native;ui;solver")
  add_executable(dynsyslab_solve_job_pane_tests
    tests/solve_job_pane_tests.cpp src/SolveJobPane.cpp src/SolveJobModel.cpp
    src/PanelCommon.cpp)
  target_include_directories(dynsyslab_solve_job_pane_tests PRIVATE include)
  target_link_libraries(dynsyslab_solve_job_pane_tests PRIVATE dynsyslab_workflow dynsyslab_ui_support)
  target_compile_features(dynsyslab_solve_job_pane_tests PRIVATE cxx_std_17)
  add_test(NAME dynsyslab_solve_job_pane_tests
    COMMAND dynsyslab_solve_job_pane_tests)
  set_tests_properties(dynsyslab_solve_job_pane_tests PROPERTIES
    LABELS "native;ui;solver;hierarchy")
  add_executable(dynsyslab_solve_context_tests
    tests/solve_context_tests.cpp src/SolveContextPanel.cpp
    src/SolveJobModel.cpp src/PanelCommon.cpp)
  target_include_directories(dynsyslab_solve_context_tests PRIVATE include)
  target_link_libraries(dynsyslab_solve_context_tests PRIVATE
    dynsyslab_workflow dynsyslab_ui_support)
  target_compile_features(dynsyslab_solve_context_tests PRIVATE cxx_std_17)
  add_test(NAME dynsyslab_solve_context_tests
    COMMAND dynsyslab_solve_context_tests)
  set_tests_properties(dynsyslab_solve_context_tests PROPERTIES
    LABELS "native;ui;solver;initial-conditions")
  add_executable(dynsyslab_scientific_parameter_formatting_tests
    tests/scientific_parameter_formatting_tests.cpp
    src/ScientificParameterFormatting.cpp)
  target_include_directories(dynsyslab_scientific_parameter_formatting_tests
    PRIVATE include)
  target_compile_features(dynsyslab_scientific_parameter_formatting_tests
    PRIVATE cxx_std_17)
  add_test(NAME dynsyslab_scientific_parameter_formatting_tests
    COMMAND dynsyslab_scientific_parameter_formatting_tests)
  set_tests_properties(dynsyslab_scientific_parameter_formatting_tests PROPERTIES
    LABELS "native;ui;solver;parameters")
  add_executable(dynsyslab_job_campaign_tests
    tests/job_campaign_tests.cpp src/JobCampaign.cpp)
  target_include_directories(dynsyslab_job_campaign_tests PRIVATE include)
  target_link_libraries(dynsyslab_job_campaign_tests PRIVATE
    dynsyslab_foundation)
  target_compile_features(dynsyslab_job_campaign_tests PRIVATE cxx_std_17)
  add_test(NAME dynsyslab_job_campaign_tests
    COMMAND dynsyslab_job_campaign_tests)
  set_tests_properties(dynsyslab_job_campaign_tests PROPERTIES
    LABELS "native;ui;solver;workflow")
  add_executable(dynsyslab_embedded_c_api_tests ../../native/tests/c_api_tests.cpp)
  target_link_libraries(dynsyslab_embedded_c_api_tests PRIVATE dynsyslab_c_api)
  add_test(NAME dynsyslab_embedded_c_api_tests COMMAND dynsyslab_embedded_c_api_tests)
  find_package(unofficial-sqlite3 CONFIG REQUIRED)  # the test holds a write lock from a second connection
  add_executable(dynsyslab_embedded_job_store_tests ../../native/tests/job_store_tests.cpp)
  target_link_libraries(dynsyslab_embedded_job_store_tests PRIVATE dynsyslab_operations unofficial::sqlite3::sqlite3)
  add_test(NAME dynsyslab_embedded_job_store_tests COMMAND dynsyslab_embedded_job_store_tests)
  add_executable(dynsyslab_workflow_c_api_tests
    ../../workflow/native/tests/workflow_c_api_tests.cpp)
  target_link_libraries(dynsyslab_workflow_c_api_tests PRIVATE dynsyslab_workflow_c_api)
  add_test(NAME dynsyslab_workflow_c_api_tests COMMAND dynsyslab_workflow_c_api_tests)
  add_executable(dynsyslab_control_factory_tests
    ../../workflow/native/tests/control_factory_tests.cpp)
  target_link_libraries(dynsyslab_control_factory_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_control_factory_tests COMMAND dynsyslab_control_factory_tests)
  add_test(NAME dynsyslab_cli_output_path_contract
    COMMAND ${CMAKE_COMMAND}
      -DCLI=$<TARGET_FILE:dynsyslab_cli>
      -DVIEWER=$<TARGET_FILE_DIR:dynsyslab_cli>/DynSysLabViewerCli.exe
      -DJOB=${CMAKE_SOURCE_DIR}/examples/native/duffing-free-solve.json
      -DROOT=${CMAKE_BINARY_DIR}/cli-output-path-contract
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/CliOutputPathContract.cmake)
  set_tests_properties(dynsyslab_cli_output_path_contract PROPERTIES LABELS "native;cli" TIMEOUT 120)
  add_test(NAME dynsyslab_cli_hub_contract
    COMMAND ${CMAKE_COMMAND}
      -DCLI=$<TARGET_FILE:dynsyslab_cli>
      -DROOT=${CMAKE_BINARY_DIR}/cli-hub-contract
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/CliHubContract.cmake)
  set_tests_properties(dynsyslab_cli_hub_contract PROPERTIES LABELS "native;cli" TIMEOUT 120)
  add_test(NAME dynsyslab_cli_quickstart_contract
    COMMAND ${CMAKE_COMMAND}
      -DCLI=$<TARGET_FILE:dynsyslab_cli>
      -DROOT=${CMAKE_BINARY_DIR}/cli-quickstart-contract
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/CliQuickstartContract.cmake)
  set_tests_properties(dynsyslab_cli_quickstart_contract PROPERTIES LABELS "native;cli" TIMEOUT 120)
  add_test(NAME dynsyslab_cli_queue_contract
    COMMAND ${CMAKE_COMMAND}
      -DCLI=$<TARGET_FILE:dynsyslab_cli>
      -DJOB=${CMAKE_SOURCE_DIR}/examples/native/duffing-free-solve.json
      -DROOT=${CMAKE_BINARY_DIR}/cli-queue-contract
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/CliQueueContract.cmake)
  add_test(NAME dynsyslab_cli_sweep_detach_contract
    COMMAND ${CMAKE_COMMAND}
      -DCLI=$<TARGET_FILE:dynsyslab_cli>
      -DSPEC=${CMAKE_SOURCE_DIR}/examples/native/pendulum-cascade-sweep.json
      -DROOT=${CMAKE_BINARY_DIR}/cli-sweep-detach-contract
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/CliSweepDetachContract.cmake)
  set_tests_properties(dynsyslab_cli_sweep_detach_contract PROPERTIES LABELS "native;cli;sweep" TIMEOUT 90)
  add_test(NAME dynsyslab_cli_sweep_labels_chain
    COMMAND ${CMAKE_COMMAND}
      -DCLI=$<TARGET_FILE:dynsyslab_cli>
      -DSPEC=${CMAKE_SOURCE_DIR}/examples/native/pendulum-cascade-sweep.json
      -DROOT=${CMAKE_BINARY_DIR}/cli-sweep-labels-chain
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/CliSweepLabelsChain.cmake)
  set_tests_properties(dynsyslab_cli_sweep_labels_chain PROPERTIES LABELS "native;cli;sweep" TIMEOUT 90)
  add_test(NAME dynsyslab_cli_legacy_import_contract
    COMMAND ${CMAKE_COMMAND}
      -DCLI=$<TARGET_FILE:dynsyslab_cli>
      -DSOURCE=${CMAKE_SOURCE_DIR}/examples/native/legacy-dynbatch-example.csv
      -DROOT=${CMAKE_BINARY_DIR}/cli-legacy-import-contract
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/CliLegacyImportContract.cmake)
  add_test(NAME dynsyslab_cli_dmd_control_contract
    COMMAND ${CMAKE_COMMAND}
      -DCLI=$<TARGET_FILE:dynsyslab_cli>
      -DSOURCE=${CMAKE_SOURCE_DIR}/examples/native/legacy-dynbatch-example.csv
      -DROOT=${CMAKE_BINARY_DIR}/cli-dmdc-contract
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/CliDmdControlContract.cmake)
  add_test(NAME dynsyslab_cli_initial_condition_contract
    COMMAND ${CMAKE_COMMAND}
      -DCLI=$<TARGET_FILE:dynsyslab_cli>
      -DJOB=${CMAKE_SOURCE_DIR}/examples/native/duffing-free-solve.json
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/CliInitialConditionContract.cmake)
  dynsyslab_tests_end()
  add_library(dynsyslab_embedded_test_extension SHARED
    ../../native/tests/test_extension.cpp)
  target_include_directories(dynsyslab_embedded_test_extension PRIVATE ../../native/include)
  add_executable(dynsyslab_embedded_extension_tests
    ../../native/tests/extension_tests.cpp)
  target_link_libraries(dynsyslab_embedded_extension_tests PRIVATE dynsyslab_foundation)
  add_test(NAME dynsyslab_embedded_extension_tests COMMAND
    dynsyslab_embedded_extension_tests $<TARGET_FILE:dynsyslab_embedded_test_extension>)
endif()

# The Assistant's chat view: Microsoft Edge WebView2 (SDK headers and static loader) showing Markdown (marked) with
# LaTeX (KaTeX). Downloaded at configure time, pinned by SHA-256.
if(WIN32)
  include(FetchContent)
  FetchContent_Declare(webview2
    URL https://api.nuget.org/v3-flatcontainer/microsoft.web.webview2/1.0.4370.26/microsoft.web.webview2.1.0.4370.26.nupkg
    URL_HASH SHA256=1c0dacac84b70109b3fd42f90c53a0ba942abc3a87590d7a4e0ccd86e4a06cf4
    DOWNLOAD_NAME webview2.zip)
  FetchContent_Declare(katex URL https://registry.npmjs.org/katex/-/katex-0.16.11.tgz
    URL_HASH SHA256=8c5494c5f7d8e8bf73ff3fe64d4bd09a340e4878b7eec9bbd9ef8d8f3e24193f)
  FetchContent_Declare(marked URL https://registry.npmjs.org/marked/-/marked-12.0.2.tgz
    URL_HASH SHA256=6cfd2d09c6bce2541558a1547e5f3b9895ed743f0d287536ff2280e318e8a074)
  FetchContent_MakeAvailable(webview2 katex marked)
  target_include_directories(dynsyslab_compute PRIVATE "${webview2_SOURCE_DIR}/build/native/include")
  target_link_libraries(dynsyslab_compute PRIVATE "${webview2_SOURCE_DIR}/build/native/x64/WebView2LoaderStatic.lib")
  # Beside the build tree's bin/ and the installed one: resources/assistant.
  set(_assistant "${CMAKE_BINARY_DIR}/resources/assistant")
  file(COPY assistant/transcript.html "${marked_SOURCE_DIR}/marked.min.js" DESTINATION "${_assistant}")
  file(COPY "${katex_SOURCE_DIR}/dist/katex.min.js" "${katex_SOURCE_DIR}/dist/katex.min.css" "${katex_SOURCE_DIR}/dist/fonts"
    DESTINATION "${_assistant}/katex")
  install(DIRECTORY "${_assistant}/" DESTINATION resources/assistant)
  install(FILES "${katex_SOURCE_DIR}/LICENSE" DESTINATION resources/third-party-licenses/katex)
  install(FILES "${marked_SOURCE_DIR}/LICENSE.md" DESTINATION resources/third-party-licenses/marked)
  install(FILES "${webview2_SOURCE_DIR}/LICENSE.txt" DESTINATION resources/third-party-licenses/webview2)
endif()
