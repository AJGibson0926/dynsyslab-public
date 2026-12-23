cmake_minimum_required(VERSION 3.20)
project(dynsyslab_workflow VERSION 0.15.0 LANGUAGES CXX)
include(${CMAKE_CURRENT_LIST_DIR}/../../native/cmake/TestPrograms.cmake)
dynsyslab_plain_links()

if(MSVC)
  set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL")
endif()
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

add_library(dynsyslab_workflow SHARED
  src/Run.cpp src/Plan.cpp src/SystemResolution.cpp src/SolveDispatch.cpp src/SolveSet.cpp src/Solve.cpp src/SolveSettings.cpp src/SolveCheckpoint.cpp src/SolveArchive.cpp src/SolveContinuation.cpp src/ExtensionModelSolve.cpp src/InitialConditions.cpp src/CurveCluster.cpp src/ControlFactory.cpp src/ControlFactoryKoopman.cpp src/ControlTargets.cpp src/PrescribedControl.cpp src/PrescribedInputs.cpp src/DelaySolve.cpp src/LatticeSolve.cpp src/MapSolve.cpp src/PDESolve.cpp src/Hierarchy.cpp src/Campaign.cpp src/Experiment.cpp src/ExperimentExpansion.cpp src/Postprocess.cpp src/SindyEigenfunctions.cpp src/PipelineFingerprint.cpp
  src/WorkflowSupport.cpp src/WorkflowExtensions.cpp src/PostprocessSupport.cpp
  src/SourceCoordinates.cpp src/ObservableQuery.cpp src/CoordinateClosureQuery.cpp
  src/AnalyticQuery.cpp src/AnalyticProgress.cpp src/PhaseCoverQuery.cpp src/FlipCascadeQuery.cpp src/PredictBifurcationQuery.cpp src/CertifyFlipsQuery.cpp src/CycleFieldsQuery.cpp src/RenormalizationQuery.cpp src/ForcedOrbitQuery.cpp src/AnalyticHistoryQuery.cpp src/TorusQuery.cpp src/PeriodicQuery.cpp src/PeriodicControlQuery.cpp src/PeriodicSnapshotQuery.cpp src/PeriodicSpectralQuery.cpp src/AnalyticArchive.cpp src/LieAlgebraQuery.cpp src/KromAuditQuery.cpp src/KromTrajectoryAudit.cpp
  src/EnsembleRelaxationQuery.cpp src/ErgodicPartitionQuery.cpp src/AnalyticOperations.cpp src/BubbleTwistQuery.cpp src/IntervalMapQueries.cpp src/InvariantDensityQuery.cpp src/TransferOperatorQuery.cpp src/PoincareCascadeQuery.cpp
  src/HalfPeriodQuery.cpp src/StroboscopicMapQuery.cpp src/BandMergeQuery.cpp src/MapRenormalizationQuery.cpp src/OrbitCensusQuery.cpp src/MergeStatisticsQuery.cpp src/BifurcationCurveQuery.cpp src/ParameterAtlasQuery.cpp src/MapCascadeQuery.cpp src/CascadeAnalysisQuery.cpp src/SpectralEntryQuery.cpp
  src/EnsembleFloquetQuery.cpp
  src/HorseshoeQuery.cpp src/MorseSmaleQuery.cpp src/CascadeCertificateQuery.cpp src/ClassMLandingQuery.cpp src/ComplexPeriodMapQuery.cpp src/ForwardChartQuery.cpp src/FamilyCertificateQuery.cpp src/CertificateCoverQuery.cpp src/CertificateCoverSupport.cpp src/CertificateCoverTransverse.cpp src/CertificateDesignQuery.cpp src/LevelFrameQuery.cpp src/GlobalConnectionQuery.cpp src/PlanarBoxQuery.cpp src/UniversalSpectrumQuery.cpp src/CriticalityLadderQuery.cpp src/QuotientSpectrumQuery.cpp
  src/FlipCurvesQuery.cpp
  src/PhaseSpaceQuery.cpp src/PhaseSpaceSerialization.cpp src/PhaseForcingConfiguration.cpp
  src/KnowledgeSerialization.cpp src/ResearchCatalogue.cpp
  src/LinearAnalysisPostprocess.cpp src/LinearSystemsPostprocess.cpp src/LinearSystemsClassical.cpp src/LoopAnalysisPostprocess.cpp src/EmpiricalObservabilityPostprocess.cpp src/ReconstructionPostprocess.cpp src/HankelAnalysis.cpp src/HankelArchive.cpp src/HdmdPostprocess.cpp src/HdmdObjects.cpp src/HdmdPooled.cpp src/OperatorFitSupport.cpp src/CoordinateDelayTaps.cpp src/SampledDomain.cpp src/SindyTraining.cpp src/SindyCalibration.cpp src/ObjectPublishing.cpp src/TimeSeriesSource.cpp src/HankelSvdPostprocess.cpp src/MeasurementMap.cpp src/ExpansionArchive.cpp src/EigenfunctionExpansionPostprocess.cpp src/DictionaryTerms.cpp src/DomainFieldPostprocess.cpp src/DomainFieldFunctions.cpp src/DomainFieldDerived.cpp src/DomainFieldLift.cpp src/LcsPostprocess.cpp src/SsmPostprocess.cpp src/OrbitGeometryPostprocess.cpp src/HistoryLinearityPostprocess.cpp src/ExperimentSweep.cpp src/ResultTable.cpp src/AnalyticJob.cpp src/ReceiverPostprocess.cpp src/TrajectoryKernelsPostprocess.cpp src/DelayDiagnosticsPostprocess.cpp src/RunInvariantPostprocess.cpp src/FieldModelPostprocess.cpp src/PulseControlPostprocess.cpp src/TrackingPredictionPostprocess.cpp src/ControllerLoopsPostprocess.cpp src/TargetMotion.cpp src/ControllerFloquetPostprocess.cpp src/MovingLoop.cpp src/HistoryTrackingPrediction.cpp src/AnimationManifest.cpp src/EigenfunctionErrorsPostprocess.cpp src/DmdPostprocess.cpp src/DmdControlPostprocess.cpp
  src/ReferenceLearningJob.cpp src/KromControlSearch.cpp src/KromControlSearchSupport.cpp src/KromControlSearchVariants.cpp
  src/TrainingPreflight.cpp
  src/EchoHistoryKoopman.cpp src/ObservationSource.cpp src/HistoryControl.cpp src/MeasuredJetControl.cpp src/IoDelayControl.cpp src/IoDelayPostprocess.cpp src/HistoryControlRegression.cpp src/InputMap.cpp src/ModeSelection.cpp src/ModeSelectionData.cpp src/ModeSelectionScore.cpp src/EigenfunctionPolynomialFit.cpp src/KlqrAugmentation.cpp src/ControlTargetLift.cpp src/DerivativeBenchmark.cpp src/HistoryPostprocess.cpp src/CoordinateSindy.cpp
  src/EstimationPostprocess.cpp src/DecompositionPostprocess.cpp
  src/CoordinateTransformPostprocess.cpp src/CoordinateChannels.cpp src/CoordinateChangeKinds.cpp src/CoordinateMeasuredDerivatives.cpp src/CoordinateResample.cpp src/CoordinateDiagnostics.cpp src/CoordinateInverse.cpp src/HankelShorthand.cpp src/SindyDynamicsPostprocess.cpp
  src/PcaPostprocess.cpp src/KromPostprocess.cpp src/KromEvidence.cpp
  src/KoopmanSpectralQuery.cpp src/KoopmanSpectralPostprocess.cpp src/RiggedMeasurePostprocess.cpp
  src/OrbitAverages.cpp src/BandProjectionPostprocess.cpp src/PostprocessPooling.cpp src/MethodCatalog.cpp src/MethodSettings.cpp src/ControlRegressionPostprocess.cpp)
target_sources(dynsyslab_workflow PRIVATE src/KromValidationPostprocess.cpp src/PeriodicIdentificationQuery.cpp src/PeriodicFeatureQuery.cpp src/PeriodicFeedback.cpp
  src/KoopmanFeedback.cpp src/EstimatedControl.cpp src/EstimatorFactory.cpp src/KlqeProcessCovariance.cpp
  src/HeldInputRecords.cpp src/BilinearCertificatePostprocess.cpp src/BilinearCertificateBinding.cpp
  src/KromDatasetSupport.cpp src/KromValidationPlan.cpp src/InputMapDatasets.cpp
  src/JobGroup.cpp src/JobGroupGraph.cpp src/ArchiveDigest.cpp src/PngCompare.cpp src/ViewerFigureJob.cpp src/ViewerFigureSources.cpp src/RiemannSurfaceJob.cpp
  src/DataPack.cpp src/DataPackLineage.cpp
  src/KromEditing.cpp src/KromReadoutStates.cpp src/ReferenceSignal.cpp src/ControlScore.cpp src/ControlScoreEstimation.cpp src/FigureDataset.cpp src/FigureDatasetOperations.cpp src/BifurcationPoints.cpp src/ObservableSpectrumComparison.cpp
  src/BoundaryPostprocess.cpp src/PrincipalEigenfunctionPostprocess.cpp src/EigenvalueOptimizationPostprocess.cpp src/SpectrumSource.cpp
  src/CampaignDesign.cpp src/SweepDesign.cpp src/SweepChunk.cpp src/SweepRepeats.cpp src/SweepSeeds.cpp src/SweepKeys.cpp src/SweepPoints.cpp src/SweepIndex.cpp src/SweepLabels.cpp src/SweepErgodicLabels.cpp src/SweepStatus.cpp src/HistoryPolicy.cpp src/JobTemplates.cpp src/PostprocessGeometry.cpp
  src/ClassicalEstimator.cpp src/KromDomainPolicy.cpp src/ControlFactoryClassical.cpp
  src/KromModeRules.cpp src/KromValidationWindows.cpp
  src/SolveHistory.cpp
  src/InputMapPulses.cpp src/InputMapMemory.cpp src/KromTools.cpp src/KlqeDesignReuse.cpp
  src/LinearAnalysisModal.cpp src/KromTrainingPlan.cpp)
target_include_directories(dynsyslab_workflow PUBLIC include)
target_link_libraries(dynsyslab_workflow PUBLIC dynsyslab_core dynsyslab_delay
  dynsyslab_lattice dynsyslab_maps dynsyslab_pde PRIVATE dynsyslab_operations dynsyslab_lie dynsyslab_math dynsyslab_numerics dynsyslab_cascade dynsyslab_gallery dynsyslab_transfer dynsyslab_orbit_census dynsyslab_poincare dynsyslab_certify dynsyslab_connection dynsyslab_criticality)
target_compile_features(dynsyslab_workflow PUBLIC cxx_std_17)
if(WIN32)
  target_link_libraries(dynsyslab_workflow PRIVATE windowscodecs ole32)
  set_target_properties(dynsyslab_workflow PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
  target_compile_definitions(dynsyslab_workflow PUBLIC WIN32_LEAN_AND_MEAN NOMINMAX)
endif()
if(MSVC)
  target_compile_options(dynsyslab_workflow PRIVATE /W4 /permissive- /EHsc /utf-8 /MP4 /bigobj)
else()
  target_compile_options(dynsyslab_workflow PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_library(dynsyslab_queue SHARED src/Queue.cpp src/QueueSubmit.cpp src/QueueServe.cpp src/QueueContinuation.cpp src/QueueStaging.cpp
  src/CampaignStatus.cpp src/CampaignRestructure.cpp src/Benchmark.cpp src/SweepSubmit.cpp src/SweepStarts.cpp src/SweepWindows.cpp src/SweepStarter.cpp src/SweepTrajectory.cpp src/SweepPointJob.cpp src/SweepSections.cpp src/SweepConsolidate.cpp src/SweepCurveSearch.cpp src/SweepLabelsSubmit.cpp
  src/QueuePlanRef.cpp src/QueueControl.cpp src/QueueService.cpp src/QueueTop.cpp src/SweepQueueAudit.cpp
  src/QueueIdentity.cpp src/QueueBenchmark.cpp src/QueueMonitor.cpp src/ComputeGuard.cpp)
target_include_directories(dynsyslab_queue PUBLIC include)
target_link_libraries(dynsyslab_queue PUBLIC dynsyslab_workflow dynsyslab_operations PRIVATE dynsyslab_orbit_census)
target_compile_features(dynsyslab_queue PUBLIC cxx_std_17)
if(WIN32)
  set_target_properties(dynsyslab_queue PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
  target_compile_definitions(dynsyslab_queue PUBLIC WIN32_LEAN_AND_MEAN NOMINMAX)
endif()
if(MSVC)
  target_compile_options(dynsyslab_queue PRIVATE /W4 /permissive- /EHsc /utf-8 /MP4)
else()
  target_compile_options(dynsyslab_queue PRIVATE -Wall -Wextra -Wpedantic)
endif()

if(BUILD_TESTING AND DYNSYSLAB_BUILD_TESTS)
  dynsyslab_tests_begin()
  add_executable(dynsyslab_lie_query_tests tests/lie_query_tests.cpp)
  target_link_libraries(dynsyslab_lie_query_tests PRIVATE dynsyslab_workflow dynsyslab_workflow_c_api)
  get_filename_component(_dsl_lie_examples "${CMAKE_CURRENT_SOURCE_DIR}/../../examples/native/lie-algebra" ABSOLUTE)
  target_compile_definitions(dynsyslab_lie_query_tests PRIVATE DYNSYSLAB_LIE_EXAMPLES="${_dsl_lie_examples}")
  add_test(NAME dynsyslab_lie_query_tests COMMAND dynsyslab_lie_query_tests)
  add_executable(dynsyslab_sindy_dynamics_tests tests/sindy_dynamics_tests.cpp)
  target_link_libraries(dynsyslab_sindy_dynamics_tests PRIVATE dynsyslab_workflow dynsyslab_operations)
  add_test(NAME dynsyslab_sindy_dynamics_tests COMMAND dynsyslab_sindy_dynamics_tests)
  add_executable(dynsyslab_koopman_feedback_tests tests/koopman_feedback_tests.cpp)
  target_link_libraries(dynsyslab_koopman_feedback_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_koopman_feedback_tests COMMAND dynsyslab_koopman_feedback_tests)
  add_executable(dynsyslab_pipeline_boundary_tests tests/pipeline_boundary_tests.cpp)
  target_link_libraries(dynsyslab_pipeline_boundary_tests PRIVATE dynsyslab_workflow dynsyslab_workflow_c_api)
  add_test(NAME dynsyslab_pipeline_boundary_tests COMMAND dynsyslab_pipeline_boundary_tests)
  add_executable(dynsyslab_experiment_job_tests tests/experiment_job_tests.cpp)
  target_link_libraries(dynsyslab_experiment_job_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_experiment_job_tests COMMAND dynsyslab_experiment_job_tests)
  add_executable(dynsyslab_experiment_analytic_tests tests/experiment_analytic_tests.cpp)
  target_link_libraries(dynsyslab_experiment_analytic_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_experiment_analytic_tests COMMAND dynsyslab_experiment_analytic_tests)
  add_executable(dynsyslab_quotient_spectrum_query_tests tests/quotient_spectrum_query_tests.cpp)
  target_link_libraries(dynsyslab_quotient_spectrum_query_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_quotient_spectrum_query_tests COMMAND dynsyslab_quotient_spectrum_query_tests)
  set_tests_properties(dynsyslab_quotient_spectrum_query_tests PROPERTIES TIMEOUT 600)
  add_executable(dynsyslab_koopman_band_count_tests tests/koopman_band_count_tests.cpp)
  target_link_libraries(dynsyslab_koopman_band_count_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_koopman_band_count_tests COMMAND dynsyslab_koopman_band_count_tests)
  add_executable(dynsyslab_history_linearity_tests tests/history_linearity_tests.cpp)
  target_link_libraries(dynsyslab_history_linearity_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_history_linearity_tests COMMAND dynsyslab_history_linearity_tests)
  add_executable(dynsyslab_dmd_control_postprocess_tests tests/dmd_control_postprocess_tests.cpp)
  target_link_libraries(dynsyslab_dmd_control_postprocess_tests PRIVATE dynsyslab_workflow dynsyslab_workflow_c_api)
  add_test(NAME dynsyslab_dmd_control_postprocess_tests COMMAND dynsyslab_dmd_control_postprocess_tests)
  add_executable(dynsyslab_research_catalogue_tests tests/research_catalogue_tests.cpp)
  target_link_libraries(dynsyslab_research_catalogue_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_research_catalogue_tests COMMAND dynsyslab_research_catalogue_tests)
  add_executable(dynsyslab_figure_pipeline_tests tests/figure_pipeline_tests.cpp)
  target_link_libraries(dynsyslab_figure_pipeline_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_figure_pipeline_tests COMMAND dynsyslab_figure_pipeline_tests)
  add_executable(dynsyslab_job_group_tests tests/job_group_tests.cpp)
  target_link_libraries(dynsyslab_job_group_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_job_group_tests COMMAND dynsyslab_job_group_tests)
  add_executable(dynsyslab_hankel_observables_tests tests/hankel_observables_tests.cpp)
  target_link_libraries(dynsyslab_hankel_observables_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_hankel_observables_tests COMMAND dynsyslab_hankel_observables_tests)
  add_executable(dynsyslab_observable_pipeline_tests tests/observable_pipeline_tests.cpp)
  target_link_libraries(dynsyslab_observable_pipeline_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_observable_pipeline_tests COMMAND dynsyslab_observable_pipeline_tests)
  add_executable(dynsyslab_sindy_inputs_tests tests/sindy_inputs_tests.cpp)
  target_link_libraries(dynsyslab_sindy_inputs_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_sindy_inputs_tests COMMAND dynsyslab_sindy_inputs_tests)
  add_executable(dynsyslab_sindy_fixes_tests tests/sindy_fixes_tests.cpp)
  target_link_libraries(dynsyslab_sindy_fixes_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_sindy_fixes_tests COMMAND dynsyslab_sindy_fixes_tests)
  add_executable(dynsyslab_principal_postprocess_tests tests/principal_postprocess_tests.cpp)
  target_link_libraries(dynsyslab_principal_postprocess_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_principal_postprocess_tests COMMAND dynsyslab_principal_postprocess_tests)
  add_executable(dynsyslab_resdmd_krom_tests tests/resdmd_krom_tests.cpp)
  target_link_libraries(dynsyslab_resdmd_krom_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_resdmd_krom_tests COMMAND dynsyslab_resdmd_krom_tests)
  add_executable(dynsyslab_operator_fit_fixes_tests tests/operator_fit_fixes_tests.cpp)
  target_link_libraries(dynsyslab_operator_fit_fixes_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_operator_fit_fixes_tests COMMAND dynsyslab_operator_fit_fixes_tests)
  set_tests_properties(dynsyslab_operator_fit_fixes_tests PROPERTIES LABELS "workflow;native;spectral")
  add_executable(dynsyslab_band_projection_tests tests/band_projection_tests.cpp)
  target_link_libraries(dynsyslab_band_projection_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_band_projection_tests COMMAND dynsyslab_band_projection_tests)
  set_tests_properties(dynsyslab_band_projection_tests PROPERTIES LABELS "workflow;native;spectral")
  add_executable(dynsyslab_identification_workflow_tests tests/identification_workflow_tests.cpp)
  target_link_libraries(dynsyslab_identification_workflow_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_identification_workflow_tests COMMAND dynsyslab_identification_workflow_tests)
  add_executable(dynsyslab_coordinate_closure_query_tests
    tests/coordinate_closure_query_tests.cpp)
  target_link_libraries(dynsyslab_coordinate_closure_query_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_coordinate_closure_query_tests
    COMMAND dynsyslab_coordinate_closure_query_tests)
  set_tests_properties(dynsyslab_coordinate_closure_query_tests PROPERTIES
    LABELS "native;workflow;observability;closure")
  add_executable(dynsyslab_solve_features_tests tests/solve_features_tests.cpp)
  target_link_libraries(dynsyslab_solve_features_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_solve_features_tests COMMAND dynsyslab_solve_features_tests)
  set_tests_properties(dynsyslab_solve_features_tests PROPERTIES LABELS "native;workflow;solver")
  add_executable(dynsyslab_solve_history_tests tests/solve_history_tests.cpp)
  target_link_libraries(dynsyslab_solve_history_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_solve_history_tests COMMAND dynsyslab_solve_history_tests)
  set_tests_properties(dynsyslab_solve_history_tests PROPERTIES LABELS "native;workflow;solver")
  add_executable(dynsyslab_initial_condition_tests
    tests/initial_condition_tests.cpp)
  target_link_libraries(dynsyslab_initial_condition_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_initial_condition_tests
    COMMAND dynsyslab_initial_condition_tests)
  set_tests_properties(dynsyslab_initial_condition_tests PROPERTIES
    LABELS "native;workflow;solver;initial-conditions")
  add_executable(dynsyslab_workflow_queue_tests tests/queue_tests.cpp)
  target_link_libraries(dynsyslab_workflow_queue_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_workflow_queue_tests COMMAND dynsyslab_workflow_queue_tests)
  set_tests_properties(dynsyslab_workflow_queue_tests PROPERTIES
    LABELS "native;workflow;queue;ui" TIMEOUT 20)
  add_executable(dynsyslab_control_estimation_workflow_tests tests/control_estimation_workflow_tests.cpp)
  target_link_libraries(dynsyslab_control_estimation_workflow_tests PRIVATE dynsyslab_workflow dynsyslab_koopman)
  add_test(NAME dynsyslab_control_estimation_workflow_tests COMMAND dynsyslab_control_estimation_workflow_tests)
  set_tests_properties(dynsyslab_control_estimation_workflow_tests PROPERTIES
    LABELS "native;workflow;control;estimation;krom" TIMEOUT 300)
  add_executable(dynsyslab_rpe_klqr_pipeline_tests tests/rpe_klqr_pipeline_tests.cpp)
  target_link_libraries(dynsyslab_rpe_klqr_pipeline_tests PRIVATE dynsyslab_workflow dynsyslab_koopman)
  get_filename_component(_dsl_rpe_experiment
    "${CMAKE_CURRENT_SOURCE_DIR}/../../examples/native/experiments/rpe-viscous-klqr-multisine/base-r.json" ABSOLUTE)
  target_compile_definitions(dynsyslab_rpe_klqr_pipeline_tests PRIVATE DYNSYSLAB_RPE_EXPERIMENT="${_dsl_rpe_experiment}")
  add_test(NAME dynsyslab_rpe_klqr_pipeline_tests COMMAND dynsyslab_rpe_klqr_pipeline_tests)
  set_tests_properties(dynsyslab_rpe_klqr_pipeline_tests PROPERTIES
    LABELS "native;workflow;rpe;krom;klqr;pipeline" TIMEOUT 600)
  add_executable(dynsyslab_queue_recovery_tests tests/queue_recovery_tests.cpp)
  target_link_libraries(dynsyslab_queue_recovery_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_queue_recovery_tests COMMAND dynsyslab_queue_recovery_tests)
  set_tests_properties(dynsyslab_queue_recovery_tests PROPERTIES
    LABELS "native;workflow;queue;campaign" TIMEOUT 120)
  add_executable(dynsyslab_sweep_label_exponent_tests tests/sweep_label_exponent_tests.cpp)
  target_link_libraries(dynsyslab_sweep_label_exponent_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_sweep_label_exponent_tests COMMAND dynsyslab_sweep_label_exponent_tests)
  set_tests_properties(dynsyslab_sweep_label_exponent_tests PROPERTIES LABELS "native;workflow;sweep")
  add_executable(dynsyslab_sweep_tests tests/sweep_tests.cpp)
  target_link_libraries(dynsyslab_sweep_tests PRIVATE dynsyslab_queue)
  # Groups of its parts, side by side (the parts and their times: the end of sweep_tests.cpp).
  set(sweep_parts_runs stroboscopic poincare continuation orphan downward invalid)
  set(sweep_parts_starts multistart grid adaptive segmented)
  set(sweep_parts_store reuse index refinement)
  set(sweep_parts_search strategies)
  set(sweep_parts_design even bands starter known)
  foreach(group runs starts store search design)
    add_test(NAME dynsyslab_sweep_${group}_tests COMMAND dynsyslab_sweep_tests ${sweep_parts_${group}})
    set_tests_properties(dynsyslab_sweep_${group}_tests PROPERTIES LABELS "native;workflow;queue;campaign;sweep" TIMEOUT 240)
  endforeach()
  find_package(unofficial-sqlite3 CONFIG REQUIRED)
  add_executable(dynsyslab_scheduler_tests tests/scheduler_tests.cpp)
  target_link_libraries(dynsyslab_scheduler_tests PRIVATE dynsyslab_queue unofficial::sqlite3::sqlite3)
  add_test(NAME dynsyslab_scheduler_tests COMMAND dynsyslab_scheduler_tests)
  set_tests_properties(dynsyslab_scheduler_tests PROPERTIES LABELS "native;workflow;queue;campaign;sweep" TIMEOUT 120)
  add_executable(dynsyslab_compute_guard_tests tests/compute_guard_tests.cpp)
  target_link_libraries(dynsyslab_compute_guard_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_compute_guard_tests COMMAND dynsyslab_compute_guard_tests)
  set_tests_properties(dynsyslab_compute_guard_tests PROPERTIES LABELS "native;workflow;queue" TIMEOUT 60)
  add_executable(dynsyslab_scheduler_benchmark tests/scheduler_benchmark.cpp)
  target_link_libraries(dynsyslab_scheduler_benchmark PRIVATE dynsyslab_queue)
  add_executable(dynsyslab_queue_scheduling_tests tests/queue_scheduling_tests.cpp)
  target_link_libraries(dynsyslab_queue_scheduling_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_queue_scheduling_tests COMMAND dynsyslab_queue_scheduling_tests)
  set_tests_properties(dynsyslab_queue_scheduling_tests PROPERTIES
    LABELS "native;workflow;queue;campaign" TIMEOUT 120)
  add_executable(dynsyslab_workflow_plan_tests tests/workflow_plan_tests.cpp)
  target_link_libraries(dynsyslab_workflow_plan_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_workflow_plan_tests COMMAND dynsyslab_workflow_plan_tests)
  add_executable(dynsyslab_solve_set_tests tests/solve_set_tests.cpp)
  target_link_libraries(dynsyslab_solve_set_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_solve_set_tests COMMAND dynsyslab_solve_set_tests)
  set_tests_properties(dynsyslab_solve_set_tests PROPERTIES
    LABELS "native;workflow;solver;ui;hierarchy")
  add_executable(dynsyslab_training_preflight_tests
    tests/training_preflight_tests.cpp)
  target_link_libraries(dynsyslab_training_preflight_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_training_preflight_tests
    COMMAND dynsyslab_training_preflight_tests)
  set_tests_properties(dynsyslab_training_preflight_tests PROPERTIES
    LABELS "native;workflow;solver;ui;training" TIMEOUT 60)
  add_executable(dynsyslab_pca_postprocess_tests tests/pca_postprocess_tests.cpp)
  target_link_libraries(dynsyslab_pca_postprocess_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_pca_postprocess_tests COMMAND dynsyslab_pca_postprocess_tests)
  set_tests_properties(dynsyslab_pca_postprocess_tests PROPERTIES
    LABELS "native;parity;postprocess;pca")
  add_executable(dynsyslab_controller_loops_tests tests/controller_loops_tests.cpp)
  target_link_libraries(dynsyslab_controller_loops_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_controller_loops_tests COMMAND dynsyslab_controller_loops_tests)
  add_executable(dynsyslab_krom_postprocess_tests tests/krom_postprocess_tests.cpp)
  target_link_libraries(dynsyslab_krom_postprocess_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_krom_postprocess_tests COMMAND dynsyslab_krom_postprocess_tests)
  set_tests_properties(dynsyslab_krom_postprocess_tests PROPERTIES
    LABELS "native;workflow;postprocess;krom")
  add_executable(dynsyslab_krom_control_fixes_tests tests/krom_control_fixes_tests.cpp)
  target_link_libraries(dynsyslab_krom_control_fixes_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_krom_control_fixes_tests COMMAND dynsyslab_krom_control_fixes_tests)
  set_tests_properties(dynsyslab_krom_control_fixes_tests PROPERTIES
    LABELS "native;workflow;postprocess;krom" TIMEOUT 300)
  add_executable(dynsyslab_krom_validation_tests tests/krom_validation_tests.cpp)
  target_link_libraries(dynsyslab_krom_validation_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_krom_validation_tests COMMAND dynsyslab_krom_validation_tests)
  set_tests_properties(dynsyslab_krom_validation_tests PROPERTIES
    LABELS "native;workflow;postprocess;krom;validation")
  add_executable(dynsyslab_echo_history_koopman_tests
    tests/echo_history_koopman_tests.cpp)
  target_link_libraries(dynsyslab_echo_history_koopman_tests PRIVATE
    dynsyslab_workflow)
  add_test(NAME dynsyslab_echo_history_koopman_tests
    COMMAND dynsyslab_echo_history_koopman_tests)
  set_tests_properties(dynsyslab_echo_history_koopman_tests PROPERTIES
    LABELS "native;workflow;postprocess;koopman;echo-history")
  add_executable(dynsyslab_expansion_producers_tests tests/expansion_producers_tests.cpp)
  target_link_libraries(dynsyslab_expansion_producers_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_expansion_producers_tests COMMAND dynsyslab_expansion_producers_tests)
  add_executable(dynsyslab_receiver_pipeline_tests tests/receiver_pipeline_tests.cpp)
  target_link_libraries(dynsyslab_receiver_pipeline_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_receiver_pipeline_tests COMMAND dynsyslab_receiver_pipeline_tests)
  add_executable(dynsyslab_experiment_sweep_tests tests/experiment_sweep_tests.cpp)
  target_link_libraries(dynsyslab_experiment_sweep_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_experiment_sweep_tests COMMAND dynsyslab_experiment_sweep_tests)
  add_executable(dynsyslab_ergodic_partition_query_tests tests/ergodic_partition_query_tests.cpp)
  target_link_libraries(dynsyslab_ergodic_partition_query_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_ergodic_partition_query_tests COMMAND dynsyslab_ergodic_partition_query_tests)
  set_tests_properties(dynsyslab_ergodic_partition_query_tests PROPERTIES LABELS "native;workflow;sweep" TIMEOUT 300)
  add_executable(dynsyslab_map_solve_tests tests/map_solve_tests.cpp)
  target_link_libraries(dynsyslab_map_solve_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_map_solve_tests COMMAND dynsyslab_map_solve_tests)
  set_tests_properties(dynsyslab_map_solve_tests PROPERTIES LABELS "native;workflow" TIMEOUT 300)
  add_executable(dynsyslab_discrete_map_tests tests/discrete_map_tests.cpp)
  target_link_libraries(dynsyslab_discrete_map_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_discrete_map_tests COMMAND dynsyslab_discrete_map_tests)
  set_tests_properties(dynsyslab_discrete_map_tests PROPERTIES LABELS "native;workflow" TIMEOUT 300)
  add_executable(dynsyslab_fitzhugh_nagumo_tests tests/fitzhugh_nagumo_tests.cpp)
  target_link_libraries(dynsyslab_fitzhugh_nagumo_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_fitzhugh_nagumo_tests COMMAND dynsyslab_fitzhugh_nagumo_tests)
  set_tests_properties(dynsyslab_fitzhugh_nagumo_tests PROPERTIES LABELS "native;workflow" TIMEOUT 300)
  add_executable(dynsyslab_interval_map_query_tests tests/interval_map_query_tests.cpp)
  target_link_libraries(dynsyslab_interval_map_query_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_interval_map_query_tests COMMAND dynsyslab_interval_map_query_tests)
  set_tests_properties(dynsyslab_interval_map_query_tests PROPERTIES LABELS "native;workflow" TIMEOUT 300)
  add_executable(dynsyslab_poincare_cascade_query_tests tests/poincare_cascade_query_tests.cpp)
  target_link_libraries(dynsyslab_poincare_cascade_query_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_poincare_cascade_query_tests COMMAND dynsyslab_poincare_cascade_query_tests)
  set_tests_properties(dynsyslab_poincare_cascade_query_tests PROPERTIES LABELS "native;workflow" TIMEOUT 300)
  add_executable(dynsyslab_transfer_operator_query_tests tests/transfer_operator_query_tests.cpp)
  target_link_libraries(dynsyslab_transfer_operator_query_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_transfer_operator_query_tests COMMAND dynsyslab_transfer_operator_query_tests)
  set_tests_properties(dynsyslab_transfer_operator_query_tests PROPERTIES LABELS "native;workflow" TIMEOUT 300)
  add_executable(dynsyslab_stroboscopic_map_query_tests tests/stroboscopic_map_query_tests.cpp)
  target_link_libraries(dynsyslab_stroboscopic_map_query_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_stroboscopic_map_query_tests COMMAND dynsyslab_stroboscopic_map_query_tests)
  set_tests_properties(dynsyslab_stroboscopic_map_query_tests PROPERTIES LABELS "native;workflow" TIMEOUT 120)
  add_executable(dynsyslab_bifurcation_atlas_query_tests tests/bifurcation_atlas_query_tests.cpp)
  target_link_libraries(dynsyslab_bifurcation_atlas_query_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_bifurcation_atlas_query_tests COMMAND dynsyslab_bifurcation_atlas_query_tests)
  set_tests_properties(dynsyslab_bifurcation_atlas_query_tests PROPERTIES LABELS "native;workflow" TIMEOUT 300)
  add_executable(dynsyslab_orbit_census_query_tests tests/orbit_census_query_tests.cpp)
  target_link_libraries(dynsyslab_orbit_census_query_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_orbit_census_query_tests COMMAND dynsyslab_orbit_census_query_tests)
  set_tests_properties(dynsyslab_orbit_census_query_tests PROPERTIES LABELS "native;workflow" TIMEOUT 300)
  add_executable(dynsyslab_family_design_level_frames_tests tests/family_design_level_frames_tests.cpp)
  target_link_libraries(dynsyslab_family_design_level_frames_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_family_design_level_frames_tests COMMAND dynsyslab_family_design_level_frames_tests)
  set_tests_properties(dynsyslab_family_design_level_frames_tests PROPERTIES LABELS "native;workflow" TIMEOUT 300)
  add_executable(dynsyslab_certificate_cover_driver_tests tests/certificate_cover_driver_tests.cpp)
  target_link_libraries(dynsyslab_certificate_cover_driver_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_certificate_cover_driver_tests COMMAND dynsyslab_certificate_cover_driver_tests ${CMAKE_SOURCE_DIR}/examples/native/experiments/family-certificate-level5/smoke.json)
  set_tests_properties(dynsyslab_certificate_cover_driver_tests PROPERTIES LABELS "native;workflow" TIMEOUT 1800)
  add_executable(dynsyslab_band_merge_query_tests tests/band_merge_query_tests.cpp)
  target_link_libraries(dynsyslab_band_merge_query_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_band_merge_query_tests COMMAND dynsyslab_band_merge_query_tests)
  add_executable(dynsyslab_analytic_progress_tests tests/analytic_progress_tests.cpp)
  target_link_libraries(dynsyslab_analytic_progress_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_analytic_progress_tests COMMAND dynsyslab_analytic_progress_tests)
  set_tests_properties(dynsyslab_analytic_progress_tests PROPERTIES LABELS "native;workflow" TIMEOUT 300)
  set_tests_properties(dynsyslab_band_merge_query_tests PROPERTIES LABELS "native;workflow;sweep" TIMEOUT 300)
  add_executable(dynsyslab_spectral_entry_query_tests tests/spectral_entry_query_tests.cpp)
  target_link_libraries(dynsyslab_spectral_entry_query_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_spectral_entry_query_tests COMMAND dynsyslab_spectral_entry_query_tests)
  set_tests_properties(dynsyslab_spectral_entry_query_tests PROPERTIES LABELS "native;workflow" TIMEOUT 300)
  add_executable(dynsyslab_cascade_analysis_query_tests tests/cascade_analysis_query_tests.cpp)
  target_link_libraries(dynsyslab_cascade_analysis_query_tests PRIVATE dynsyslab_queue)
  add_test(NAME dynsyslab_cascade_analysis_query_tests COMMAND dynsyslab_cascade_analysis_query_tests)
  set_tests_properties(dynsyslab_cascade_analysis_query_tests PROPERTIES LABELS "native;workflow" TIMEOUT 120)
  add_executable(dynsyslab_geometry_postprocess_tests tests/geometry_postprocess_tests.cpp)
  target_link_libraries(dynsyslab_geometry_postprocess_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_geometry_postprocess_tests COMMAND dynsyslab_geometry_postprocess_tests)
  add_executable(dynsyslab_field_model_workflow_tests tests/field_model_workflow_tests.cpp)
  target_link_libraries(dynsyslab_field_model_workflow_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_field_model_workflow_tests COMMAND dynsyslab_field_model_workflow_tests)
  add_executable(dynsyslab_pulse_control_workflow_tests tests/pulse_control_workflow_tests.cpp)
  target_link_libraries(dynsyslab_pulse_control_workflow_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_pulse_control_workflow_tests COMMAND dynsyslab_pulse_control_workflow_tests)
  add_executable(dynsyslab_reference_learning_job_tests tests/reference_learning_job_tests.cpp)
  target_link_libraries(dynsyslab_reference_learning_job_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_reference_learning_job_tests COMMAND dynsyslab_reference_learning_job_tests
    "${CMAKE_CURRENT_SOURCE_DIR}/../../examples/native/duffing-reference-learning.json")
  add_executable(dynsyslab_domain_field_tests tests/domain_field_tests.cpp)
  target_link_libraries(dynsyslab_domain_field_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_domain_field_tests COMMAND dynsyslab_domain_field_tests)
  add_executable(dynsyslab_coordinate_record_tests tests/coordinate_record_tests.cpp)
  target_link_libraries(dynsyslab_coordinate_record_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_coordinate_record_tests COMMAND dynsyslab_coordinate_record_tests)
  add_executable(dynsyslab_coordinate_fixes_tests tests/coordinate_fixes_tests.cpp)
  target_link_libraries(dynsyslab_coordinate_fixes_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_coordinate_fixes_tests COMMAND dynsyslab_coordinate_fixes_tests)
  add_executable(dynsyslab_hankel_svd_record_tests tests/hankel_svd_record_tests.cpp)
  target_link_libraries(dynsyslab_hankel_svd_record_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_hankel_svd_record_tests COMMAND dynsyslab_hankel_svd_record_tests)
  add_executable(dynsyslab_hdmd_scattered_krom_tests
    tests/hdmd_scattered_krom_tests.cpp)
  target_link_libraries(dynsyslab_hdmd_scattered_krom_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_hdmd_scattered_krom_tests
    COMMAND dynsyslab_hdmd_scattered_krom_tests)
  set_tests_properties(dynsyslab_hdmd_scattered_krom_tests PROPERTIES
    LABELS "native;workflow;postprocess;krom;hdmd")
  # Frozen-reference and analytic replacements for the retired MATLAB parity scripts.
  add_executable(dynsyslab_colbrook_reference_tests tests/colbrook_reference_tests.cpp)
  target_link_libraries(dynsyslab_colbrook_reference_tests PRIVATE dynsyslab_workflow dynsyslab_numerics)
  target_compile_definitions(dynsyslab_colbrook_reference_tests PRIVATE
    DYNSYSLAB_REFERENCE_DATA="${CMAKE_CURRENT_SOURCE_DIR}/tests/data")
  add_test(NAME dynsyslab_colbrook_reference_tests COMMAND dynsyslab_colbrook_reference_tests)
  set_tests_properties(dynsyslab_colbrook_reference_tests PROPERTIES
    LABELS "native;workflow;koopman;spectral;reference")
  add_executable(dynsyslab_rpe_hdmd_reference_tests tests/rpe_hdmd_reference_tests.cpp)
  target_link_libraries(dynsyslab_rpe_hdmd_reference_tests PRIVATE dynsyslab_workflow dynsyslab_numerics)
  add_test(NAME dynsyslab_rpe_hdmd_reference_tests COMMAND dynsyslab_rpe_hdmd_reference_tests)
  set_tests_properties(dynsyslab_rpe_hdmd_reference_tests PROPERTIES
    LABELS "native;workflow;rpe;hdmd;reference")
  add_executable(dynsyslab_linear_systems_postprocess_tests
    tests/linear_systems_postprocess_tests.cpp)
  target_link_libraries(dynsyslab_linear_systems_postprocess_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_linear_systems_postprocess_tests
    COMMAND dynsyslab_linear_systems_postprocess_tests)
  set_tests_properties(dynsyslab_linear_systems_postprocess_tests PROPERTIES
    LABELS "native;workflow;postprocess;linear-systems")
  add_executable(dynsyslab_empirical_observability_postprocess_tests
    tests/empirical_observability_postprocess_tests.cpp)
  target_link_libraries(dynsyslab_empirical_observability_postprocess_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_empirical_observability_postprocess_tests
    COMMAND dynsyslab_empirical_observability_postprocess_tests)
  set_tests_properties(dynsyslab_empirical_observability_postprocess_tests PROPERTIES
    LABELS "native;workflow;postprocess;linear-systems")
  add_executable(dynsyslab_bilinear_certificate_tests tests/bilinear_certificate_tests.cpp)
  target_link_libraries(dynsyslab_bilinear_certificate_tests PRIVATE dynsyslab_workflow dynsyslab_numerics)
  add_test(NAME dynsyslab_bilinear_certificate_tests COMMAND dynsyslab_bilinear_certificate_tests)
  set_tests_properties(dynsyslab_bilinear_certificate_tests PROPERTIES
    LABELS "native;workflow;postprocess;krom;control")
  add_executable(dynsyslab_input_map_datasets_tests tests/input_map_datasets_tests.cpp)
  target_link_libraries(dynsyslab_input_map_datasets_tests PRIVATE dynsyslab_workflow dynsyslab_numerics)
  add_test(NAME dynsyslab_input_map_datasets_tests COMMAND dynsyslab_input_map_datasets_tests)
  set_tests_properties(dynsyslab_input_map_datasets_tests PROPERTIES
    LABELS "native;workflow;postprocess;krom;control")
  add_executable(dynsyslab_bilinear_workflow_tests tests/bilinear_workflow_tests.cpp)
  target_link_libraries(dynsyslab_bilinear_workflow_tests PRIVATE dynsyslab_workflow dynsyslab_numerics)
  add_test(NAME dynsyslab_bilinear_workflow_tests COMMAND dynsyslab_bilinear_workflow_tests)
  set_tests_properties(dynsyslab_bilinear_workflow_tests PROPERTIES
    LABELS "native;workflow;postprocess;krom;control")
  add_executable(dynsyslab_mode_selection_tests tests/mode_selection_tests.cpp)
  target_link_libraries(dynsyslab_mode_selection_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_mode_selection_tests COMMAND dynsyslab_mode_selection_tests)
  set_tests_properties(dynsyslab_mode_selection_tests PROPERTIES
    LABELS "native;workflow;postprocess;mode-selection")
  add_executable(dynsyslab_model_fit_fixes_tests tests/model_fit_fixes_tests.cpp)
  target_link_libraries(dynsyslab_model_fit_fixes_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_model_fit_fixes_tests COMMAND dynsyslab_model_fit_fixes_tests)
  set_tests_properties(dynsyslab_model_fit_fixes_tests PROPERTIES LABELS "native;workflow;postprocess;krom")
  add_executable(dynsyslab_boundary_postprocess_tests
    tests/boundary_postprocess_tests.cpp)
  target_link_libraries(dynsyslab_boundary_postprocess_tests PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_boundary_postprocess_tests
    COMMAND dynsyslab_boundary_postprocess_tests)
  set_tests_properties(dynsyslab_boundary_postprocess_tests PROPERTIES
    LABELS "native;workflow;postprocess;krom;boundary")
  add_executable(dynsyslab_eigenvalue_optimization_postprocess_tests
    tests/eigenvalue_optimization_postprocess_tests.cpp)
  target_link_libraries(dynsyslab_eigenvalue_optimization_postprocess_tests
    PRIVATE dynsyslab_workflow)
  add_test(NAME dynsyslab_eigenvalue_optimization_postprocess_tests
    COMMAND dynsyslab_eigenvalue_optimization_postprocess_tests)
  set_tests_properties(dynsyslab_eigenvalue_optimization_postprocess_tests PROPERTIES
    LABELS "native;workflow;postprocess;koopman;spectrum")
  set(_dsl_case_study_root "${CMAKE_CURRENT_SOURCE_DIR}/../..")
  # Private parity test: runs only where the author's local K-ROM archive exists (never in a
  # public clone or a release), so the archive is located by pattern rather than named.
  file(GLOB _dsl_duffing_case_archive
    "${_dsl_case_study_root}/archives/derived/koopman-krom-extract/duffing-reference-free-training-30-exact-ics__*__f5b4dab7.np[z]")
  if(DYNSYSLAB_ENABLE_ARCHIVE_IO AND DYNSYSLAB_ENABLE_LINALG
      AND DYNSYSLAB_ENABLE_SUNDIALS AND EXISTS "${_dsl_duffing_case_archive}")
    add_executable(dynsyslab_klqr_case_study_parity_tests
      tests/klqr_case_study_parity_tests.cpp)
    target_link_libraries(dynsyslab_klqr_case_study_parity_tests
      PRIVATE dynsyslab_workflow)
    add_test(NAME dynsyslab_klqr_case_study_parity_tests
      COMMAND dynsyslab_klqr_case_study_parity_tests "${_dsl_case_study_root}")
    set_tests_properties(dynsyslab_klqr_case_study_parity_tests PROPERTIES
      LABELS "native;parity;klqr;case-study" TIMEOUT 120
      WORKING_DIRECTORY "${_dsl_case_study_root}")
  endif()
endif()

dynsyslab_tests_end()
add_library(dynsyslab_workflow_c_api SHARED src/WorkflowCApi.cpp)
target_include_directories(dynsyslab_workflow_c_api PUBLIC include)
target_compile_features(dynsyslab_workflow_c_api PUBLIC cxx_std_17)
target_compile_definitions(dynsyslab_workflow_c_api PRIVATE
  DYNSYSLAB_WORKFLOW_C_API_BUILD=1)
target_link_libraries(dynsyslab_workflow_c_api PRIVATE dynsyslab_workflow dynsyslab_queue
  PUBLIC dynsyslab_c_api)
if(MSVC)
  target_compile_options(dynsyslab_workflow_c_api PRIVATE /W4 /permissive- /EHsc /utf-8)
endif()

install(TARGETS dynsyslab_workflow dynsyslab_workflow_c_api dynsyslab_queue
  ARCHIVE DESTINATION lib LIBRARY DESTINATION bin
  RUNTIME DESTINATION bin)
install(DIRECTORY include/ DESTINATION include)

if(BUILD_TESTING AND DYNSYSLAB_BUILD_TESTS)
  dynsyslab_tests_begin()
  add_executable(dynsyslab_krom_audit_query_tests tests/krom_audit_query_tests.cpp)
  target_link_libraries(dynsyslab_krom_audit_query_tests PRIVATE dynsyslab_workflow dynsyslab_workflow_c_api)
  add_test(NAME dynsyslab_krom_audit_query_tests COMMAND dynsyslab_krom_audit_query_tests)
endif()

# Remote workers (docs/architecture/REMOTE_WORKERS.md): coordinator, worker, bundle and a minimal
# HTTP/1.1 layer over the system sockets; no further dependency.
dynsyslab_tests_end()
add_library(dynsyslab_remote SHARED src/RemoteHttp.cpp src/RemoteSupport.cpp src/RemoteProtocol.cpp
  src/RemoteBundle.cpp src/RemoteToolRepo.cpp src/RemoteLease.cpp src/RemoteCoordinator.cpp src/RemoteControl.cpp src/RemoteWorker.cpp
  src/RemoteJobSpec.cpp src/RemoteJobStore.cpp src/RemoteJobProcess.cpp src/RemoteJobWorker.cpp src/RemoteJobClient.cpp)
target_include_directories(dynsyslab_remote PUBLIC include)
target_link_libraries(dynsyslab_remote PUBLIC dynsyslab_queue)
target_compile_features(dynsyslab_remote PUBLIC cxx_std_17)
if(WIN32)
  target_link_libraries(dynsyslab_remote PRIVATE ws2_32 bcrypt advapi32)
  set_target_properties(dynsyslab_remote PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
  target_compile_definitions(dynsyslab_remote PUBLIC WIN32_LEAN_AND_MEAN NOMINMAX)
endif()
if(MSVC)
  target_compile_options(dynsyslab_remote PRIVATE /W4 /permissive- /EHsc /utf-8)
else()
  target_compile_options(dynsyslab_remote PRIVATE -Wall -Wextra -Wpedantic)
endif()
install(TARGETS dynsyslab_remote ARCHIVE DESTINATION lib LIBRARY DESTINATION bin RUNTIME DESTINATION bin)

if(BUILD_TESTING AND DYNSYSLAB_BUILD_TESTS)
  dynsyslab_tests_begin()
  add_executable(dynsyslab_remote_protocol_tests tests/remote_protocol_tests.cpp)
  target_include_directories(dynsyslab_remote_protocol_tests PRIVATE src)
  target_link_libraries(dynsyslab_remote_protocol_tests PRIVATE dynsyslab_remote)
  add_test(NAME dynsyslab_remote_protocol_tests COMMAND dynsyslab_remote_protocol_tests)
  set_tests_properties(dynsyslab_remote_protocol_tests PROPERTIES LABELS "native;workflow;queue;remote" TIMEOUT 60)
  add_executable(dynsyslab_remote_loopback_tests tests/remote_loopback_tests.cpp)
  target_include_directories(dynsyslab_remote_loopback_tests PRIVATE src)
  target_link_libraries(dynsyslab_remote_loopback_tests PRIVATE dynsyslab_remote)
  add_test(NAME dynsyslab_remote_loopback_tests COMMAND dynsyslab_remote_loopback_tests)
  set_tests_properties(dynsyslab_remote_loopback_tests PROPERTIES LABELS "native;workflow;queue;remote;sweep" TIMEOUT 300)
endif()
