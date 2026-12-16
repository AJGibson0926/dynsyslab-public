execute_process(
  COMMAND "${CLI}" generate-ics "${JOB}"
  RESULT_VARIABLE status
  OUTPUT_VARIABLE output
  ERROR_VARIABLE error)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "generate-ics failed: ${error}")
endif()
string(JSON schema GET "${output}" schema)
string(JSON count GET "${output}" trajectory_count)
string(JSON first_x GET "${output}" values 0 0)
if(NOT schema STREQUAL "dynsyslab.initial-conditions/v1")
  message(FATAL_ERROR "unexpected IC response schema: ${schema}")
endif()
if(NOT count EQUAL 1 OR NOT first_x EQUAL -1)
  message(FATAL_ERROR "unexpected generated IC response: ${output}")
endif()

# A cluster of three along a line through (0, 1), beside one of one state: sizes of their own, and a law along a curve.
file(READ "${JOB}" job)
string(JSON job SET "${job}" initial_conditions [=[{"mode": "explicit", "count": 4, "clusters": 2, "cluster_sizes": [1, 3],
  "values": [[5, 6], [0, 0], [0, 0], [0, 0]], "cluster_specs": [null, {"mode": "curve", "shape": "line", "center": [0, 1],
  "size": 0.5, "distribution": "triangular", "mean": 0.5, "spread": 0.2, "seed": 3}]}]=])
set(drawn "${CMAKE_CURRENT_BINARY_DIR}/drawn-cluster.json")
file(WRITE "${drawn}" "${job}")
execute_process(COMMAND "${CLI}" generate-ics "${drawn}" RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE error)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "generate-ics failed on a drawn cluster: ${error}")
endif()
string(JSON kept GET "${output}" values 0 0)
if(NOT kept EQUAL 5)
  message(FATAL_ERROR "the first cluster changed: ${output}")
endif()
foreach(row 1 2 3)
  string(JSON x GET "${output}" values ${row} 0)
  string(JSON y GET "${output}" values ${row} 1)
  if(NOT y EQUAL 1 OR x GREATER 0.1 OR x LESS -0.1)
    message(FATAL_ERROR "a drawn state is off its line or beyond its law: ${output}")
  endif()
endforeach()
