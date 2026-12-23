# `sweep submit` queues the Lyapunov/Floquet label jobs (`sweep_labels`) behind the sweep by itself,
# and `--no-labels` opts out. Only enqueues: no scheduler is started, nothing is computed.
cmake_policy(SET CMP0054 NEW)

if(NOT EXISTS "${CLI}" OR NOT EXISTS "${SPEC}")
  message(FATAL_ERROR "compiled CLI or sweep spec is missing")
endif()
file(REMOVE_RECURSE "${ROOT}")

execute_process(COMMAND "${CLI}" sweep submit "${SPEC}" --archive-root "${ROOT}"
    --set campaign.axes.0.points=16 --set campaign.systems_per_job=4
  RESULT_VARIABLE status OUTPUT_VARIABLE submitted ERROR_VARIABLE error TIMEOUT 60)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "sweep submit failed: ${error}")
endif()
string(JSON labelJobs LENGTH "${submitted}" payload labels job_ids)
string(JSON priority GET "${submitted}" payload labels priority)
# One job now plus one after the every-8th pending chunk (4 chunks: the last one).
if(labelJobs LESS 2)
  message(FATAL_ERROR "expected the label jobs to follow the sweep, got ${labelJobs}: ${submitted}")
endif()
if(NOT priority LESS 0)
  message(FATAL_ERROR "label jobs must run after the sweep's own chunks (priority ${priority})")
endif()

file(REMOVE_RECURSE "${ROOT}")
execute_process(COMMAND "${CLI}" sweep submit "${SPEC}" --archive-root "${ROOT}" --no-labels
    --set campaign.axes.0.points=16 --set campaign.systems_per_job=4
  RESULT_VARIABLE status OUTPUT_VARIABLE plain ERROR_VARIABLE error TIMEOUT 60)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "sweep submit --no-labels failed: ${error}")
endif()
string(JSON none ERROR_VARIABLE missing GET "${plain}" payload labels)
if(NOT missing)
  message(FATAL_ERROR "--no-labels still queued label jobs: ${plain}")
endif()
file(REMOVE_RECURSE "${ROOT}")
