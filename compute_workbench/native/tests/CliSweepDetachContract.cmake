# `sweep submit --detach` returns at once even when its output is a pipe (execute_process captures
# stdout and stderr through pipes): the detached server must not inherit them. The sweep is still
# running when submit returns; the server is then stopped and the archive removed.
cmake_policy(SET CMP0054 NEW)

if(NOT EXISTS "${CLI}" OR NOT EXISTS "${SPEC}")
  message(FATAL_ERROR "compiled CLI or sweep spec is missing")
endif()
file(REMOVE_RECURSE "${ROOT}")

string(TIMESTAMP started "%s" UTC)
# 48 points after a 500-period transient: tens of seconds of work, far beyond the timeout below.
execute_process(COMMAND "${CLI}" sweep submit "${SPEC}" --detach --archive-root "${ROOT}"
    --set campaign.axes.0.points=48 --set campaign.systems_per_job=4
  RESULT_VARIABLE status OUTPUT_VARIABLE submitted ERROR_VARIABLE error TIMEOUT 20)
string(TIMESTAMP finished "%s" UTC)
math(EXPR seconds "${finished} - ${started}")
if(NOT status EQUAL 0)
  message(FATAL_ERROR "sweep submit --detach failed or did not return (${status}, ${seconds} s): ${error}")
endif()
string(JSON pid GET "${submitted}" payload server process_id)
string(JSON status_file GET "${submitted}" payload status_file)
string(JSON id GET "${submitted}" payload sweep_id)

execute_process(COMMAND "${CLI}" sweep status "${id}" --archive-root "${ROOT}"
  RESULT_VARIABLE status OUTPUT_VARIABLE current ERROR_VARIABLE error TIMEOUT 20)
string(JSON state GET "${current}" payload state)

# Stop the detached server before judging, so a failure leaves nothing running.
if(WIN32)
  execute_process(COMMAND taskkill /F /T /PID ${pid} OUTPUT_QUIET ERROR_QUIET)
else()
  execute_process(COMMAND kill ${pid} OUTPUT_QUIET ERROR_QUIET)
endif()

if(seconds GREATER 15)
  message(FATAL_ERROR "sweep submit --detach took ${seconds} s to return")
endif()
if(NOT EXISTS "${status_file}" OR state STREQUAL "completed")
  message(FATAL_ERROR "the sweep should still be running when submit returns (state ${state})")
endif()
execute_process(COMMAND "${CMAKE_COMMAND}" -E sleep 1)
file(REMOVE_RECURSE "${ROOT}")
