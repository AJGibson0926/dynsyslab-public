# DYNSYSLAB_DEV_UI: the interface compiled for fast edits, not for use: no optimisation, one precompiled header, no copying of
# library DLLs after each link (they are in bin already). The core, workflow and their tests are untouched. A build with this
# option cannot be installed. Turn it on and off with tools/build/ui-loop.sh; timings in docs/BUILD_SPEED.md.
set(DYNSYSLAB_DEV_UI_HEADER "${CMAKE_CURRENT_LIST_DIR}/../native_ui/DevPrecompiled.hpp")

macro(dynsyslab_dev_ui_begin)
  if(DYNSYSLAB_DEV_UI AND MSVC)
    string(REPLACE "/O2 /Ob2" "/Od" CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE}")
    set(VCPKG_APPLOCAL_DEPS OFF)
  endif()
endmacro()

function(dynsyslab_dev_ui_end)
  if(NOT (DYNSYSLAB_DEV_UI AND MSVC))
    return()
  endif()
  foreach(_target dynsyslab_ui_support dynsyslab_viewer_services dynsyslab_viewer_workbench dynsyslab_compute)
    if(TARGET ${_target})
      set_target_properties(${_target} PROPERTIES DISABLE_PRECOMPILE_HEADERS OFF)
      target_precompile_headers(${_target} PRIVATE "${DYNSYSLAB_DEV_UI_HEADER}")
    endif()
  endforeach()
  install(CODE "message(FATAL_ERROR \"This build has DYNSYSLAB_DEV_UI on (no optimisation). Turn it off first: bash tools/build/ui-loop.sh STREAM off\")")
endfunction()
