#pragma once
// A "waveform" control's input sampled by the solver's own law (PrescribedControl.cpp), for previews
// that must show exactly what a solve applies. Times and frequencies are in model units (no system
// scaling); invalid settings throw the solver's own error.
#include <dynsyslab/workflow/Json.hpp>

#include <cstddef>
#include <vector>

namespace dynsyslab::workflow {

[[nodiscard]] std::vector<double> sampleWaveform(const json::Value& settings, double start, double stop,
                                                 std::size_t count);

}  // namespace dynsyslab::workflow
