#pragma once

#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/Json.hpp>

#include <filesystem>
#include <string>
#include <vector>

namespace dsl {

// A controller's loop along its target (a controller_loops archive): the plant and the law are linearised at each target
// state, so every classical quantity is a function of the target state, and so of time.
//   loop_margins       gain, phase and delay margins, min |1 + L|, the slowest pole and the target, against time; then the
//                      margins against each target state
//   loop_poles         closed- and open-loop poles in the plane, coloured by time, and their real and imaginary parts in time
//   nyquist, loop_bode, sensitivity        the curves of every time in one plane, coloured by time
//   nyquist_surface, loop_bode_surface,
//   sensitivity_surface                    the same curves as a surface, time along the target as the third axis
// Frozen-time loops describe a slowly varying loop (Rugh & Shamma 2000, Automatica 36:1401-1425); margins as in
// Astrom & Murray, Feedback Systems, 2nd ed., 2021, ch. 10.
bool isAlongTarget(const dynsyslab::core::json::Value& metadata);
bool isAlongTargetView(const std::string& view);
std::vector<std::string> alongTargetViews();
Payload buildAlongTargetPayload(const std::filesystem::path& source, const std::string& view,
                                const dynsyslab::core::NpzRecord& record, const dynsyslab::core::json::Value& metadata);

}  // namespace dsl
