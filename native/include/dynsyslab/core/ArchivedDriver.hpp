#pragma once
// The sinusoidal driver of an archived run, whichever record names it: a solve's `system_driver`, or the
// `driver` of a derived record's system configuration. Amplitude 0 when the run has none.
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/System.hpp>

namespace dynsyslab::core {

[[nodiscard]] SinusoidalDriver archivedDriver(const json::Value& metadata);
[[nodiscard]] json::Value driverJson(const SinusoidalDriver& driver);

}  // namespace dynsyslab::core
