#pragma once
// What a job, query or analysis uses for a number its request leaves out: resources/settings/job-defaults.json, by the reading
// source file and the entry ("flip-cascade.levels"). docs/architecture/SETTINGS.md; tools/build/settings-check.py checks the names.
#include <dynsyslab/core/Settings.hpp>

namespace dynsyslab::workflow {
[[nodiscard]] inline double jobDefault(const char* entry) { return core::settings::number("job-defaults", entry); }
}  // namespace dynsyslab::workflow
