#pragma once
// The eigenvalues a K-ROM left behind: those of the K-ROM it was extracted from, drawn faintly beside its own.
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Json.hpp>

#include <complex>
#include <filesystem>
#include <functional>
#include <vector>

namespace dsl {

// A faint, unselectable trace of the parent's eigenvalues that are not among `own`, in the plane of `plane` (a parent's
// spectrum to display values); no points when the K-ROM has no parent or the parent's archive is gone.
Trace parentEigenvalues(const dynsyslab::core::json::Value& metadata, const std::vector<std::complex<double>>& own,
                        const std::function<std::vector<std::complex<double>>(const std::filesystem::path& parent)>& plane);

}  // namespace dsl
