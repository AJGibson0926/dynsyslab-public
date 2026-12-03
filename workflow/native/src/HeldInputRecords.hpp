#pragma once
// Held-input pairs (psi_k, u_k) -> psi_{k+1} from forced records, for every coordinate
// kind: state/observable KROMs, measured coordinates, and causal-history KROMs (through
// the frozen transform). Shared by input_map and bilinear_certificate.
//
// A pair is usable only when u really was constant across the interval:
//   control_interval_values            interval-aligned, always held;
//   sampled control, clock = N * dt    held across each output interval;
//   sampled control, other clock       refused when strict;
//   other sample-aligned records       strict keeps only pairs with u_{k+1} == u_k.
#include "PostprocessInternal.hpp"

#include <dynsyslab/core/ControlRegression.hpp>
#include <dynsyslab/core/HistoryObservation.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>

#include <complex>
#include <cstddef>
#include <filesystem>
#include <vector>

namespace dynsyslab::workflow::postprocess_detail {

// How a record's input runs between its samples: held (interval inputs, a sampled controller whose clock is
// a whole number of record steps, or no record of it), or linear (a command the solver evaluated continuously).
[[nodiscard]] dynsyslab::core::InputBetweenSamples inputBetween(const SourceData& source, double dt);

struct HeldInputRow {
    std::vector<std::complex<double>> psi, next;
    double u{};
    std::vector<double> past;  // u_{k-1}, ..., u_{k-L} when memoryLags = L > 0 (input_memory fits)
};

struct HeldInputRecords {
    std::vector<HeldInputRow> rows;
    double sampleTime{};
    std::size_t droppedAtInputChange{};  // strict mode: pairs whose input was not held
};

// `transform` is required for causal-history KROMs and ignored otherwise. Reads
// fit_start, measurement_observable and (not for history) state_window from settings.
// memoryLags > 0 keeps only pairs with L earlier inputs on record and fills HeldInputRow::past.
HeldInputRecords heldInputRecords(const dynsyslab::core::KoopmanModel& model,
    const dynsyslab::core::FrozenHistoryTransform* transform,
    const std::vector<std::filesystem::path>& sources, const json::Value& settings, bool strictHold,
    std::size_t memoryLags = 0);

}  // namespace dynsyslab::workflow::postprocess_detail
