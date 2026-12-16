#pragma once
// Weights, covariances, gains and lifted vectors given for a K-ROM's real lifted coordinates
// (KoopmanModel::splitModes), in either layout: one block per conjugate pair, or the older one with both
// members of each pair (the "stored" layout of archives and jobs written before 2026-11-29). With
// z_stored = T z the maps are exact: Q = T' Q_stored T, W = T^+ W_stored T^+', K = K_stored T, L = T^+ L_stored.
// A scalar weight is per stored eigenfunction, so designs keep the numbers they had: Q gives a conjugate pair 2 Q on each
// of its two coordinates and a complex eigenfunction stored without its conjugate Q. A list [q, q] is q on each either way.
// (Four weights for a single pair read as the stored diagonal.)
#include <dynsyslab/core/KoopmanModel.hpp>

#include <vector>

namespace dynsyslab::core {

// State penalty: a scalar (empty values), a diagonal, or a square matrix.
[[nodiscard]] std::vector<double> splitStateWeight(const KoopmanModel& model, const std::vector<double>& values,
                                                   double scalar, const char* name);
// Process-noise covariance, in the same forms.
[[nodiscard]] std::vector<double> splitCovariance(const KoopmanModel& model, const std::vector<double>& values,
                                                  double scalar, const char* name);
// A lifted vector.
[[nodiscard]] std::vector<double> splitCoordinates(const KoopmanModel& model, std::vector<double> values, const char* name);
// rows x coordinates (a feedback gain or a readout).
[[nodiscard]] std::vector<double> splitGain(const KoopmanModel& model, std::vector<double> gain, std::size_t rows,
                                            const char* name);
// coordinates x columns (an estimator gain).
[[nodiscard]] std::vector<double> splitRows(const KoopmanModel& model, std::vector<double> matrix, std::size_t columns,
                                            const char* name);
// The stored-layout values of a split vector.
[[nodiscard]] std::vector<double> storedSplitValues(const KoopmanModel& model, const std::vector<double>& split);

}  // namespace dynsyslab::core
