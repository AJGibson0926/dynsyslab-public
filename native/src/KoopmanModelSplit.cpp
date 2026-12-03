// The real split of a K-ROM's eigenfunctions. The complex eigenfunctions of a real system come in conjugate
// pairs; keeping both members as four real states is not a minimal realization, because the
// conjugate-inconsistent directions are uncontrollable and unobservable (Kalman, J. SIAM Control 1, 1963).
// One 2 x 2 real block stands for a pair; settings in the redundant layout map to it (KoopmanSplit.hpp).
#include <dynsyslab/core/KoopmanModel.hpp>
#include <dynsyslab/core/KoopmanSplit.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using Complex = std::complex<double>;

// Is f_k = ratio conj(f_j)? `value(j, i)` are the coefficients (or base-point values) that the two functions
// combine with the same real weights.
template <class Value>
std::optional<Complex> conjugateRatio(const Value& value, std::size_t count, std::size_t j, std::size_t k) {
    double energy = 0.0, partnerEnergy = 0.0, error = 0.0;
    Complex cross{};
    bool plain = true;
    for (std::size_t i = 0; i < count; ++i) {
        energy += std::norm(value(j, i));
        partnerEnergy += std::norm(value(k, i));
        cross += value(j, i) * value(k, i);
        plain = plain && value(k, i) == std::conj(value(j, i));
    }
    if (!(energy > 0.0) || !(partnerEnergy > 0.0)) return std::nullopt;
    if (plain) return Complex(1.0, 0.0);
    const auto ratio = cross / energy;
    for (std::size_t i = 0; i < count; ++i) error += std::norm(value(k, i) - ratio * std::conj(value(j, i)));
    if (!(error <= 1e-12 * partnerEnergy)) return std::nullopt;
    return ratio;
}
// The phase of f_j when it is real up to one (to 1e-4 of its energy).
template <class Value>
std::optional<Complex> realPhase(const Value& value, std::size_t count, std::size_t j) {
    double energy = 0.0;
    Complex square{};
    bool real = true;
    for (std::size_t i = 0; i < count; ++i) {
        energy += std::norm(value(j, i));
        square += value(j, i) * value(j, i);
        real = real && value(j, i).imag() == 0.0;
    }
    if (real || !(energy > 0.0)) return Complex(1.0, 0.0);
    if (std::abs(square) < (1.0 - 1e-4) * energy) return std::nullopt;
    const auto phase = std::sqrt(square / std::abs(square));  // principal root: Re >= 0
    return std::abs(phase.imag()) <= 1e-12 ? Complex(1.0, 0.0) : phase;
}
}  // namespace

void KoopmanModel::pairModes() {
    splitModes_.clear();
    splitDimension_ = 0;
    const std::size_t modes = liftedDimension();
    const auto rate = [&](std::size_t j) {
        const auto value = spectrum().continuousRate(j);
        return value ? *value : spectrum().values()[j];
    };
    const auto ratio = [&](std::size_t j, std::size_t k) {
        if (scattered_) {
            const auto& values = scattered_->data().trainingValues;
            return conjugateRatio([&](std::size_t mode, std::size_t i) { return values[i * modes + mode]; },
                                  values.size() / modes, j, k);
        }
        const auto& c = polynomial_->coefficients();  // dictionary terms are real
        const std::size_t terms = polynomial_->dictionary().size();
        return conjugateRatio([&](std::size_t mode, std::size_t i) { return c[mode * terms + i]; }, terms, j, k);
    };
    const auto phase = [&](std::size_t j) {
        if (scattered_) {
            const auto& values = scattered_->data().trainingValues;
            return realPhase([&](std::size_t mode, std::size_t i) { return values[i * modes + mode]; },
                             values.size() / modes, j);
        }
        const auto& c = polynomial_->coefficients();
        const std::size_t terms = polynomial_->dictionary().size();
        return realPhase([&](std::size_t mode, std::size_t i) { return c[mode * terms + i]; }, terms, j);
    };
    std::vector<bool> used(modes, false);
    for (std::size_t j = 0; j < modes; ++j) {
        if (used[j]) continue;
        used[j] = true;
        SplitMode block;
        block.mode = j;
        if (isRealMode(j))  // two real eigenfunctions of one eigenvalue may be stored as a complex combination
            if (const auto found = phase(j)) { block.real = true; block.phase = *found; }
        block.coordinate = splitDimension_;
        const auto value = rate(j);
        for (std::size_t k = j + 1; !block.real && !block.partner && k < modes; ++k) {
            if (used[k] || isRealMode(k) != isRealMode(j)) continue;
            if (std::abs(rate(k) - std::conj(value)) > 1e-8 + 1e-5 * std::abs(value)) continue;  // the functions decide
            if (const auto found = ratio(j, k)) { block.partner = k; block.ratio = *found; used[k] = true; }
        }
        splitDimension_ += block.real ? 1 : 2;
        splitModes_.push_back(block);
    }
}

std::vector<double> KoopmanModel::splitDiagonal(const std::vector<Complex>& perMode) const {
    if (perMode.size() != liftedDimension()) throw std::invalid_argument("split diagonal needs one factor per mode");
    const std::size_t n = splitDimension();
    std::vector<double> result(n * n, 0.0);
    for (const auto& block : splitModes_) {
        const auto value = perMode[block.mode];
        const auto row = block.coordinate;
        result[row * n + row] = value.real();
        if (block.real) continue;
        result[row * n + row + 1] = -value.imag();
        result[(row + 1) * n + row] = value.imag();
        result[(row + 1) * n + row + 1] = value.real();
    }
    return result;
}

std::size_t KoopmanModel::storedSplitDimension() const noexcept {
    std::size_t result = 0;
    for (std::size_t j = 0; j < liftedDimension(); ++j) result += isRealMode(j) ? 1 : 2;
    return result;
}

std::vector<double> KoopmanModel::storedSplitExpansion() const {
    const std::size_t n = splitDimension(), stored = storedSplitDimension();
    std::vector<std::size_t> first(liftedDimension());
    std::size_t next = 0;
    for (std::size_t j = 0; j < liftedDimension(); ++j) { first[j] = next; next += isRealMode(j) ? 1 : 2; }
    std::vector<double> T(stored * n, 0.0);
    for (const auto& block : splitModes_) {
        const auto row = first[block.mode], column = block.coordinate;
        T[row * n + column] = 1.0;
        if (block.real) continue;
        const bool one = isRealMode(block.mode);  // that layout kept the real part alone
        if (!one) T[(row + 1) * n + column + 1] = 1.0;
        if (!block.partner) continue;
        const auto partner = first[*block.partner];  // ratio (a - i b)
        T[partner * n + column] = block.ratio.real();
        T[partner * n + column + 1] = block.ratio.imag();
        if (one) continue;
        T[(partner + 1) * n + column] = block.ratio.imag();
        T[(partner + 1) * n + column + 1] = -block.ratio.real();
    }
    return T;
}

namespace {
// left (rows x inner) times right (inner x columns); small dense blocks, so no linear-algebra library here.
std::vector<double> product(const std::vector<double>& left, std::size_t rows, std::size_t inner,
                            const std::vector<double>& right, std::size_t columns) {
    std::vector<double> out(rows * columns, 0.0);
    for (std::size_t i = 0; i < rows; ++i)
        for (std::size_t k = 0; k < inner; ++k) {
            const double value = left[i * inner + k];
            if (value == 0.0) continue;
            for (std::size_t j = 0; j < columns; ++j) out[i * columns + j] += value * right[k * columns + j];
        }
    return out;
}

std::vector<double> transposed(const std::vector<double>& M, std::size_t rows, std::size_t columns) {
    std::vector<double> out(M.size());
    for (std::size_t i = 0; i < rows; ++i)
        for (std::size_t j = 0; j < columns; ++j) out[j * rows + i] = M[i * columns + j];
    return out;
}

// T^+ (split x stored): T^T T is diagonal (1 + |ratio|^2 on a pair), so T^+ = (T^T T)^-1 T^T.
std::vector<double> projection(const std::vector<double>& T, std::size_t stored, std::size_t n) {
    auto P = transposed(T, stored, n);
    for (std::size_t i = 0; i < n; ++i) {
        double weight = 0.0;
        for (std::size_t j = 0; j < stored; ++j) weight += P[i * stored + j] * P[i * stored + j];
        for (std::size_t j = 0; weight > 0.0 && j < stored; ++j) P[i * stored + j] /= weight;
    }
    return P;
}

std::vector<double> matrixOf(const std::vector<double>& values, double scalar, std::size_t n, const char* name) {
    if (values.size() == n * n) return values;
    if (!values.empty() && values.size() != n)
        throw std::invalid_argument(std::string(name) + " must be scalar, diagonal, or square");
    std::vector<double> result(n * n, 0.0);
    for (std::size_t k = 0; k < n; ++k) result[k * n + k] = values.empty() ? scalar : values[k];
    return result;
}

bool storedLayout(const std::vector<double>& values, std::size_t n, std::size_t stored) {
    return stored != n && (values.empty() || values.size() == stored || values.size() == stored * stored);
}

[[noreturn]] void wrongShape(const char* name) {
    throw std::invalid_argument(std::string(name) + " differs in shape from the K-ROM's real lifted coordinates");
}
}  // namespace

std::vector<double> splitStateWeight(const KoopmanModel& model, const std::vector<double>& values, double scalar,
                                     const char* name) {
    const std::size_t n = model.splitDimension(), stored = model.storedSplitDimension();
    if (!storedLayout(values, n, stored)) return matrixOf(values, scalar, n, name);
    const auto T = model.storedSplitExpansion();
    const auto QT = product(matrixOf(values, scalar, stored, name), stored, stored, T, n);
    return product(transposed(T, stored, n), n, stored, QT, n);
}

std::vector<double> splitCovariance(const KoopmanModel& model, const std::vector<double>& values, double scalar,
                                    const char* name) {
    const std::size_t n = model.splitDimension(), stored = model.storedSplitDimension();
    if (!storedLayout(values, n, stored)) return matrixOf(values, scalar, n, name);
    const auto P = projection(model.storedSplitExpansion(), stored, n);
    const auto PW = product(P, n, stored, matrixOf(values, scalar, stored, name), stored);
    return product(PW, n, stored, transposed(P, n, stored), n);
}

std::vector<double> splitCoordinates(const KoopmanModel& model, std::vector<double> values, const char* name) {
    const std::size_t n = model.splitDimension(), stored = model.storedSplitDimension();
    if (values.size() == n) return values;
    if (values.size() != stored) wrongShape(name);
    return product(projection(model.storedSplitExpansion(), stored, n), n, stored, values, 1);
}

std::vector<double> splitGain(const KoopmanModel& model, std::vector<double> gain, std::size_t rows, const char* name) {
    const std::size_t n = model.splitDimension(), stored = model.storedSplitDimension();
    if (gain.size() == rows * n) return gain;
    if (gain.size() != rows * stored) wrongShape(name);
    return product(gain, rows, stored, model.storedSplitExpansion(), n);
}

std::vector<double> splitRows(const KoopmanModel& model, std::vector<double> matrix, std::size_t columns, const char* name) {
    const std::size_t n = model.splitDimension(), stored = model.storedSplitDimension();
    if (matrix.size() == n * columns) return matrix;
    if (matrix.size() != stored * columns) wrongShape(name);
    return product(projection(model.storedSplitExpansion(), stored, n), n, stored, matrix, columns);
}

std::vector<double> storedSplitValues(const KoopmanModel& model, const std::vector<double>& split) {
    return product(model.storedSplitExpansion(), model.storedSplitDimension(), model.splitDimension(), split, 1);
}

}  // namespace dynsyslab::core
