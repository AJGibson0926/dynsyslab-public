#include "SindyCalibration.hpp"
#include "DerivativeSettings.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
using Complex = std::complex<double>;

std::vector<Complex> fittedValues(const c::EigenfunctionFitResult& result, const std::vector<double>& q, std::size_t rows) {
    const std::size_t d = result.functions.coordinateDimension();
    std::vector<Complex> out;
    out.reserve(rows * result.spectrum.size());
    for (std::size_t k = 0; k < rows; ++k) {
        const auto values = result.functions.evaluate(q.data() + k * d);
        out.insert(out.end(), values.begin(), values.end());
    }
    return out;
}

std::vector<Complex> polynomialValues(const c::EigenfunctionFitResult& result, const c::Observable& coordinates,
                                      const std::vector<double>& states, std::size_t rows) {
    return fittedValues(result, coordinates.evaluateRealBatch(states, rows), rows);
}

namespace {
// Multiplies each mode's coefficients by its factor (the residuals are relative and do not change).
void scaleModes(c::EigenfunctionFitResult& result, const std::vector<Complex>& factors) {
    auto coefficients = result.functions.coefficients();
    const std::size_t features = result.functions.dictionary().size();
    for (std::size_t j = 0; j < factors.size(); ++j)
        for (std::size_t f = 0; f < features; ++f) coefficients[j * features + f] *= factors[j];
    result.functions = c::FunctionExpansion(result.functions.dictionaryHandle(), std::move(coefficients),
                                            result.functions.coordinates(), result.functions.outputNames());
}
}  // namespace

Calibration calibrate(c::EigenfunctionFitResult& result, const std::vector<Complex>& p, const std::vector<Complex>* psi,
                      std::size_t rows, const std::vector<Complex>& q, std::size_t normalizationRows,
                      double tolerance, bool apply) {
    const std::size_t m = result.spectrum.size();
    Calibration out{std::vector<Complex>(m, 1.0), std::vector<double>(m, 0.0), std::vector<bool>(m, false)};
    for (std::size_t j = 0; j < m; ++j) {
        Complex cross{}; double pp = 0, refNorm = 0;
        if (psi)
            for (std::size_t k = 0; k < rows; ++k) {
                const auto pk = p[k * m + j];
                pp += std::norm(pk);
                cross += std::conj(pk) * (*psi)[k * m + j]; refNorm += std::norm((*psi)[k * m + j]);
            }
        Complex factor = 1.0;
        if (psi && pp > 0) {
            factor = cross / pp;
            if (refNorm > 0) {
                double error = 0;
                for (std::size_t k = 0; k < rows; ++k) error += std::norm(factor * p[k * m + j] - (*psi)[k * m + j]);
                out.mismatch[j] = std::sqrt(error / refNorm);
            }
            out.referenced[j] = out.mismatch[j] <= tolerance;
        }
        if (!out.referenced[j]) {
            double qq = 0;
            for (std::size_t k = 0; k < normalizationRows; ++k) qq += std::norm(q[k * m + j]);
            factor = qq > 0 ? std::polar(1.0 / std::sqrt(qq / double(normalizationRows)), -std::arg(q[j])) : Complex(1.0);
        }
        out.scale[j] = apply ? factor : Complex(1.0);
    }
    scaleModes(result, out.scale);
    return out;
}

std::vector<double> trajectoryRates(const std::vector<double>& values, const std::vector<double>& time, std::size_t d,
                                    const std::vector<std::size_t>& segments, const json::Value& settings) {
    const auto spec = parseDerivativeSpec(settings);
    std::vector<double> out(values.size());
    const auto lengths = segments.empty() ? std::vector<std::size_t>{time.size()} : segments;
    for (std::size_t first = 0, s = 0; s < lengths.size(); first += lengths[s++]) {
        if (lengths[s] < 3) throw std::invalid_argument("SINDy derivatives need three samples per trajectory");
        const double dt = time[first + 1] - time[first];
        for (std::size_t k = first + 1; k < first + lengths[s]; ++k)
            if (std::abs(time[k] - time[k - 1] - dt) > 1e-7 * std::abs(dt))
                throw std::invalid_argument("SINDy derivative needs uniformly sampled trajectories");
        for (std::size_t i = 0; i < d; ++i) {
            std::vector<double> column(lengths[s]);
            for (std::size_t k = 0; k < lengths[s]; ++k) column[k] = values[(first + k) * d + i];
            const auto rates = c::differentiate(column, dt, spec).derivative;
            for (std::size_t k = 0; k < lengths[s]; ++k) out[(first + k) * d + i] = rates[k];
        }
    }
    return out;
}

}  // namespace dynsyslab::workflow::postprocess_detail
