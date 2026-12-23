// Post-processing method "history_linearity": is an eigenfunction psi a linear function of history coordinates xi
// (research/classical-loops-2026-12-06 xi_lin.py, xi_lin2.py)?
//   {"name": "history_linearity", "sources": [the eigenfunction archive (principal_eigenfunctions, a krom: eigenfunction_values,
//    training_time), xi record, ...], "settings": {"mode": index (default: the largest imaginary rate), "quadratic": true,
//    "quantiles": [0.5, 0.9]}}
// For each xi record (coordinate_transform kind history: Broomhead and King 1986, Physica D 20:217), psi at the record's
// times (matched to 1e-6) is fitted by least squares as psi ~ a + c . xi (Golub and Van Loan 2013, sec. 5.3). The score is the
// relative rms residual |r| / rms(psi - mean psi), overall, over the samples with |psi| at or below the first quantile and
// at or above the second; with "quadratic", the same for a full quadratic in (xi_1, xi_2) alone. The exact eigenfunction
// along a record is that of Lan and Mezic 2013 (Physica D 242:42). Report: history_linearity[k] per xi record.
#include "PostprocessInternal.hpp"
#include "GeometryPostprocess.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/numerics/LeastSquares.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace {
namespace c = dynsyslab::core;
using J = json::Value;
using Cx = std::complex<double>;

// Relative rms residual of the least-squares fit psi ~ A coef, on all samples and on the |psi| tails.
J score(const std::vector<Cx>& psi, const std::vector<double>& columns, std::size_t width, const std::vector<double>& amplitude,
        double low, double high) {
    const auto n = psi.size();
    std::vector<Cx> matrix(columns.begin(), columns.end());
    const auto coef = numerics::solveLeastSquares(matrix, n, width, psi, 1);
    Cx mean = 0; for (const auto& p : psi) mean += p; mean /= double(n);
    double base = 0, all = 0, small = 0, large = 0; std::size_t ns = 0, nl = 0;
    for (std::size_t k = 0; k < n; ++k) {
        Cx fit = 0; for (std::size_t j = 0; j < width; ++j) fit += columns[k * width + j] * coef[j];
        const double r2 = std::norm(psi[k] - fit);
        base += std::norm(psi[k] - mean); all += r2;
        if (amplitude[k] <= low) { small += r2; ++ns; }
        if (amplitude[k] >= high) { large += r2; ++nl; }
    }
    base = std::sqrt(base / double(n));
    const auto rel = [&](double sum, std::size_t count) { return count && base > 0 ? J(std::sqrt(sum / double(count)) / base) : J(); };
    return J::Object{{"all", rel(all, n)}, {"small", rel(small, ns)}, {"large", rel(large, nl)}, {"terms", double(width)}};
}

double quantile(std::vector<double> v, double q) {
    std::sort(v.begin(), v.end());
    const double at = q * double(v.size() - 1);
    const auto i = static_cast<std::size_t>(std::floor(at));
    return i + 1 < v.size() ? v[i] + (at - double(i)) * (v[i + 1] - v[i]) : v.back();
}

}  // namespace

std::filesystem::path runHistoryLinearity(const std::vector<std::filesystem::path>& sources, const J& settings,
                                          const std::filesystem::path& root, const std::string& label) {
    if (sources.size() < 2) throw std::invalid_argument("history_linearity needs the eigenfunction archive and at least one xi record");
    const auto eigen = c::readNpz(sources.front());
    if (!eigen.contains("eigenfunction_values") || !eigen.contains("training_time"))
        throw std::invalid_argument("history_linearity: the first source must hold eigenfunction_values and training_time");
    const auto& valuesArray = eigen.at("eigenfunction_values");
    const auto values = valuesArray.complexDoubles();
    const auto psiTime = eigen.at("training_time").doubles();
    const auto modes = valuesArray.shape.size() == 2 ? valuesArray.shape[1] : 1;
    if (psiTime.empty() || values.size() != psiTime.size() * modes) throw std::invalid_argument("history_linearity: eigenfunction values do not match their times");
    std::size_t mode = 0;
    if (!settings.at("mode").isNull()) mode = static_cast<std::size_t>(settings.at("mode").number());
    else if (eigen.contains("continuous_eigenvalues")) {
        const auto rates = eigen.at("continuous_eigenvalues").complexDoubles();
        for (std::size_t j = 1; j < rates.size() && j < modes; ++j) if (rates[j].imag() > rates[mode].imag()) mode = j;
    }
    if (mode >= modes) throw std::invalid_argument("history_linearity mode is out of range");
    std::vector<double> quantiles{0.5, 0.9};
    if (!settings.at("quantiles").isNull()) { quantiles.clear(); for (const auto& q : settings.at("quantiles").array()) quantiles.push_back(q.number()); }
    if (quantiles.size() != 2) throw std::invalid_argument("history_linearity quantiles are two numbers in [0, 1]");
    J::Array reports;
    for (std::size_t s = 1; s < sources.size(); ++s) {
        const auto xi = loadSource(sources[s]);
        const auto r = xi.dimension(), n = xi.samples();
        std::vector<Cx> psi; std::vector<double> X, amplitude;
        std::size_t at = 0;
        for (std::size_t k = 0; k < n; ++k) {  // psi at the xi record's times
            const double t = xi.time()[k];
            while (at < psiTime.size() && psiTime[at] < t - 1e-9) ++at;
            if (at == psiTime.size() || std::abs(psiTime[at] - t) > 1e-6) continue;
            psi.push_back(values[at * modes + mode]); amplitude.push_back(std::abs(psi.back()));
            X.insert(X.end(), xi.values().begin() + std::ptrdiff_t(k * r), xi.values().begin() + std::ptrdiff_t((k + 1) * r));
        }
        if (psi.size() < 3 * (r + 1)) throw std::invalid_argument("history_linearity: too few common times with " + sources[s].u8string());
        const double low = quantile(amplitude, quantiles[0]), high = quantile(amplitude, quantiles[1]);
        std::vector<double> linear;
        for (std::size_t k = 0; k < psi.size(); ++k) { linear.push_back(1.0); linear.insert(linear.end(), X.begin() + std::ptrdiff_t(k * r), X.begin() + std::ptrdiff_t((k + 1) * r)); }
        J::Object report{{"source", sources[s].generic_u8string()}, {"rank", double(r)}, {"samples", double(psi.size())},
                         {"linear", score(psi, linear, r + 1, amplitude, low, high)}};
        if (settings.at("quadratic").boolean(false) && r >= 2) {
            std::vector<double> quad;
            for (std::size_t k = 0; k < psi.size(); ++k) {
                const double a = X[k * r], b = X[k * r + 1];
                quad.insert(quad.end(), {1.0, a, b, a * a, a * b, b * b});
            }
            report["quadratic2"] = score(psi, quad, 6, amplitude, low, high);
        }
        reports.push_back(J(std::move(report)));
    }
    const auto first = loadSource(sources[1]);
    auto meta = json::parse(metadata(first, "history-linearity", label, "\"schema\":\"dynsyslab.history-linearity/v1\"")).object();
    meta["settings"] = settings;
    meta["mode"] = double(mode);
    meta["eigenfunction_archive"] = sources.front().generic_u8string();
    meta["history_linearity"] = J(std::move(reports));
    meta["references"] = J::Array{"Broomhead and King 1986, Physica D 20:217", "Lan and Mezic 2013, Physica D 242:42",
                                  "Golub and Van Loan 2013, Matrix Computations, sec. 5.3"};
    c::NpzRecord archive;
    archive.arrays["metadata_json"] = c::NpyArray::fromString(json::dump(J(meta)));
    return publishObject(root, first, c::object_kind::report, "history-linearity", std::move(archive));
}

}  // namespace dynsyslab::workflow::postprocess_detail
