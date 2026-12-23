#include "SampledDomain.hpp"
#include "JobDefaults.hpp"
#include "TimeSeriesSource.hpp"
#include "PostprocessInternal.hpp"
#include <dynsyslab/core/LongPath.hpp>
#include "KromEvidence.hpp"
#include "KromModeRules.hpp"

#include <dynsyslab/core/EigenfunctionProducts.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/math/Query.hpp>
#include <dynsyslab/workflow/KromValidationPlan.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <optional>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace {

// Rule-based selection over the parent's stored (energy-sorted) mode order:
//   {"rule":"oscillatory_pairs","count":N}  first N nonreal modes + conjugates
//   {"rule":"leading","count":N}            first N modes, conjugates completed
// Optional "max_real_part": R skips modes whose continuous rate has real part above R
// (growing modes); absent or null keeps every mode.
// so a job can say "the dominant oscillatory pair" without inspecting indices.
std::vector<std::size_t> ruleIndices(const json::Value& rule,
                                     const dynsyslab::core::KoopmanModel& parent) {
    const auto name = rule.at("rule").string();
    const double countValue = rule.at("count").number(1);
    if (!(countValue >= 1) || std::floor(countValue) != countValue)
        throw std::invalid_argument("mode_selection.count must be a positive integer");
    const auto wanted = static_cast<std::size_t>(countValue);
    const bool continuous = parent.spectrum().hasContinuousRates();
    const auto spectrum = continuous ? parent.spectrum().continuousRates() : parent.spectrum().values();
    const double tolerance = rule.at("imaginary_tolerance").number(jobDefault("krom-postprocess.imaginary_tolerance"));
    auto partner = [&](std::size_t mode) -> std::optional<std::size_t> {
        for (std::size_t other = 0; other < spectrum.size(); ++other)
            if (other != mode && std::abs(spectrum[other] - std::conj(spectrum[mode]))
                                     <= 1e-9 + 1e-7 * std::abs(spectrum[mode])) return other;
        return std::nullopt;
    };
    const auto& maxRealSetting = rule.at("max_real_part");
    if (!maxRealSetting.isNull() && !continuous)
        throw std::invalid_argument("mode_selection.max_real_part needs continuous eigenvalues");
    const double maxReal = maxRealSetting.isNull() ? INFINITY : maxRealSetting.number();
    std::vector<std::size_t> result; std::size_t taken = 0;
    auto chosen = [&](std::size_t mode) {
        return std::find(result.begin(), result.end(), mode) != result.end(); };
    for (std::size_t mode = 0; mode < spectrum.size() && taken < wanted; ++mode) {
        if (chosen(mode)) continue;
        const bool oscillatory = std::abs(spectrum[mode].imag()) > tolerance;
        if (name == "oscillatory_pairs" && !oscillatory) continue;
        if (spectrum[mode].real() > maxReal) continue;
        if (name != "oscillatory_pairs" && name != "leading")
            throw std::invalid_argument("mode_selection.rule must be oscillatory_pairs or leading");
        result.push_back(mode); ++taken;
        if (oscillatory) {
            const auto other = partner(mode);
            if (!other) throw std::invalid_argument("selected oscillatory mode has no stored conjugate");
            result.push_back(*other);
        }
    }
    if (taken < wanted) throw std::invalid_argument("parent KROM has too few modes for mode_selection");
    return result;
}

// {"rule":"observable_energy","reconstructions":[names],"thresholds":[...],"caps":[...],
//  "max_real_part":0,"exclude_constant":false,"constant_tolerance":1e-6}
// For each named reconstruction C_o, rank modes by |C_o,j| * rms(psi_j) over the parent's
// training eigenfunction values and keep modes until `threshold` of that energy (capped).
// Modes whose continuous rate has real part above max_real_part (growing modes) are
// never kept; exclude_constant drops |lambda| < constant_tolerance (pair it with
// refit_reconstructions.intercept). Conjugates are completed. Mirrors the MATLAB
// suite's extract(method="observable", threshold, caps).
std::vector<std::size_t> observableEnergyIndices(const json::Value& rule,
                                                 const dynsyslab::core::KoopmanModel& parent) {
    if (!parent.spectrum().hasContinuousRates() || !parent.samples().samples())
        throw std::invalid_argument("observable_energy needs continuous eigenvalues and training eigenfunction values");
    const auto rates = parent.spectrum().continuousRates();
    const auto& values = parent.samples().values;
    const std::size_t samples = parent.samples().samples(), modes = parent.liftedDimension();
    if (rates.size() != modes) throw std::invalid_argument("observable_energy: spectrum and eigenfunction values differ");
    (void)samples;
    const auto rms = dynsyslab::core::eigenfunctionRms(values, modes);
    const double maxReal = rule.at("max_real_part").number(0.0);
    const bool excludeConstant = rule.at("exclude_constant").boolean(false);
    const double constantTolerance = rule.at("constant_tolerance").number(jobDefault("krom-postprocess.constant_tolerance"));
    const double imagTolerance = rule.at("imaginary_tolerance").number(jobDefault("krom-postprocess.imaginary_tolerance"));
    auto allowed = [&](std::size_t j) {
        return rates[j].real() <= maxReal && !(excludeConstant && std::abs(rates[j]) < constantTolerance);
    };
    const auto& names = rule.at("reconstructions").array();
    if (names.empty()) throw std::invalid_argument("observable_energy needs reconstructions");
    const auto& thresholds = rule.at("thresholds").array();
    const auto& caps = rule.at("caps").array();
    std::vector<std::size_t> result;
    auto has = [&](std::size_t j) { return std::find(result.begin(), result.end(), j) != result.end(); };
    for (std::size_t o = 0; o < names.size(); ++o) {
        const auto key = names[o].string();
        if (!parent.hasReconstruction(key)) throw std::invalid_argument("observable_energy: the K-ROM has no readout " + key);
        const auto& C = parent.reconstruction(key);
        const auto& c = C.matrix;
        std::vector<double> weight(modes, 0.0);
        for (std::size_t j = 0; j < modes; ++j) {
            if (!allowed(j)) continue;
            double w = 0; for (std::size_t r = 0; r < C.outputs; ++r) w += std::norm(c[r * modes + j]);
            weight[j] = w * rms[j] * rms[j];
        }
        std::vector<std::size_t> order(modes);
        for (std::size_t j = 0; j < modes; ++j) order[j] = j;
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return weight[a] > weight[b]; });
        double total = 0; for (double w : weight) total += w;
        if (!(total > 0)) continue;
        const double threshold = o < thresholds.size() ? thresholds[o].number() : rule.at("threshold").number(jobDefault("krom-postprocess.threshold"));
        const double capValue = o < caps.size() ? caps[o].number() : rule.at("cap").number(double(modes));
        double cumulative = 0; std::size_t taken = 0;
        for (const auto j : order) {
            if (!(weight[j] > 0) || double(taken) >= capValue) break;
            if (!has(j)) result.push_back(j);
            ++taken; cumulative += weight[j];
            if (cumulative >= threshold * total) break;
        }
    }
    // complete conjugate pairs
    const auto chosen = result;
    for (const auto j : chosen) {
        if (std::abs(rates[j].imag()) <= imagTolerance) continue;
        std::size_t best = j; double gap = INFINITY;
        for (std::size_t k = 0; k < modes; ++k)
            if (k != j && std::abs(rates[k] - std::conj(rates[j])) < gap) { gap = std::abs(rates[k] - std::conj(rates[j])); best = k; }
        if (best == j || gap > 1e-9 + 1e-7 * std::abs(rates[j]))
            throw std::invalid_argument("observable_energy: selected oscillatory mode has no stored conjugate");
        if (!has(best)) result.push_back(best);
    }
    if (result.empty()) throw std::invalid_argument("observable_energy selected no modes");
    std::sort(result.begin(), result.end());
    return result;
}

// Refit named reconstructions on the selected modes' training eigenfunction values, optionally
// with a real intercept: h(x) ~= offset + C psi(x). Uses the parent's aligned training states.
json::Value::Array refitReconstructions(dynsyslab::core::KoopmanModel& reduced, const json::Value& refit,
                                        const dynsyslab::core::KoopmanModel& parent,
                                        const dynsyslab::core::NpzRecord& parentArchive,
                                        const std::vector<std::size_t>& indices) {
    namespace c = dynsyslab::core;
    using Complex = std::complex<double>;
    json::Value::Array report;
    if (refit.isNull()) return report;
    if (!parent.samples().samples())
        throw std::invalid_argument("refit_reconstructions needs training eigenfunction values and states");
    const auto& all = parent.samples().values;
    const std::size_t samples = parent.samples().samples(), parentModes = parent.liftedDimension(), k = indices.size();
    // States at the training samples: stored by the producing method (DMDc/EDMDc export) or found
    // through the eigenfunctions' origin.
    std::vector<double> states;
    std::size_t stateWidth = 0, stateRows = 0;
    if (parentArchive.contains("training_states")) {
        states = parentArchive.at("training_states").doubles();
        stateWidth = parentArchive.at("training_states").shape.at(1);
        stateRows = parentArchive.at("training_states").shape.at(0);
    } else {
        auto found = trainingStates(parent);  // through the input series' origin, not a stored copy
        states = std::move(found.values);
        stateWidth = found.dimension;
        stateRows = samples;
    }
    if (stateRows != samples)
        throw std::invalid_argument("refit_reconstructions: training states and eigenfunction values are not aligned");
    const bool intercept = refit.at("intercept").boolean(true);
    const double ridge = refit.at("ridge").number(jobDefault("krom-postprocess.ridge"));
    // Centered design (intercept) or raw design.
    std::vector<Complex> mean(k, 0.0), Z(samples * k);
    for (std::size_t i = 0; i < samples; ++i)
        for (std::size_t j = 0; j < k; ++j) Z[i * k + j] = all[i * parentModes + indices[j]];
    if (intercept) {
        for (std::size_t i = 0; i < samples; ++i) for (std::size_t j = 0; j < k; ++j) mean[j] += Z[i * k + j];
        for (auto& m : mean) m /= double(samples);
        for (std::size_t i = 0; i < samples; ++i) for (std::size_t j = 0; j < k; ++j) Z[i * k + j] -= mean[j];
    }
    // Normal equations G = Z^H Z (+ ridge * max diag).
    std::vector<Complex> G(k * k, 0.0);
    for (std::size_t i = 0; i < samples; ++i)
        for (std::size_t a = 0; a < k; ++a) {
            const auto za = std::conj(Z[i * k + a]);
            for (std::size_t b = 0; b < k; ++b) G[a * k + b] += za * Z[i * k + b];
        }
    double diag = 0; for (std::size_t a = 0; a < k; ++a) diag = std::max(diag, std::abs(G[a * k + a]));
    for (std::size_t a = 0; a < k; ++a) G[a * k + a] += ridge * (diag > 0 ? diag : 1.0);
    auto solve = [&](std::vector<Complex> b) {  // Gaussian elimination on a copy of G
        auto A = G;
        for (std::size_t c0 = 0; c0 < k; ++c0) {
            std::size_t p = c0;
            for (std::size_t r = c0 + 1; r < k; ++r) if (std::abs(A[r * k + c0]) > std::abs(A[p * k + c0])) p = r;
            if (!(std::abs(A[p * k + c0]) > 1e-300)) throw std::invalid_argument("refit_reconstructions is singular; add ridge");
            if (p != c0) { for (std::size_t j = 0; j < k; ++j) std::swap(A[c0 * k + j], A[p * k + j]); std::swap(b[c0], b[p]); }
            for (std::size_t r = c0 + 1; r < k; ++r) {
                const auto f = A[r * k + c0] / A[c0 * k + c0];
                for (std::size_t j = c0; j < k; ++j) A[r * k + j] -= f * A[c0 * k + j];
                b[r] -= f * b[c0];
            }
        }
        std::vector<Complex> x(k);
        for (std::size_t r = k; r-- > 0;) { Complex v = b[r]; for (std::size_t j = r + 1; j < k; ++j) v -= A[r * k + j] * x[j]; x[r] = v / A[r * k + r]; }
        return x;
    };
    const auto system = c::createSystem(reduced.systemConfiguration());
    const auto catalog = system->observableCatalog();
    for (const auto& item : refit.at("observables").array()) {
        const auto name = item.string();
        const auto observable = catalog.at(name);
        const auto out = observable.evaluateRealBatch(states, samples);
        const std::size_t q = out.size() / samples;
        std::vector<double> ymean(q, 0.0);
        if (intercept) { for (std::size_t i = 0; i < samples; ++i) for (std::size_t r = 0; r < q; ++r) ymean[r] += out[i * q + r];
                         for (auto& v : ymean) v /= double(samples); }
        c::KoopmanModes fitted; fitted.outputs = q; fitted.modes = k; fitted.matrix.assign(q * k, 0.0);
        double residual = 0, energy = 0, worst = 0;
        const auto unpaired = c::modesWithoutConjugate(reduced);
        if (!unpaired.empty()) {  // a parent that itself holds one of a pair
            std::vector<Complex> raw(samples * k);
            for (std::size_t i = 0; i < samples; ++i) for (std::size_t j = 0; j < k; ++j) raw[i * k + j] = all[i * parentModes + indices[j]];
            fitted = c::fitObservableReconstruction(raw, samples, k, std::vector<Complex>(out.begin(), out.end()), q, ridge * diag, intercept, unpaired);
        } else for (std::size_t r = 0; r < q; ++r) {
            std::vector<Complex> b(k, 0.0);
            for (std::size_t i = 0; i < samples; ++i)
                for (std::size_t a = 0; a < k; ++a) b[a] += std::conj(Z[i * k + a]) * (out[i * q + r] - ymean[r]);
            const auto x = solve(b);
            for (std::size_t a = 0; a < k; ++a) fitted.matrix[r * k + a] = x[a];
        }
        if (intercept && unpaired.empty()) {
            fitted.offset.assign(q, 0.0);
            for (std::size_t r = 0; r < q; ++r) {
                Complex shift = ymean[r];
                for (std::size_t a = 0; a < k; ++a) shift -= fitted.matrix[r * k + a] * mean[a];
                fitted.offset[r] = shift.real();
            }
        }
        for (std::size_t i = 0; i < samples; ++i)
            for (std::size_t r = 0; r < q; ++r) {
                Complex y = intercept ? Complex(fitted.offset[r]) : Complex(0.0);
                for (std::size_t a = 0; a < k; ++a) y += fitted.matrix[r * k + a] * all[i * parentModes + indices[a]];
                const double e = out[i * q + r] - y.real();
                residual += e * e; worst = std::max(worst, std::abs(e)); energy += std::pow(out[i * q + r] - ymean[r], 2);
            }
        fitted.residualRms = std::sqrt(residual / double(samples * q)); fitted.residualMaximum = worst;
        fitted.relativeResidual = energy > 0 ? std::sqrt(residual / energy) : 0.0;
        // The reduced model's mode order follows `indices` (KoopmanModel::extract keeps that order).
        reduced.setReconstruction(name, fitted);
        json::Value::Array offsets; for (double v : fitted.offset) offsets.emplace_back(v);
        report.emplace_back(json::Value::Object{{"observable", json::Value(name)}, {"intercept", json::Value(intercept)},
            {"offset", json::Value(std::move(offsets))}, {"relative_residual", json::Value(fitted.relativeResidual)},
            {"residual_rms", json::Value(fitted.residualRms)}});
    }
    return report;
}

// {"rule":"principal","target_state":[...]}: the principal eigenfunctions of an operating point
// (Mauroy & Mezić, IEEE TAC 61(11), 2016; Kvalheim & Revzen, Physica D 425, 2021).
// Modes are chosen greedily by the part of their gradient at the target state (normalized by the mode's
// training rms) that is independent of the modes already chosen, until the gradients span the state.
// Products and harmonics of chosen eigenfunctions (eigenvalues k*lambda) have zero gradient at the
// target and are never chosen; at an unstable target they would be unstable lifted modes that a constant
// input map cannot reach, which makes the lifted (A, B) unstabilizable for KLQR. Conjugates are completed.
std::vector<std::size_t> principalIndices(const json::Value& rule, const dynsyslab::core::KoopmanModel& model,
                                          const dynsyslab::core::NpzRecord& parent) {
    using Complex = std::complex<double>;
    const auto dimension = model.physicalStateDimension();
    if (!dimension) throw std::invalid_argument("mode_selection principal needs a physical-state KROM");
    const auto& targetValue = rule.at("target_state");
    if (targetValue.isNull() || targetValue.array().size() != *dimension)
        throw std::invalid_argument("mode_selection principal needs target_state with one value per state component");
    std::vector<double> target; for (const auto& v : targetValue.array()) target.push_back(v.number());
    const std::size_t n = *dimension, modes = model.liftedDimension();
    std::vector<double> rms(modes, 1.0);
    if (model.samples().samples()) {
        const auto& values = model.samples().values;
        const std::size_t samples = model.samples().samples();
        for (std::size_t j = 0; j < modes; ++j) {
            double sum = 0; for (std::size_t i = 0; i < samples; ++i) sum += std::norm(values[i * modes + j]);
            rms[j] = samples ? std::sqrt(sum / double(samples)) : 1.0; if (!(rms[j] > 0)) rms[j] = 1.0;
        }
    }
    std::vector<std::vector<Complex>> gradient(modes, std::vector<Complex>(n));
    for (std::size_t i = 0; i < n; ++i) {
        const double h = 1e-6 * std::max(1.0, std::abs(target[i]));
        auto plus = target, minus = target; plus[i] += h; minus[i] -= h;
        const auto a = model.evaluateFromState(plus.data()), b = model.evaluateFromState(minus.data());
        for (std::size_t j = 0; j < modes; ++j) gradient[j][i] = (a[j] - b[j]) / (2 * h * rms[j]);
    }
    const auto spectrum = model.continuousEigenvalues();
    // Optional consistency filter (ResDMD-style residual stored by the EDMDc export): skip modes whose
    // relative one-step residual exceeds max_residual (default 0.3), but always keep the 2n+1 best.
    std::vector<bool> allowed(modes, true);
    if (parent.contains("mode_consistency") && parent.at("mode_consistency").shape.at(0) == modes) {
        const auto residuals = parent.at("mode_consistency").doubles();
        auto sorted = residuals; std::sort(sorted.begin(), sorted.end());
        const double floor = sorted[std::min(modes - 1, 2 * n)], limit = std::max(rule.at("max_residual").number(jobDefault("krom-postprocess.max_residual")), floor);
        for (std::size_t j = 0; j < modes; ++j) allowed[j] = residuals[j] <= limit;
    }
    std::vector<std::vector<double>> basis; std::vector<std::size_t> result;
    auto residual = [&](std::vector<double> v) {
        for (const auto& q : basis) { double d = 0; for (std::size_t i = 0; i < n; ++i) d += q[i] * v[i];
            for (std::size_t i = 0; i < n; ++i) v[i] -= d * q[i]; }
        return v; };
    auto norm = [&](const std::vector<double>& v) { double s = 0; for (double x : v) s += x * x; return std::sqrt(s); };
    std::vector<double> consistency(modes, 0.0);
    if (parent.contains("mode_consistency") && parent.at("mode_consistency").shape.at(0) == modes)
        consistency = parent.at("mode_consistency").doubles();
    auto independent = [&](std::size_t j) {   // gradient part independent of the chosen modes, per real dimension
        std::vector<double> re(n), im(n); for (std::size_t i = 0; i < n; ++i) re[i] = gradient[j][i].real(), im[i] = gradient[j][i].imag();
        const bool pair = std::abs(spectrum[j].imag()) > 1e-9;
        return std::hypot(norm(residual(re)), norm(residual(im))) / (pair ? std::sqrt(2.0) : 1.0); };
    while (basis.size() < n) {
        double largest = 0;
        for (std::size_t j = 0; j < modes; ++j)
            if (allowed[j] && std::find(result.begin(), result.end(), j) == result.end()) largest = std::max(largest, independent(j));
        if (largest < 1e-12) break;
        // The target's instability must be represented: the first pick is the most consistent growing mode
        // whose gradient is non-negligible (if any); later picks take the largest independent gradient.
        std::size_t pick = modes; double best = INFINITY;
        for (std::size_t j = 0; j < modes; ++j)
            if (result.empty() && allowed[j] && spectrum[j].real() > 0 && std::find(result.begin(), result.end(), j) == result.end()
                && independent(j) > 0.1 * largest && consistency[j] < best) best = consistency[j], pick = j;
        if (pick == modes) {
            best = 0;
            for (std::size_t j = 0; j < modes; ++j)
                if (allowed[j] && std::find(result.begin(), result.end(), j) == result.end() && independent(j) > best)
                    best = independent(j), pick = j;
        }
        result.push_back(pick);
        for (int part = 0; part < 2; ++part) {
            std::vector<double> v(n); for (std::size_t i = 0; i < n; ++i) v[i] = part ? gradient[pick][i].imag() : gradient[pick][i].real();
            v = residual(v); const double length = norm(v);
            if (length > 1e-9 && basis.size() < n) { for (double& x : v) x /= length; basis.push_back(v); }
        }
        if (std::abs(spectrum[pick].imag()) > 1e-9)
            for (std::size_t other = 0; other < modes; ++other)
                if (other != pick && std::abs(spectrum[other] - std::conj(spectrum[pick])) <= 1e-9 + 1e-7 * std::abs(spectrum[pick])
                    && std::find(result.begin(), result.end(), other) == result.end()) { result.push_back(other); break; }
    }
    if (result.empty()) throw std::invalid_argument("mode_selection principal found no mode with a gradient at target_state");
    std::sort(result.begin(), result.end());
    return result;
}

std::vector<std::size_t> modeIndices(const json::Value& settings,
                                     const dynsyslab::core::KoopmanModel& parent) {
    if (!settings.at("mode_selection").isNull()) {
        if (!settings.at("selected_modes").isNull())
            throw std::invalid_argument("give selected_modes or mode_selection, not both");
        if (settings.at("mode_selection").at("rule").string() == "observable_energy")
            return observableEnergyIndices(settings.at("mode_selection"), parent);
        return ruleIndices(settings.at("mode_selection"), parent);
    }
    std::vector<std::size_t> result;
    for (const auto& value : settings.at("selected_modes").array()) {
        const double number=value.number(-1.0);
        const auto index=static_cast<std::size_t>(number);
        if (number<0.0 || number!=static_cast<double>(index))
            throw std::invalid_argument("selected_modes must contain nonnegative integers");
        result.push_back(index);
    }
    if (result.empty())
        throw std::invalid_argument("KROM extraction requires selected_modes");
    return result;
}

// "lattice_members": [[2, 0], [1, 1]]: eigenfunctions prod_j psi_j^{n_j} to keep beside the selected pairs, each with its conjugate
// (EigenfunctionProducts.hpp), one power per generator of the parent's first lattice, else one per pair.
std::vector<std::vector<std::size_t>> latticeMembers(const json::Value& setting,const dynsyslab::core::KoopmanModel& parent) {
    std::vector<std::vector<std::size_t>> result;
    const auto& spectrum=parent.spectrum();
    for(const auto& item:setting.array()) {
        std::vector<std::size_t> given;
        // Powers of the first lattice's generators, or {"lattice": 1, "powers": [...]} for another lattice.
        const bool named=std::holds_alternative<json::Value::Object>(item.storage());
        const double at=named?item.at("lattice").number(0.0):0.0;
        if(!(at>=0.0)||at!=std::floor(at)||(named&&at>=double(spectrum.lattices().size())))
            throw std::invalid_argument("lattice_members names a lattice this K-ROM does not have");
        const auto which=static_cast<std::size_t>(at);
        for(const auto& value:(named?item.at("powers"):item).array()) {
            const double power=value.number(-1.0);
            if(!(power>=0.0)||power!=std::floor(power)||power>64)throw std::invalid_argument("lattice_members holds powers 0, 1, 2, ...");
            given.push_back(static_cast<std::size_t>(power));
        }
        if(!spectrum.lattices().empty()&&given.size()==spectrum.lattices()[which].generators.size()) {
            std::vector<std::size_t> powers(spectrum.size(),0);
            for(std::size_t g=0;g<given.size();++g) {
                const auto mode=spectrum.modeIndex(spectrum.lattices()[which].generators[g]);
                if(!mode)throw std::invalid_argument("a generator of this lattice is not a pair of this K-ROM");
                powers[*mode]=given[g];
            }
            given=std::move(powers);
        }
        if(given.size()!=spectrum.size())throw std::invalid_argument("lattice_members needs one power per lattice generator");
        // The conjugate member: each nonreal pair's power goes to its partner. A real member is its own.
        auto conjugate=given;
        for(std::size_t j=0;j<given.size();++j)if(const auto k=spectrum.conjugate(j))conjugate[*k]=given[j];
        for(auto* powers:{&given,&conjugate})
            if(std::find(result.begin(),result.end(),*powers)==result.end())result.push_back(std::move(*powers));
    }
    return result;
}

json::Value extractionMetadata(const std::filesystem::path& source,
    const std::string& label,const std::vector<std::size_t>& indices,
    const dynsyslab::core::KoopmanModel& model,const json::Value& parent) {
    json::Value::Array selected;
    for (const auto index : indices) selected.emplace_back(static_cast<double>(index));
    json::Value::Array maps;
    if(model.hasControlMap("exact"))maps.emplace_back("exact");
    for (const auto& map : model.controlMaps()) maps.emplace_back(map.first);
    json::Value::Array reconstructions;
    for (const auto& item : model.reconstructions()) reconstructions.emplace_back(item.first);
    json::Value::Object backend;
    backend["name"]="native-cpp"; backend["compiled"]=true;
    backend["python_required"]=false;
    json::Value::Object metadata;
    metadata["schema"]="dynsyslab.derived/v1";
    metadata["label"]=label;
    metadata["method"]="krom-extract";
    metadata["source_archive"]=source.generic_u8string();
    metadata["source_krom"]=source.generic_u8string();
    metadata["selected_modes"]=json::Value(std::move(selected));
    metadata["control_maps"]=json::Value(std::move(maps));
    metadata["reconstruction_observables"]=json::Value(std::move(reconstructions));
    metadata["independent_archive"]=true;
    const double deltaTime=parent.at("delta_t").number();
    if (deltaTime>0.0) metadata["delta_t"]=deltaTime;
    metadata["eigenvalue_domain"]=model.spectrum().domain()==dynsyslab::core::EigenvalueDomain::discreteTime
        ?"discrete-time":"continuous-time";
    metadata["execution_backend"]=json::Value(std::move(backend));
    return json::Value(std::move(metadata));
}

}  // namespace

// Report-only eigenvalue-lattice candidates for the extracted modes (Mezic 2005; Budisic, Mohr & Mezic 2012).
// Never changes the mode selection, and failure of the diagnostic never fails an extraction.
json::Value latticeCandidates(const dynsyslab::core::KoopmanModel& parent,const std::vector<std::size_t>& indices) {
    const bool continuous=parent.spectrum().hasContinuousRates();
    try {
        const auto spectrum=continuous?parent.spectrum().continuousRates():parent.spectrum().values();
        json::Value::Array values;
        for(const auto index:indices)if(index<spectrum.size())
            values.emplace_back(json::Value::Array{spectrum[index].real(),spectrum[index].imag()});
        const json::Value request=json::Value::Object{{"schema","dynsyslab.math-query/v1"},{"operation","eigenvalue_lattice"},{"eigenvalues",values},
            {"clock",continuous?"continuous":"discrete"}};
        return dynsyslab::math::evaluateQuery(request).at("result");
    } catch(const std::exception& error) {
        return json::Value::Object{{"error",std::string(error.what())}};
    }
}

std::filesystem::path runKromExtraction(
    const std::filesystem::path& source,const json::Value& settings,
    const std::filesystem::path& root,const std::string& label) {
    if (!std::filesystem::is_regular_file(dynsyslab::core::extendedLengthPath(source)))
        throw std::invalid_argument("KROM extraction source does not exist");
    if (const auto named=settings.at("krom").string(); !named.empty()) {  // the source is the krom
        std::error_code error;
        if(!std::filesystem::equivalent(std::filesystem::u8path(named),source,error))
            throw std::invalid_argument("krom_extract reads its source; settings \"krom\" names another archive");
    }
    // The parent krom (with the binding's representation and interpolation choices); the reduced
    // K-ROM is its child: the selected modes and anything refitted here.
    auto binding = composedBinding(settings);
    const auto parentArchive=dynsyslab::core::readNpz(source);
    const auto parentMetadata=parentArchive.metadataJson().empty()
        ? json::Value{}:json::parse(parentArchive.metadataJson());
    const auto domain=settings.at("interpolation_domain").string();
    binding.interpolationDomain=domain;
    binding.interpolationMethod=settings.at("interpolation_method");
    const auto parent=dynsyslab::core::loadKoopmanModel(source,binding);
    const auto& selection=settings.at("mode_selection");
    json::Value selectionReport;
    const auto members=latticeMembers(settings.at("lattice_members"),parent);
    const bool onlyMembers=!members.empty()&&selection.isNull()&&settings.at("selected_modes").array().empty();
    const auto chosen=onlyMembers?std::vector<std::size_t>{}
        : !selection.isNull()&&selection.at("rule").string()=="principal"
        ? principalIndices(selection,parent,parentArchive)
        : !selection.isNull()&&isExtendedModeRule(selection.at("rule").string())
        ? extendedModeRule(selection,parent,parentArchive,selectionReport) : modeIndices(settings,parent);
    // A nonreal eigenvalue brings its conjugate, whichever way it was chosen: a K-ROM never holds half of a stored pair.
    const auto indices=parent.spectrum().withConjugates(chosen);
    auto reduced=members.empty()?parent.extract(indices):dynsyslab::core::extractWithProducts(parent,indices,members);
    const auto refitReport=refitReconstructions(reduced,settings.at("refit_reconstructions"),parent,parentArchive,indices);
    const auto directory=kindFolder(root, dynsyslab::core::object_kind::krom);
    std::filesystem::create_directories(dynsyslab::core::extendedLengthPath(directory));
    const auto path=unusedArchivePath(directory,source.stem().u8string()+"__krom-extract__"+timestamp());
    auto inherited=inheritedSourceModes(parentArchive,reduced,indices);
    for(std::size_t k=indices.size();k<indices.size()+members.size();++k)inherited.push_back(reduced.spectrum().modeId(k));
    std::vector<double> sourceIndices;
    for (const auto index : inherited) sourceIndices.push_back(static_cast<double>(index));
    std::map<std::string,dynsyslab::core::NpyArray> extra;
    extra["source_mode_indices"]=dynsyslab::core::NpyArray::fromDoubles(
        {sourceIndices.size()},sourceIndices);
    auto meta=extractionMetadata(source,label,indices,reduced,parentMetadata);
    // The fit the eigenfunctions come from: steps between it and this one (input_map, ...) write their own method.
    auto origin=parentMetadata.at("extraction_algorithm").string();
    if(origin.empty())origin=parent.origin().method;
    if(origin.empty())origin=parentMetadata.at("method").string();
    meta.object()["extraction_algorithm"]=origin;
    meta.object()["eigenvalue_lattice"]=latticeCandidates(parent,indices);
    if(!members.empty())meta.object()["lattice_members"]=settings.at("lattice_members");
    meta.object()["eigenfunction_representation_name"]=reduced.representation().name;  // the one the K-ROM evaluates
    if(!refitReport.empty())meta.object()["refit_reconstructions"]=json::Value(refitReport);
    if(!selectionReport.isNull())meta.object()["mode_selection_report"]=selectionReport;
    if(origin=="edmdc") {
        const auto plan=planAutonomousKoopmanValidation(reduced,path,root);
        for(const auto& ref:dynsyslab::core::koopmanDatasetReferencesFromMetadata(plan))reduced.addDatasetReference(ref);
        meta.object()["autonomous_validation_plan"]=plan;
    }
    dynsyslab::core::saveKoopmanModel(path,reduced,withDataObject(json::dump(meta),dynsyslab::core::object_kind::krom,{source}),std::move(extra));
    return path;
}

}  // namespace dynsyslab::workflow::postprocess_detail
