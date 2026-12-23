#include "InputMapMemory.hpp"
#include "JobDefaults.hpp"

#include <dynsyslab/core/HeldInputKernel.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

// The input memory of an estimate formed from a window of past measurements (derivation and checks:
// research/rpe-echo-xi-koopman-2026-12-03/REPORT.md, sec. 4). Uncompensated, it caps the loop rate and rotates a
// memoryless held-input B by about omega x lag; removing it restores state feedback in the linear regime. The loop
// is the one-pair KLQR law (Kalman 1964, J. Basic Eng. 86:51-60; closed form in TRACKING_PREDICTION.md, statement 2).
namespace dynsyslab::workflow::postprocess_detail {
namespace {
namespace c = dynsyslab::core;
using Complex = std::complex<double>;

// Solve G X = H for real symmetric G (n x n, row-major) and complex right-hand sides H (n x m), with a relative ridge.
std::vector<Complex> solveReal(std::vector<double> G, std::vector<Complex> H, std::size_t n, std::size_t m, double ridge) {
    double scale = 0; for (std::size_t i = 0; i < n; ++i) scale = std::max(scale, G[i * n + i]);
    for (std::size_t i = 0; i < n; ++i) G[i * n + i] += ridge * (scale > 0 ? scale : 1.0);
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t p = k;
        for (std::size_t i = k + 1; i < n; ++i) if (std::abs(G[i * n + k]) > std::abs(G[p * n + k])) p = i;
        if (!(std::abs(G[p * n + k]) > 1e-300)) throw std::invalid_argument("input_map input_memory regression is singular (excite the input more richly)");
        if (p != k) {
            for (std::size_t j = 0; j < n; ++j) std::swap(G[k * n + j], G[p * n + j]);
            for (std::size_t j = 0; j < m; ++j) std::swap(H[k * m + j], H[p * m + j]);
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            const double f = G[i * n + k] / G[k * n + k];
            if (f == 0.0) continue;
            for (std::size_t j = k; j < n; ++j) G[i * n + j] -= f * G[k * n + j];
            for (std::size_t j = 0; j < m; ++j) H[i * m + j] -= f * H[k * m + j];
        }
    }
    std::vector<Complex> X(n * m);
    for (std::size_t k = n; k-- > 0;)
        for (std::size_t j = 0; j < m; ++j) {
            Complex s = H[k * m + j];
            for (std::size_t i = k + 1; i < n; ++i) s -= G[k * n + i] * X[i * m + j];
            X[k * m + j] = s / G[k * n + k];
        }
    return X;
}

// One-pair KLQR gains at loop rate w (TRACKING_PREDICTION.md, statement 2): u = -Re[(p - i m) psi / b].
Complex klqrGain(Complex lambda, double w) {
    const double sg = lambda.real(), om = lambda.imag(), L = std::abs(lambda), rho = w * w;
    const double a0 = L * std::sqrt(L * L + rho), a1 = std::sqrt(rho + 2 * a0 + 2 * (sg * sg - om * om));
    const double p = a1 + 2 * sg, m = (a0 - L * L + sg * p) / om;
    return {p, -m};
}

// Growth rate of the discrete loop psi_{k+1} = mu psi_k + bd u_k, u_k = -Re[c psihat_k / b] from psi_0 = 1 (negative:
// stable). With `memory` the law sees the estimate psihat = psi + sum_l F_l u_{k-l} (uncompensated); without, the
// memory has been removed and psihat = psi.
double loopGrowth(Complex lambda, Complex b, Complex bd, const std::vector<Complex>& F, double dt, double w, bool memory) {
    const Complex mu = std::exp(lambda * dt), cgain = klqrGain(lambda, w) / b;
    const std::size_t L = F.size(), steps = std::max<std::size_t>(20000, 8 * L);
    std::vector<double> past(L, 0.0);
    std::size_t head = 0;  // past[(head + l - 1) % L] = u_{k-l}
    Complex psi = 1.0;
    double early = 0, late = 0;
    for (std::size_t k = 0; k < steps; ++k) {
        Complex estimate = psi;
        if (memory) for (std::size_t l = 1; l <= L; ++l) estimate += F[l - 1] * past[(head + l - 1) % L];
        const double u = -(cgain * estimate).real();
        psi = mu * psi + bd * u;
        if (L) { head = (head + L - 1) % L; past[head] = u; }
        if (!std::isfinite(std::abs(psi))) return 1e300;
        const double size = std::abs(psi) + std::abs(u * b);
        if (k >= steps / 2 && k < steps / 2 + steps / 10) early = std::max(early, size);
        if (k >= steps - steps / 10) late = std::max(late, size);
    }
    if (!(early > 0)) return -1e300;
    return std::log(std::max(late, 1e-300) / early) / (0.4 * double(steps) * dt);
}

// The largest loop rate of the stable range that starts at the lowest rate (0 when even that is unstable).
double ceiling(Complex lambda, Complex b, Complex bd, const std::vector<Complex>& F, double dt, bool memory) {
    double best = 0;
    for (int i = 0; i <= 48; ++i) {
        const double w = std::pow(10.0, -1.0 + i * (std::log10(0.5 / dt) + 1.0) / 48.0);
        if (loopGrowth(lambda, b, bd, F, dt, w, memory) < 0) best = w; else break;
    }
    return best;
}
}  // namespace

json::Value::Object heldInputMemoryRegression(c::KoopmanModel& model, const HeldInputRecords& records,
    const json::Value& settings, const std::string& mapName, std::size_t lags) {
    const auto& rows = records.rows;
    const double dt = records.sampleTime, ridge = settings.at("ridge").number(jobDefault("input-map-memory.ridge"));
    const auto driftKind = settings.at("drift").string("none");
    if (driftKind != "none" && driftKind != "affine") throw std::invalid_argument("input_map drift must be none or affine");
    const bool drift = driftKind == "affine";
    const std::size_t L = lags, m = model.liftedDimension(), nu = L + 1, n = nu + (drift ? 1 + 2 * m : 0);
    if (rows.size() < 4 * n) throw std::invalid_argument("input_map input_memory needs at least 4 x (window + 1) forced pairs");
    const auto& rates = model.spectrum().continuousRates();
    // Normal equations with real regressors x = [u_k, u_{k-1}, ..., u_{k-L}]; rows are strided so the
    // accumulation stays below ~2e10 operations.
    const std::size_t stride = std::max<std::size_t>(1, std::size_t(double(rows.size()) * double(n) * double(n) / 2e10));
    std::vector<double> G(n * n, 0.0), x(n);
    std::vector<Complex> H(n * m, 0.0);
    std::vector<Complex> q(m);
    std::size_t used = 0;
    double inputEnergy = 0;
    for (std::size_t r = 0; r < rows.size(); r += stride, ++used) {
        const auto& row = rows[r];
        x[0] = row.u; for (std::size_t l = 0; l < L; ++l) x[l + 1] = row.past[l];
        if (drift) {  // nuisance a(psi) = a0 + sum (alpha_i Re psi_i + beta_i Im psi_i): zero-input closure error
            x[nu] = 1.0;
            for (std::size_t i = 0; i < m; ++i) { x[nu + 1 + 2 * i] = row.psi[i].real(); x[nu + 2 + 2 * i] = row.psi[i].imag(); }
        }
        inputEnergy += row.u * row.u;
        for (std::size_t j = 0; j < m; ++j) q[j] = row.next[j] - std::exp(rates[j] * dt) * row.psi[j];
        for (std::size_t a = 0; a < n; ++a) {
            if (x[a] == 0.0) continue;
            for (std::size_t b = a; b < n; ++b) G[a * n + b] += x[a] * x[b];
            for (std::size_t j = 0; j < m; ++j) H[a * m + j] += x[a] * q[j];
        }
    }
    if (!(inputEnergy > 0)) throw std::invalid_argument("input_map forced records carry no input");
    for (std::size_t a = 0; a < n; ++a) for (std::size_t b = 0; b < a; ++b) G[a * n + b] = G[b * n + a];
    const auto beta = solveReal(G, H, n, m, ridge);
    c::ConstantControlMap map;
    map.modes = m; map.inputs = 1; map.sampleTime = dt;
    map.matrix.resize(m); map.discreteMatrix.resize(m); map.inputMemory.assign(m * L, 0.0);
    json::Value::Array perMode;
    double residual = 0, energy = 0;
    for (std::size_t j = 0; j < m; ++j) {
        const Complex mu = std::exp(rates[j] * dt);
        std::vector<Complex> F(L + 1, 0.0);  // F[l] for l = 1..L, F[L] = F_L, F_{L+1} = 0
        Complex next = 0.0;
        for (std::size_t l = L; l >= 1; --l) { F[l] = (next - beta[l * m + j]) / mu; next = F[l]; }
        const Complex bd = beta[0 * m + j] - (L ? F[1] : Complex(0.0));
        const Complex phi = c::heldInputKernel(rates[j], 0.0, dt);
        if (!(std::abs(phi) > 1e-12 * dt)) throw std::invalid_argument("input_map held-input conversion is aliased at this sample time");
        const Complex b = bd / phi;
        map.discreteMatrix[j] = bd; map.matrix[j] = b;
        std::vector<Complex> kernel(F.begin() + 1, F.end());
        for (std::size_t l = 0; l < L; ++l) map.inputMemory[j * L + l] = kernel[l];
        // residual, the plain (memoryless) held-input b and the memory's lag centroid
        double res = 0, en = 0, uu = 0; Complex uq = 0;
        for (std::size_t r = 0; r < rows.size(); r += stride) {
            const auto& row = rows[r];
            const Complex qr = row.next[j] - mu * row.psi[j];
            Complex fit = beta[0 * m + j] * row.u;
            for (std::size_t l = 0; l < L; ++l) fit += beta[(l + 1) * m + j] * row.past[l];
            if (drift) {
                fit += beta[nu * m + j];
                for (std::size_t i = 0; i < m; ++i)
                    fit += beta[(nu + 1 + 2 * i) * m + j] * row.psi[i].real() + beta[(nu + 2 + 2 * i) * m + j] * row.psi[i].imag();
            }
            res += std::norm(qr - fit); en += std::norm(qr); uu += row.u * row.u; uq += row.u * qr;
        }
        residual += res; energy += en;
        const Complex plain = (uq / uu) / phi;
        double weight = 0, moment = 0;
        for (std::size_t l = 0; l < L; ++l) { weight += std::abs(kernel[l]); moment += double(l + 1) * dt * std::abs(kernel[l]); }
        json::Value::Object mode{{"relative_residual", json::Value(en > 0 ? std::sqrt(res / en) : 0.0)},
            {"b", json::Value(json::Value::Array{json::Value(b.real()), json::Value(b.imag())})},
            {"memoryless_b", json::Value(json::Value::Array{json::Value(plain.real()), json::Value(plain.imag())})},
            {"memoryless_b_magnitude_ratio", json::Value(std::abs(plain) / std::abs(b))},
            {"memoryless_b_phase_error_deg", json::Value(std::arg(plain / b) * 180.0 / 3.14159265358979323846)},
            {"memory_lag_centroid", json::Value(weight > 0 ? moment / weight : 0.0)}};
        if (rates[j].imag() > 1e-12) {
            mode["loop_rate_ceiling_uncompensated"] = json::Value(ceiling(rates[j], b, bd, kernel, dt, true));
            mode["loop_rate_ceiling_memory_removed"] = json::Value(ceiling(rates[j], b, bd, kernel, dt, false));
        }
        perMode.emplace_back(std::move(mode));
    }
    map.provenance = "input_map held_input constant with input_memory (" + std::to_string(L)
        + " lags; forced records, frozen eigenvalues), b and the memory F by back-substitution with F_{L+1} = 0";
    model.setControlMap(mapName, map);
    return {{"regression_pairs", json::Value(double(used))}, {"pair_stride", json::Value(double(stride))},
            {"drift", json::Value(driftKind)},
            {"memory_lags", json::Value(double(L))}, {"ridge", json::Value(ridge)}, {"delta_t", json::Value(dt)},
            {"relative_residual", json::Value(energy > 0 ? std::sqrt(residual / energy) : 0.0)},
            {"by_mode", json::Value(std::move(perMode))},
            {"input_rms", json::Value(std::sqrt(inputEnergy / double(used)))},
            {"pairs_dropped_at_input_change", json::Value(double(records.droppedAtInputChange))}};
}

}  // namespace dynsyslab::workflow::postprocess_detail
