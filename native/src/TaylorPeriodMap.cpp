// Taylor-series period map of a driven catalogue system (TaylorPeriodMap.hpp). Moore 1966; Jorba & Zou 2005, Exp. Math.
// 14:99. Ports research/pendulum-atlas/runs/numerics-2026-12-19/pend.c and crossover-2026-12-19/duff.c onto the catalogue's
// expressions; the variational equation and Liouville's formula ride in the same series.
#include <dynsyslab/core/TaylorPeriodMap.hpp>

#include "TaylorTape.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace dynsyslab::core {
namespace {
constexpr double kPi = 3.141592653589793238462643383279502884;
double wrapAngle(double a) { return a - 2 * kPi * std::round(a / (2 * kPi)); }
}  // namespace

struct TaylorPeriodMap::Impl {
    std::size_t n{}, K{}, S{}, NS{};
    double T{}, h{}, amplitude{}, omega{}, phase{};
    bool input{};
    TaylorSettings settings;
    detail::TaylorTape plain, variational;   // roots: f (n), b (n when input); variational adds Df (n n), Db (n n when input)
    std::vector<double> unit;                // NS x S: coefficients of cos(omega t + phi) about each step's start
    std::vector<int> jacobianKind;           // per entry of Df + u Db: 0 zero, 1 constant, 2 varying
    Impl(const ODESystem& system, const SinusoidalDriver& driver, TaylorSettings s, const std::vector<AnalyticExpression>& f,
         const std::vector<AnalyticExpression>& b, const std::vector<AnalyticExpression>& df, const std::vector<AnalyticExpression>& db)
        : n(f.size()), K(s.order), S(s.order + 1), NS(s.stepsPerPeriod), settings(std::move(s)),
          plain(concat(f, b), f.size()), variational(concat(concat(f, b), concat(df, db)), f.size()) {
        input = !b.empty();
        const std::size_t df0 = input ? 2 * n : n;
        for (std::size_t e = 0; e < n * n; ++e) {
            const bool fc = variational.rootConstant(df0 + e);
            const bool bZero = !input || (variational.rootConstant(df0 + n * n + e) && variational.rootValueIfConstant(df0 + n * n + e) == 0);
            const bool zero = fc && bZero && variational.rootValueIfConstant(df0 + e) == 0;
            jacobianKind.push_back(zero ? 0 : fc && bZero ? 1 : 2);
        }
        T = 1.0 / driver.frequencyHz;
        amplitude = driver.amplitude;
        omega = 2 * kPi * driver.frequencyHz;
        phase = driver.phaseRadians;
        schedule();
        (void)system;
    }
    void schedule() {   // the steps' length and the drive's series about each start
        h = T / double(NS);
        unit.assign(NS * S, 0.0);
        for (std::size_t st = 0; st < NS; ++st) {
            const double arg = omega * double(st) * h + phase, c = std::cos(arg), sn = std::sin(arg);
            double scale = 1;   // omega^k / k!
            for (std::size_t k = 0; k <= K; ++k) {
                if (k) scale *= omega / double(k);
                const double d = k % 4 == 0 ? c : k % 4 == 1 ? -sn : k % 4 == 2 ? -c : sn;
                unit[st * S + k] = scale * d;
            }
        }
    }
    static std::vector<AnalyticExpression> concat(std::vector<AnalyticExpression> a, const std::vector<AnalyticExpression>& b) {
        a.insert(a.end(), b.begin(), b.end());
        return a;
    }
    // With `inAmplitude` the last tangent is the derivative in the drive's amplitude.
    void step(std::size_t st, double* x, double* tangents, std::size_t m, double* logDet, bool inAmplitude = false) const;
};

namespace {
// One workspace per thread, fetched once per step: indexing thread_local vectors inside the loops costs a TLS lookup each.
struct Workspace { std::vector<double> X, V, A, U, Phi, Aser, L; detail::TaylorTape::Program program; };
Workspace& workspace() { thread_local Workspace w; return w; }
}  // namespace

void TaylorPeriodMap::Impl::step(std::size_t st, double* state, double* tangents, std::size_t m, double* logDet,
                                 bool inAmplitude) const {
    const bool var = m > 0 || logDet;
    const auto& tape = var ? variational : plain;
    auto& w = workspace();
    w.X.assign(n * S, 0.0);
    w.V.resize(tape.size() * S);
    w.A.resize(tape.size() * S);
    w.U.resize(S);
    if (m) w.Phi.assign(n * m * S, 0.0);
    if (var) { w.Aser.assign(n * n * S, 0.0); w.L.assign(S, 0.0); }
    double* X = w.X.data();
    double* V = w.V.data();
    double* A = w.A.data();
    double* U = w.U.data();
    double* Phi = w.Phi.data();
    double* Aser = w.Aser.data();
    double* L = w.L.data();
    const double* unitRow = unit.data() + st * S;
    for (std::size_t k = 0; k <= K; ++k) U[k] = amplitude * unitRow[k];
    for (std::size_t i = 0; i < n; ++i) X[i * S] = state[i];
    for (std::size_t q = 0; q < n * m; ++q) Phi[q * S] = tangents[q];
    auto& program = w.program;
    tape.bind(program, S, X, V, A);
    const auto& roots = program.roots;
    // u(t) times a series: (u g)_k = sum_j u_j g_{k-j}
    const auto times = [&](const double* u, std::size_t root, std::size_t k) {
        const double* g = roots[root];
        if (tape.rootConstant(root)) return g[0] * u[k];
        double acc = 0;
        for (std::size_t j = 0; j <= k; ++j) acc += u[j] * g[k - j];
        return acc;
    };
    const auto forced = [&](std::size_t root, std::size_t k) { return times(U, root, k); };
    const std::size_t df = input ? 2 * n : n, db = df + n * n;
    for (std::size_t k = 0; k < K; ++k) {
        detail::TaylorTape::run(program, k);
        const double inv = 1.0 / double(k + 1);
        for (std::size_t i = 0; i < n; ++i) {
            double g = roots[i][k];
            if (input) g += forced(n + i, k);
            X[i * S + k + 1] = g * inv;
        }
        if (!var) continue;
        double trace = 0;
        for (std::size_t e = 0; e < n * n; ++e) {
            double a = roots[df + e][k];
            if (input) a += forced(db + e, k);
            Aser[e * S + k] = a;
            if (e / n == e % n) trace += a;
        }
        L[k + 1] = trace * inv;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t c = 0; c < m; ++c) {
                double acc = 0;
                for (std::size_t l = 0; l < n; ++l) {
                    const double* a = Aser + (i * n + l) * S;
                    const double* p = Phi + (l * m + c) * S;
                    const auto kind = jacobianKind[i * n + l];
                    if (kind == 0) continue;                                // identically zero
                    if (kind == 1) { acc += a[0] * p[k]; continue; }        // constant
                    for (std::size_t j = 0; j <= k; ++j) acc += a[j] * p[k - j];
                }
                if (inAmplitude && input && c + 1 == m) acc += times(unitRow, n + i, k);
                Phi[(i * m + c) * S + k + 1] = acc * inv;
            }
    }
    const auto horner = [&](const double* c) { double s = c[K]; for (std::size_t k = K; k-- > 0;) s = s * h + c[k]; return s; };
    for (std::size_t i = 0; i < n; ++i) state[i] = horner(X + i * S);
    for (std::size_t q = 0; q < n * m; ++q) tangents[q] = horner(Phi + q * S);
    if (logDet) *logDet += horner(L);
}

TaylorPeriodMap::TaylorPeriodMap(const ODESystem& system, const SinusoidalDriver& driver, TaylorSettings settings) {
    if (!(driver.frequencyHz > 0)) throw std::invalid_argument("taylor period map: the driver needs a positive frequency");
    if (settings.order < 2 || settings.order > 60) throw std::invalid_argument("taylor period map: order must be in 2..60");
    if (settings.stepsPerPeriod < 1 || settings.stepsPerPeriod > 100000)
        throw std::invalid_argument("taylor period map: steps per period out of range");
    const std::size_t n = system.descriptor().stateDimension;
    const auto f = system.driftExpressions();
    auto b = system.inputExpressions();
    if (f.size() != n) throw std::invalid_argument("taylor period map: system " + system.descriptor().identifier + " has no drift expressions");
    for (const auto a : settings.angles) if (a >= n) throw std::invalid_argument("taylor period map: angle component out of range");
    if (!b.empty() && b.size() != n) throw std::invalid_argument("taylor period map: input expressions have the wrong size");
    std::vector<AnalyticExpression> df, db;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            df.push_back(f[i].derivative(j));
            if (!b.empty()) db.push_back(b[i].derivative(j));
        }
    impl_ = std::make_unique<Impl>(system, driver, std::move(settings), f, b, df, db);
    // The expressions must be the right-hand side: compare at a state, with and without input.
    std::vector<double> x = system.initialState();
    if (x.size() != n) x.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) x[i] += 0.3137 + 0.1 * double(i);
    for (const double u : {0.0, 0.7}) {
        std::vector<double> expect(n), X(n * impl_->S, 0.0), V(impl_->plain.size() * impl_->S), A(V.size());
        system.rhsWithInput(0.0, x.data(), u, expect.data());
        for (std::size_t i = 0; i < n; ++i) X[i * impl_->S] = x[i];
        detail::TaylorTape::Program program;
        impl_->plain.bind(program, impl_->S, X.data(), V.data(), A.data());
        detail::TaylorTape::run(program, 0);
        for (std::size_t i = 0; i < n; ++i) {
            double got = program.roots[i][0];
            if (impl_->input) got += u * program.roots[n + i][0];
            if (!(std::abs(got - expect[i]) <= 1e-9 * (1 + std::abs(expect[i]))))
                throw std::invalid_argument("taylor period map: the expressions of " + system.descriptor().identifier +
                                            " do not match its right-hand side (component " + std::to_string(i) + ")");
        }
    }
}
TaylorPeriodMap::TaylorPeriodMap(std::unique_ptr<Impl> impl) noexcept : impl_(std::move(impl)) {}
TaylorPeriodMap TaylorPeriodMap::resampled(std::size_t order, std::size_t steps) const {
    if (order < 2 || order > 60 || steps < 1 || steps > 100000) throw std::invalid_argument("taylor period map: order in 2..60, steps in 1..100000");
    auto impl = std::make_unique<Impl>(*impl_);
    impl->K = order;
    impl->S = order + 1;
    impl->NS = steps;
    impl->settings.order = order;
    impl->settings.stepsPerPeriod = steps;
    impl->schedule();
    return TaylorPeriodMap(std::move(impl));
}
TaylorPeriodMap::~TaylorPeriodMap() = default;
TaylorPeriodMap::TaylorPeriodMap(TaylorPeriodMap&&) noexcept = default;
TaylorPeriodMap& TaylorPeriodMap::operator=(TaylorPeriodMap&&) noexcept = default;

std::size_t TaylorPeriodMap::dimension() const noexcept { return impl_->n; }
const TaylorSettings& TaylorPeriodMap::settings() const noexcept { return impl_->settings; }
double TaylorPeriodMap::period() const noexcept { return impl_->T; }
double TaylorPeriodMap::amplitude() const noexcept { return impl_->amplitude; }
void TaylorPeriodMap::setAmplitude(double amplitude) noexcept { impl_->amplitude = amplitude; }

void TaylorPeriodMap::advance(double* state, std::size_t periods, double* tangents, std::size_t m, double* logDet) const {
    for (std::size_t p = 0; p < periods; ++p) {
        for (std::size_t st = 0; st < impl_->NS; ++st) impl_->step(st, state, tangents, m, logDet);
        for (const auto a : impl_->settings.angles) state[a] = wrapAngle(state[a]);
        for (std::size_t i = 0; i < impl_->n; ++i)
            if (!std::isfinite(state[i])) throw std::runtime_error("taylor period map: the solution is not finite");
    }
}

std::vector<double> TaylorPeriodMap::flow(const std::vector<double>& x, std::size_t periods, std::vector<double>* monodromy,
                                          double* logDet) const {
    const std::size_t n = impl_->n;
    if (x.size() != n) throw std::invalid_argument("taylor period map: state dimension");
    std::vector<double> y = x, phi;
    if (monodromy) { phi.assign(n * n, 0.0); for (std::size_t i = 0; i < n; ++i) phi[i * n + i] = 1; }
    for (std::size_t p = 0; p < periods; ++p)
        for (std::size_t st = 0; st < impl_->NS; ++st)
            impl_->step(st, y.data(), monodromy ? phi.data() : nullptr, monodromy ? n : 0, logDet);
    for (const double v : y) if (!std::isfinite(v)) throw std::runtime_error("taylor period map: the solution is not finite");
    if (monodromy) *monodromy = std::move(phi);
    return y;
}

std::vector<double> TaylorPeriodMap::flowInAmplitude(const std::vector<double>& x, std::size_t periods, std::vector<double>& monodromy,
                                                     std::vector<double>& derivative) const {
    const std::size_t n = impl_->n, m = n + 1;
    if (x.size() != n) throw std::invalid_argument("taylor period map: state dimension");
    std::vector<double> y = x, tangents(n * m, 0.0);
    for (std::size_t i = 0; i < n; ++i) tangents[i * m + i] = 1;
    for (std::size_t p = 0; p < periods; ++p)
        for (std::size_t st = 0; st < impl_->NS; ++st) impl_->step(st, y.data(), tangents.data(), m, nullptr, true);
    for (const double v : y) if (!std::isfinite(v)) throw std::runtime_error("taylor period map: the solution is not finite");
    monodromy.resize(n * n);
    derivative.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        std::copy_n(tangents.begin() + std::ptrdiff_t(i * m), n, monodromy.begin() + std::ptrdiff_t(i * n));
        derivative[i] = tangents[i * m + n];
    }
    return y;
}

std::vector<double> TaylorPeriodMap::flowSteps(const std::vector<double>& x, std::size_t steps, std::vector<double>* monodromy,
                                               double* logDet) const {
    const std::size_t n = impl_->n;
    if (x.size() != n) throw std::invalid_argument("taylor period map: state dimension");
    std::vector<double> y = x, phi;
    if (monodromy) { phi.assign(n * n, 0.0); for (std::size_t i = 0; i < n; ++i) phi[i * n + i] = 1; }
    for (std::size_t k = 0; k < steps; ++k)
        impl_->step(k % impl_->NS, y.data(), monodromy ? phi.data() : nullptr, monodromy ? n : 0, logDet);
    for (const double v : y) if (!std::isfinite(v)) throw std::runtime_error("taylor period map: the solution is not finite");
    if (monodromy) *monodromy = std::move(phi);
    return y;
}

bool supportsTaylorPeriodMap(const ODESystem& system) {
    try {
        TaylorPeriodMap probe(system, SinusoidalDriver{0.0, 1.0, 0.0}, TaylorSettings{4, 4, {}});
        return true;
    } catch (const std::invalid_argument&) {
        return false;
    }
}

const TaylorPeriodMap& cachedTaylorPeriodMap(const ODESystem& system, const SinusoidalDriver& driver, const TaylorSettings& s) {
    struct Entry {
        const ODESystem* system; SystemConfiguration config; double frequency, phase; std::size_t order, steps;
        std::vector<std::size_t> angles; std::unique_ptr<TaylorPeriodMap> map;
    };
    thread_local std::vector<Entry> cache;
    const auto& c = system.configuration();
    for (auto& e : cache)
        if (e.system == &system && e.frequency == driver.frequencyHz && e.phase == driver.phaseRadians && e.order == s.order &&
            e.steps == s.stepsPerPeriod && e.angles == s.angles && e.config.identifier == c.identifier &&
            e.config.preset == c.preset && e.config.parameters == c.parameters) {
            e.map->setAmplitude(driver.amplitude);
            return *e.map;
        }
    if (cache.size() >= 8) cache.erase(cache.begin());
    cache.push_back({&system, c, driver.frequencyHz, driver.phaseRadians, s.order, s.stepsPerPeriod, s.angles,
                     std::make_unique<TaylorPeriodMap>(system, driver, s)});
    return *cache.back().map;
}

}  // namespace dynsyslab::core
