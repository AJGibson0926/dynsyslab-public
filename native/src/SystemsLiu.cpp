#include "BubbleSupport.hpp"
#include "DynamicalKnowledgeInternal.hpp"
#include "LiuShapeModes.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <string>
#include <utility>

// The Liu model: a stationary encapsulated bubble with viscous shape modes k = 2, 3, 4 (physics, references and the
// boundary-layer closure in LiuShapeModes.hpp). State (dimensionless, lengths / R0, time / t_s with t_s the
// uncoated bubble's natural period): r, dr/dtau, then per mode a_k, da_k/dtau, b_k, db_k/dtau (a_k the normal and b_k
// the tangential shape amplitude). Input: control pressure p_control/p0 added to the far-field pressure.
namespace dynsyslab::core::detail {
namespace {

constexpr int kFirstMode = 2, kModes = 3, kStates = 2 + 4 * kModes;

class LiuNative final : public ODESystem {
public:
    explicit LiuNative(SystemConfiguration configuration)
        : configuration_(std::move(configuration)), descriptor_(descriptorFor("liu")) {
        // Liu & Wang (2016) Table II case (a): rho 1000, mu 1 mPa s, gamma 0, R0 10 um, Gs 0.5 N/m, Gb 1e-13 N m,
        // mu_s 1e-8 kg/s; nu (Love bending) 0.5 as in Liu, Calvisi & Wang (2018).
        const BubbleMedium reference{1000.0, 1.0e-3, 0.0, 0.0, 1.4};
        const auto medium = bubbleMedium(configuration_, reference);
        p_.density = medium.density; p_.viscosity = medium.viscosity; p_.surfaceTension = medium.surfaceTension;
        p_.vaporPressure = medium.vaporPressure; p_.kappa = medium.kappa;
        p_.radius0 = resolvedParameter(configuration_, "equilibrium_radius_m", 10.0e-6);
        p_.ambientPressure = resolvedParameter(configuration_, "ambient_pressure_pa", 101325.0);
        p_.shearModulus = resolvedParameter(configuration_, "shell_shear_modulus_n_m", 0.5);
        p_.bendingModulus = resolvedParameter(configuration_, "shell_bending_modulus_n_m", 1.0e-13);
        p_.shellViscosity = resolvedParameter(configuration_, "shell_viscosity_kg_s", 1.0e-8);
        p_.bendingRatio = resolvedParameter(configuration_, "bending_poisson_ratio", 0.5);
        if (!(p_.radius0 > 0.0 && p_.ambientPressure > 0.0 && p_.density > 0.0 && p_.viscosity > 0.0
              && p_.shearModulus >= 0.0 && p_.bendingModulus >= 0.0 && p_.shellViscosity >= 0.0
              && p_.surfaceTension >= 0.0))
            throw std::invalid_argument("Liu model: radius, pressure, density and viscosity must be positive; "
                                        "shell moduli, shell viscosity and surface tension nonnegative");
        initializeSpectrum();
        const std::vector<double> standard{1.2, 0.0, 0.01, 0.0, 0.0, 0.0, 0.01, 0.0, 0.0, 0.0, 0.01, 0.0, 0.0, 0.0};
        initial_ = selectedInitial(configuration_, standard);
        if (initial_.size() != kStates) throw std::invalid_argument("Liu model initial state must have size 14");
    }

    const SystemDescriptor& descriptor() const override { return descriptor_; }
    const SystemConfiguration& configuration() const override { return configuration_; }
    std::vector<double> initialState() const override { return initial_; }
    DynamicalKnowledge dynamicalKnowledge() const override {
        return builtInDynamicalKnowledge(descriptor_, configuration_);
    }
    void rhs(double time, const double* state, double* derivative) const override {
        const auto scaling = coordinates();
        const double physical = configuration_.driver.value(
            scaling.physicalTimeAvailable ? scaling.physicalTime(time) : time);
        rhsWithInput(time, state, scaling.physicalInputAvailable
            ? scaling.modelInput(physical) : physical, derivative);
    }
    void rhsWithInput(double, const double* x, double input, double* out) const override {
        const double r0 = p_.radius0, ts = timeScale_;
        const double R = x[0] * r0, Rd = x[1] * r0 / ts;
        const double Rdd = liu::radialAcceleration(p_, R, Rd, input * p_.ambientPressure);
        out[0] = x[1];
        out[1] = Rdd * ts * ts / r0;
        for (int m = 0; m < kModes; ++m) {
            const int i = 2 + 4 * m, k = kFirstMode + m;
            const liu::ShapeState s{x[i] * r0, x[i + 1] * r0 / ts, x[i + 2] * r0, x[i + 3] * r0 / ts};
            const auto acc = liu::shapeAcceleration(p_, k, modeFrequency_[m], R, Rd, Rdd, s);
            out[i] = x[i + 1];
            out[i + 1] = acc[0] * ts * ts / r0;
            out[i + 2] = x[i + 3];
            out[i + 3] = acc[1] * ts * ts / r0;
        }
    }
    std::vector<double> jacobian(double time, const double* state) const override {
        std::vector<double> matrix(kStates * kStates), plus(state, state + kStates), minus(plus), fp(kStates), fm(kStates);
        for (int column = 0; column < kStates; ++column) {
            const double step = 1.0e-7 * std::max(1.0, std::abs(state[column]));
            plus[column] += step; minus[column] -= step;
            rhs(time, plus.data(), fp.data()); rhs(time, minus.data(), fm.data());
            for (int row = 0; row < kStates; ++row)
                matrix[row * kStates + column] = (fp[row] - fm[row]) / (2.0 * step);
            plus[column] = state[column]; minus[column] = state[column];
        }
        return matrix;
    }
    // The input enters linearly (through Rdd): B(x) = f(x, 1) - f(x, 0).
    std::vector<double> inputMatrix(const double* x) const override {
        std::vector<double> on(kStates), off(kStates);
        rhsWithInput(0.0, x, 1.0, on.data());
        rhsWithInput(0.0, x, 0.0, off.data());
        for (int i = 0; i < kStates; ++i) on[i] -= off[i];
        return on;
    }
    bool invalid(double, const double* state) const override {
        return genericInvalid(state, kStates) || state[0] <= 0.0;
    }
    std::map<std::string, std::string> observableAliases() const override {
        return {{"r", "radius"}, {"R", "radius"}, {"rdot", "radial_velocity"}, {"Rdot", "radial_velocity"},
                {"a2", "shape_2"}, {"a3", "shape_3"}, {"a4", "shape_4"}};
    }

private:
    // Linearization at the equilibrium (r = 1, all shapes zero) and the exact at-rest shape eigenvalues, as named
    // dimensionless groups (rates per tau = t/t_s) that the catalogue (native/catalog/systems/liu.json) refers to.
    void initializeSpectrum() {
        BubbleMedium medium{p_.density, p_.viscosity, p_.surfaceTension, p_.vaporPressure, p_.kappa};
        const auto scaling = bubbleScaling(medium, p_.radius0, p_.ambientPressure);
        timeScale_ = scaling.timeScale;
        const double ts = timeScale_;
        auto& g = configuration_.dimensionlessGroups;
        g = {{"natural_frequency_hz", scaling.naturalFrequency}, {"characteristic_time_s", ts},
             {"gas_pressure_ratio", liu::gasPressure0(p_) / p_.ambientPressure}};
        const auto radial = liu::radialLinearization(p_);
        const double damped = radial.omega0Squared - radial.damping * radial.damping / 4.0;
        if (!(radial.omega0Squared > 0.0)) throw std::invalid_argument("Liu model: the equilibrium radius is not stable");
        g["radial_stiffness"] = radial.omega0Squared * ts * ts;
        g["radial_damping"] = radial.damping * ts;
        g["radial_frequency"] = damped > 0.0 ? std::sqrt(damped) * ts : 0.0;
        for (int m = 0; m < kModes; ++m) {  // the closure needs every mode's exact frequency first
            const int k = kFirstMode + m;
            const std::string n = "shape_" + std::to_string(k);
            const double w = liu::undampedShapeFrequency(p_, k);
            if (!(w > 0.0)) throw std::invalid_argument("Liu model: shape mode " + std::to_string(k)
                + " has no restoring force (shell moduli and surface tension all zero)");
            const auto exact = exactRoot(k, w);
            modeFrequency_[m] = exact.imag();
            g[n + "_undamped_frequency"] = w * ts;
            g[n + "_exact_decay"] = -exact.real() * ts;
            g[n + "_exact_frequency"] = exact.imag() * ts;
        }
        for (int m = 0; m < kModes; ++m) {
            const int k = kFirstMode + m;
            const std::string n = "shape_" + std::to_string(k);
            // The quartic's roots: the shape pair (frequency nearest the exact one) and the tangential pair, a fast,
            // strongly damped membrane oscillation (the closure's added mass against the tangential stiffness).
            const auto model = liu::modelShapeEigenvalues(p_, k, modeFrequency_[m]);
            std::complex<double> shape{}, tangential{};
            double nearest = 1e300;
            for (const auto& z : model)
                if (z.imag() > 0.0 && std::abs(z.imag() - modeFrequency_[m]) < nearest) {
                    nearest = std::abs(z.imag() - modeFrequency_[m]); shape = z; }
            double slowestReal = -1e300;  // without a membrane the tangential roots can be real: keep the slower
            for (const auto& z : model) {
                if (z.imag() > 0.0 && z != shape) tangential = z;
                if (std::abs(z.imag()) <= 1e-9 * std::abs(z)) slowestReal = std::max(slowestReal, z.real());
            }
            // (a zero root is legitimate: with no membrane b has no restoring force)
            const bool tangentialFound = tangential != std::complex<double>{} || slowestReal > -1e300;
            if (tangential == std::complex<double>{} && slowestReal > -1e300) tangential = slowestReal;
            if (!(nearest < 1e300) || !tangentialFound)
            {
                std::string roots;
                for (const auto& z : model) roots += " (" + std::to_string(z.real()) + ", " + std::to_string(z.imag()) + ")";
                throw std::runtime_error("Liu model: mode " + std::to_string(k) + " has no oscillatory shape pair at rest; "
                    "omega_k = " + std::to_string(modeFrequency_[m]) + ", roots" + roots);
            }
            g[n + "_decay"] = -shape.real() * ts;
            g[n + "_frequency"] = shape.imag() * ts;
            g[n + "_tangential_decay"] = -tangential.real() * ts;
            g[n + "_tangential_frequency"] = tangential.imag() * ts;
            leftEigenvector(m, shape, 1, n + "_left_");
            leftEigenvector(m, tangential, 3, n + "_tangential_left_");
        }
        configuration_.dimensionlessGroupUnits = {{"natural_frequency_hz", "Hz"}, {"characteristic_time_s", "s"}};
        configuration_.coordinateScaling = {ts, p_.ambientPressure, true, true, "tau", "p_control/p0", "Pa"};
        std::vector<double> perState{p_.radius0, p_.radius0 / ts};
        std::vector<std::string> units{"m", "m/s"};
        for (int m = 0; m < kModes; ++m) {
            perState.insert(perState.end(), {p_.radius0, p_.radius0 / ts, p_.radius0, p_.radius0 / ts});
            units.insert(units.end(), {"m", "m/s", "m", "m/s"});
        }
        configuration_.coordinateScaling.physicalStatePerModelState = perState;
        configuration_.coordinateScaling.physicalStateUnits = units;
    }

    // The exact root nearest the inviscid frequency, from a few starts (Newton can fall into spurious roots).
    std::complex<double> exactRoot(int k, double w) const {
        std::complex<double> best{};
        double bestDistance = 1e300;
        for (double re : {-0.05, -0.15, -0.3, -0.6})
            for (double im : {0.95, 0.85, 0.7, 0.55}) {
                try {
                    const auto s = liu::exactShapeEigenvalue(p_, k, {re * w, im * w});
                    if (!(s.real() < 0.0 && s.imag() > 0.05 * w)) continue;
                    const double distance = std::abs(s - std::complex<double>(0.0, w));
                    if (distance < bestDistance) { bestDistance = distance; best = s; }
                } catch (const std::exception&) {}
            }
        if (bestDistance == 1e300)
            throw std::runtime_error("Liu model: no exact oscillatory root for shape mode " + std::to_string(k));
        return best;
    }

    // Left eigenvector of the mode's at-rest Jacobian block (states a, ad, b, bd, dimensionless) for eigenvalue s
    // (rad/s), normalized so component `pivot` is 1 (ad for the oscillatory pair, bd for a tangential rate): the
    // principal eigenfunction's linear part, stored as groups <name>{a,ad,b,bd}_{re,im}.
    void leftEigenvector(int m, std::complex<double> s, int pivot, const std::string& name) {
        std::vector<double> x(kStates, 0.0), f0(kStates), fp(kStates);
        x[0] = 1.0;
        const int i = 2 + 4 * m;
        double block[4][4];
        rhsWithInput(0.0, x.data(), 0.0, f0.data());
        for (int c = 0; c < 4; ++c) {
            x[i + c] = 1.0;
            rhsWithInput(0.0, x.data(), 0.0, fp.data());  // linear in the shape states at the equilibrium
            for (int r = 0; r < 4; ++r) block[r][c] = fp[i + r] - f0[i + r];
            x[i + c] = 0.0;
        }
        using C = std::complex<double>;
        const C lam = s * timeScale_;
        // Solve w (A - lam I) = 0 with w_pivot = 1: the three columns other than the pivot give 3 equations.
        C M[3][3], rhsv[3];
        int unknown[3], u3 = 0;
        for (int j = 0; j < 4; ++j) if (j != pivot) unknown[u3++] = j;
        for (int e = 0; e < 3; ++e) {
            const int col = unknown[e];
            for (int u = 0; u < 3; ++u)
                M[e][u] = block[unknown[u]][col] - (unknown[u] == col ? lam : C(0.0));
            rhsv[e] = -block[pivot][col];
        }
        // Cramer's rule.
        auto det3 = [](C a[3][3]) {
            return a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
                + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]); };
        const C d = det3(M);
        C w[4];
        w[pivot] = 1.0;
        for (int u = 0; u < 3; ++u) {
            C t[3][3];
            for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) t[r][c] = c == u ? rhsv[r] : M[r][c];
            w[unknown[u]] = det3(t) / d;
        }
        static const char* parts[4] = {"a", "ad", "b", "bd"};
        for (int j = 0; j < 4; ++j) {
            configuration_.dimensionlessGroups[name + parts[j] + "_re"] = w[j].real();
            configuration_.dimensionlessGroups[name + parts[j] + "_im"] = w[j].imag();
        }
    }

    SystemConfiguration configuration_;
    SystemDescriptor descriptor_;
    liu::Parameters p_;
    std::vector<double> initial_;
    double timeScale_{1.0};
    double modeFrequency_[kModes]{};
};

}  // namespace

std::unique_ptr<ODESystem> makeLiu(const SystemConfiguration& configuration) {
    return std::make_unique<LiuNative>(configuration);
}

}  // namespace dynsyslab::core::detail
