#include <dynsyslab/core/BifurcationMarks.hpp>
#include <dynsyslab/core/Settings.hpp>

#include <algorithm>
#include <cmath>

namespace dynsyslab::core {
namespace {
constexpr double pi = 3.14159265358979323846;
double get(const std::map<std::string, double>& p, const char* name, double fallback) {
    const auto found = p.find(name);
    return found == p.end() ? fallback : found->second;
}
}  // namespace

std::vector<BifurcationMark> bifurcationMarks(const std::string& system, const std::map<std::string, double>& p,
                                              double omega, double highest) {
    using Kind = BifurcationMark::Kind;
    std::vector<BifurcationMark> marks;
    if (!(omega > 0)) return marks;
    if (system == "nonlinear_pendulum") {
        // x'' + b x' + a sin x = F cos(omega t), per unit inertia. On the separatrix x' = 2 sqrt(a) sech(sqrt(a) t):
        // b * 8 sqrt(a) = F * 2 pi sech(pi omega / (2 sqrt(a))).
        const double inertia = get(p, "mass_kg", 1) * std::pow(get(p, "length_m", 1), 2);
        const double a = get(p, "gravity_m_s2", 0) / get(p, "length_m", 1), b = get(p, "damping_n_m_s", 0) / inertia;
        if (a > 0 && inertia > 0 && b > 0) {
            const double root = std::sqrt(a);
            marks.push_back({Kind::threshold, inertia * 4 * b * root / pi * std::cosh(pi * omega / (2 * root)), "M",
                             "Melnikov threshold of the separatrix"});
        }
        // At strong drive x = A sin(omega t + ...) + slow part, A = F / (omega sqrt(omega^2 + b^2)), and the averaged restoring
        // force is a J_0(A): the chaotic bands gather near its zeros (numerical observation).
        if (inertia > 0)
            for (int k = 1; k <= 64; ++k)
                marks.push_back({Kind::band, inertia * [&] {
                    double z = (k - 0.25) * pi;                                     // McMahon's start, then Newton: J_0' = -J_1
                    for (int i = 0; i < 6; ++i) z += std::cyl_bessel_j(0.0, z) / std::cyl_bessel_j(1.0, z);
                    return z;
                }() * omega * std::sqrt(omega * omega + b * b), "j_{0," + std::to_string(k) + "}",
                "averaged restoring force vanishes"});
    }
    if (settings::has("bifurcation-marks"))
        for (const auto& entry : settings::value("bifurcation-marks", "located").array()) {
            if (entry.at("system").string() != system) continue;
            const auto close = [](double x, double y) { return std::abs(x - y) <= 1e-9 * std::max(1.0, std::abs(y)); };
            bool same = close(omega, entry.at("omega").number(omega));
            for (const auto& [name, value] : entry.at("parameters").object()) same = same && close(get(p, name.c_str(), NAN), value.number());
            if (!same) continue;
            for (const auto& mark : entry.at("marks").array())
                marks.push_back({Kind::located, mark.at("amplitude").number(), mark.at("label").string(), mark.at("meaning").string()});
        }
    marks.erase(std::remove_if(marks.begin(), marks.end(), [&](const auto& m) { return !(m.amplitude >= 0 && m.amplitude <= highest); }), marks.end());
    std::stable_sort(marks.begin(), marks.end(), [](const auto& x, const auto& y) { return x.amplitude < y.amplitude; });
    return marks;
}

}  // namespace dynsyslab::core
