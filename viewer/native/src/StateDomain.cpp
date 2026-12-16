#include "dynsyslab_viewer/StateDomain.hpp"

#include "dynsyslab_viewer/MathText.hpp"

#include <algorithm>
#include <cmath>

namespace dsl {
namespace {
constexpr double kPi = 3.14159265358979323846;
// Whether `symbol` is `name` alone, or with an index or a unit after it ("r_1", "\theta\;(\mathrm{rad})").
bool named(const std::string& symbol, const std::string& name) {
    if (symbol.rfind(name, 0) != 0) return false;
    if (symbol.size() == name.size()) return true;
    const char next = symbol[name.size()];
    return next == '_' || next == '\\' || next == ' ';
}
}  // namespace

AxisKind axisKind(const std::string& label) {
    if (label.empty()) return AxisKind::plain;
    const auto symbol = axisSymbol(label);
    for (const char* angle : {"\\theta", "\\phi", "\\varphi", "\xCE\xB8", "\xCF\x86"})   // and the letters theta, phi
        if (named(symbol, angle)) return AxisKind::angle;
    if (label == "angle" || label.rfind("angle_", 0) == 0) return AxisKind::angle;
    if (named(symbol, "r") || named(symbol, "R")) return AxisKind::positive;
    return AxisKind::plain;
}

void keepPhysical(AxisKind kind, double& low, double& high, double dataLow, bool wrap) {
    const double span = high - low;
    if (!(span > 0) || !std::isfinite(span)) return;
    if (kind == AxisKind::positive && low < 0 && !(dataLow < 0)) { low = 0; high = std::max(high, span); }
    if (kind == AxisKind::angle && wrap) {
        if (span >= 2 * kPi) { low = -kPi; high = kPi; return; }
        if (low < -kPi) { high += -kPi - low; low = -kPi; }
        if (high > kPi) { low -= high - kPi; high = kPi; }
    }
}

std::vector<double> branchCuts(double low, double high) {
    std::vector<double> cuts;
    if (!(high > low) || !std::isfinite(low) || !std::isfinite(high) || high - low > 400 * kPi) return cuts;
    const double margin = 1e-9 * (high - low);
    for (double k = std::ceil((low / kPi - 1) / 2); ; ++k) {
        const double at = (2 * k + 1) * kPi;
        if (at >= high - margin) break;
        if (at > low + margin) cuts.push_back(at);
    }
    return cuts;
}

double wrapAngle(double angle) {
    if (!std::isfinite(angle)) return angle;
    const double wrapped = angle - 2 * kPi * std::floor((angle + kPi) / (2 * kPi));   // in [-pi, pi)
    return wrapped == -kPi ? kPi : wrapped;
}

}  // namespace dsl
