// Sweep labels as MathText (SweepLabels.hpp).
#include "dynsyslab_viewer/SweepLabels.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <set>

namespace dsl {
namespace {

bool isTex(const std::string& label) { return label.find(static_cast<char>(92)) != std::string::npos || label.find('$') != std::string::npos; }

std::size_t headEnd(const std::string& label) {
    const auto at = label.find_first_of("([");
    return at == std::string::npos ? label.size() : at;
}

std::string convertHead(const std::string& head) {
    static const std::set<std::string> greek{"alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta",
        "kappa", "lambda", "mu", "nu", "xi", "pi", "rho", "sigma", "tau", "phi", "chi", "psi", "omega",
        "Gamma", "Delta", "Theta", "Lambda", "Xi", "Pi", "Sigma", "Phi", "Psi", "Omega"};
    std::string out;
    for (std::size_t at = 0; at < head.size();) {
        if (!std::isalpha(static_cast<unsigned char>(head[at]))) { out += head[at++]; continue; }
        std::size_t end = at;
        while (end < head.size() && std::isalpha(static_cast<unsigned char>(head[end]))) ++end;
        const auto word = head.substr(at, end - at);
        if (greek.count(word)) out += R"(\mathit{\)" + word + "}";
        else if (word.size() == 1) out += R"(\mathit{)" + word + "}";
        else out += R"(\text{)" + word + "}";
        at = end;
    }
    return out;
}

std::string trimmed(std::string text) {
    while (!text.empty() && text.back() == ' ') text.pop_back();
    return text;
}

}  // namespace

std::string sweepMathLabel(const std::string& label) {
    if (isTex(label)) return label;
    const auto end = headEnd(label);
    return convertHead(label.substr(0, end)) + (end < label.size() ? R"(\text{)" + label.substr(end) + "}" : "");
}

std::string sweepMathSymbol(const std::string& label) {
    const auto head = trimmed(label.substr(0, headEnd(label)));
    return isTex(label) ? head : convertHead(head);
}

std::wstring sweepNumberText(double value, int decimals) {
    char text[64];
    std::snprintf(text, sizeof text, "%.*f", std::max(0, decimals), value);
    std::wstring out;
    for (const char* c = text; *c; ++c) out += *c == '-' ? L'\u2212' : static_cast<wchar_t>(*c);
    if (out == L"\u22120" || out.rfind(L"\u22120.", 0) == 0) {   // -0.000 reads as 0.000
        bool zero = true;
        for (const auto c : out) if (c >= L'1' && c <= L'9') zero = false;
        if (zero) out.erase(0, 1);
    }
    return out;
}

std::wstring sweepCountText(std::size_t count) {
    auto digits = std::to_wstring(count);
    for (int at = static_cast<int>(digits.size()) - 3; at > 0; at -= 3) digits.insert(static_cast<std::size_t>(at), L",");
    return digits;
}

}  // namespace dsl
