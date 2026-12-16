#include "dynsyslab_viewer/MathText.hpp"
#include <algorithm>
#include <cwctype>
#include <cctype>
#include <map>
namespace dsl {
namespace {
std::wstring symbol(const std::wstring& name) {
    static const std::map<std::wstring,std::wstring> values{
        {L"alpha",L"α"},{L"beta",L"β"},{L"gamma",L"γ"},{L"delta",L"δ"},
        {L"Delta",L"Δ"},{L"kappa",L"κ"},{L"lambda",L"λ"},{L"mu",L"μ"},
        {L"nu",L"ν"},{L"xi",L"ξ"},{L"Xi",L"Ξ"},{L"rho",L"ρ"},{L"sigma",L"σ"},{L"tau",L"τ"},
        {L"theta",L"\u03b8"},{L"Theta",L"\u0398"},
        {L"omega",L"ω"},{L"chi",L"χ"},{L"Pi",L"Π"},{L"psi",L"ψ"},
        {L"Psi",L"Ψ"},{L"phi",L"φ"},{L"varphi",L"φ"},{L"nabla",L"∇"},{L"times",L"×"},
        {L"cdot",L"·"},{L"div",L"÷"},{L"infty",L"∞"},{L"partial",L"∂"},
        {L"pi",L"π"},{L"epsilon",L"ε"},{L"eta",L"η"},{L"zeta",L"ζ"},{L"Gamma",L"Γ"},
        {L"Lambda",L"Λ"},{L"Sigma",L"Σ"},{L"Phi",L"Φ"},{L"Omega",L"Ω"},
        {L"varepsilon",L"ε"},{L"ell",L"ℓ"},{L"pm",L"±"},{L"le",L"≤"},{L"leq",L"≤"},{L"ge",L"≥"},{L"geq",L"≥"},
        {L"in",L"∈"},{L"to",L"→"},{L"approx",L"≈"},{L"langle",L"⟨"},{L"rangle",L"⟩"},{L"ldots",L"…"},{L"cdots",L"⋯"},
        {L"sum",L"∑"},{L"prime",L"′"},{L"ne",L"≠"},{L"int",L"∫"},{L"mp",L"∓"},
        {L"propto",L"∝"},{L"lvert",L"|"},{L"rvert",L"|"},{L"vert",L"|"},{L"lbrace",L"{"},{L"rbrace",L"}"},
        {L"bmod",L" mod "},{L"mid",L" | "},{L"star",L"⋆"},{L"ast",L"∗"},{L"circ",L"∘"},{L"neq",L"≠"},{L"rightarrow",L"→"},
        {L"leftarrow",L"←"},{L"mapsto",L"↦"},{L"emptyset",L"∅"},{L"subset",L"⊂"},{L"cup",L"∪"},{L"cap",L"∩"},{L"sim",L"∼"},{L"equiv",L"≡"},{L"ll",L"≪"},{L"gg",L"≫"},{L"hbar",L"ℏ"},{L"wp",L"℘"}};
    const auto found=values.find(name);
    return found==values.end()?name:found->second;
}
struct Parser {
    const std::wstring& input;
    std::size_t at=0;
    std::wstring group() {
        if(at>=input.size()) return {};
        if(input[at]!=L'{') return input.substr(at++,1);
        const auto start=++at; int depth=1;
        while(at<input.size()&&depth) {
            if(input[at]==L'{') ++depth;
            if(input[at]==L'}') --depth;
            if(depth) ++at;
        }
        const auto result=input.substr(start,at-start);
        if(at<input.size()) ++at;
        return result;
    }
    std::vector<MathTextSpan> parse() {
        std::vector<MathTextSpan> result;
        auto text=[&](std::wstring value) {
            if(!result.empty()&&result.back().role==MathTextRole::normal)
                result.back().text+=value;
            else result.push_back({std::move(value)});
        };
        while(at<input.size()) {
            const auto ch=input[at++];
            if(ch==L'$'||ch==L'{'||ch==L'}') continue;
            if(ch==L'_'||ch==L'^') {
                auto children=parseMathText(group()); std::wstring plain;
                for(const auto& child:children) plain+=child.text;
                result.push_back({plain,ch==L'_'?MathTextRole::subscript:
                    MathTextRole::superscript,std::move(children)});
            } else if(ch==L'\\') {
                const auto start=at;
                while(at<input.size()&&std::iswalpha(input[at])) ++at;
                const auto name=input.substr(start,at-start);
                if(name==L"left"||name==L"right"||name==L"big"||name==L"Big"||name==L"bigl"||name==L"bigr") {
                    // a sized delimiter: the delimiter itself follows ("." for none)
                    if(at<input.size()&&input[at]==L'.') ++at;
                } else if(name==L"sqrt") {
                    result.push_back({{},MathTextRole::radical,parseMathText(group())});
                } else if(name==L"frac"||name==L"tfrac"||name==L"dfrac") {
                    const auto top=group(), bottom=group();
                    result.push_back({{},MathTextRole::fraction,
                        parseMathText(top),parseMathText(bottom)});
                } else if(name==L"overline"||name==L"bar") {
                    result.push_back({{},MathTextRole::overline,parseMathText(group())});
                } else if(name==L"mathrm"||name==L"text"||name==L"operatorname"||name==L"mathbf"||name==L"mathsf") text(group());
                else if(name==L"mathit") {
                    std::wstring slanted;
                    for(const auto& part:parseMathText(group())) slanted+=part.text;
                    result.push_back({slanted,MathTextRole::italic});
                }
                else if(name==L"dot"||name==L"ddot") {
                    for(const auto& part:parseMathText(group())) text(part.text);
                    text(name==L"dot"?L"\u0307":L"\u0308");
                } else if(name.empty()) {
                    if(at<input.size()) { const auto escaped=input[at++];
                        text(escaped==L','||escaped==L';'||escaped==L' '?L" ":
                            std::wstring(1,escaped)); }
                } else text(symbol(name));
            } else text(std::wstring(1,ch));
        }
        return result;
    }
};
}
std::vector<MathTextSpan> parseMathText(const std::wstring& source) {
    return Parser{source}.parse();
}
std::string scientificMathLabel(std::string source) {
    const std::pair<const char*,const char*> replacements[]{
        {" (dimensionless)",""},{" (dimensional)",""},
        {"dr/d\\tau","\\dot{r}"},{"dr/dtau","\\dot{r}"},
        {"dx/dt","\\frac{dx}{dt}"},{"dy/dt","\\frac{dy}{dt}"},{"dz/dt","\\frac{dz}{dt}"},
        {"dR/dt","\\frac{dR}{dt}"},{"R/R_{0}","\\frac{R}{R_{0}}"},
        {"R/R0","\\frac{R}{R_{0}}"}};
    for(const auto& entry:replacements) {
        std::size_t at=0;
        while((at=source.find(entry.first,at))!=std::string::npos) {
            source.replace(at,std::char_traits<char>::length(entry.first),entry.second);
            at+=std::char_traits<char>::length(entry.second);
        }
    }
    std::size_t at = 0;
    while ((at = source.find("tau", at)) != std::string::npos) {
        const bool left = at == 0 || (!std::isalnum(static_cast<unsigned char>(source[at-1])) && source[at-1] != '\\');
        const bool right = at + 3 == source.size() || !std::isalnum(static_cast<unsigned char>(source[at+3]));
        if (left && right) { source.replace(at, 3, "\\tau"); at += 4; }
        else at += 3;
    }
    return source;
}
std::string axisSymbol(std::string label) {
    const auto trim = [](std::string text) {
        while (!text.empty() && text.back() == ' ') text.pop_back();
        while (!text.empty() && text.front() == ' ') text.erase(0, 1);
        return text;
    };
    if (label.rfind("\\(", 0) == 0 && label.size() > 4) label = label.substr(2, label.size() - 4);
    std::string unit;
    if (const auto at = label.find(" ["); at != std::string::npos && label.back() == ']') {
        unit = label.substr(at + 2, label.size() - at - 3);
        label.erase(at);
    }
    if (const auto equals = label.find(" = "); equals != std::string::npos) label.erase(equals);
    label = trim(label);
    if (label.empty()) return label;
    // A derivative in time, in either spelling, is a dot over its symbol.
    bool rate = false;
    for (const char* time : {"t", "\\tau", "tau"}) {
        const std::string slash = std::string("/d") + time, fraction = std::string("}{d") + time + "}";
        const auto ends = [&](const std::string& tail) {
            return label.size() > tail.size() && label.compare(label.size() - tail.size(), tail.size(), tail) == 0;
        };
        if (label.front() == 'd' && ends(slash)) { label = label.substr(1, label.size() - slash.size() - 1); rate = true; break; }
        if (label.rfind("\\frac{d", 0) == 0 && ends(fraction)) {
            label = label.substr(7, label.size() - fraction.size() - 7); rate = true; break;
        }
    }
    // A label already written with a dot (\dot{r}, \dot{a}_{2}): the rate of the symbol inside.
    if (!rate && label.rfind("\\dot{", 0) == 0) {
        if (const auto close = label.find('}'); close != std::string::npos) {
            label = label.substr(5, close - 5) + label.substr(close + 1); rate = true;
        }
    }
    // One factor: a letter or command and its index, written a2, a_2 or a_{2}.
    const auto symbol = [](const std::string& text, bool dotted) -> std::string {
        if (text.empty()) return {};
        std::size_t end = text.front() == '\\' ? 1 : 0;
        while (end < text.size() && std::isalpha(static_cast<unsigned char>(text[end]))) ++end;
        if (!end || (text.front() != '\\' && end != 1)) return {};
        const auto base = text.substr(0, end);
        auto index = text.substr(end);
        if (!index.empty() && index.front() == '_') index.erase(0, 1);
        if (index.size() > 1 && index.front() == '{' && index.back() == '}') index = index.substr(1, index.size() - 2);
        if (!std::all_of(index.begin(), index.end(), [](unsigned char c) { return std::isalnum(c) != 0; })) return {};
        return (dotted ? "\\dot{" + base + "}" : base) + (index.empty() ? "" : "_{" + index + "}");
    };
    const auto slash = label.find('/');
    auto result = symbol(label.substr(0, slash), rate);
    if (!result.empty() && slash != std::string::npos) {
        const auto below = symbol(label.substr(slash + 1), false);
        result = below.empty() ? std::string{} : result + "/" + below;
    }
    if (result.empty()) result = rate ? "\\frac{d}{dt}\\," + label : label;
    return unit.empty() ? result : result + "\\;(\\mathrm{" + unit + "})";
}
}
