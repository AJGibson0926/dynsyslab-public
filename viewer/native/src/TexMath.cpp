// TeX-style math lists (MathText.hpp): atoms, operator spacing, fences, roots and accents.
#include "dynsyslab_viewer/MathText.hpp"
#include <algorithm>
#include <cwctype>
#include <set>
#include <utility>
namespace dsl {
namespace {
bool latin(wchar_t c) { return (c >= L'a' && c <= L'z') || (c >= L'A' && c <= L'Z'); }
bool greek(wchar_t c) { return c >= L'α' && c <= L'ω'; }   // capitals stand upright, as in TeX
bool namedFunction(const std::wstring& name) {
    static const std::set<std::wstring> names{L"sin", L"cos", L"tan", L"sinh", L"cosh", L"tanh", L"sech", L"exp", L"log", L"ln",
        L"min", L"max", L"lim", L"arg", L"det", L"Re", L"Im", L"sgn"};
    return names.count(name) != 0;
}
constexpr float thin = 1.f / 6, medium = 2.f / 9, thick = 5.f / 18;

struct Parser {
    const std::wstring& input;
    bool script = false;   // inside a sub- or superscript: no operator space
    std::size_t at = 0;
    std::vector<MathTextSpan> out;
    bool operand = false;  // the last atom can be the left side of a binary operator

    std::wstring group() {
        while (at < input.size() && input[at] == L' ') ++at;
        if (at >= input.size()) return {};
        if (input[at] == L'\\') {   // a command as a bare argument: \frac\pi2
            const auto start = at++;
            if (at < input.size() && !latin(input[at])) ++at;
            else while (at < input.size() && latin(input[at])) ++at;
            return input.substr(start, at - start);
        }
        if (input[at] != L'{') return input.substr(at++, 1);
        const auto start = ++at;
        int depth = 1;
        while (at < input.size() && depth) {
            if (input[at] == L'{') ++depth;
            if (input[at] == L'}') --depth;
            if (depth) ++at;
        }
        auto result = input.substr(start, at - start);
        if (at < input.size()) ++at;
        return result;
    }
    static std::vector<MathTextSpan> list(const std::wstring& source, bool inScript) {
        Parser inner{source, inScript};
        inner.run();
        return std::move(inner.out);
    }
    std::vector<MathTextSpan> list(const std::wstring& source) const { return list(source, script); }
    void text(const std::wstring& value, MathTextRole role = MathTextRole::normal) {
        if (!out.empty() && out.back().role == role && out.back().numerator.empty()) out.back().text += value;
        else out.push_back({value, role});
    }
    void space(float em) {
        if (script) return;
        MathTextSpan gap;
        gap.role = MathTextRole::space;
        gap.space = em;
        out.push_back(std::move(gap));
    }
    void put(MathTextRole role, std::vector<MathTextSpan> first, std::vector<MathTextSpan> second = {}, std::wstring value = {}) {
        out.push_back({std::move(value), role, std::move(first), std::move(second)});
        operand = true;
    }
    void variable(const std::wstring& value) { text(value, MathTextRole::italic); operand = true; }
    void relation(const std::wstring& value) { space(thick); text(value); space(thick); operand = false; }
    void binary(const std::wstring& value) {
        if (!operand) { text(value); return; }   // a sign, not an operation
        space(medium); text(value); space(medium); operand = false;
    }
    void function(const std::wstring& name) {
        if (operand) space(thin);
        text(name);
        operand = false;
        auto next = at;
        while (next < input.size() && input[next] == L' ') ++next;
        if (next < input.size() && input[next] != L'(' && input[next] != L'^' && input[next] != L'_' && input[next] != L'[') space(thin);
    }
    void character(wchar_t c) {
        const std::wstring one(1, c);
        if (c == L'-' || c == L'−') binary(L"−");
        else if (c == L'+' || c == L'±' || c == L'∓' || c == L'×' || c == L'·') binary(one);
        else if (c == L'=' || c == L'<' || c == L'>' || c == L'≤' || c == L'≥' || c == L'∈' || c == L'→' || c == L'≈'
            || c == L'≠' || c == L'∝' || c == L'∼' || c == L'≡' || c == L'≪' || c == L'≫') relation(one);
        else if (c == L',' || c == L';') { text(one); space(thin); operand = false; }
        else if (c == L'(' || c == L'[') { text(one); operand = false; }
        else if (latin(c) || greek(c)) variable(one);
        else { text(one); operand = true; }
    }
    // \left( ... \right): the delimiters as tall as what they hold.
    void fence() {
        const auto delimiter = [&]() -> wchar_t {
            while (at < input.size() && input[at] == L' ') ++at;
            if (at < input.size() && input[at] == L'\\') ++at;   // \{
            return at < input.size() ? input[at++] : L'.';
        };
        const wchar_t open = delimiter();
        const auto start = at;
        int depth = 1;
        std::size_t end = input.size();
        for (; at < input.size(); ++at) {
            if (input.compare(at, 5, L"\\left") == 0 && (at + 5 >= input.size() || !latin(input[at + 5]))) ++depth;
            else if (input.compare(at, 6, L"\\right") == 0 && (at + 6 >= input.size() || !latin(input[at + 6])) && --depth == 0) {
                end = at;
                at += 6;
                break;
            }
        }
        const wchar_t close = delimiter();
        put(MathTextRole::fence, list(input.substr(start, end - start)), {}, {open, close});
    }
    void command() {
        const auto start = at;
        while (at < input.size() && latin(input[at])) ++at;
        const auto name = input.substr(start, at - start);
        if (name.empty()) {
            if (at >= input.size()) return;
            const auto c = input[at++];
            if (c == L',') space(thin);
            else if (c == L';' || c == L':') space(thick);
            else if (c == L' ') space(.25f);
            else if (c != L'!') { text(std::wstring(1, c)); operand = c == L'}'; }
        }
        else if (name == L"quad") space(1);
        else if (name == L"qquad") space(2);
        else if (name == L"frac" || name == L"tfrac") {
            auto top = list(group());
            auto bottom = list(group());
            put(MathTextRole::fraction, std::move(top), std::move(bottom));
        }
        else if (name == L"sqrt") put(MathTextRole::radical, list(group()));
        else if (name == L"overline" || name == L"bar") put(MathTextRole::overline, list(group()));
        else if (name == L"dot") put(MathTextRole::accent, list(group()), {}, L".");
        else if (name == L"ddot") put(MathTextRole::accent, list(group()), {}, L"..");
        else if (name == L"left") fence();
        else if (name == L"sum") { if (operand) space(thin); put(MathTextRole::largeOperator, {}, {}, L"∑"); operand = false; }
        else if (name == L"mathrm" || name == L"text" || name == L"operatorname" || name == L"mathbf") {
            std::wstring upright;
            for (const auto& part : parseMathText(group())) upright += part.text;
            if (name == L"operatorname") function(upright);
            else { text(upright); operand = true; }
        }
        else if (name == L"mathit") {
            std::wstring slanted;
            for (const auto& part : parseMathText(group())) slanted += part.text;
            variable(slanted);
        }
        else if (name == L"mathbb") {   // the number sets
            const auto set = group();
            text(set == L"R" ? L"ℝ" : set == L"C" ? L"ℂ" : set == L"N" ? L"ℕ" : set == L"Z" ? L"ℤ" : set);
            operand = true;
        }
        else if (namedFunction(name)) function(name);
        else if (name == L"prime") text(L"′");
        else if (name == L"mid") relation(L"|");
        else {
            const auto parts = parseMathText(L"\\" + name);
            for (const wchar_t c : parts.empty() ? std::wstring() : parts.front().text) character(c);
        }
    }
    void run() {
        while (at < input.size()) {
            const auto c = input[at];
            if (c == L'$' || c == L' ' || c == L'}') { ++at; continue; }
            if (c == L'{') { put(MathTextRole::row, list(group())); continue; }
            ++at;
            if (c == L'_' || c == L'^') {
                auto children = list(group(), true);
                std::wstring plain;
                for (const auto& child : children) plain += child.text;
                out.push_back({plain, c == L'_' ? MathTextRole::subscript : MathTextRole::superscript, std::move(children)});
            }
            else if (c == L'\'') text(L"′");
            else if (c == L'\\') command();
            else if (latin(c)) {   // Re, Im, sin, ... written without a backslash
                auto end = at;
                while (end < input.size() && latin(input[end])) ++end;
                const auto word = input.substr(at - 1, end - at + 1);
                if (word.size() > 1 && namedFunction(word)) { at = end; function(word); }
                else character(c);
            }
            else character(c);
        }
    }
};
}  // namespace

std::vector<MathTextSpan> parseTexMath(const std::wstring& source) { return Parser::list(source, false); }

bool isFormula(const std::wstring& source) {
    if (source.empty()) return false;
    bool marked = false;
    for (std::size_t i = 0; i < source.size();) {
        const auto c = source[i];
        if (c == L'\\') {
            auto end = ++i;
            while (end < source.size() && latin(source[end])) ++end;
            const auto name = source.substr(i, end - i);
            marked = true;
            i = std::max(end, i + 1);
            if ((name == L"mathrm" || name == L"text" || name == L"operatorname") && i < source.size() && source[i] == L'{') {
                const auto close = source.find(L'}', i);
                i = close == std::wstring::npos ? source.size() : close + 1;
            }
            continue;
        }
        if (c == L'_' || c == L'^' || c == L'$' || c == L'=') marked = true;
        if (!latin(c)) {
            if (c == L':' || c == L';') return false;   // "name: value" and lists are prose
            ++i;
            continue;
        }
        auto end = i;
        while (end < source.size() && latin(source[end])) ++end;
        if (end - i > 2 && !namedFunction(source.substr(i, end - i))) return false;   // a word
        i = end;
    }
    return marked || source.size() == 1;
}
}  // namespace dsl
