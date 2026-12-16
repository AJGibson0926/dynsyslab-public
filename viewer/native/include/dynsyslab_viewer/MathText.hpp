#pragma once

#include <string>
#include <vector>

namespace dsl {

// italic: a variable, drawn slanted (\mathit{...}, and every letter in TeX mode). parseMathText also writes radical (\sqrt);
// the other roles after overline come from parseTexMath only: space (an empty stretch of `space` em), radical (over `numerator`), fence (`text` holds the opening and
// closing delimiter, '.' for none, around `numerator`), largeOperator (a sum, its limits above and below), accent (`text` is
// "." or ".." over `numerator`), row (`numerator` as it stands).
enum class MathTextRole { normal, subscript, superscript, fraction, italic, overline,
                          space, radical, fence, largeOperator, accent, row };

struct MathTextSpan {
    std::wstring text;
    MathTextRole role{MathTextRole::normal};
    std::vector<MathTextSpan> numerator;
    std::vector<MathTextSpan> denominator;
    float space{};
};

[[nodiscard]] std::vector<MathTextSpan> parseMathText(
    const std::wstring& source);
// The same source read as TeX reads math: letters are italic variables unless in \mathrm or \text or a named function, source
// spaces do not count, and operators and relations bring their own space (Knuth, The TeXbook, chapters 16 to 18).
[[nodiscard]] std::vector<MathTextSpan> parseTexMath(const std::wstring& source);
// Whether a label is a formula (read as TeX) rather than prose with symbols in it.
[[nodiscard]] bool isFormula(const std::wstring& source);
[[nodiscard]] std::string scientificMathLabel(std::string source);
// The symbol of a state label as TeX, for an axis: "r = R/R0" is r, "dx_1/dt" is \dot{x}_{1}, "a2/R0" is a_{2}/R_{0},
// "x [m]" is x\;(\mathrm{m}). Prose is returned unchanged.
[[nodiscard]] std::string axisSymbol(std::string label);

}  // namespace dsl
