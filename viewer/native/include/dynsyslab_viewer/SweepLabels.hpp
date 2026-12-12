#pragma once
// Axis and value labels of parameter sweeps as MathText (MathText.hpp). A label written in TeX
// ("$\gamma$", "\theta (wrapped)") is kept as written. Otherwise, before the first parenthesis or
// bracket, a spelled-out Greek name becomes its letter and a one-letter word a variable, both
// italic ("gamma" -> \mathit{\gamma}); other words, units and the parenthetical stay upright.
#include <string>

namespace dsl {

[[nodiscard]] std::string sweepMathLabel(const std::string& label);
// The label's symbol alone, without its parenthetical ("theta (wrapped)" -> \mathit{\theta}).
[[nodiscard]] std::string sweepMathSymbol(const std::string& label);
// A tick or readout number with `decimals` places and a true minus sign (U+2212).
[[nodiscard]] std::wstring sweepNumberText(double value, int decimals);
// A count with thousands separators: 364464 -> "364,464".
[[nodiscard]] std::wstring sweepCountText(std::size_t count);

}  // namespace dsl
