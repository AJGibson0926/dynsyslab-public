#pragma once

#include <string>

namespace dsl::compute {

// The symbol of a parameter or dimensionless group, as TeX.
std::wstring scientificParameterLatex(const std::string& key);
// The number as edited (Unicode) and as drawn (TeX).
std::wstring scientificParameterNumber(double value, bool longPrecision);
std::wstring scientificParameterTex(double value, bool longPrecision);
// TeX: kg/m^3 is \mathrm{kg}/\mathrm{m}^{3}; 1/s is \mathrm{s}^{-1}; empty when dimensionless.
std::wstring scientificParameterUnit(const std::string& unit);
bool parseScientificParameterInput(const std::wstring& input, double& value);

}  // namespace dsl::compute
