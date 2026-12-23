#pragma once

#include <string>

namespace dynsyslab::core {

[[nodiscard]] std::wstring wide(const std::string& value);
[[nodiscard]] std::string narrow(const std::wstring& value);
// Text that reads back as the same number, without the digits only rounding puts there: 0.3, 500, 1e-10 (std::to_string: 0.000000).
[[nodiscard]] std::string shortestNumber(double value);

}  // namespace dynsyslab::core
