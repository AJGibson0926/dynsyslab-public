#pragma once
// dynsyslab-cli usage text.
#include <string>
namespace dynsyslab::cli {
// The whole manual, or what it says of one command (and one operation of it); false when it does not know the command.
bool usage(const std::string& command = {}, const std::string& operation = {});
}  // namespace dynsyslab::cli
