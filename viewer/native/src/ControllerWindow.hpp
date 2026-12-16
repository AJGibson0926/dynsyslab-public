#pragma once
// The two pop-up windows of "Build controller": the choice of law, then its configuration with the loop's analysis beside it
// (margins, poles, Nyquist and Bode plots along the target, LoopAlongTargetPayload.hpp).
#include "dynsyslab_viewer/Theme.hpp"

#include <windows.h>

#include <filesystem>
#include <functional>
#include <optional>
#include <string>

namespace dsl {

// The law chosen (ControllerKind::id), or nothing when the window is closed.
std::optional<std::string> chooseController(HWND owner, const theme::Fonts& fonts, const std::wstring& krom);

// Opens the configuration window of a law on a K-ROM; it frees itself when closed. Saved analyses and runs go to
// `archives`, and `saved` is called with each one.
void openControllerWindow(HWND owner, const theme::Fonts& fonts, const std::string& kind, const std::filesystem::path& krom,
                          const std::filesystem::path& archives, std::function<void(const std::filesystem::path&)> saved);

}  // namespace dsl
