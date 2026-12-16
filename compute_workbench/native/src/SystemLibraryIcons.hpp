#pragma once

#include "dynsyslab_compute/Registry.hpp"

#include <windows.h>
#include <commctrl.h>

namespace dsl::compute {

bool drawSystemLibraryArt(HDC target, RECT bounds, const std::string& identifier);
HIMAGELIST createSystemLibraryIcons(HWND window, int width, int height,
    const std::vector<SystemDefinition>& systems);

}  // namespace dsl::compute
