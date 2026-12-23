#pragma once
// The system headers of the interface, precompiled when DYNSYSLAB_DEV_UI is on (cmake/DevUi.cmake). Only headers from outside
// the repository belong here: a project header would rebuild everything when it changes. A source file still includes what it
// uses, since the ordinary build has no such header.
#include <windows.h>
#include <windowsx.h>
#include <commctrl.h>
#include <objidl.h>
#include <gdiplus.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <optional>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>
#undef small                 // rpcndr.h, from objidl.h: the ordinary build never defines it
