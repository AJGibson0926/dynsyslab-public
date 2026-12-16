#pragma once
// Every setting of a Koopman controller (KLQR, KPID, KMPC) beyond Q, R, the input map, the horizon and the input limit, which
// stand above it: gains, loop rate, feedforward, integral action, PID correction and what of the K-ROM is used. One child
// window that reads and writes the job's controller settings (workflow/native/src/KlqrAugmentation.hpp describes them).
#include "dynsyslab_viewer/Theme.hpp"

#include <windows.h>

#include <string>

namespace dsl::compute {

// The parent gets WM_COMMAND with this id when a box is ticked or cleared.
HWND createKoopmanSettings(HWND parent, const dsl::theme::Fonts& fonts, int id);
// Shows the settings of this law ("klqr", "kpid" or "kmpc").
void setKoopmanLaw(HWND pane, const std::string& kind);
// Integral action or a PID correction is on: the law has a state of its own and needs a sampled evaluation.
bool koopmanLawHasMemory(HWND pane);
int koopmanSettingsHeight(HWND pane, int width);   // what its settings take at this width
void loadKoopmanSettings(HWND pane, const std::string& settings);
// `settings` with every value shown here; the others stay. A value that does not read as a number throws, naming its field.
std::string mergedKoopmanSettings(HWND pane, const std::string& settings);

}  // namespace dsl::compute
