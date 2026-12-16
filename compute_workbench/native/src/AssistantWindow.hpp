#pragma once
// The workbench's Assistant: a chat over the DynSysLab Agent (AssistantAgent), which runs the pipeline's jobs, renders
// figures (shown inline), opens archives in the Viewer and asks before shell commands. The header shows what the session has
// cost so far, the last request's cost and the live token counts of the request in progress.
#include <windows.h>

#include <filesystem>
#include <functional>

namespace dsl::compute {

bool registerAssistantClasses(HINSTANCE instance);
// The Assistant as a pane of `parent`. `openArchive` receives the archives the agent wants to show in the Viewer.
HWND createAssistantPane(HWND parent, int controlId, bool startAgent,
    std::function<void(const std::filesystem::path&)> openArchive);
// False, after telling the user, while the Assistant is installing a pipeline release.
bool assistantMayClose(HWND pane);

}  // namespace dsl::compute
