#pragma once
// The workbench's Assistant: a chat window over the DynSysLab Agent (AssistantAgent), which runs the pipeline's jobs, renders
// figures (shown inline), opens archives in the Viewer and asks before shell commands. The header shows what the session has
// cost so far, the last request's cost and the live token counts of the request in progress.
#include <windows.h>

namespace dsl::compute {

bool registerAssistantClasses(HINSTANCE instance);
// Open the Assistant, or bring it to the front when it is already open.
void showAssistant(HINSTANCE instance);

}  // namespace dsl::compute
