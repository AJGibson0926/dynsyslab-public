#pragma once
// One child process for a remote job: BelowNormal (never higher), no window, its whole tree killed on timeout
// or cancellation, CPU of the tree accounted (Windows job object; POSIX process group).
// Mirrors what tools/streams/jobs-run.ps1 does for local jobs.

#include <filesystem>
#include <functional>
#include <string>
#include <vector>

namespace dynsyslab::workflow::remote {

struct ProcessRun {
    std::vector<std::string> argv;            // argv[0]: a program path or a bare name found on PATH
    std::filesystem::path cwd, stdoutFile, stderrFile;
    double timeoutSeconds{0};                 // 0: none
    std::function<bool()> cancelled;          // polled about once a second
    std::function<void(double)> tick;         // called about once a second with the tree's CPU seconds
};

struct ProcessOutcome {
    bool started{};
    int exitCode{-1};
    bool timedOut{}, wasCancelled{};
    double cpuSeconds{};
};

[[nodiscard]] ProcessOutcome runBelowNormal(const ProcessRun& run);

}  // namespace dynsyslab::workflow::remote
