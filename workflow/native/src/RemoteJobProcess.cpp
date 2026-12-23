// Child process of a remote job (RemoteJobProcess.hpp).
#include "RemoteJobProcess.hpp"

#include <dynsyslab/core/Text.hpp>

#include <chrono>
#include <thread>

#ifdef _WIN32
#include <windows.h>
#else
#include <csignal>
#include <fcntl.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace dynsyslab::workflow::remote {

namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;

#ifdef _WIN32
namespace {

// The argument quoting CommandLineToArgvW undoes.
std::wstring quote(const std::wstring& value) {
    if (!value.empty() && value.find_first_of(L" \t\n\v\"") == std::wstring::npos) return value;
    std::wstring result = L"\"";
    for (std::size_t index = 0;; ++index) {
        std::size_t slashes = 0;
        while (index < value.size() && value[index] == L'\\') { ++slashes; ++index; }
        if (index == value.size()) { result.append(slashes * 2, L'\\'); break; }
        if (value[index] == L'"') { result.append(slashes * 2 + 1, L'\\'); result += L'"'; }
        else { result.append(slashes, L'\\'); result += value[index]; }
    }
    return result + L"\"";
}

HANDLE openInheritable(const fs::path& file, bool write) {
    SECURITY_ATTRIBUTES attributes{sizeof(attributes), nullptr, TRUE};
    return CreateFileW(file.c_str(), write ? GENERIC_WRITE : GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE, &attributes,
                       write ? CREATE_ALWAYS : OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
}

double treeCpu(HANDLE job) {
    JOBOBJECT_BASIC_ACCOUNTING_INFORMATION info{};
    if (!QueryInformationJobObject(job, JobObjectBasicAccountingInformation, &info, sizeof(info), nullptr)) return 0.0;
    return static_cast<double>(info.TotalUserTime.QuadPart + info.TotalKernelTime.QuadPart) * 1e-7;
}

}  // namespace

ProcessOutcome runBelowNormal(const ProcessRun& run) {
    ProcessOutcome outcome;
    if (run.argv.empty()) return outcome;
    std::wstring command;
    for (std::size_t index = 0; index < run.argv.size(); ++index) command += (index ? L" " : L"") + quote(core::wide(run.argv[index]));
    const HANDLE out = openInheritable(run.stdoutFile, true), err = openInheritable(run.stderrFile, true);
    const HANDLE nul = openInheritable(L"NUL", false);
    const HANDLE job = CreateJobObjectW(nullptr, nullptr);
    if (job) {   // the tree dies with this handle, even if the worker is killed
        JOBOBJECT_EXTENDED_LIMIT_INFORMATION limits{};
        limits.BasicLimitInformation.LimitFlags = JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE;
        SetInformationJobObject(job, JobObjectExtendedLimitInformation, &limits, sizeof(limits));
    }
    STARTUPINFOW startup{};
    startup.cb = sizeof(startup);
    startup.dwFlags = STARTF_USESTDHANDLES;
    startup.hStdInput = nul; startup.hStdOutput = out; startup.hStdError = err;
    PROCESS_INFORMATION process{};
    const bool bare = run.argv[0].find_first_of("/\\") == std::string::npos;
    const std::wstring program = core::wide(run.argv[0]);
    outcome.started = CreateProcessW(bare ? nullptr : program.c_str(), command.data(), nullptr, nullptr, TRUE,
                                     CREATE_NO_WINDOW | CREATE_SUSPENDED | BELOW_NORMAL_PRIORITY_CLASS, nullptr,
                                     run.cwd.empty() ? nullptr : run.cwd.c_str(), &startup, &process) != 0;
    for (const HANDLE handle : {out, err, nul}) if (handle != INVALID_HANDLE_VALUE) CloseHandle(handle);
    if (!outcome.started) { if (job) CloseHandle(job); return outcome; }
    if (job) AssignProcessToJobObject(job, process.hProcess);
    ResumeThread(process.hThread);
    const auto begun = Clock::now();
    while (WaitForSingleObject(process.hProcess, 1000) == WAIT_TIMEOUT) {
        if (run.tick) run.tick(job ? treeCpu(job) : 0.0);
        const double elapsed = std::chrono::duration<double>(Clock::now() - begun).count();
        outcome.timedOut = run.timeoutSeconds > 0 && elapsed >= run.timeoutSeconds;
        outcome.wasCancelled = !outcome.timedOut && run.cancelled && run.cancelled();
        if (outcome.timedOut || outcome.wasCancelled) {
            if (job) TerminateJobObject(job, 1); else TerminateProcess(process.hProcess, 1);
            WaitForSingleObject(process.hProcess, 15000);
            break;
        }
    }
    DWORD code = 1;
    GetExitCodeProcess(process.hProcess, &code);
    outcome.exitCode = outcome.timedOut ? 124 : static_cast<int>(code);
    if (job) { outcome.cpuSeconds = treeCpu(job); CloseHandle(job); }
    CloseHandle(process.hThread); CloseHandle(process.hProcess);
    return outcome;
}
#else
ProcessOutcome runBelowNormal(const ProcessRun& run) {
    ProcessOutcome outcome;
    if (run.argv.empty()) return outcome;
    const pid_t child = fork();
    if (child < 0) return outcome;
    if (child == 0) {
        setpgid(0, 0);
        setpriority(PRIO_PROCESS, 0, 10);
        if (!run.cwd.empty() && chdir(run.cwd.c_str()) != 0) _exit(126);
        const int out = open(run.stdoutFile.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
        const int err = open(run.stderrFile.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
        const int nul = open("/dev/null", O_RDONLY);
        dup2(nul, 0); dup2(out, 1); dup2(err, 2);
        std::vector<char*> argv;
        for (const auto& item : run.argv) argv.push_back(const_cast<char*>(item.c_str()));
        argv.push_back(nullptr);
        execvp(argv[0], argv.data());
        _exit(127);
    }
    outcome.started = true;
    const auto begun = Clock::now();
    int status = 0;
    struct rusage usage{};
    for (;;) {
        const pid_t finished = wait4(child, &status, WNOHANG, &usage);
        if (finished == child) break;
        std::this_thread::sleep_for(std::chrono::seconds(1));
        if (run.tick) run.tick(0.0);
        const double elapsed = std::chrono::duration<double>(Clock::now() - begun).count();
        outcome.timedOut = run.timeoutSeconds > 0 && elapsed >= run.timeoutSeconds;
        outcome.wasCancelled = !outcome.timedOut && run.cancelled && run.cancelled();
        if (outcome.timedOut || outcome.wasCancelled) {
            kill(-child, SIGKILL);
            wait4(child, &status, 0, &usage);
            break;
        }
    }
    outcome.exitCode = outcome.timedOut ? 124 : WIFEXITED(status) ? WEXITSTATUS(status) : 128 + (WIFSIGNALED(status) ? WTERMSIG(status) : 0);
    outcome.cpuSeconds = static_cast<double>(usage.ru_utime.tv_sec + usage.ru_stime.tv_sec)
        + 1e-6 * static_cast<double>(usage.ru_utime.tv_usec + usage.ru_stime.tv_usec);
    return outcome;
}
#endif

}  // namespace dynsyslab::workflow::remote
