#include "CliScheduler.hpp"

#include "CliProcess.hpp"

#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/workflow/QueueControl.hpp>
#include <dynsyslab/workflow/Sweep.hpp>

#include <iostream>
#include <stdexcept>
#include <vector>

#ifdef _WIN32
#include <windows.h>
#else
#include <fcntl.h>
#include <unistd.h>
#ifdef __linux__
#include <sys/syscall.h>
#endif
#endif

namespace dynsyslab::cli {
namespace {

namespace json = dynsyslab::core::json;
namespace fs = std::filesystem;
using dynsyslab::core::narrow;

void print(const std::string& operation, json::Value payload) {
    std::cout << json::dump(json::Value(json::Value::Object{{"schema", "dynsyslab.sweep-cli/v1"},
        {"operation", operation}, {"payload", std::move(payload)}})) << std::endl;
}

fs::path executable() {
#ifdef _WIN32
    std::wstring buffer(32768, L'\0');
    buffer.resize(GetModuleFileNameW(nullptr, buffer.data(), static_cast<DWORD>(buffer.size())));
    return buffer;
#else
    return fs::read_symlink("/proc/self/exe");
#endif
}

// Starts the program with these arguments detached from this console: stdout and stderr go to `log`,
// stdin is NUL, and no other handle is inherited (a caller reading our stdout through a pipe must not
// wait for the server). Returns the process id.
double spawnDetached(const std::vector<std::wstring>& arguments, const fs::path& log) {
#ifdef _WIN32
    std::wstring command = quoteArgument(executable().wstring());
    for (const auto& argument : arguments) command += L" " + quoteArgument(argument);
    SECURITY_ATTRIBUTES inherit{sizeof(inherit), nullptr, TRUE};
    HANDLE output = CreateFileW(log.c_str(), FILE_APPEND_DATA, FILE_SHARE_READ | FILE_SHARE_WRITE, &inherit,
                                OPEN_ALWAYS, FILE_ATTRIBUTE_NORMAL, nullptr);
    if (output == INVALID_HANDLE_VALUE) throw std::runtime_error("unable to open " + log.u8string());
    HANDLE input = CreateFileW(L"NUL", GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE, &inherit, OPEN_EXISTING,
                               FILE_ATTRIBUTE_NORMAL, nullptr);
    HANDLE handles[2] = {output, input};
    const DWORD handleCount = input == INVALID_HANDLE_VALUE ? 1 : 2;
    SIZE_T size = 0;
    InitializeProcThreadAttributeList(nullptr, 1, 0, &size);
    std::vector<unsigned char> storage(size);
    auto* attributes = reinterpret_cast<LPPROC_THREAD_ATTRIBUTE_LIST>(storage.data());
    if (!InitializeProcThreadAttributeList(attributes, 1, 0, &size)
        || !UpdateProcThreadAttribute(attributes, 0, PROC_THREAD_ATTRIBUTE_HANDLE_LIST, handles,
                                      handleCount * sizeof(HANDLE), nullptr, nullptr)) {
        CloseHandle(output); if (input != INVALID_HANDLE_VALUE) CloseHandle(input);
        throw std::runtime_error("unable to prepare the detached scheduler");
    }
    STARTUPINFOEXW startup{}; startup.StartupInfo.cb = sizeof(startup);
    startup.StartupInfo.dwFlags = STARTF_USESTDHANDLES;
    startup.StartupInfo.hStdInput = input == INVALID_HANDLE_VALUE ? nullptr : input;
    startup.StartupInfo.hStdOutput = output; startup.StartupInfo.hStdError = output;
    startup.lpAttributeList = attributes;
    PROCESS_INFORMATION process{};
    const DWORD flags = DETACHED_PROCESS | CREATE_NEW_PROCESS_GROUP | CREATE_NO_WINDOW | EXTENDED_STARTUPINFO_PRESENT;
    // Break away from a job object (a terminal that kills its children on close) when allowed.
    BOOL started = CreateProcessW(nullptr, command.data(), nullptr, nullptr, TRUE, flags | CREATE_BREAKAWAY_FROM_JOB,
                                  nullptr, nullptr, &startup.StartupInfo, &process);
    if (!started) started = CreateProcessW(nullptr, command.data(), nullptr, nullptr, TRUE, flags, nullptr, nullptr,
                                           &startup.StartupInfo, &process);
    DeleteProcThreadAttributeList(attributes);
    CloseHandle(output);
    if (input != INVALID_HANDLE_VALUE) CloseHandle(input);
    if (!started) throw std::runtime_error("unable to start the detached scheduler");
    const auto pid = static_cast<double>(process.dwProcessId);
    CloseHandle(process.hThread); CloseHandle(process.hProcess);
    return pid;
#else
    const auto program = executable();
    std::vector<std::string> narrowed{program.string()};
    for (const auto& argument : arguments) narrowed.push_back(narrow(argument));
    std::vector<char*> argv;
    for (auto& item : narrowed) argv.push_back(item.data());
    argv.push_back(nullptr);
    const long descriptorLimit = sysconf(_SC_OPEN_MAX);
    const pid_t child = fork();
    if (child < 0) throw std::runtime_error("unable to start the detached scheduler");
    if (child == 0) {
        if (setsid() < 0) _exit(127);
        const int input = ::open("/dev/null", O_RDONLY);
        const int output = ::open(log.c_str(), O_WRONLY | O_CREAT | O_APPEND, 0644);
        if (input < 0 || output < 0 || dup2(input, 0) < 0 || dup2(output, 1) < 0 || dup2(output, 2) < 0)
            _exit(127);
        // A high-numbered descriptor can keep the caller's output pipe open.
        bool closedRange = false;
#ifdef SYS_close_range
        closedRange = syscall(SYS_close_range, 3u, ~0u, 0u) == 0;
#endif
        if (!closedRange) {
            const long limit = descriptorLimit > 0 ? descriptorLimit : 1024;
            for (long descriptor = 3; descriptor < limit; ++descriptor)
                ::close(static_cast<int>(descriptor));
        }
        execv(program.c_str(), argv.data());
        _exit(127);
    }
    return static_cast<double>(child);
#endif
}

}  // namespace

json::Value detachScheduler(const fs::path& root, const std::map<std::string, std::string>& options) {
    auto info = dynsyslab::workflow::schedulerInfo(root);
    if (info.at("alive").boolean())
        return json::Value::Object{{"started", false}, {"process_id", info.at("process_id")},
                                   {"log", (root / L"job_manager" / L"scheduler.log").generic_u8string()},
                                   {"scheduler", info}};
    fs::create_directories(root / L"job_manager");
    const auto log = root / L"job_manager" / L"scheduler.log";
    std::vector<std::wstring> arguments{L"queue", L"serve", L"--archive-root", fs::absolute(root).wstring()};
    bool idleExit = false;
    for (const auto& [name, value] : options)
        if (name == "--workers" || name == "--max-threads" || name == "--max-memory-mib" || name == "--poll-seconds"
            || name == "--pool-threads" || name == "--max-running" || name == "--idle-exit"
            || name == "--coordinator-listen" || name == "--token-file") {
            arguments.push_back(dynsyslab::core::wide(name));
            arguments.push_back(dynsyslab::core::wide(value));
            idleExit = idleExit || name == "--idle-exit";
        }
    // Long-lived, but not forever: it leaves after 15 idle minutes; the next submit starts it again.
    if (!idleExit) { arguments.push_back(L"--idle-exit"); arguments.push_back(L"900"); }
    const double pid = spawnDetached(arguments, log);
    return json::Value::Object{{"started", true}, {"process_id", pid}, {"log", log.generic_u8string()}};
}

bool isSweepSchedulingOperation(const Arguments& args) {
    if (args.positional.size() < 2) return false;
    const auto operation = narrow(args.positional[1]);
    return operation == "cancel" || operation == "pause" || operation == "resume" || operation == "priority"
        || operation == "workers" || operation == "queue";
}

int sweepSchedulingCommand(const Arguments& args) {
    const auto operation = narrow(args.positional[1]);
    std::vector<std::string> operands;
    std::string format;
    for (std::size_t index = 2; index < args.positional.size(); ++index) {
        const auto token = narrow(args.positional[index]);
        if (token == "--format" && index + 1 < args.positional.size()) { format = narrow(args.positional[++index]); continue; }
        operands.push_back(token);
    }
    const auto& root = args.archiveRoot;
    if (operation == "queue") {
        const auto top = dynsyslab::workflow::queueTop(root);
        if (format == "text") std::cout << dynsyslab::workflow::queueTopText(top);
        else print("queue", top);
        return 0;
    }
    if (operands.empty()) throw std::invalid_argument("sweep " + operation + " needs a sweep id or status file");
    const auto id = dynsyslab::workflow::resolveSweepId(root, operands.front());
    if (operation == "priority") {
        if (operands.size() < 2) throw std::invalid_argument("sweep priority needs an id and a priority");
        print("priority", dynsyslab::workflow::campaignPriority(root, id, std::stoi(operands[1])));
        return 0;
    }
    if (operation == "workers") {
        print("workers", dynsyslab::workflow::campaignWorkers(root, id, json::Value::Array(operands.begin() + 1, operands.end())));
        return 0;
    }
    auto result = dynsyslab::workflow::campaignControl(root, id, operation);
    try { result.at("sweep_state") = dynsyslab::workflow::refreshSweepStatus(root, id, true).at("state"); }
    catch (const std::exception&) { /* a campaign without a status file */ }
    print(operation, std::move(result));
    return 0;
}

}  // namespace dynsyslab::cli
