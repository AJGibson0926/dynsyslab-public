#include "PhaseContext.hpp"
#include <stdexcept>
#include <vector>
#include <windows.h>
namespace dsl {
namespace {
// The independently packaged workflow module is optional in a standalone Viewer.
// Resolve its C ABI from the executable directory, never a working-directory DLL.
struct Callbacks {
    int (*cancellation)(void *);
    void (*progress)(const char *, const char *, double, size_t, size_t, void *);
    void *userData;
    size_t maximumThreads;
    size_t maximumMemoryBytes;
};
struct Bridge {
    HMODULE module{};
    using Query = int (*)(const char *, const char *, const Callbacks *, void **);
    using Submit = int (*)(const char *, const char *, void **);
    using Read = int (*)(const void *, char *, size_t, size_t *);
    using Error = int (*)(char *, size_t, size_t *);
    using Destroy = void (*)(void *);
    using Run = int (*)(const char *, const char *, const char *, const Callbacks *, void **);
    Query query{}, curvesWithProgress{}, consolidate{};
    Run run{};
    Submit submit{};
    Submit trajectory{}, curves{}, campaign{}, labels{};
    Read read{};
    Error error{};
    Destroy destroy{};
    Bridge() {
        std::vector<wchar_t> filename(32768);
        const auto length = GetModuleFileNameW(nullptr, filename.data(), DWORD(filename.size()));
        if (!length || length >= filename.size())
            throw std::runtime_error("Cannot resolve Viewer installation");
        const auto dll =
            std::filesystem::path(std::wstring(filename.data(), length)).parent_path() /
            L"dynsyslab_workflow_c_api.dll";
        module =
            LoadLibraryExW(dll.c_str(), nullptr,
                           LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR | LOAD_LIBRARY_SEARCH_DEFAULT_DIRS);
        if (!module)
            throw std::runtime_error(
                "This action requires the installed DynSysLab solver module");
        query = reinterpret_cast<Query>(GetProcAddress(module, "dsl_workflow_phase_space_json"));
        run = reinterpret_cast<Run>(GetProcAddress(module, "dsl_workflow_run_json"));
        submit = reinterpret_cast<Submit>(GetProcAddress(module, "dsl_workflow_submit_sweep_refinement_json"));
        trajectory = reinterpret_cast<Submit>(GetProcAddress(module, "dsl_workflow_sweep_trajectory_json"));
        curves = reinterpret_cast<Submit>(GetProcAddress(module, "dsl_workflow_sweep_find_curves_json"));
        curvesWithProgress = reinterpret_cast<Query>(GetProcAddress(module, "dsl_workflow_sweep_find_curves_ex_json"));
        consolidate = reinterpret_cast<Query>(GetProcAddress(module, "dsl_workflow_sweep_consolidate_json"));
        campaign = reinterpret_cast<Submit>(GetProcAddress(module, "dsl_workflow_campaign_control_json"));
        labels = reinterpret_cast<Submit>(GetProcAddress(module, "dsl_workflow_submit_sweep_labels_json"));
        read = reinterpret_cast<Read>(GetProcAddress(module, "dsl_workflow_result_json"));
        error = reinterpret_cast<Error>(GetProcAddress(module, "dsl_workflow_last_error"));
        destroy = reinterpret_cast<Destroy>(GetProcAddress(module, "dsl_workflow_result_destroy"));
        if (!read || !error || !destroy) {
            FreeLibrary(module);
            module = nullptr;
            throw std::runtime_error("Installed solver does not support the Viewer workflow API");
        }
    }
    ~Bridge() {
        if (module)
            FreeLibrary(module);
    }
};
Bridge& workflowBridge() {
    static Bridge bridge;
    return bridge;
}

json::Value readReply(const Bridge& bridge, int status, void* raw) {
    struct Result {
        void *handle;
        Bridge::Destroy destroy;
        ~Result() {
            if (handle)
                destroy(handle);
        }
    } result{raw, bridge.destroy};
    size_t size = 0;
    if (status != 0) {
        bridge.error(nullptr, 0, &size);
        std::vector<char> buffer(size ? size : 1);
        bridge.error(buffer.data(), buffer.size(), &size);
        throw std::runtime_error(buffer.data());
    }
    bridge.read(raw, nullptr, 0, &size);
    if (!size || size > 256 * 1024 * 1024)
        throw std::runtime_error("Invalid workflow response size");
    std::vector<char> buffer(size);
    if (bridge.read(raw, buffer.data(), buffer.size(), &size) != 0)
        throw std::runtime_error("Cannot read workflow response");
    return json::parse(buffer.data());
}
} // namespace

json::Value callPhaseSidecar(const json::Value &request, const std::filesystem::path &archives,
                            const std::atomic_bool *cancelled) {
    const auto& bridge = workflowBridge();
    if (!bridge.query) throw std::runtime_error("Installed solver does not support the phase-space API");
    Callbacks callbacks{};
    callbacks.userData = const_cast<std::atomic_bool *>(cancelled);
    callbacks.cancellation = [](void *state) {
        return state && static_cast<std::atomic_bool *>(state)->load() ? 1 : 0;
    };
    void* raw = nullptr;
    const auto status = bridge.query(json::dump(request).c_str(), archives.u8string().c_str(), &callbacks, &raw);
    return readReply(bridge, status, raw);
}

json::Value callWorkflowJob(const json::Value& job, const std::filesystem::path& archives, const std::atomic_bool* cancelled) {
    const auto& bridge = workflowBridge();
    if (!bridge.run) throw std::runtime_error("Installed solver does not support compute jobs");
    Callbacks callbacks{};
    callbacks.userData = const_cast<std::atomic_bool*>(cancelled);
    callbacks.cancellation = [](void* state) {
        return state && static_cast<std::atomic_bool*>(state)->load() ? 1 : 0;
    };
    callbacks.maximumThreads = 2;
    void* raw = nullptr;
    const auto status = bridge.run(json::dump(job).c_str(), archives.u8string().c_str(), nullptr, &callbacks, &raw);
    return readReply(bridge, status, raw);
}

json::Value callSweepSidecar(const json::Value& request, const std::filesystem::path& archives) {
    const auto& bridge = workflowBridge();
    if (!bridge.submit) throw std::runtime_error("Installed solver does not support sweep refinement");
    void* raw = nullptr;
    const auto status = bridge.submit(json::dump(request).c_str(), archives.u8string().c_str(), &raw);
    return readReply(bridge, status, raw);
}

json::Value callSweepConsolidateSidecar(const json::Value& request, const std::filesystem::path& archives,
                                        const SweepCurveProgressSink& progress, const std::atomic_bool& cancelled) {
    const auto& bridge = workflowBridge();
    if (!bridge.consolidate) throw std::runtime_error("Installed solver does not support sweep consolidation");
    struct State { const SweepCurveProgressSink& progress; const std::atomic_bool& cancelled; } state{progress, cancelled};
    Callbacks callbacks{};
    callbacks.userData = &state;
    callbacks.cancellation = [](void* data) { return static_cast<State*>(data)->cancelled.load() ? 1 : 0; };
    callbacks.progress = [](const char*, const char* message, double, std::size_t done, std::size_t total, void* data) {
        try { static_cast<State*>(data)->progress(message ? message : "", done, total); }
        catch (...) { /* progress is best effort and cannot cross the C ABI */ }
    };
    void* raw = nullptr;
    const auto status = bridge.consolidate(json::dump(request).c_str(), archives.u8string().c_str(), &callbacks, &raw);
    return readReply(bridge, status, raw);
}

json::Value callSweepLabelsSidecar(const json::Value& request, const std::filesystem::path& archives) {
    const auto& bridge = workflowBridge();
    if (!bridge.labels) throw std::runtime_error("Installed solver does not support label back-fill");
    void* raw = nullptr;
    const auto status = bridge.labels(json::dump(request).c_str(), archives.u8string().c_str(), &raw);
    return readReply(bridge, status, raw);
}

json::Value callCampaignControl(const std::string& campaign, const std::string& action, const std::filesystem::path& archives) {
    const auto& bridge = workflowBridge();
    if (!bridge.campaign) throw std::runtime_error("Installed solver does not support sweep control");
    const json::Value request(json::Value::Object{{"campaign_id", campaign}, {"action", action}});
    void* raw = nullptr;
    const auto status = bridge.campaign(json::dump(request).c_str(), archives.u8string().c_str(), &raw);
    return readReply(bridge, status, raw);
}

json::Value callSweepCurvesSidecar(const json::Value& request, const std::filesystem::path& archives,
                                   const SweepCurveProgressSink& progress) {
    const auto& bridge = workflowBridge();
    void* raw = nullptr;
    if (bridge.curvesWithProgress && progress) {
        Callbacks callbacks{};
        callbacks.userData = const_cast<SweepCurveProgressSink*>(&progress);
        callbacks.progress = [](const char*, const char* message, double, std::size_t done, std::size_t total, void* data) {
            try { (*static_cast<const SweepCurveProgressSink*>(data))(message ? message : "", done, total); }
            catch (...) { /* progress is best effort and cannot cross the C ABI */ }
        };
        const auto status = bridge.curvesWithProgress(json::dump(request).c_str(), archives.u8string().c_str(),
            &callbacks, &raw);
        return readReply(bridge, status, raw);
    }
    if (!bridge.curves) throw std::runtime_error("Installed solver does not support curve searches");
    const auto status = bridge.curves(json::dump(request).c_str(), archives.u8string().c_str(), &raw);
    return readReply(bridge, status, raw);
}

json::Value callSweepTrajectorySidecar(const json::Value& request, const std::filesystem::path& archives) {
    const auto& bridge = workflowBridge();
    if (!bridge.trajectory) throw std::runtime_error("Installed solver does not support sweep trajectories");
    void* raw = nullptr;
    const auto status = bridge.trajectory(json::dump(request).c_str(), archives.u8string().c_str(), &raw);
    return readReply(bridge, status, raw);
}
} // namespace dsl
