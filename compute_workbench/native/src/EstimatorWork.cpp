// KLQE: the Kalman-Bucy filter (Kalman & Bucy 1961) on a K-ROM's lifted linear dynamics (Surana & Banaszuk 2016); the
// design here is the pipeline's own (workflow::bindKlqe), so the page shows what a solve with these settings will use.
#include "EstimatorWork.hpp"

#include "dynsyslab_compute/Backend.hpp"
#include "dynsyslab_viewer/NativePayload.hpp"

#include <dynsyslab/core/EstimatorDefaults.hpp>
#include <dynsyslab/core/Execution.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/workflow/EstimatorFactory.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <utility>

namespace dsl::compute {
namespace {
using J = dsl::json::Value;

std::wstring number(double value) {
    char out[40];
    std::snprintf(out, sizeof out, "%.4g", value);
    const std::string text = out;
    const auto e = text.find('e');
    return dsl::wide(e == std::string::npos ? text : text.substr(0, e) + " \\times 10^{" + std::to_string(std::stoi(text.substr(e + 1))) + "}");
}
std::wstring complexNumber(std::complex<double> z) {
    auto text = number(z.real());
    if (std::abs(z.imag()) > 1e-12) text += (z.imag() < 0 ? L" - " : L" + ") + number(std::abs(z.imag())) + L"\\,i";
    return text;
}
InlineSetting fact(std::wstring label, std::wstring value, bool math = false) {
    InlineSetting out;
    out.label = std::move(label); out.value = std::move(value); out.math = math;
    return out;
}
std::wstring joined(const std::vector<std::string>& names) {
    std::string text;
    for (const auto& name : names) text += (text.empty() ? "" : ", ") + name;
    return text.empty() ? L"none" : dsl::wide(text);
}

std::filesystem::path temporaryFolder() {
    static std::atomic<unsigned> count{0};
    return std::filesystem::temp_directory_path() / (L"dynsyslab-estimate-" + std::to_wstring(GetCurrentProcessId()) + L"-" + std::to_wstring(++count));
}
}  // namespace

std::shared_ptr<EstimatorDesign> designEstimator(std::string key, const J& estimator) {
    namespace c = dynsyslab::core;
    auto out = std::make_shared<EstimatorDesign>();
    out->key = std::move(key);
    out->source = estimator.at("krom").string();
    try {
        std::vector<std::size_t> selected;
        for (const auto& mode : estimator.at("selected_modes").array()) selected.push_back(std::size_t(std::max(0.0, mode.number())));
        const auto model = c::loadKoopmanModel(std::filesystem::u8path(out->source), selected);
        for (const auto& item : model.reconstructions()) out->readouts.push_back(item.first);
        for (const auto& item : model.controlMaps()) out->maps.push_back(item.first);
        if (model.hasPhysicalSystem()) out->defaults = dsl::json::parse(c::json::dump(c::estimatorDefaults("klqe", model.systemConfiguration(), &model)));
        InlineSettingGroup krom{L"K-ROM", {}};
        krom.items.push_back(fact(L"Eigenfunctions", std::to_wstring(model.eigenfunctionCount())));
        krom.items.push_back(fact(L"Real lifted states", std::to_wstring(model.splitDimension())));
        krom.items.push_back(fact(L"Readouts", joined(out->readouts)));
        krom.items.push_back(fact(L"Input maps", joined(out->maps)));
        for (const auto& [name, modes] : model.reconstructions())   // how well the eigenfunctions decode what is measured and output
            if (modes.relativeResidual > 0 && (name == estimator.at("measurement").string() || name == estimator.at("output").string()))
                krom.items.push_back(fact(dsl::wide(name) + L" fit residual", number(100 * modes.relativeResidual) + L" %"));
        if (const double step = model.spectrum().sampleInterval(); step > 0) krom.items.push_back(fact(L"\\Delta t", number(step), true));
        out->groups.push_back(std::move(krom));
        InlineSettingGroup design{L"Design", {}};
        try {
            if (!model.hasPhysicalSystem()) throw std::invalid_argument("this K-ROM has no physical system to simulate its sensors");
            const auto system = c::createSystem(model.systemConfiguration());
            const auto bound = dynsyslab::workflow::bindKlqe(c::json::parse(dsl::json::dump(estimator)), model, *system);
            const auto& solution = bound.design.solution;
            design.items.push_back(fact(L"Detectable", solution.detectable ? L"yes" : L"no"));
            design.items.push_back(fact(L"Riccati residual", number(solution.relativeResidual), true));
            auto poles = solution.observerPoles;
            std::sort(poles.begin(), poles.end(), [](auto a, auto b) { return a.real() > b.real(); });   // the slowest first
            for (std::size_t j = 0; j < poles.size() && j < 8; ++j)
                design.items.push_back(fact(L"\\lambda_{" + std::to_wstring(j + 1) + L"}(A - L C)", complexNumber(poles[j]), true));
            const std::size_t m = bound.design.outputDimension, n = solution.stateDimension;
            const auto& C = bound.design.stateReconstructionMatrix;
            const auto names = system->descriptor().stateNames;
            for (std::size_t i = 0; i < m && C.size() == m * n && solution.covariance.size() == n * n; ++i) {
                double variance = 0;
                for (std::size_t a = 0; a < n; ++a) for (std::size_t b = 0; b < n; ++b) variance += C[i * n + a] * solution.covariance[a * n + b] * C[i * n + b];
                const auto name = m == names.size() ? dsl::wide(names[i]) : L"x_{" + std::to_wstring(i + 1) + L"}";
                design.items.push_back(fact(L"\\sigma\\;(" + name + L")", number(std::sqrt(std::max(0.0, variance))), true));
            }
        } catch (const std::exception& error) {
            design.items.push_back(fact(L"Not designed", dsl::wide(error.what())));
        }
        out->groups.push_back(std::move(design));
    } catch (const std::exception& error) {
        out->error = error.what();
    }
    return out;
}

std::shared_ptr<EstimatorRun> runEstimator(std::string key, const std::string& text, std::shared_ptr<std::atomic_bool> stop) {
    auto out = std::make_shared<EstimatorRun>();
    out->key = std::move(key);
    const auto folder = temporaryFolder();
    struct Remove { std::filesystem::path path; ~Remove() { std::error_code ignored; std::filesystem::remove_all(path, ignored); } } remove{folder};
    try {
        auto job = dsl::json::parse(text);
        using Object = J::Object;
        job.at("archive") = Object{{"enabled", true}};
        job.at("campaign") = Object{{"enabled", false}};
        job.at("preflight") = Object{{"enabled", false}};
        auto& initial = job.at("initial_conditions");
        if (initial.at("mode").string() == "explicit" && !initial.at("values").array().empty()) {
            const auto first = initial.at("values").array().front();
            initial.at("values") = J::Array{first};
        }
        initial.at("count") = 1.0;
        initial.at("clusters") = 1.0;
        initial.object().erase("cluster_specs");
        initial.object().erase("cluster_sizes");
        std::filesystem::create_directories(folder);
        BackendConfig config;
        config.archiveRoot = config.cache = folder;
        try { (void)Backend(std::move(config)).execute("run", dsl::json::dump(job), {}, [&] { return stop->load(); }); }
        catch (const dynsyslab::core::ExecutionCancelled&) { return out; }
        for (const auto& entry : std::filesystem::recursive_directory_iterator(folder)) {
            if (entry.path().extension() != L".npz" || entry.path().parent_path().filename() == L"systems") continue;
            try {
                out->payload = std::make_shared<dsl::Payload>(dsl::buildNativePayload(entry.path(), "estimator"));
                out->payload->columns = 2;
                return out;
            } catch (const std::exception&) {}   // not the run's record
        }
        out->message = L"The run archived no estimator record.";
    } catch (const std::exception& error) {
        out->message = dsl::wide(error.what());
    }
    return out;
}

}  // namespace dsl::compute
