#include "HdmdObjects.hpp"
#include "OperatorFitSupport.hpp"
#include "SampledDomain.hpp"
#include "TimeSeriesSource.hpp"

#include <algorithm>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
using J = json::Value;

namespace {

std::vector<std::string> orderedNames(const J& requested, std::vector<std::string> available, const char* what) {
    if (requested.isNull()) return available;
    std::vector<std::string> out;
    for (const auto& item : requested.array()) {
        const auto name = item.string();
        if (std::find(available.begin(), available.end(), name) == available.end())
            throw std::invalid_argument(std::string("hdmd ") + what + " " + name + " is not available here");
        out.push_back(name);
    }
    if (out.empty()) throw std::invalid_argument(std::string("hdmd ") + what + " must not be empty");
    return out;
}

// The shared interpolation (SampledDomain.hpp, core::interpolateSamples): by default on the full state the
// input series' origin leads to; H-DMD stores no copy of its input.
std::shared_ptr<const c::FunctionRepresentation> sampleInterpolation(const c::EigenfunctionSamples& samples,
    const std::vector<std::size_t>& columns, const HdmdFitContext& context) {
    const auto& settings = *context.settings;
    const auto& members = *context.members;
    J request = settings.at("interpolation_domain");
    if (request.isNull() && !settings.at("interpolation_domains").isNull())  // former setting: its first domain
        request = settings.at("interpolation_domains").array().at(0);
    std::vector<std::vector<std::size_t>> rows(members.size());
    for (const auto row : samples.sampleIndices) {  // member by member, as the samples are
        const auto [member, local] = hdmdRow(members, row);
        rows[member].push_back(local);
    }
    SampledDomain sampled;
    bool first = true;
    for (std::size_t m = 0; m < members.size(); ++m) {
        if (rows[m].empty()) continue;
        auto own = sampledDomain(request, members[m].view.record, rows[m], columns);
        if (first) { sampled = std::move(own); first = false; continue; }
        if (own.domain.dimension != sampled.domain.dimension || c::domainName(own.domain) != c::domainName(sampled.domain))
            throw std::invalid_argument("pooled hdmd: " + members[m].view.path.filename().u8string()
                                        + " gives another interpolation domain than the first record");
        sampled.states.insert(sampled.states.end(), own.states.begin(), own.states.end());
    }
    std::size_t neighbors = countSetting(settings, "interpolation_neighbors", 8, 1);
    const auto method = settings.at("interpolation_method").isNull() ? c::InterpolationMethod{}
        : c::interpolationMethodFromJson(settings.at("interpolation_method"), &neighbors);
    return c::interpolateSamples(sampled.states, samples.samples(), sampled.domain, samples.values, method, neighbors,
                                 "hdmd eigenfunctions at their training samples");
}

}  // namespace

std::pair<std::size_t, std::size_t> hdmdRow(const std::vector<HdmdMember>& members, std::size_t row) {
    std::size_t member = 0;
    while (member + 1 < members.size() && members[member + 1].offset <= row) ++member;
    return {member, row - members[member].offset};
}

c::HankelWindowLayout recordWindowLayout(const HankelAnalysis& hankel, const c::TimeSeriesRecord& record,
                                        std::size_t labelOffset) {
    c::HankelWindowLayout layout;
    layout.window = hankel.matrix.window;
    layout.alignEnd = hankel.alignEnd;
    layout.labelOffset = labelOffset;
    for (const auto& channel : hankel.provenance.at("channels").array()) {
        const auto column = std::size_t(channel.at("measurement_column").number());
        layout.channels.push_back({column, std::size_t(channel.at("lag_samples").number()), channel.at("scale").number(1.0)});
        layout.channelObservables.push_back(record.channels.at(column).observable);
    }
    return layout;
}

c::KoopmanModel hdmdEigenfunctions(const c::HankelDMDResult& result, const HdmdFitContext& context) {
    const auto& members = *context.members;
    const auto& lead = members.front();
    const auto& settings = *context.settings;
    const std::size_t modes = result.rank, n = result.samples;

    c::DataOrigin origin{"hdmd", settings, {}};
    for (const auto& member : members)
        for (const auto& input : member.view.record.origin.inputs) origin.inputs.push_back(input);

    c::EigenfunctionSamples samples;
    samples.modes = modes;
    samples.values = result.coordinates;
    for (std::size_t k = 0; k < n; ++k) {
        const auto row = result.coordinateSampleOffsets.at(k);
        const auto [member, local] = hdmdRow(members, row);
        samples.sampleIndices.push_back(row);
        samples.time.push_back(members[member].view.record.series.time(local));
    }

    // Window layout in record columns (the Hankel builder indexed its own channel list).
    const auto layout = recordWindowLayout(lead.hankel, lead.view.record, context.labelOffset);
    std::vector<std::size_t> columns;
    for (const auto& channel : layout.channels)
        if (std::find(columns.begin(), columns.end(), channel.input) == columns.end()) columns.push_back(channel.input);

    J requested = settings.at("representations");
    if (!requested.isNull()) {  // former names of the window map
        J::Array names;
        for (const auto& item : requested.array())
            names.emplace_back(item.string() == "window_map" || item.string() == "time-delay" ? std::string("expansion") : item.string());
        requested = names;
    }
    std::vector<std::shared_ptr<const c::FunctionRepresentation>> representations;
    for (const auto& name : orderedNames(requested, {"interpolation", "expansion"}, "representation")) {
        if (name == "interpolation") representations.push_back(sampleInterpolation(samples, columns, context));
        else  // the time-delay representation: the window map T = G^-1 Phi^H, an expansion on the window domain
            representations.push_back(c::windowMapFromModes(layout, result.modes, result.modeGram, modes));
    }

    auto spectrum = result.spectrum;
    spectrum.withOrigin(origin);
    c::KoopmanModel model(std::move(spectrum), samples, std::move(origin), std::move(representations));
    setOneStepResiduals(model, result.pairResiduals);
    for (std::size_t channel = 0; channel < result.observableNames.size(); ++channel) {  // C of each channel the matrix read
        const auto& source = layout.channels[channel];
        std::vector<double> values;
        for (const auto row : samples.sampleIndices) {
            const auto [member, local] = hdmdRow(members, row);
            values.push_back(members[member].view.record.series.value(local - source.lag * layout.window.sampleStride, source.input));
        }
        model.setReconstruction(result.observableNames[channel],
            channelModes({result.reconstructionMatrix.begin() + std::ptrdiff_t(channel * modes),
                          result.reconstructionMatrix.begin() + std::ptrdiff_t((channel + 1) * modes)}, samples.values, values));
    }
    return model;
}

std::vector<double> hdmdValueErrors(const c::KoopmanModel& model, const HdmdFitContext& context) {
    const auto& function = *model.representation().function;
    const auto& samples = model.samples();
    const std::size_t modes = samples.modes;
    const auto* interpolation = dynamic_cast<const c::FunctionInterpolation*>(&function);
    const auto& window = function.coordinates().window;
    if (!interpolation && !window) throw std::logic_error("H-DMD publishes an interpolation and a window map");
    std::vector<double> error(modes), norm(modes);
    for (std::size_t k = 0; k < samples.samples(); ++k) {
        std::vector<std::complex<double>> value;
        if (window) {
            const auto [member, local] = hdmdRow(*context.members, samples.sampleIndices[k]);
            value = function.evaluate(window->window_at((*context.members)[member].view.record.series, local).data());
        } else {
            value = function.evaluate(interpolation->points().data() + k * function.coordinateDimension());
        }
        for (std::size_t j = 0; j < modes; ++j) {
            error[j] += std::norm(value[j] - samples.values[k * modes + j]);
            norm[j] += std::norm(samples.values[k * modes + j]);
        }
    }
    for (std::size_t j = 0; j < modes; ++j) error[j] = std::sqrt(error[j] / std::max(norm[j], 1e-300));
    return error;
}

}  // namespace dynsyslab::workflow::postprocess_detail
