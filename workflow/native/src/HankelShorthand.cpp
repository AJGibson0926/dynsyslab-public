// Older jobs (and the Solver dialogs) name physics observables directly in a
// Hankel method, e.g. hdmd {"observables": ["radius", "far_field_acoustic_echo"]}.
// The Hankel module only selects columns, so the orchestrator expands that
// shorthand into the explicit form: a coordinate_transform step that evaluates
// the observables, followed by the Hankel method reading that step's columns.
#include "HankelShorthand.hpp"
#include "CoordinateChannels.hpp"
#include "MethodCatalog.hpp"

#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace {
using J = json::Value;

bool hankelMethod(const std::string& name) { return methods::usesHankel(name) || name == "hankel_matrix"; }

J::Array selectors(const J& settings) {
    if (!settings.at("observables").array().empty()) return settings.at("observables").array();
    const auto& single = settings.at("observable");
    if (single.isNull() || (std::holds_alternative<std::string>(single.storage()) && single.string().empty())) return {};
    return {single};
}

bool hasNamedSelector(const J& job) {
    for (const auto& stage : job.at("methods").array()) {
        if (!hankelMethod(stage.at("name").string())) continue;
        for (const auto& item : selectors(stage.at("settings"))) {
            const bool object = std::holds_alternative<J::Object>(item.storage());
            const auto& selector = object ? item.at("observable") : item;
            if (!std::holds_alternative<double>(selector.storage())) return true;
            if (object && item.at("derivative_order").number(0) > 0) return true;
        }
    }
    return false;
}
}  // namespace

J expandHankelCoordinateShorthand(const J& job) {
    if (!hasNamedSelector(job) || job.at("sources").array().empty()) return job;
    std::vector<std::vector<std::string>> columns;  // of each source
    for (const auto& source : job.at("sources").array())
        columns.push_back(timeSeriesColumnNames(loadSource(std::filesystem::u8path(source.string()))));
    J result = job;
    J::Array methods, explicitChanges;  // the job's own coordinate changes that lead to the one in effect
    std::string current; // channels of the coordinate change now in effect
    bool inserted = false;  // the coordinate change in effect is one this function added
    for (const auto& stage : job.at("methods").array()) {
        const auto& settings = stage.at("settings");
        const bool enabled = stage.at("enabled").boolean(true), previous = settings.at("use_previous_output").boolean();
        if (enabled && previous && inserted && !explicitChanges.empty()) {
            for (const auto& change : explicitChanges) methods.push_back(change);
            current.clear();
            inserted = false;
        }
        if (enabled && stage.at("name").string() == "coordinate_transform") {
            current.clear();
            inserted = false;
            if (!previous) explicitChanges.clear();
            explicitChanges.push_back(stage);
        }
        const auto items = selectors(settings);
        bool needed = false;
        if (hankelMethod(stage.at("name").string()) && enabled
            && settings.at("hankel_archive").isNull() && !settings.at("use_previous_hankel").boolean() && !previous)
            for (std::size_t s = 0; s < columns.size(); ++s) {
                bool here = false;
                for (const auto& item : items) here = here || selectorNeedsCoordinateChange(item, columns[s]);
                if (s && here != needed)
                    throw std::invalid_argument(stage.at("name").string() + ": the named observables are stored columns of only some of the "
                        "sources; give such sources in separate jobs, or a coordinate_transform with columns each source has");
                needed = here;
            }
        if (!needed) { methods.push_back(stage); continue; }
        // Channel specs carry everything physical; the Hankel items keep only taps.
        J::Array channels, rewritten;
        for (const auto& item : items) {
            const bool object = std::holds_alternative<J::Object>(item.storage()) && item.at("artifact").isNull();
            J spec = object ? item.at("observable") : item;
            if (object && item.at("derivative_order").number(0) > 0)
                spec = J::Object{{"observable", item.at("observable")}, {"derivative_order", item.at("derivative_order")}};
            const auto key = json::dump(spec);
            std::size_t index = 0;
            while (index < channels.size() && json::dump(channels[index]) != key) ++index;
            if (index == channels.size()) channels.push_back(spec);
            J::Object column{{"observable", double(index)}};
            if (object && !item.at("taps").isNull()) column["taps"] = item.at("taps");
            rewritten.emplace_back(std::move(column));
        }
        // Consecutive Hankel methods over the same channels share one coordinate change.
        const J change = J::Object{{"kind", "channels"}, {"channels", channels}, {"expanded_for", stage.at("name")}};
        if (json::dump(J(channels)) != current) {
            methods.emplace_back(J::Object{{"name", "coordinate_transform"}, {"enabled", true}, {"settings", change}});
            current = json::dump(J(channels));
        }
        inserted = true;
        J replaced = stage;
        auto& out = replaced.at("settings");
        out.object().erase("observable");
        out.at("observables") = rewritten;
        out.at("use_previous_output") = true;
        if (!settings.at("additional_sources").array().empty()) out.at("additional_coordinates") = change;
        methods.push_back(std::move(replaced));
    }
    result.at("methods") = methods;
    return result;
}

PooledMembers transformPooledMembers(const J& settings, const std::filesystem::path& root, const std::string& label) {
    PooledMembers out{settings, {}};
    const auto change = settings.at("additional_coordinates");
    if (change.isNull()) return out;
    J::Array members;
    for (const auto& item : settings.at("additional_sources").array()) {
        const auto path = std::filesystem::u8path(item.string());
        const StageScope scope("coordinate_transform", change, {path});
        out.objects.push_back(runCoordinateTransform(loadCoordinateInput(path, change), change, root, label + " / coordinate_transform"));
        members.emplace_back(std::filesystem::absolute(out.objects.back()).generic_u8string());
    }
    out.settings.at("additional_sources") = J(std::move(members));
    out.settings.object().erase("additional_coordinates");
    return out;
}

} // namespace dynsyslab::workflow::postprocess_detail
