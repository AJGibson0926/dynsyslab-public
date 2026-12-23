// Analytic query operation "predict_bifurcation": the predicted structure of a bifurcation diagram as sweep-plot curves,
// from the first computed flips alone (core/BifurcationPrediction.hpp, which cites the theory).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"predict_bifurcation",
//  "cascade":<a flip_cascade report> or "flips":[{"amplitude":a, "cycle":[[...], ...]}, ...],
//  "first":a0, "last":a1, "component":0, "points":2000, "settings_key":"<the sweep's>"}
// Returns dynsyslab.sweep-curves/v1 of kind "prediction": the Q curves Q_1..Q_4, the unstable orbit P_1, and vertical lines
// at the predicted accumulation point, band merges and windows. Saved beside a sweep as sweep-prediction.json, the Viewer
// draws it over that sweep's bifurcation diagram.
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/BifurcationPrediction.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;

json::Value evaluatePredictBifurcationQuery(const json::Value& request) {
    const auto& source = request.at("cascade").isNull() ? request.at("flips") : request.at("cascade").at("flips");
    std::vector<c::PredictionFlip> flips;
    for (const auto& item : source.array()) {
        c::PredictionFlip flip;
        flip.amplitude = item.at("amplitude").number();
        for (const auto& point : item.at("cycle").array()) {
            std::vector<double> x;
            for (const auto& value : point.array()) x.push_back(value.number());
            flip.cycle.push_back(std::move(x));
        }
        flips.push_back(std::move(flip));
    }
    const double missing = std::numeric_limits<double>::quiet_NaN();
    c::PredictionOptions options;
    options.first = request.at("first").number(missing);
    options.last = request.at("last").number(missing);
    options.columns = std::size_t(request.at("points").number(jobDefault("predict-bifurcation.points")));
    options.samples = 0;
    options.critical = 4;
    const auto component = std::size_t(request.at("component").number(0));
    const auto p = c::predictBifurcation(flips, options);
    if (component >= p.stateMap.size() || p.parameters.empty())
        throw std::invalid_argument("predict_bifurcation: nothing to draw for this component and range");

    const auto numbers = [](const std::vector<double>& v) {
        json::Value::Array a;
        for (const double x : v) a.emplace_back(x);
        return a;
    };
    double low = std::numeric_limits<double>::infinity(), high = -low;
    json::Value::Array curves;
    const auto add = [&](const std::string& label, const std::vector<double>& y) {
        curves.emplace_back(json::Value::Object{{"label", label}, {"y", numbers(y)}});
    };
    for (std::size_t k = 0; k < p.critical[component].size(); ++k) {
        add("Q" + std::to_string(k + 1), p.critical[component][k]);
        for (const double y : p.critical[component][k]) { low = std::min(low, y); high = std::max(high, y); }
    }
    add("P1", p.saddle[component]);
    json::Value::Array marks;
    const auto vertical = [&](const std::string& name, double a) {
        marks.emplace_back(json::Value::Object{{"name", name}, {"parameter", a}});
        if (a < options.first || a > options.last) return;
        curves.emplace_back(json::Value::Object{{"label", name}, {"x", numbers({a, a})}, {"y", numbers({low, high})}});
    };
    vertical("accumulation", p.accumulation);
    for (const auto* list : {&p.flips, &p.merges, &p.windows})
        for (const auto& m : *list) vertical(m.name, m.parameter);
    return json::Value::Object{{"schema", "dynsyslab.sweep-curves/v1"}, {"settings_key", request.at("settings_key")},
        {"kind", "prediction"}, {"x", numbers(p.parameters)}, {"curves", std::move(curves)}, {"marks", std::move(marks)},
        {"accumulation", p.accumulation}, {"parameter_map", numbers(p.parameterMap)}, {"fit_residual", p.fitResidual}};
}

}  // namespace dynsyslab::workflow
