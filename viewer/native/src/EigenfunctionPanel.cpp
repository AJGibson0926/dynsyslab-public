#include "EigenfunctionPanel.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace dsl {

namespace c = dynsyslab::core;

void describeMeasures(const c::EigenfunctionMeasures& measures, const std::string& asked, Payload::EigenpairView& view) {
    view.measures.clear();
    view.measure = "value";
    for (const auto& m : measures.measures()) {
        view.measures.push_back({m.id, m.name, m.available, m.reason});
        if (m.id == asked && m.available) view.measure = asked;
    }
}

void describeMeasures(const std::string& reason, Payload::EigenpairView& view) {
    view.measure = "value";
    view.measures = {{"value", "\xCF\x88", true, ""}, {"gradient", "|\xE2\x88\x87\xCF\x88|", false, reason},
        {"input", "|\xE2\x88\x87\xCF\x88\xC2\xB7" "B|", false, reason}, {"alignment", "Alignment with B", false, reason},
        {"slow_rate", "Slow rate", false, reason}, {"fold", "Folding", false, reason}, {"feedforward", "Feedforward error", false, reason}};
}

void shareColorKey(Payload& payload) {
    const auto coloured = [](const Figure& f) { return f.kind == "krom_heatmap" && !f.traces.empty() && (f.traces.front().encoding == "domain-color" || f.traces.front().encoding == "phase"); };
    if (std::count_if(payload.figures.begin(), payload.figures.end(), coloured) < 2) return;
    for (auto& f : payload.figures) if (coloured(f)) f.colorKey = false;
}

std::vector<Figure> measurePanels(EigenfunctionFields& from, const std::string& id, const std::vector<EigenfunctionMember>& members,
                                  const std::string& xLabel, const std::string& yLabel) {
    const auto& measure = from.measures()->measure(id);
    const auto& grid = from.grid();
    std::vector<c::EigenfunctionFactors> factors;
    for (const auto& m : members) factors.push_back(m.factors);
    // Point by point and member by member: where one is undefined (a real pair's slow rate) the others are still drawn.
    const auto fields = from.measure(id, factors);
    std::vector<Figure> out;
    for (std::size_t i = 0; i < members.size(); ++i) {
        const bool formula = measure.formula.find('\\') != std::string::npos;
        Figure f{"krom_heatmap", members[i].name + ":   " + (formula ? measure.formula : measure.name), xLabel, yLabel, false};
        f.titleColor = members[i].color;
        f.legendPlacement = "none";
        Trace t;
        t.label = members[i].name; t.heatmap = true; t.encoding = "scalar";
        t.x = grid.axisValues(0); t.y = grid.axisValues(1);
        t.zShape = {int(t.y.size()), int(t.x.size())};
        std::vector<double> sorted;
        t.z = fields[i];
        for (const double v : t.z) if (std::isfinite(v)) sorted.push_back(v);
        if (sorted.empty()) f.notes.push_back("Not defined for a real eigenvalue");
        else {
            std::sort(sorted.begin(), sorted.end());
            double low = sorted[(sorted.size() - 1) * 2 / 100], high = sorted[(sorted.size() - 1) * 98 / 100];
            if (measure.isSigned) {
                high = id == "fold" ? 1.0 : std::max(std::abs(low), std::abs(high));
                low = -high;
                t.colorMap = "signed";
                if (sorted.front() < 0 && sorted.back() > 0) { t.contourValues = t.z; t.contourLevels = {0}; }
            } else if (id == "alignment") { low = 0; high = 1; }
            if (high > low) t.colorLimits = {low, high};
        }
        f.traces.push_back(std::move(t));
        out.push_back(std::move(f));
    }
    return out;
}

}  // namespace dsl
