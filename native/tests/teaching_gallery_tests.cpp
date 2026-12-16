// Tests of the teaching gallery (core/TeachingGallery.hpp) and of bifurcation prediction (core/BifurcationPrediction.hpp).
#include <dynsyslab/core/BifurcationPrediction.hpp>
#include <dynsyslab/core/TeachingGallery.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace dynsyslab::core;

static void require(bool ok, const std::string& what) { if (!ok) throw std::runtime_error(what); }

// The cycle of period p of the logistic map at its flip, by Newton's method on f^p(x) = x.
static std::vector<std::vector<double>> cycle(double r, std::size_t p) {
    double x = 0.5;
    for (std::size_t i = 0; i < 20000 * p; ++i) x = r * x * (1 - x);
    for (int it = 0; it < 60; ++it) {
        double y = x, d = 1;
        for (std::size_t i = 0; i < p; ++i) { d *= r * (1 - 2 * y); y = r * y * (1 - y); }
        x -= (y - x) / (d - 1);
    }
    std::vector<std::vector<double>> out;
    for (std::size_t i = 0; i < p; ++i) { out.push_back({x}); x = r * x * (1 - x); }
    return out;
}

int main() {
    try {
        {   // The template predicting itself: the parameter map is a = r and the state map x.
            const std::vector<PredictionFlip> flips{{3.0, cycle(3.0, 1)}, {3.4494897427831781, cycle(3.4494897427831781, 2)},
                                                    {3.5440903595519228, cycle(3.5440903595519228, 4)}};
            PredictionOptions options;
            options.first = 2.9;
            options.last = 3.9;
            options.columns = 101;
            const auto p = predictBifurcation(flips, options);
            require(std::abs(p.accumulation - 3.5699456718709449) < 1e-9, "accumulation parameter");
            require(p.fitResidual < 1e-6, "state map residual");
            require(std::abs(p.systemParameter(3.6785735104283222) - 3.6785735104283222) < 1e-9, "parameter map");
            require(!p.merges.empty() && std::abs(p.merges.front().parameter - 3.6785735104283222) < 1e-9, "first merge");
            require(std::abs(p.templateParameter(3.2) - 3.2) < 1e-9, "inverse parameter map");
            require(p.parameters.size() == 101 && p.orbit.size() == 1, "diagram grid");
            require(std::abs(p.saddle[0].back() - (1 - 1 / 3.9)) < 1e-6, "saddle curve");
        }
        {   // Too few flips are refused.
            bool refused = false;
            try { (void)predictBifurcation({{3.0, cycle(3.0, 1)}}, PredictionOptions{2.9, 3.9}); }
            catch (const std::invalid_argument&) { refused = true; }
            require(refused, "one flip must be refused");
        }
        {   // A gallery entry is a Viewer document: each plot with its text panel.
            const auto entry = json::parse(R"j({"key":"t","title":"T","explanation":["Text."],
                "figures":[{"generator":"cobweb","map":"a*x*(1-x)","parameter":2.8,"x0":0.2}]})j");
            const auto document = buildTeachingEntry(entry);
            require(document.at("schema").string() == "dynsyslab.viewer.payload/v1", "schema");
            require(document.at("figures").array().size() == 2, "plot and text panel");
            require(!teachingGenerators().empty(), "generator list");
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
