// campaign.sweep.labels (SweepDesign.hpp): the option that gives chaotic sweep orbits the long-time exponent of
// period_map_lyapunov (docs/architecture/SWEEP_COLOURING.md), and its validation.
#include "../src/SweepDesign.hpp"

#include <dynsyslab/core/Json.hpp>

#include <iostream>
#include <stdexcept>
#include <string>

namespace json = dynsyslab::core::json;

namespace {
void require(bool ok, const std::string& m) { if (!ok) throw std::runtime_error(m); }

json::Value job(const char* labels) {
    auto j = json::parse(R"({"kind":"solve","system":{"name":"nonlinear_pendulum"},"controller":{"kind":"none"},
        "time":{"transient_cycles":10,"retained_cycles":10,"samples_per_cycle":1},
        "campaign":{"enabled":true,"sweep":{"sampling":"stroboscopic"}}})");
    if (labels) j.at("campaign").at("sweep").at("labels") = json::parse(labels);
    return j;
}
}  // namespace

int main() {
    try {
        using dynsyslab::workflow::detail::sweepSettings;
        require(!sweepSettings(job(nullptr)).labelExponent.periodMap, "the RK4 colour by default");
        const auto s = sweepSettings(job(R"({"lyapunov":"period_map","transient":500,"blocks":4,"block_length":1000})"));
        const auto& e = s.labelExponent;
        require(e.periodMap && e.transient == 500 && e.blocks == 4 && e.blockLength == 1000 && e.taylorOrder == 16 && e.stepsPerPeriod == 40,
                "period_map options read");
        bool rejected = false;
        try { (void)sweepSettings(job(R"({"lyapunov":"benettin"})")); } catch (const std::invalid_argument&) { rejected = true; }
        require(rejected, "an unknown exponent rule is rejected");
        rejected = false;
        try { (void)sweepSettings(job(R"({"lyapunov":"period_map","blocks":0})")); } catch (const std::invalid_argument&) { rejected = true; }
        require(rejected, "at least one block");
        std::cout << "sweep label exponent tests passed\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
