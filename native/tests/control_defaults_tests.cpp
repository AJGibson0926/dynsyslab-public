// controlDefaults: the starting settings every form shares; normalPseudospectrum: the distance to the nearest eigenvalue.
#include <dynsyslab/core/ControlDefaults.hpp>
#include <dynsyslab/core/EstimatorDefaults.hpp>
#include <dynsyslab/core/Pseudospectrum.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace c = dynsyslab::core;
namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
}

int main() {
    try {
        c::SystemConfiguration rpe;
        rpe.identifier = "rpe";
        const auto klqr = c::controlDefaults("klqr", rpe);
        require(klqr.at("settings").at("Q").number() == 100 && klqr.at("settings").at("R").number() == 1 && klqr.at("settings").at("feedforward").boolean(false), "KLQR gains");
        require(klqr.at("solver").at("control_sample_time").number() == 0.002 && klqr.at("target").at("kind").string() == "waveform", "its clock and target");
        const auto kpid = c::controlDefaults("kpid", rpe);
        require(kpid.at("settings").at("Kp").number() == 10 && kpid.at("settings").at("Ki").number() == 5, "KPID gains");
        require(c::controlDefaults("sdre", rpe).at("settings").at("control_limit").number() == 8, "a bubble's SDRE is limited");
        require(c::controlDefaults("waveform", rpe).at("target").isNull(), "a prescribed input has no target");
        c::SystemConfiguration bistable;
        bistable.identifier = "lorenz";
        const auto lorenz = c::controlDefaults("pid", bistable).at("target");
        require(lorenz.at("kind").string() == "constant" && lorenz.at("state").array().size() == 3, "a system without a kinematic pair is held at rest");

        const auto klqe = c::estimatorDefaults("klqe", rpe);
        require(klqe.at("measurement").string() == "far_field_acoustic_echo" && klqe.at("output").string() == "state", "KLQE measures the echo");
        require(klqe.at("control_representation").string() == "none" && klqe.at("sample_time").isNull(), "and without a K-ROM ignores the input");
        const auto readouts = c::estimatorReadouts(rpe);
        require(readouts.size() == 2 && readouts.front() == "far_field_acoustic_echo" && readouts.back() == "state", "the readouts KLQE needs");
        require(c::estimatorReadouts(bistable).size() == 1, "a system without an echo needs only the state");

        const auto exact = c::normalPseudospectrum({{0, 1}, {0, -1}}, {{0, 1}, {0, 0}, {3, 5}});
        require(exact.minimum[0] == 0 && exact.minimum[1] == 1 && std::abs(exact.minimum[2] - 5) < 1e-14, "the distance to the nearest eigenvalue");
        std::cout << "control defaults tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "control defaults tests failed: " << error.what() << "\n";
        return 1;
    }
}
