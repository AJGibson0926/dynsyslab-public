// core/ReferenceLearning.hpp on a loop whose answer is known in closed form: output = g(reference) with a delay and a square term.
#include <dynsyslab/core/ReferenceLearning.hpp>

#include <cmath>
#include <cstdio>
#include <stdexcept>

using namespace dynsyslab::core;
namespace {
void require(bool ok, const char* m) { if (!ok) throw std::runtime_error(m); }
}

int main() {
    try {
        const ReferenceTones wanted{1.0, {0.7, 1.9}, {0.2, 0.0}, {0.0, 0.1}};
        std::vector<double> times;
        for (int i = 0; i < 1500; ++i) times.push_back(0.05 * i);
        std::size_t runs = 0;
        // The loop answers late, too weakly and with a square: tones at sums and differences appear.
        const auto plant = [&](double square) {
            return [&, square](const std::vector<ReferenceTones>& references) {
                std::vector<std::vector<double>> out;
                for (const auto& r : references) {
                    ++runs;
                    out.emplace_back();
                    for (const double t : times) {
                        const double q = r.value(t - 0.3) - 1.0;
                        out.back().push_back(1.0 + 0.8 * q + square * q * q - wanted.value(t));
                    }
                }
                return out;
            };
        };
        const ReferenceLearningOptions o{6, 0, 0.01, 1e-2, 6, 0.1};
        const auto linear = learnReference(wanted, times, plant(0.0), o);
        require(linear.front().rmsError > 0.03 && linear.back().rmsError < 1e-6, "a linear loop is followed exactly");
        const auto& r = linear.back().reference;   // 0.8 r(t - 0.3) = wanted(t): amplitude 0.2 / 0.8, advanced by 0.3
        require(std::abs(std::hypot(r.sines[0], r.cosines[0]) - 0.25) < 1e-5 && std::abs(std::atan2(r.cosines[0], r.sines[0]) - 0.7 * 0.3) < 1e-5,
                "the learned reference undoes the gain and the delay");
        const auto few = learnReference(wanted, times, plant(0.2), o);
        auto more = o;
        more.iterations = 12;
        more.extraTones = 3;
        const auto many = learnReference(wanted, times, plant(0.2), more);
        require(many.back().rmsError < 0.1 * few.back().rmsError, "added tones cancel the second and third order that the square term leaves");
        for (std::size_t i = 1; i < many.size(); ++i) require(many[i].rmsError < many[i - 1].rmsError, "every kept step is better");
        bool thrown = false;
        try { (void)learnReference(wanted, times, [](const auto& rs) { return std::vector<std::vector<double>>(rs.size()); }, o); }
        catch (const std::runtime_error&) { thrown = true; }
        require(thrown, "a failing first run is an error");
        std::printf("reference learning: linear %.2e -> %.2e, square %.2e, with added tones %.2e, %zu runs\n", linear.front().rmsError,
                    linear.back().rmsError, few.back().rmsError, many.back().rmsError, runs);
    } catch (const std::exception& e) { std::fprintf(stderr, "reference learning: %s\n", e.what()); return 1; }
}
