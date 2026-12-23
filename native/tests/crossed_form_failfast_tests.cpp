// Differential tests of the fail-fast crossed form (core/CrossedForm.hpp): the verdicts and all numbers of a proving run are
// identical with and without fail-fast, a failing run gives the same verdicts with far fewer enclosures, and a ProgressSink
// budget ends the run with an unproved partial result (core/Progress.hpp).
#include <dynsyslab/core/CrossedForm.hpp>
#include <dynsyslab/core/Progress.hpp>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {
using namespace dynsyslab;
using numerics::Interval;
using numerics::IVec2;
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }

// Linear map about the centre c of the set it starts in: x -> c + J (x - c); the sets are at (0,0) (good: diag(3, 1/3)) and
// (0,10) (bad: diag(1/2, 2), so lip_P = 2 > 1 on every piece). With `throws` the bad one throws instead.
core::ValidatedJacobianMap map(bool throws) {
    return [throws](const core::LohnerSet& x) {
        const bool bad = x.center[1] > 5;
        if (bad && throws) throw std::runtime_error("interval with lo > hi or NaN");
        const double cy = bad ? 10 : 0;
        const numerics::IMat2 J = bad ? numerics::IMat2{Interval(0.5), Interval(0), Interval(0), Interval(2)}
                                      : numerics::IMat2{Interval(3), Interval(0), Interval(0), Interval(1) / Interval(3)};
        const IVec2 c{Interval(0), Interval(cy)};
        const IVec2 d = numerics::multiply(J, IVec2{Interval(x.center[0]), Interval(x.center[1] - cy)});
        return core::JacobianEnclosure{core::lohnerImage(x, IVec2{c[0] + d[0], c[1] + d[1]}, J), J};
    };
}

bool sameVerdicts(const core::CrossedFormCertificate& a, const core::CrossedFormCertificate& b) {
    if (a.proved != b.proved || a.allEdges != b.allEdges || a.edges.size() != b.edges.size() || a.fullShift != b.fullShift) return false;
    for (std::size_t i = 0; i < a.edges.size(); ++i) if (a.edges[i].proved != b.edges[i].proved) return false;
    return true;
}
bool sameNumbers(const core::CrossedFormCertificate& a, const core::CrossedFormCertificate& b) {
    if (!sameVerdicts(a, b) || a.lambda != b.lambda || a.enclosures != b.enclosures || a.transition != b.transition) return false;
    for (std::size_t i = 0; i < a.edges.size(); ++i) {
        const auto &x = a.edges[i], &y = b.edges[i];
        if (x.lipP != y.lipP || x.lipQ != y.lipQ || x.minAbsA != y.minAbsA || x.signA != y.signA || x.pieces != y.pieces) return false;
    }
    return true;
}
}  // namespace

int main() {
    try {
        const core::HSet good{{0, 0}, {1, 0, 0, 1}}, bad{{0, 10}, {1, 0, 0, 1}};
        core::CrossedFormOptions slow, fast;
        slow.failFast = false; slow.worstFirst = false;
        slow.gridU = fast.gridU = 4; slow.maxDepth = fast.maxDepth = 6;

        {   // A case that proves: identical verdicts and numbers, to the last bit.
            const auto a = core::certifyCrossedForm(map(false), {good}, {{0, 0, 0, 1}}, 0, slow);
            const auto b = core::certifyCrossedForm(map(false), {good}, {{0, 0, 0, 1}}, 0, fast);
            require(a.edges[0].proved && b.edges[0].proved && sameNumbers(a, b) && b.probes == 0, "proving case: identical numbers");
        }
        {   // A case that fails on the bounds at every piece: same verdicts, a handful of enclosures instead of the whole tree.
            const auto a = core::certifyCrossedForm(map(false), {bad}, {{0, 0, 0, 1}}, 0, slow);
            const auto b = core::certifyCrossedForm(map(false), {bad}, {{0, 0, 0, 1}}, 0, fast);
            std::printf("bounds failure: %zu enclosures without fail-fast, %zu + %zu probes with\n", a.enclosures, b.enclosures, b.probes);
            require(!a.proved && !b.proved && sameVerdicts(a, b) && !b.edges[0].failure.empty(), "failing case: same verdicts");
            require(b.enclosures + b.probes <= 4 * 2 && a.enclosures > 2 * (b.enclosures + b.probes), "failing case: abandoned at the first piece");
        }
        {   // A case where every enclosure throws (the ATLAS failure): the whole bisection tree against one probe per piece.
            const auto a = core::certifyCrossedForm(map(true), {bad}, {{0, 0, 0, 1}}, 0, slow);
            const auto b = core::certifyCrossedForm(map(true), {bad}, {{0, 0, 0, 1}}, 0, fast);
            std::printf("throwing map: %zu enclosures without fail-fast, %zu + %zu probes with\n", a.enclosures, b.enclosures, b.probes);
            require(!a.proved && !b.proved && sameVerdicts(a, b), "throwing case: same verdicts");
            require(b.enclosures == 1 && b.probes == 1 && a.enclosures >= 4 * 2 * 127, "throwing case: one piece and one probe");
        }
        {   // Two sources, the bad one second: worst first and stop-on-failure leave the good one not attempted; without stop it
            // still proves its relation with the very numbers of the plain run.
            const std::vector<core::HorseshoeEdge> edges{{0, 0, 0, 1}, {1, 1, 0, 1}};
            const auto plain = core::certifyCrossedForm(map(false), {good, bad}, edges, 0, slow);
            const auto ordered = core::certifyCrossedForm(map(false), {good, bad}, edges, 0, fast);
            require(sameVerdicts(plain, ordered) && plain.edges[0].proved && !plain.edges[1].proved, "two sources: same verdicts");
            require(plain.edges[0].lipP == ordered.edges[0].lipP && plain.edges[0].pieces == ordered.edges[0].pieces, "two sources: same numbers");
            auto stop = fast; stop.stopOnFailure = true;
            const auto first = core::certifyCrossedForm(map(false), {good, bad}, edges, 0, stop);
            require(!first.proved && first.notAttempted == 1 && !first.edges[0].proved && first.edges[0].failure.rfind("not attempted", 0) == 0 &&
                    !first.edges[1].proved && first.enclosures <= 1, "stop on failure: the worst relation runs first, the rest is skipped");
        }
        {   // A ProgressSink budget: a clean unproved partial result, heartbeat lines in the side file.
            const char* path = "crossed_form_progress_test.jsonl";
            core::ProgressConfig config;
            config.file = path; config.minSeconds = 0; config.budgetPieces = 5;
            core::CrossedFormCertificate c;
            {
                core::ProgressScope scope(config);
                c = core::certifyCrossedForm(map(false), {good}, {{0, 0, 0, 1}}, 0, fast);
                require(core::ProgressSink::get().exhausted(), "budget exhausted flag");
            }
            require(c.budgetExhausted && !c.proved && c.edges[0].failure == "budget exhausted" && c.enclosures <= 6, "budget: unproved partial result");
            std::ifstream in(path);
            std::stringstream text; text << in.rdbuf();
            require(text.str().find("\"stage\":\"crossed_form\"") != std::string::npos && text.str().find("budget_exhausted") != std::string::npos &&
                    text.str().find("\"final\":true") != std::string::npos, "heartbeat file");
            in.close();
            std::remove(path);
            require(!core::ProgressSink::get().active(), "sink off after the scope");
            const auto d = core::certifyCrossedForm(map(false), {good}, {{0, 0, 0, 1}}, 0, fast);
            require(d.edges[0].proved && !d.budgetExhausted, "disabled sink: the proof runs");
        }
        std::cout << "crossed form fail-fast tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
