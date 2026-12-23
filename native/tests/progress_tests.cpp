// ProgressSink (core/Progress.hpp): disabled cost, heartbeat lines and rate limit, ETA, piece and wall-clock budgets, scopes.
#include <dynsyslab/core/Progress.hpp>

#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <thread>

namespace {
using namespace dynsyslab::core;
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
std::string slurp(const char* path) { std::ifstream in(path); std::stringstream s; s << in.rdbuf(); return s.str(); }
std::size_t lines(const std::string& t) { std::size_t n = 0; for (const char c : t) n += c == '\n'; return n; }
}  // namespace

int main() {
    try {
        const char* path = "progress_tests.jsonl";
        auto& sink = ProgressSink::get();
        require(!sink.active() && sink.poll("x", 1, 2) && !sink.exhausted(), "disabled sink: poll is true and nothing happens");
        {   // Heartbeat: the first poll writes at once, later ones are rate limited, the scope end writes a final line.
            ProgressConfig c; c.file = path; c.minSeconds = 3600;
            ProgressScope scope(c);
            require(scope.owner() && sink.active(), "scope configures the sink");
            for (std::size_t i = 1; i <= 50; ++i) require(sink.poll("stage \"a\"", i, 50 - i, 3, 100), "no budget: always continue");
            const auto text = slurp(path);
            require(lines(text) == 1, "rate limit: one line");
            require(text.find("\"stage\":\"stage \\\"a\\\"\"") != std::string::npos && text.find("\"done\":1,") != std::string::npos &&
                    text.find("\"depth\":3") != std::string::npos && text.find("\"eta_s\":") != std::string::npos, "line fields");
            ProgressScope inner(ProgressConfig{});
            require(!inner.owner() && sink.active(), "a nested scope leaves the outer configuration alone");
            const auto s = sink.summary();
            require(s.pieces == 50 && s.done == 50 && s.stage == "stage \"a\"" && !s.exhausted, "summary");
        }
        require(!sink.active(), "sink off after the scope");
        {
            const auto text = slurp(path);
            require(lines(text) == 2 && text.find("\"final\":true") != std::string::npos, "final line");
        }
        {   // Piece budget.
            ProgressConfig c; c.budgetPieces = 10;
            ProgressScope scope(c);
            std::size_t ok = 0;
            while (sink.poll("p", ok, 0)) ++ok;
            require(ok == 10 && sink.exhausted() && !sink.poll("p", 0, 0) && sink.summary().reason == "pieces", "piece budget");
            bool thrown = false;
            try { sink.pollOrThrow("p", 0, 0); } catch (const BudgetExhausted&) { thrown = true; }
            require(thrown, "pollOrThrow after the budget");
        }
        {   // Wall-clock budget.
            ProgressConfig c; c.budgetSeconds = 0.05;
            ProgressScope scope(c);
            require(sink.poll("w", 0, 0), "inside the wall budget");
            std::this_thread::sleep_for(std::chrono::milliseconds(120));
            require(!sink.poll("w", 1, 0) && sink.summary().reason == "wall_clock", "wall-clock budget");
        }
        require(!sink.active() && !sink.exhausted(), "a new run starts clean");
        std::remove(path);
        std::cout << "progress tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
