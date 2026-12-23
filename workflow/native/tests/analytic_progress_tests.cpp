// The optional "progress" field of an analytic query (AnalyticProgress.cpp): heartbeat file, budget, partial unproved result.
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace json = dynsyslab::workflow::json;
static void require(bool condition, const std::string& message) { if (!condition) throw std::runtime_error(message); }

int main() {
    try {
        const std::string base = R"("schema":"dynsyslab.analytic-query/v1","operation":"horseshoe","map":{"kind":"henon","a":1.4,"b":0.3},
            "start":[0.1,0.1],"search":{"max_iterate":8,"samples":2000,"margin":0.14,"width_factor":1.2},"crossed_form":false)";
        const char* path = "analytic_progress_test.jsonl";
        const auto cut = dynsyslab::workflow::evaluateAnalyticQuery(json::parse("{" + base + R"(,"progress":{"file":")" + path +
                                                                                 R"(","min_interval_s":0,"budget_pieces":3}})"));
        require(cut.at("progress").at("budget_exhausted").boolean() && cut.at("budget_exhausted").boolean(), "budget flag in the result");
        require(!cut.at("cells").array().at(0).at("proved").boolean(true), "a partial result is not a proof");
        std::ifstream in(path);
        std::stringstream text; text << in.rdbuf();
        require(text.str().find("\"stage\":\"covering\"") != std::string::npos, "heartbeat file written by the covering loop");
        in.close();
        std::remove(path);
        const auto plain = dynsyslab::workflow::evaluateAnalyticQuery(json::parse("{" + base + "}"));
        require(plain.at("progress").isNull() && plain.at("budget_exhausted").isNull(), "no progress field without the request");
        require(plain.at("cells").array().at(0).at("proved").boolean(), "the same query proves without a budget");
        std::cout << "analytic progress tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
