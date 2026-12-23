// certificate_cover as the chart-family driver (docs/architecture/CERTIFICATE_COVER.md, "The driver"): the smoke job of
// examples/native/experiments/family-certificate-level5 (periods 1, cells (0,0) and (1,0)) must give the same pieces and
// verdict for one thread and for two (deterministic merge), record its design, write a heartbeat and the per-cell table,
// and reuse the stored pieces on a second run. argv[1] is smoke.json.
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace json = dynsyslab::workflow::json;
namespace fs = std::filesystem;

static void require(bool ok, const std::string& m) { if (!ok) throw std::runtime_error(m); }

static json::Value readFile(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    require(bool(in), "cannot read " + p.string());
    std::stringstream s;
    s << in.rdbuf();
    return json::parse(s.str());
}

static json::Value run(const json::Value& job, const std::string& store, int threads) {
    json::Value::Object q = job.at("stages").array().at(0).at("job").at("query").object();
    for (const auto& st : job.at("stages").array()) if (st.at("id").string() == "line") q = st.at("job").at("query").object();
    q["schema"] = "dynsyslab.analytic-query/v1";
    q["budget"] = 1.0; q["store"] = store; q["threads"] = double(threads);
    return dynsyslab::workflow::evaluateAnalyticQuery(json::Value(q));
}

int main(int argc, char** argv) {
    try {
        require(argc > 1, "usage: certificate_cover_driver_tests smoke.json");
        const auto job = readFile(argv[1]);
        const fs::path root = fs::temp_directory_path() / "dynsyslab_cover_driver_test";
        fs::remove_all(root);
        const auto a = run(job, (root / "one").string(), 1);
        const auto b = run(job, (root / "two").string(), 2);
        require(a.at("error").isNull(), "run failed");
        require(a.at("cells").number() == 2, "two cells");
        // the merge does not depend on the thread count
        require(json::dump(a.at("pieces")) == json::dump(b.at("pieces")), "pieces differ between 1 and 2 threads");
        require(a.at("defect_full").number() == b.at("defect_full").number(), "defect differs between 1 and 2 threads");
        // the design is recorded
        require(a.at("design").at("layout").at("rows").array().size() > 0, "design layout");
        require(!a.at("design").at("analysis").at("polynomial").isNull(), "design polynomial");
        // the heartbeat and the table
        const auto hb = readFile(root / "one" / "progress.json");
        require(hb.at("state").string() == "done" && hb.at("stage").string() == "analyse", "heartbeat final state");
        require(fs::exists(root / "one" / "cells.csv"), "per-cell table");
        // a second run reads the pieces from the store: no enclosure time
        const auto c = run(job, (root / "one").string(), 1);
        require(c.at("enclosure_seconds").number() == 0, "stored pieces reused");
        require(json::dump(a.at("pieces")) == json::dump(c.at("pieces")), "resumed run differs");
        fs::remove_all(root);
        std::cout << "certificate cover driver tests passed (" << a.at("enclosure_seconds").number() << " s enclosure)\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
