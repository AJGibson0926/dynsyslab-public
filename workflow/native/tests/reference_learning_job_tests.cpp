// Job kind "reference_learning" (docs/architecture/REFERENCE_LEARNING.md): the shipped Duffing example. A soft PID loop leaves
// a large tracking error; the learned reference removes most of it with the same controller.
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/workflow/Plan.hpp>
#include <dynsyslab/workflow/Run.hpp>

#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace json = dynsyslab::core::json;
namespace {
void require(bool ok, const std::string& m) { if (!ok) throw std::runtime_error(m); }
}

int main(int argc, char** argv) {
    const auto root = std::filesystem::temp_directory_path() / "dynsyslab-reference-learning-tests";
    try {
        require(argc == 2, "usage: tests EXAMPLE");
        std::filesystem::remove_all(root);
        auto job = json::load(std::filesystem::path(argv[1]).wstring());
        require(dynsyslab::workflow::planJob(job).at("tones").number() == 2, "the plan counts the tones");
        const auto result = dynsyslab::workflow::executeJob(job, root);
        require(result.kind == "reference_learning" && result.archives.size() == 2, "the learned run and the record of the learning");
        const auto record = dynsyslab::core::readNpz(result.archives.back());
        const auto error = record.at("relative_error").doubles();
        std::cout << "reference learning job: relative error " << error.front() << " -> " << error.back() << " in " << error.size() - 1 << " steps\n";
        require(error.front() > 0.15 && error.back() < 0.01, "from a fifth of the target to below one percent");
        const auto metadata = json::parse(record.metadataJson());
        const auto learned = json::load(std::filesystem::u8path(metadata.at("learned_job").string()).wstring());
        require(learned.at("kind").string() == "solve" && learned.at("controller").at("settings").at("Kp").number() == 6, "a solve job with the same controller");
        for (const auto& entry : std::filesystem::directory_iterator(root))
            require(entry.path().filename().string().rfind("trials", 0) != 0, "trial runs are gone");
        job.at("solve").at("controller").at("target") = json::parse(R"({"kind":"constant","state":[1,0]})");
        bool thrown = false;
        try { (void)dynsyslab::workflow::planJob(job); } catch (const std::invalid_argument&) { thrown = true; }
        require(thrown, "a constant target cannot be learned");
        std::filesystem::remove_all(root);
    } catch (const std::exception& e) { std::cerr << "reference learning job: " << e.what() << '\n'; return 1; }
}
