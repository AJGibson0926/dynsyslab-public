// Standalone form of `dynsyslab-cli queue benchmark` (QueueControl.hpp, QueueBenchmark.cpp):
//   dynsyslab_scheduler_benchmark create <root> [--jobs 4000] [--arrays 20] [--line 10] [--manifest-kib 126]
//   dynsyslab_scheduler_benchmark claim <root> [--claims 200] [--threads 1]
// Prints dynsyslab.scheduler-benchmark/v1 JSON.
#include <dynsyslab/workflow/QueueControl.hpp>

#include <iostream>
#include <map>
#include <string>

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "usage: dynsyslab_scheduler_benchmark create|claim <root> [--option value]...\n";
        return 2;
    }
    std::map<std::string, double> values;
    for (int index = 3; index + 1 < argc; index += 2) values[argv[index]] = std::stod(argv[index + 1]);
    const auto option = [&](const char* name, double fallback) {
        const auto found = values.find(name);
        return static_cast<std::size_t>(found == values.end() ? fallback : found->second);
    };
    const std::string mode = argv[1];
    const auto root = std::filesystem::u8path(argv[2]);
    try {
        namespace workflow = dynsyslab::workflow;
        if (mode == "create")
            std::cout << workflow::json::dump(workflow::createSchedulerBenchmarkStore(root,
                {option("--jobs", 4000), option("--arrays", 20), option("--line", 10), option("--manifest-kib", 126)})) << '\n';
        else if (mode == "claim")
            std::cout << workflow::json::dump(workflow::measureSchedulerClaims(root, option("--claims", 200),
                                                                               option("--threads", 1))) << '\n';
        else { std::cerr << "unknown mode " << mode << '\n'; return 2; }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
