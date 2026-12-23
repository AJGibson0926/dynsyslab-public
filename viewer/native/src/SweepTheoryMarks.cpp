// The theory's marks for a sweep of the drive amplitude, from the system and parameters its catalogue entry records.
#include "SweepTheoryMarks.hpp"
#include "SweepCatalogRead.hpp"

#include <dynsyslab/core/BifurcationMarks.hpp>
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/SweepOrbitLabels.hpp>

#include <limits>
#include <set>

namespace dsl {
std::filesystem::path sweepClockFile(const std::filesystem::path& root, const std::string& settingsKey) {
    namespace core = dynsyslab::core;
    if (root.empty()) return {};
    const auto unnamed = core::unnamedSweepClockPath(root);
    std::set<std::string> problems;   // of the root's sweeps
    std::filesystem::path own;
    if (const auto connection = openSweepCatalog(root))
        if (auto query = sweepCatalogQuery(connection.get(), "SELECT settings_key,description_json FROM sweep_settings"))
            while (sqlite3_step(query.get()) == SQLITE_ROW) {
                const auto problem = core::sweepClockProblem(core::json::parse(catalogText(query.get(), 1)));
                problems.insert(core::json::dump(problem));
                if (catalogText(query.get(), 0) == settingsKey) own = core::sweepClockPath(root, problem);
            }
    std::error_code error;
    if (!own.empty() && std::filesystem::exists(own, error)) return own;
    return problems.size() < 2 ? unnamed : std::filesystem::path{};
}

std::vector<SweepFigure::SweepMark> sweepTheoryMarks(const std::filesystem::path& root, const std::string& settingsKey, double scale) {
    std::vector<SweepFigure::SweepMark> out;
    if (root.empty() || settingsKey.empty() || !(scale > 0)) return out;
    const auto connection = openSweepCatalog(root);
    if (!connection) return out;
    auto query = sweepCatalogQuery(connection.get(), "SELECT description_json FROM sweep_settings WHERE settings_key=?");
    if (!query) return out;
    sqlite3_bind_text(query.get(), 1, settingsKey.c_str(), -1, SQLITE_TRANSIENT);
    if (sqlite3_step(query.get()) != SQLITE_ROW) return out;
    const auto record = dynsyslab::core::json::parse(catalogText(query.get(), 0));
    const auto& system = record.at("system");
    std::map<std::string, double> parameters;
    for (const auto& [name, value] : system.at("parameters").object()) parameters[name] = value.number(std::numeric_limits<double>::quiet_NaN());
    const double omega = 6.283185307179586 * system.at("driver").at("frequency_hz").number(0.0);
    using Kind = dynsyslab::core::BifurcationMark::Kind;
    for (const auto& mark : dynsyslab::core::bifurcationMarks(system.at("name").string(), parameters, omega, 1e300))
        out.push_back({mark.amplitude / scale, mark.label, mark.meaning, mark.kind == Kind::band, mark.kind == Kind::located});
    return out;
}
}  // namespace dsl
