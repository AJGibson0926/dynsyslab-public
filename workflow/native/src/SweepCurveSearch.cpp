#include <dynsyslab/workflow/Sweep.hpp>
#include <dynsyslab/workflow/SweepCurveSearch.hpp>

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/SweepResults.hpp>

#include "SweepDesign.hpp"
#include "SolveSettings.hpp"
#include "PeriodicCurveQuery.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <mutex>
#include <numeric>
#include <set>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace {
namespace fs = std::filesystem;
using Array = json::Value::Array;
using Object = json::Value::Object;
using State = std::vector<double>;
constexpr double tau = 6.283185307179586;

double distance(const State& a, const State& b) {
    return std::hypot(std::remainder(a[0] - b[0], tau), a[1] - b[1]);
}

std::size_t observedPeriod(const std::vector<State>& orbit) {
    for (std::size_t p = 1; p <= 16 && 3 * p < orbit.size(); ++p) {
        const auto n = orbit.size();
        if (distance(orbit[n-1], orbit[n-1-p]) < 2e-4
            && distance(orbit[n-1-p], orbit[n-1-2*p]) < 2e-4
            && distance(orbit[n-1-2*p], orbit[n-1-3*p]) < 2e-4) return p;
    }
    return 0;
}

std::vector<State> orbitOf(const core::SweepChunkRecord& chunk, std::size_t row) {
    if (chunk.dimension != 2 || row >= chunk.sampleCounts.size()) return {};
    const auto start = static_cast<std::size_t>(std::accumulate(chunk.sampleCounts.begin(),
        chunk.sampleCounts.begin() + row, 0.0));
    const auto count = static_cast<std::size_t>(chunk.sampleCounts[row]);
    if (count < 4 || start + count > chunk.sampleStates.size() / 2) return {};
    std::vector<State> orbit;
    for (auto i = start + count - std::min<std::size_t>(count, 768); i < start + count; ++i)
        orbit.push_back({chunk.sampleStates[2*i], chunk.sampleStates[2*i+1]});
    return orbit;
}

// Fit a scalar one-cycle map and its lift into phase space from one trajectory.
// Reject poorly predicted held-out strobes and ambiguous or weakly supported folds.
std::array<double, 6> criticalImages(std::vector<State> orbit, double mix, const core::ODESystem& system,
                                    const core::SinusoidalDriver& driver) {
    const double missing = std::numeric_limits<double>::quiet_NaN();
    std::array<double, 6> result;
    result.fill(missing);
    if (orbit.size() < 180 || observedPeriod(orbit)) return result;
    std::vector<double> angles;
    for (const auto& s : orbit) angles.push_back(std::remainder(s[0], tau));
    std::sort(angles.begin(), angles.end());
    double gap = 0, seam = angles.front();
    for (std::size_t i = 0; i < angles.size(); ++i) {
        const auto next = i + 1 == angles.size() ? angles.front() + tau : angles[i+1];
        if (next - angles[i] > gap) { gap = next - angles[i]; seam = (next + angles[i]) / 2; }
    }
    if (gap < .25) return result;
    const double center = seam + tau / 2;
    const auto lift = [center](double theta) { return center + std::remainder(theta - center, tau); };
    const auto scalar = [&](const State& s) { return lift(s[0]) + mix * s[1]; };
    std::vector<std::array<double, 4>> training;
    const auto split = orbit.size() * 2 / 3;
    for (std::size_t i = 0; i + 1 < split; ++i)
        training.push_back({scalar(orbit[i]), scalar(orbit[i+1]), lift(orbit[i][0]), orbit[i][1]});
    std::sort(training.begin(), training.end());
    const double lo = training.front()[0], hi = training.back()[0], span = hi - lo;
    if (span < .18) return result;
    const auto fit = [&](double u) -> std::optional<std::array<double, 3>> {
        const auto lower = std::lower_bound(training.begin(), training.end(), u - .10 * span,
            [](const auto& row, double x) { return row[0] < x; });
        double weight = 0, sx = 0, sxx = 0;
        std::array<double, 3> sy{}, sxy{};
        for (auto it = lower; it != training.end() && (*it)[0] < u + .10 * span; ++it) {
            const double x = ((*it)[0] - u) / span;
            const double w = std::max(0., 1 - std::abs(x) * 10);
            weight += w; sx += w*x; sxx += w*x*x;
            for (std::size_t j = 0; j < sy.size(); ++j) {
                sy[j] += w * (*it)[j+1]; sxy[j] += w*x * (*it)[j+1];
            }
        }
        const double determinant = weight * sxx - sx*sx;
        if (weight < 3 || determinant < 1e-5) return {};
        for (std::size_t j = 0; j < sy.size(); ++j) sy[j] = (sxx * sy[j] - sx * sxy[j]) / determinant;
        return sy;
    };
    double error = 0;
    std::size_t covered = 0;
    for (auto i = split; i + 1 < orbit.size(); ++i) {
        const auto predict = fit(scalar(orbit[i]));
        if (!predict) continue;
        const double delta = ((*predict)[0] - scalar(orbit[i+1])) / span;
        error += delta * delta;
        ++covered;
    }
    if (covered < (orbit.size() - split) * .85 || std::sqrt(error / covered) > .035) return result;
    constexpr int knots = 65;
    const auto coordinate = [&](int i) { return lo + span * i / (knots - 1); };
    std::array<std::optional<std::array<double, 3>>, knots> grid;
    for (int i = 0; i < knots; ++i) grid[i] = fit(coordinate(i));
    int fold = 0;
    double prominence = .075 * span;
    for (int i = 8; i < knots - 8; ++i) {
        if (!grid[i-6] || !grid[i-1] || !grid[i] || !grid[i+1] || !grid[i+6]) continue;
        const double value = (*grid[i])[0], before = (*grid[i-1])[0], after = (*grid[i+1])[0];
        if ((value - before) * (after - value) >= 0) continue;
        const double left = value - (*grid[i-6])[0], right = value - (*grid[i+6])[0];
        if (left * right <= 0 || std::min(std::abs(left), std::abs(right)) <= prominence) continue;
        prominence = std::min(std::abs(left), std::abs(right));
        fold = i;
    }
    if (!fold) return result;
    const core::StroboscopicSettings verify{192, {0}}, coarse{96, {0}};
    const auto seedAt = [&](double x) {
        const auto model = fit(x);
        return model ? State{(*model)[1], (*model)[2]} : State{};
    };
    // Locate the fold of the lifted full flow, not the jagged fitted samples.
    auto a = coordinate(fold-2), b = coordinate(fold+2);
    const auto derivative = [&](double u) {
        const double h = .002 * span;
        const auto s = seedAt(u), left = seedAt(u-h), right = seedAt(u+h);
        if (s.empty() || left.empty() || right.empty()) return missing;
        std::vector<double> jacobian;
        (void)core::stroboscopicMap(system, driver, coarse, s, &jacobian);
        return (jacobian[0] + mix*jacobian[2]) * (right[0]-left[0])
            + (jacobian[1] + mix*jacobian[3]) * (right[1]-left[1]);
    };
    double da = derivative(a);
    if (!(da * derivative(b) < 0)) return result;
    for (int i = 0; i < 12; ++i) {
        const double mid = (a+b)/2, dm = derivative(mid);
        if (!std::isfinite(dm)) return result;
        if (da * dm > 0) { a = mid; da = dm; } else b = mid;
    }
    const double critical = (a+b)/2;
    auto precise = seedAt(critical), rough = precise;
    auto left = seedAt(critical - .004 * span), right = seedAt(critical + .004 * span);
    if (precise.empty() || left.empty() || right.empty()) return result;
    for (auto& image : result) {
        precise = core::stroboscopicMap(system, driver, verify, precise);
        rough = core::stroboscopicMap(system, driver, coarse, rough);
        left = core::stroboscopicMap(system, driver, coarse, left);
        right = core::stroboscopicMap(system, driver, coarse, right);
        double near = 1e9;
        for (auto i = split; i < orbit.size(); ++i) near = std::min(near, distance(orbit[i], precise));
        if (near > .12 || distance(precise, rough) > 2e-4
            || std::max(distance(precise, left), distance(precise, right)) > .065) break;
        image = std::remainder(precise[0], tau);
    }
    return result;
}

std::mutex searchMutex;

std::size_t publish(const fs::path& file, const std::string& key, json::Value document) {
    std::error_code error;
    if (fs::exists(file, error)) {
        const auto saved = json::load(file.wstring());
        if (saved.at("settings_key").string() == key
            && saved.at("schema").string() == "dynsyslab.sweep-curves/v1"
            && !saved.at("curves").array().empty()) return saved.at("curves").array().size();
    }
    const auto count = std::as_const(document).at("curves").array().size();
    if (!count) return 0;
    auto temp = file;
    temp += ".find-curves.partial";
    {
        std::ofstream output(temp, std::ios::binary | std::ios::trunc);
        output << json::dump(document);
        output.close();
        if (!output) throw std::runtime_error("Could not write curve data.");
    }
    fs::rename(temp, file);
    return count;
}
} // namespace

json::Value findSweepCurves(const fs::path& root, const json::Value& request,
                           const core::ExecutionContext& execution) {
    execution.report({"preparing", "Preparing archived curve search"});
    std::lock_guard lock(searchMutex);
    const auto id = request.at("source").string();
    const auto database = root / "job_manager" / "state.sqlite";
    const auto plan = core::CampaignRegistry(database).plan(id);
    if (!plan || plan->kind != "bifurcation_sweep") throw std::invalid_argument("The sweep has no archived plan.");
    const auto job = json::parse(plan->planJson);
    const auto& campaign = job.at("campaign"), &section = campaign.at("sweep");
    const auto& axes = campaign.at("axes").array();
    const double wrap = section.at("wrap_period").number();
    if (job.at("system").at("name").string() != "nonlinear_pendulum" || axes.size() != 1
        || axes.front().at("path").string() != "system.driver.amplitude"
        || section.at("sampling").string() != "stroboscopic" || std::abs(wrap - tau) > 1e-8
        || section.at("value_component").number() != 0)
        throw std::invalid_argument("Curve search currently supports wrapped-angle pendulum amplitude sheets.");
    const auto folder = core::sweepDirectory(root, id);
    const auto status = json::load((folder / "status.json").wstring());
    const auto key = status.at("sweep").at("settings_key").string();
    if (key.empty()) throw std::invalid_argument("Wait for the first samples to publish on this sheet.");
    const auto& axis = axes.front();
    const auto& grid = axis.at("values").array();
    if (grid.size() < 2) throw std::invalid_argument("The sweep needs at least two amplitudes.");
    double first = std::min(grid.front().number(), grid.back().number());
    double last = std::max(grid.front().number(), grid.back().number());
    const double scale = axis.at("scale").number(1.0);
    const auto& spec = job.at("system");
    const auto system = core::createSystem(detail::jobSystemConfiguration(job));
    const auto& forcing = spec.at("driver");
    core::SinusoidalDriver driver{0, forcing.at("frequency_hz").number(),
        forcing.at("phase_radians").number(forcing.at("phase_rad").number())};
    if (!(driver.frequencyHz > 0)) throw std::invalid_argument("Curve search requires a positive drive frequency.");
    core::SweepPointIndex index(database);
    const auto sheetGeometry = [](json::Value description) {
        description.at("system").at("driver").object().erase("amplitude");
        auto& sampling = description.at("section").object();
        for (const auto* field : {"cycles_per_block", "transient", "segments"}) sampling.erase(field);
        return json::dump(Object{{"system", description.at("system")}, {"section", description.at("section")},
            {"axes", description.at("axes")}, {"time_coordinates", description.at("time").at("coordinate_system")}});
    };
    const auto groups = index.settingsGroups("nonlinear_pendulum");
    const auto anchor = std::find_if(groups.begin(), groups.end(), [&](const auto& group) { return group.settingsKey == key; });
    if (anchor == groups.end()) throw std::invalid_argument("Wait for the first samples to publish on this sheet.");
    const auto geometry = sheetGeometry(json::parse(anchor->descriptionJson));
    std::map<std::string, std::map<double, core::SweepPointRecord>> tracks;
    std::vector<std::string> compatibleGroups;
    for (const auto& group : groups) {
        if (sheetGeometry(json::parse(group.descriptionJson)) == geometry)
            compatibleGroups.push_back(group.settingsKey);
    }
    execution.report({"indexing", "Reading archived seed groups"});
    for (const auto& settings : compatibleGroups) {
        execution.checkpoint();
        for (auto row : index.bySettings(settings)) {
            if (row.branchKey == "solution_archive" || row.sampleCount < 4 || row.startIndex != 0) continue;
            auto& track = tracks[row.sweepId];
            track.try_emplace(row.coordinate, std::move(row));
        }
    }
    for (const auto& entry : tracks) {
        first = std::min(first, entry.second.begin()->first);
        last = std::max(last, entry.second.rbegin()->first);
    }
    const json::Value query = Object{{"schema", "dynsyslab.analytic-query/v1"}, {"operation", "periodic_curves"},
        {"system", spec}, {"settings_key", key}, {"angle_components", Array{0.0}}, {"amplitude_scale", scale},
        {"wrap_period", wrap}, {"value_component", 0.0}};
    Array pCurves, qCurves;
    std::size_t readOrbits = 0, detectedPeriods = 0, validatedImages = 0, rejectedReadsOrFits = 0;
    std::string firstError;
    std::set<std::pair<int, std::size_t>> attempted;
    const auto sampleStride = [](std::size_t size) { return std::max<std::size_t>(1, size / 240); };
    std::size_t scanned = 0, positions = 0;
    for (const auto& entry : tracks) {
        const auto size = entry.second.size();
        if (size >= 2) positions += (size - 1) / sampleStride(size) + 1;
    }
    const auto reportSearch = [&](std::string stage, std::string message) {
        execution.report({std::move(stage), std::move(message),
            positions ? double(scanned) / double(positions) : 0.0, scanned, positions});
    };
    for (const auto& entry : tracks) {
        const auto& track = entry.second;
        if (track.size() < 2) continue;
        std::string path;
        core::SweepChunkRecord chunk;
        std::vector<const core::SweepPointRecord*> rows;
        for (const auto& point : track) rows.push_back(&point.second);
        const std::size_t stride = sampleStride(rows.size());
        constexpr std::array<double, 4> mixes{-.8, 0, -.4, .4};
        std::array<std::array<Array, 6>, mixes.size()> curveX, curveY;
        const auto flush = [&](std::size_t mix, std::size_t order) {
            auto& x = curveX[mix][order];
            auto& y = curveY[mix][order];
            if (x.size() >= 2 && qCurves.size() < 150)
                qCurves.emplace_back(Object{{"label", "Q" + std::to_string(order+1)}, {"projection_mix", mixes[mix]},
                    {"x", std::move(x)}, {"y", std::move(y)}});
            x.clear();
            y.clear();
        };
        const auto flushAll = [&] {
            for (std::size_t mix = 0; mix < mixes.size(); ++mix)
                for (std::size_t order = 0; order < curveX[mix].size(); ++order) flush(mix, order);
        };
        for (std::size_t i = 0; i < rows.size(); i += stride, ++scanned) {
            reportSearch("searching", "Scanning archived candidate positions");
            const auto& row = *rows[i];
            const bool periodicProbe = i % (stride * 13) == 0 && attempted.size() < 26 && pCurves.size() < 140;
            if (!periodicProbe && (row.sampleCount < 180 || qCurves.size() >= 150)) continue;
            try {
                if (path != row.chunkPath) {
                    chunk = core::readSweepChunk(root / fs::u8path(row.chunkPath));
                    path = row.chunkPath;
                }
                const auto orbit = orbitOf(chunk, row.orbitRow);
                if (orbit.empty()) continue;
                ++readOrbits;
                const auto period = observedPeriod(orbit);
                if (period) ++detectedPeriods;
                if (periodicProbe && period && attempted.emplace(
                        int(12 * (row.coordinate-first)/(last-first)), period).second) {
                    auto fit = query;
                    const auto range = std::min(.13, (last-first)*.24);
                    fit.at("first") = std::max(first, row.coordinate-range);
                    fit.at("last") = std::min(last, row.coordinate+range);
                    fit.at("points") = 81.0;
                    fit.at("seed_at") = row.coordinate;
                    fit.at("period") = double(period);
                    fit.at("seeds") = Array{json::Value(Array{orbit.back()[0], orbit.back()[1]})};
                    auto continuation = execution;
                    continuation.progress = [&](const core::ExecutionProgress& stage) {
                        reportSearch("periodic", stage.message);
                    };
                    auto result = evaluatePeriodicCurvesRange(fit, &continuation);
                    for (auto& curve : result.at("curves").array()) {
                        curve.at("x") = result.at("x");
                        pCurves.push_back(std::move(curve));
                    }
                }
                if (orbit.size() < 180 || qCurves.size() >= 150) continue;
                driver.amplitude = row.coordinate * scale;
                for (std::size_t mix = 0; mix < mixes.size(); ++mix) {
                    reportSearch("critical", "Validating Q-curve projection " + std::to_string(mix + 1)
                        + "/" + std::to_string(mixes.size()));
                    const auto q = criticalImages(orbit, mixes[mix], *system, driver);
                    if (std::isfinite(q.front())) ++validatedImages;
                    for (std::size_t order = 0; order < q.size(); ++order) {
                        if (!std::isfinite(q[order])) continue;
                        auto& x = curveX[mix][order];
                        auto& y = curveY[mix][order];
                        // One unsupported sample need not break a smooth verified
                        // segment, but never join different projections or span a wide gap.
                        if (!y.empty() && (std::abs(std::remainder(q[order] - y.back().number(), tau)) > .13
                            || row.coordinate - x.back().number() > (last-first)/90)) flush(mix, order);
                        x.emplace_back(row.coordinate);
                        y.emplace_back(q[order]);
                    }
                }
            } catch (const core::ExecutionCancelled&) {
                throw;
            } catch (const std::exception& error) {
                ++rejectedReadsOrFits;
                if (firstError.empty()) firstError = error.what();
                flushAll();
            }
        }
        flushAll();
    }
    execution.report({"saving", "Saving the curve overlays"});
    const auto p = publish(folder / "sweep-curves.json", key, Object{{"schema", "dynsyslab.sweep-curves/v1"},
        {"settings_key", key}, {"kind", "periodic_curves"}, {"amplitude_scale", scale}, {"wrap_period", wrap},
        {"value_component", 0.0}, {"curves", std::move(pCurves)}});
    const auto q = publish(folder / "sweep-q-curves.json", key, Object{{"schema", "dynsyslab.sweep-curves/v1"},
        {"settings_key", key}, {"kind", "q_curves"}, {"curves", std::move(qCurves)}});
    return Object{{"p_series", double(p)}, {"q_series", double(q)}, {"checked_orbits", double(readOrbits)},
        {"closed_orbits", double(detectedPeriods)}, {"validated_critical_points", double(validatedImages)},
        {"failed_probes", double(rejectedReadsOrFits)}, {"first_failed_probe", firstError}};
}

json::Value findSweepCurves(const fs::path& root, const json::Value& request) {
    return findSweepCurves(root, request, {});
}
} // namespace dynsyslab::workflow
