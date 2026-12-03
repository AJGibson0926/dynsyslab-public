// What a derived series is and where it came from: its value space, forcing, inputs, states and units;
// recorded coordinate changes; pooled named observables; and the small data stages around them.
#include "../src/HankelShorthand.hpp"
#include "../src/PostprocessInternal.hpp"
#include "../src/SampledDomain.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/Extrema.hpp>
#include <dynsyslab/core/GridFieldArchive.hpp>
#include <dynsyslab/core/PCA.hpp>
#include <dynsyslab/workflow/Postprocess.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace {
namespace c = dynsyslab::core;
namespace wf = dynsyslab::workflow;
namespace pd = wf::postprocess_detail;
namespace json = c::json;
namespace fs = std::filesystem;
using O = json::Value::Object;
using A = json::Value::Array;

void require(bool condition, const std::string& what) {
    if (!condition) throw std::runtime_error(what);
}
template <class F> void refused(F&& f, const std::string& text, const std::string& what) {
    try { f(); } catch (const std::exception& error) {
        if (std::string(error.what()).find(text) != std::string::npos) return;
        throw std::runtime_error(what + ": unexpected error: " + error.what());
    }
    throw std::runtime_error(what + ": was accepted");
}

std::vector<fs::path> run(const std::vector<fs::path>& sources, const fs::path& root, A methods) {
    A list;
    for (const auto& s : sources) list.emplace_back(s.generic_u8string());
    const json::Value job = O{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "postprocess"}, {"label", "fixes"},
                              {"sources", list}, {"methods", std::move(methods)}};
    return wf::executePostprocess(job, root).archives;
}
fs::path one(const fs::path& source, const fs::path& root, const std::string& method, O settings) {
    return run({source}, root, A{O{{"name", method}, {"settings", std::move(settings)}}}).front();
}
fs::path change(const fs::path& source, const fs::path& root, O settings) { return one(source, root, "coordinate_transform", std::move(settings)); }
json::Value meta(const fs::path& path) { return json::parse(c::readNpz(path).metadataJson()); }
std::vector<double> array(const fs::path& path, const char* name) { return c::readNpz(path).at(name).doubles(); }

constexpr const char* kDuffing = R"("system":"duffing","system_preset":"double_well_reference","resolved_system_parameters":{"delta":0},"integration_form":"dimensionless")";

// A two-state Duffing-shaped record with optional inputs.
struct Spec { std::size_t n = 200; double dt = 0.05; std::string forcing = "free"; int inputs = 0; bool jitter = false; double scale = 1; std::string extra; };
fs::path record(const fs::path& root, const std::string& name, const Spec& s = {}) {
    std::vector<double> t, x, u;
    for (std::size_t k = 0; k < s.n; ++k) {
        t.push_back(s.dt * (double(k) + (s.jitter && k % 2 ? 0.2 : 0.0)));
        x.push_back(s.scale * (1 + 0.3 * std::cos(1.3 * t.back())));
        x.push_back(-s.scale * 0.39 * std::sin(1.3 * t.back()));
        u.push_back(0.2 * std::sin(0.7 * t.back()));
    }
    c::NpzRecord r;
    r.arrays["time"] = c::NpyArray::fromDoubles({s.n}, t);
    r.arrays["values"] = c::NpyArray::fromDoubles({s.n, 2}, x);
    if (s.inputs == 1) r.arrays["control_values"] = c::NpyArray::fromDoubles({s.n, 1}, u);
    if (s.inputs == 2) {
        u.pop_back();
        for (std::size_t k = 0; k < u.size(); ++k) u[k] = double(k / 10 + 1);  // held over ten steps
        r.arrays["control_interval_values"] = c::NpyArray::fromDoubles({s.n - 1, 1}, u);
    }
    r.arrays["metadata_json"] = c::NpyArray::fromString(std::string("{") + kDuffing + ",\"label\":\"r\",\"forcing_type\":\"" + s.forcing + "\"" + s.extra + "}");
    const auto path = root / (name + ".npz");
    c::writeNpzAtomic(path, r);
    return path;
}

void derivedSeries(const fs::path& root) {
    const auto source = record(root, "solve");
    const auto pairs = one(source, root, "delay_pairs", {{"channel", 0.0}, {"lags", A{0.0}}});
    // Two columns of a two-state system, but not its state.
    const auto info = meta(pairs);
    require(info.at("coordinate_names").array()[1].string() == "position_secant" && !pd::isStateRecord(info), "delay pairs name their own columns");
    refused([&] { change(pairs, root, {{"kind", "observable"}, {"observable", "force"}}); }, "physical state", "an observable of delay pairs");
    refused([&] { change(pairs, root, {{"kind", "identity"}, {"system_derivatives", true}}); }, "physical-state", "exact rates of delay pairs");
    // An archive written before delay_pairs recorded a value space.
    auto old = c::readNpz(pairs);
    auto oldMeta = info;
    for (const char* key : {"coordinate_names", "coordinate_provider", "value_space"}) oldMeta.object().erase(key);
    old.arrays["metadata_json"] = c::NpyArray::fromString(json::dump(oldMeta));
    c::writeNpzAtomic(root / "old-pairs.npz", old);
    refused([&] { change(root / "old-pairs.npz", root, {{"kind", "observable"}, {"observable", "force"}}); }, "physical state", "an older delay pair archive");
    refused([&] { one(record(root, "jitter", {60, 0.05, "free", 0, true}), root, "delay_pairs", {{"lags", A{0.0}}}); }, "uniform", "secants on an uneven clock");
    // The states behind it are the solve's.
    const auto loaded = pd::loadSource(pairs);
    const auto states = pd::statesAtSamples(loaded.record, loaded.time());
    require(states && states->values.size() == loaded.samples() * 2 && states->values[0] == array(source, "values")[2], "states behind a derived series");

    // Forcing survives, and with it the refusal to fit free dynamics.
    const auto forced = record(root, "forced", {200, 0.05, "forced", 1});
    const auto forcedPairs = one(forced, root, "delay_pairs", {{"lags", A{0.0}}});
    require(meta(forcedPairs).at("forcing_type").string() == "forced" && c::readNpz(forcedPairs).contains("control_values"), "forcing and inputs carried");
    refused([&] { one(forcedPairs, root, "hdmd", {{"matrix_size", 20.0}, {"sampling_window", 5.0}}); }, "forced", "hdmd on pairs of a forced record");

    // Delay consistency.
    O zero{{"lags", A{0.0}}};
    refused([&] { one(pairs, root, "delay_consistency", zero); }, "delayed tap", "no delayed tap");
    auto shifted = c::readNpz(pairs);
    auto clock = shifted.at("time").doubles();
    for (auto& t : clock) t += 0.5;
    shifted.arrays["time"] = c::NpyArray::fromDoubles({clock.size()}, clock);
    c::writeNpzAtomic(root / "shifted.npz", shifted);
    const auto two = one(source, root, "delay_pairs", {{"lags", A{0.0, 4.0}}});
    auto twoShifted = c::readNpz(two);
    auto twoClock = twoShifted.at("time").doubles();
    for (auto& t : twoClock) t += 0.5;
    twoShifted.arrays["time"] = c::NpyArray::fromDoubles({twoClock.size()}, twoClock);
    c::writeNpzAtomic(root / "two-shifted.npz", twoShifted);
    refused([&] { one(two, root, "delay_consistency", {{"lags", A{0.0, 0.2}}, {"reference", (root / "two-shifted.npz").generic_u8string()}}); },
            "other times", "a reference on another clock");
}

void chainsAndClocks(const fs::path& root) {
    const auto source = record(root, "chain-solve");
    const auto x = array(source, "values");
    // force -> taps of force: the states are the solve's, not the force.
    const auto taps = change(source, root, {{"kind", "chain"}, {"names", A{"a", "b"}},
        {"steps", A{O{{"kind", "observable"}, {"observable", "force"}}, O{{"kind", "delay_taps"}, {"lag_samples", A{0.0, 3.0}}}}}});
    const auto loaded = pd::loadSource(taps);
    require(loaded.record.stateSource && fs::equivalent(fs::u8path(loaded.record.stateSource->path), source), "a chain's state source is the solve");
    const auto states = pd::statesAtSamples(loaded.record, {loaded.time()[0]});
    require(states && states->dimension == 2 && states->values[0] == x[6] && states->values[1] == x[7], "states at a chained record's samples");
    const auto info = meta(taps);
    require(info.at("coordinate_names").array()[0].string() == "a", "chain names are the last step's");
    require(info.at("coordinate_provider").string() == "causal-history" && !info.at("coordinate_transform_identity").string().empty()
        && std::abs(info.at("history_span").number() - 0.15) < 1e-12 && info.at("warmup_samples").number() == 3, "delay taps are an identified history map");

    // A resampled solve is a record of states at its own times: H-DMD runs on it.
    const auto resampled = change(source, root, {{"kind", "resample"}, {"time_step", 0.033}});
    require(pd::isStateRecord(meta(resampled)), "a resampled solve stays physical");
    (void)one(resampled, root, "hdmd", {{"observables", A{0.0}}, {"matrix_size", 60.0}, {"sampling_window", 6.0}, {"rank", 2.0}});
    const auto longer = one(source, root, "prehistory", {{"duration", 1.0}});
    (void)one(longer, root, "hdmd", {{"observables", A{0.0}}, {"matrix_size", 60.0}, {"sampling_window", 6.0}, {"rank", 2.0}});
    // Coordinates on new times have no states: their own samples still serve as the domain.
    const auto force = change(source, root, {{"kind", "observable"}, {"observable", "force"}});
    const auto forceResampled = change(force, root, {{"kind", "resample"}, {"time_step", 0.033}, {"names", A{"f"}}});
    (void)one(forceResampled, root, "hdmd", {{"observables", A{0.0}}, {"matrix_size", 60.0}, {"sampling_window", 6.0}, {"rank", 2.0}, {"interpolation_domain", "input"}});
    const auto renamed = meta(change(taps, root, {{"kind", "resample"}, {"time_step", 0.033}, {"names", A{"p", "q"}}}));
    require(renamed.at("coordinate_provider").string() == "causal-history" && renamed.at("coordinate_transform_identity").string() == info.at("coordinate_transform_identity").string()
        && renamed.at("coordinate_names").array()[0].string() == "p", "renaming resampled coordinates keeps what they are");

    refused([&] { change(source, root, {{"kind", "identity"}, {"names", A{"only"}}}); }, "one entry per coordinate", "a wrong number of names");
    for (const char* kind : {"resample", "delay_taps", "measured_derivatives"})
        refused([&] { change(source, root, {{"kind", kind}, {"time_step", 0.1}, {"lags", A{0.0}}, {"columns", A{0.0}}, {"system_derivatives", true}}); },
                "system_derivatives", std::string("exact rates of ") + kind);
    const auto column = change(source, root, {{"kind", "columns"}, {"columns", A{"state_1"}}, {"system_derivatives", true}});
    require(array(column, "coordinate_derivatives").size() == 200 && meta(column).at("derivative_evidence").string() == "system-rhs/chain-rule",
            "a column of the state with its exact rate");
    require(array(column, "coordinate_derivatives")[0] != 0 && array(column, "values")[4] == x[9], "the named column");
    refused([&] { change(source, root, {{"kind", "delay_taps"}, {"lags", A{0.0}}, {"columns", A{"nothing"}}}); }, "not a column", "an unknown column");
    require(array(change(source, root, {{"kind", "delay_taps"}, {"lags", A{0.0}}, {"columns", A{"velocity"}}}), "values")[1] == x[3], "a tap of a named column");

    // Inputs follow the clock.
    const auto forced = record(root, "forced-inputs", {200, 0.05, "forced", 1});
    const auto moved = change(forced, root, {{"kind", "resample"}, {"time_step", 0.1}});
    require(std::abs(array(moved, "control_values")[7] - array(forced, "control_values")[14]) < 1e-15, "resampled inputs");
    const auto held = record(root, "held-inputs", {201, 0.05, "forced", 2});
    require(array(change(held, root, {{"kind", "identity"}}), "control_interval_values").size() == 200, "held inputs carried");
    require(array(change(held, root, {{"kind", "resample"}, {"time_step", 0.25}}), "control_interval_values")[3] == 2, "inputs held over longer steps");
    const auto dropped = change(held, root, {{"kind", "resample"}, {"time_step", 0.3}});
    require(!c::readNpz(dropped).contains("control_interval_values") && !meta(dropped).at("inputs_not_carried").string().empty(), "a changing held input is not averaged");
    (void)one(moved, root, "dmdc", {{"rank", 2.0}});

    // Measured signals.
    auto signal = c::readNpz(source);
    std::vector<double> y(200);
    for (std::size_t k = 0; k < 200; ++k) y[k] = std::sin(0.1 * double(k));
    signal.arrays["sensor"] = c::NpyArray::fromDoubles({200, 1}, y);
    c::writeNpzAtomic(root / "sensor.npz", signal);
    const auto integral = change(root / "sensor.npz", root, {{"kind", "window_integral"}, {"measurement_array", "sensor"}, {"window_duration", 1.0}});
    const auto carried = c::readNpz(integral);
    require(carried.at("source_states").shape[1] == 2 && carried.at("source_states").doubles()[1] == x[2 * 20 + 1], "the states of a measured signal are the solve's");

    // A replayed record checks every archive it was computed from.
    auto basis = change(source, root, {{"kind", "history"}, {"measurement", "force"}, {"delays", 8.0}, {"hankel_rank", 2.0}, {"coordinate_rank", 2.0}});
    const auto basisPath = fs::u8path(meta(basis).at("coordinate_transform_archive").string());
    const auto copy = root / "basis-copy.npz";
    fs::copy_file(basisPath, copy);
    const auto applied = change(source, root, {{"kind", "history"}, {"measurement", "force"}, {"transform_archive", copy.generic_u8string()}});
    (void)c::readNpz(applied);
    auto edited = c::readNpz(copy);
    auto left = edited.at("left_singular_vectors").doubles();
    for (auto& v : left) v = -v;
    edited.arrays["left_singular_vectors"] = c::NpyArray::fromDoubles(edited.at("left_singular_vectors").shape, left);
    c::writeNpzAtomic(copy, edited);
    refused([&] { (void)c::readNpz(applied); }, "changed since", "a changed basis");
    // A record written before inputs were listed still replays.
    auto older = c::readNpzStored(force);
    auto olderMeta = json::parse(older.metadataJson());
    olderMeta.at("recorded_archive").object().erase("inputs");
    olderMeta.at("recorded_archive").at("settings").object()["names"] = A{"too", "many"};
    older.arrays["metadata_json"] = c::NpyArray::fromString(json::dump(olderMeta));
    c::writeNpzAtomic(root / "older.npz", older);
    require(array(root / "older.npz", "values") == array(force, "values"), "an earlier coordinate record");

    refused([&] { one(forced, root, "prehistory", {{"duration", 1.0}}); }, "forced", "a free past of a forced record");
    refused([&] { one(change(source, root, {{"kind", "identity"}}), root, "prehistory", {{"duration", 1.0}}); }, "physical state", "a past of coordinates");
}

void shorthand(const fs::path& root) {
    const auto a = record(root, "pool-a"), b = record(root, "pool-b", {200, 0.05, "free", 0, false, 1.1});
    const json::Value fit = O{{"name", "hdmd"}, {"settings", O{{"observables", A{"force"}}, {"matrix_size", 60.0}, {"sampling_window", 6.0},
        {"rank", 2.0}, {"additional_sources", A{b.generic_u8string()}}}}};
    json::Value job = O{{"sources", A{a.generic_u8string()}}, {"methods", A{fit}}};
    const auto expanded = pd::expandHankelCoordinateShorthand(job);
    const auto& stages = expanded.at("methods").array();
    require(stages.size() == 2 && !stages[1].at("settings").at("additional_coordinates").isNull(), "the pooled members need the change too");
    const auto members = pd::transformPooledMembers(stages[1].at("settings"), root, "pool");
    require(members.objects.size() == 1 && members.settings.at("additional_coordinates").isNull(), "one member transformed");
    const auto member = members.settings.at("additional_sources").array()[0].string();
    require(meta(fs::u8path(member)).at("coordinate_names").array()[0].string() == "force", "the member holds the lead's channel");

    // End to end: one fit over both records.
    const auto pooled = run({a, b}, root, A{O{{"name", "hdmd"}, {"settings", O{{"pool", true}, {"observables", A{"force"}}, {"matrix_size", 60.0},
        {"sampling_window", 6.0}, {"rank", 2.0}}}}});
    require(c::dataObjectKind(c::readNpz(pooled.back()).metadataJson()) == "krom", "a pooled fit of a named observable");

    // A later use_previous_output reads the job's own change, not the inserted one.
    job.at("methods") = A{O{{"name", "coordinate_transform"}, {"settings", O{{"kind", "columns"}, {"columns", A{0.0}}}}},
                          O{{"name", "hdmd"}, {"settings", O{{"observables", A{"force"}}}}},
                          O{{"name", "dmd"}, {"settings", O{{"use_previous_output", true}}}}};
    const auto mixed = pd::expandHankelCoordinateShorthand(job).at("methods").array();
    require(mixed.size() == 5 && mixed[3].at("settings").at("kind").string() == "columns" && mixed[4].at("name").string() == "dmd", "the explicit change is in effect again");

    // Sources must read the same way.
    const auto stored = change(b, root, {{"kind", "channels"}, {"channels", A{"force"}}});
    json::Value both = O{{"sources", A{a.generic_u8string(), stored.generic_u8string()}}, {"methods", A{O{{"name", "hdmd"}, {"settings", O{{"observables", A{"force"}}}}}}}};
    refused([&] { pd::expandHankelCoordinateShorthand(both); }, "only some of the sources", "sources with different columns");
}

void decompositions(const fs::path& root) {
    const auto source = record(root, "pca");
    const auto x = array(source, "values");
    const auto pod = c::readNpz(one(source, root, "pod", {{"amplitude_queries", A{json::Value(A{3.0, -2.0})}}}));
    const auto mean = pod.at("mean").doubles(), v = pod.at("components").doubles();
    const auto phi = pod.at("pod_amplitude_queries").doubles(), back = pod.at("pod_reconstruction_queries").doubles();
    require(std::abs(phi[0] - ((3 - mean[0]) * v[0] + (-2 - mean[1]) * v[1])) < 1e-12 && std::abs(back[0] - 3) < 1e-12 && std::abs(back[1] + 2) < 1e-12,
            "amplitudes are the linear map, also off the data");
    refused([&] { one(source, root, "pca", {{"center", false}}); }, "centers", "an uncentered pca");
    require(meta(one(source, root, "svd", {})).at("explained_ratio_of").string() == "energy", "uncentered ratios are energy");
    std::vector<double> cloud;
    for (int k = 0; k < 60; ++k) for (int j = 0; j < 3; ++j) cloud.push_back(std::sin(1.7 * k * (j + 1) + j) * (3 - j) + 0.4 * std::cos(0.9 * k));
    c::BaggedPCAOptions options;
    options.bags = 4; options.seed = 5;
    const auto bagged = c::baggedPrincipalComponentAnalysis(cloud, 60, 3, options).decomposition;
    for (std::size_t i = 0; i < bagged.rank; ++i) {
        double size = 0;
        for (std::size_t k = 0; k < 60; ++k) size += bagged.scores[k * bagged.rank + i] * bagged.scores[k * bagged.rank + i];
        require(std::abs(std::sqrt(size) - bagged.singularValues[i]) < 1e-9, "singular values of the scores");
        for (std::size_t j = 0; j <= i; ++j) {
            double dot = 0;
            for (std::size_t k = 0; k < 3; ++k) dot += bagged.components[i * 3 + k] * bagged.components[j * 3 + k];
            require(std::abs(dot - (i == j ? 1 : 0)) < 1e-10, "bagged components are orthonormal");
        }
    }
    require(array(one(source, root, "bagged_pca", {{"bags", 3.0}}), "components") == array(one(source, root, "bagged_pca", {{"bags", 3.0}}), "components"),
            "bagged_pca is reproducible by default");
    const auto robust = one(source, root, "robust_pca", {{"max_iterations", 20.0}});
    require(c::dataObjectKind(c::readNpz(robust).metadataJson()) == "time_series" && c::readNpz(robust).contains("values") && !pd::isStateRecord(meta(robust)),
            "a denoised record is a time series, not the state");
}

void tablesAndFields(const fs::path& root) {
    require(c::postTransientMaxima(std::vector<double>(40, 2.0), 0.5).empty(), "a constant tail has no maximum");
    require(c::postTransientMaxima({0, 0, 1, 1, 1, 0, 2, 2, 3, 1}, 1.0).size() == 2, "a plateau is one maximum, a shoulder none");
    const auto source = record(root, "table");
    const auto forced = record(root, "table-forced", {200, 0.05, "forced", 1});
    auto constant = c::readNpz(source);
    constant.arrays["values"] = c::NpyArray::fromDoubles({200, 2}, std::vector<double>(400, 1.0));
    c::writeNpzAtomic(root / "rest.npz", constant);
    const auto points = run({root / "rest.npz"}, root, A{O{{"name", "bifurcation_points"}, {"settings",
        O{{"runs", A{O{{"archive", (root / "rest.npz").generic_u8string()}, {"parameter", 1.0}}}}}}}}).front();
    require(array(points, "maximum").size() == 1 && array(points, "settled")[0] == 1 && meta(points).at("method").string() == "bifurcation_points", "a settled run is one marked point");

    // minus with its own operation; diff per the clock the column was put onto; unequal clocks refused.
    const auto fine = record(root, "fine", {399, 0.025});
    const auto table = run({source}, root, A{O{{"name", "figure_dataset"}, {"settings", O{
        {"inputs", O{{"run", source.generic_u8string()}, {"fine", fine.generic_u8string()}}},
        {"arrays", A{
            O{{"name", "gap"}, {"from", "run"}, {"array", "values"}, {"column", 0.0}, {"operation", "difference"},
              {"minus", O{{"from", "run"}, {"array", "values"}, {"columns", A{0.0, 1.0}}, {"operation", "norm"}}}},
            O{{"name", "slope"}, {"from", "run"}, {"array", "values"}, {"column", 0.0}, {"onto", O{{"from", "fine"}, {"array", "time"}}},
              {"operation", "diff"}, {"per_time", true}}}}}}}}).front();
    const auto x = array(source, "values");
    require(std::abs(array(table, "gap")[5] - (x[10] - std::hypot(x[10], x[11]))) < 1e-14, "minus keeps its operation");
    require(std::abs(array(table, "slope")[100] - (x[102] - x[100]) / 0.05) < 1e-9, "diff per time on the new clock");
    const auto late = record(root, "late", {200, 0.05});
    auto moved = c::readNpz(late);
    auto clock = moved.at("time").doubles();
    for (auto& t : clock) t += 0.01;
    moved.arrays["time"] = c::NpyArray::fromDoubles({200}, clock);
    c::writeNpzAtomic(late, moved);
    refused([&] { run({source}, root, A{O{{"name", "figure_dataset"}, {"settings", O{{"inputs", O{{"run", source.generic_u8string()}, {"late", late.generic_u8string()}}},
        {"arrays", A{O{{"name", "d"}, {"from", "run"}, {"array", "values"}, {"operation", "difference"}, {"minus", O{{"from", "late"}, {"array", "values"}}}}}}}}}}); },
        "different times", "a difference of two clocks");

    // Fields.
    const auto field = one(source, root, "domain_field", {{"function", O{{"observable", "force"}}},
        {"domain", O{{"lower", A{-1.0, -1.0}}, {"upper", A{1.0, 1.0}}, {"points", A{7.0, 5.0}}}}});
    require(c::readGridFieldArchive(c::readNpz(field)).frames.front().grid.size() == 35, "points per axis");
    (void)one(source, root, "domain_field", {{"operation", "fold_set"}, {"map", O{{"expression", A{"position", "velocity^3"}}}},
        {"domain", O{{"lower", A{-1.0, -1.0}}, {"upper", A{1.0, 1.0}}, {"points", 5.0}}}});
    refused([&] { one(one(source, root, "delay_pairs", {{"lags", A{0.0}}}), root, "domain_field", {{"function", O{{"observable", "force"}}}}); },
            "other coordinates", "a field over delay pairs");
    auto later = c::readNpz(source);
    auto t = later.at("time").doubles();
    for (auto& v : t) v += 3;
    later.arrays["time"] = c::NpyArray::fromDoubles({200}, t);
    c::writeNpzAtomic(root / "later.npz", later);
    const O box{{"lower", A{-1.0, -1.0}}, {"upper", A{1.0, 1.0}}, {"points", 5.0}};
    const auto ftle = meta(one(root / "later.npz", root, "ftle", {{"domain", box}, {"integration_time", 0.5}, {"directions", "forward"}, {"lcs", O{{"enabled", false}}}}));
    require(ftle.at("initial_time").number() == 3 && ftle.at("ftle").array().size() == 1, "ftle starts at the record's start, in one direction");
    refused([&] { one(forced, root, "ftle", {{"domain", box}, {"integration_time", 0.5}}); }, "controlled", "ftle of a controlled record");

    // The derivative benchmark.
    const O noise{{"label", "none"}, {"kind", "white"}, {"level", 0.0}};
    const auto bench = one(source, root, "derivative_benchmark", {{"observable", "position"}, {"reference_derivative", "velocity"}, {"noises", A{noise}},
        {"methods", A{O{{"label", "bad"}, {"method", "savitzky_golay"}}}}, {"trace_window", A{1.0, 2.0}}});
    const auto best = json::parse(c::readNpz(bench).at("best_json").string());
    require(best.array()[0].at("derivative_error").isNull() && std::isnan(array(bench, "trace_derivative")[0]), "a failed differentiator has no trace");
    refused([&] { one(change(source, root, {{"kind", "columns"}, {"columns", A{0.0}}}), root, "derivative_benchmark", {{"observable", "position"},
        {"reference_derivative", "velocity"}, {"noises", A{noise}}, {"methods", A{O{{"method", "savitzky_golay"}}}}}); }, "full state", "a benchmark of a narrower record");

    // The reference signal is a time series of targets.
    const auto target = run({source}, root, A{O{{"name", "reference_signal"}, {"settings", O{{"target", O{{"kind", "constant"}, {"state", A{1.0, 0.0}}}},
        {"clock", O{{"array", "time"}}}}}}}).front();
    require(array(target, "values") == array(target, "target_values") && !pd::isStateRecord(meta(target)), "the target series loads, as a target");
    refused([&] { run({source, forced}, root, A{O{{"name", "reference_signal"}, {"settings", O{{"target", O{{"kind", "constant"}, {"state", A{1.0, 0.0}}}},
        {"clock", O{{"array", "time"}}}}}}}); }, "one source", "a second source");
}

void receivers(const fs::path& root) {
    std::vector<double> t, x;
    for (std::size_t k = 0; k < 400; ++k) {
        t.push_back(0.005 * double(k));
        x.push_back(1 + 0.1 * std::cos(6 * t.back()));
        x.push_back(-0.6 * std::sin(6 * t.back()));
    }
    const auto write = [&](const std::string& name, double shift, const std::string& coordinates = "dimensionless") {
        auto states = x;
        for (std::size_t k = 0; k < 400; ++k) states[2 * k] += shift;
        c::NpzRecord r;
        r.arrays["time"] = c::NpyArray::fromDoubles({400}, t);
        r.arrays["values"] = c::NpyArray::fromDoubles({400, 2}, states);
        r.arrays["metadata_json"] = c::NpyArray::fromString(R"({"system":"rpe","archive_coordinate_system":")" + coordinates + R"(","forcing_type":"free"})");
        const auto path = root / (name + ".npz");
        c::writeNpzAtomic(path, r);
        return path;
    };
    const auto features = [&](const fs::path& source, double y) {
        return one(source, root, "receiver_signals", {{"receivers", A{A{0.005, 0.0, 0.0}, A{0.0, y, 0.0}}}, {"stride", 2.0}});
    };
    const auto a = features(write("rec-a", 0), 0.006), b = features(write("rec-b", 0.02), 0.006), other = features(write("rec-c", 0.03), 0.007);
    require(!pd::isStateRecord(meta(a)) && meta(a).at("forcing_type").string() == "free", "pressures are not states");
    refused([&] { change(a, root, {{"kind", "observable"}, {"observable", "echo_jet2"}}); }, "physical state", "an observable of two pressures");
    refused([&] { one(a, root, "receiver_signals", {{"receivers", A{json::Value(A{0.005, 0.0, 0.0})}}}); }, "other coordinates", "receivers of pressures");
    refused([&] { one(write("rec-d", 0), root, "receiver_signals", {{"receivers", A{json::Value(A{0.005, 0.0, 0.0})}}, {"stride", 1.5}}); }, "whole", "a fractional stride");
    (void)one(a, root, "state_readout", {{"mode", "linear"}, {"equilibrium", A{1.0, 0.0}}});  // needs no training
    refused([&] { one(a, root, "state_readout", {{"mode", "linear"}, {"equilibrium", A{1.2, 0.0}}}); }, "equilibrium", "a point that is not an equilibrium");
    refused([&] { one(a, root, "state_readout", {{"training", A{other.generic_u8string()}}}); }, "other receivers", "training from other receivers");
    const auto estimate = one(a, root, "state_readout", {{"training", A{b.generic_u8string()}}, {"neighbors", 3.0}});
    const auto loaded = pd::loadSource(estimate);
    require(!pd::isStateRecord(loaded) && loaded.record.stateSource && loaded.record.stateSource->path.find("rec-a") != std::string::npos
        && loaded.record.stateSource->path.find("receiver") == std::string::npos, "the states behind an estimate are the solve's");
    refused([&] { one(estimate, root, "ring_errors", {{"role", "system"}}); }, "reserved", "a role that would replace provenance");
    // Fewer than two maxima: the pooled scores only.
    auto brief = c::readNpz(estimate);
    brief.arrays["ring_bounds"] = c::NpyArray::fromDoubles({1}, std::vector<double>{0.5});
    c::writeNpzAtomic(root / "brief.npz", brief);
    require(meta(one(root / "brief.npz", root, "ring_errors", {{"center", A{1.0, 0.0}}})).at("validation").at("rings").number() == 0, "a record shorter than a ring");

    // Units: the clock of a measured array in a dimensional archive is the model's.
    c::SystemConfiguration configuration;
    configuration.identifier = "rpe";
    const auto system = c::createSystem(configuration);
    const auto scale = system->coordinates();
    auto dimensional = c::readNpz(write("rec-si", 0, "dimensional"));
    auto seconds = t, states = x;
    for (auto& v : seconds) v *= scale.secondsPerModelTime;
    for (std::size_t k = 0; k < 400; ++k) for (std::size_t j = 0; j < 2; ++j) states[2 * k + j] *= scale.physicalStatePerModelState[j];
    dimensional.arrays["time"] = c::NpyArray::fromDoubles({400}, seconds);
    dimensional.arrays["values"] = c::NpyArray::fromDoubles({400, 2}, states);
    dimensional.arrays["sensor"] = c::NpyArray::fromDoubles({400}, t);
    c::writeNpzAtomic(root / "rec-si.npz", dimensional);
    const auto integral = c::readNpz(change(root / "rec-si.npz", root, {{"kind", "window_integral"}, {"measurement_array", "sensor"}, {"window_duration", 0.5}}));
    require(std::abs(integral.at("time").doubles().back() - t.back()) < 1e-9 && std::abs(integral.at("source_states").doubles()[0] - x[200]) < 1e-9,
            "a measured array's clock and states are in model units");
    const auto audit = one(root / "rec-si.npz", root, "clock_audit", {{"reference", write("rec-model", 0).generic_u8string()}});
    require(array(audit, "max_abs")[0] < 1e-9, "a dimensional record against a model-unit reference");
    auto broken = c::readNpz(root / "rec-si.npz");
    broken.arrays["metadata_json"] = c::NpyArray::fromString(R"({"system":"rpe","resolved_system_parameters":{"equilibrium_radius_m":-1},"archive_coordinate_system":"dimensional"})");
    c::writeNpzAtomic(root / "broken.npz", broken);
    refused([&] { pd::loadSource(root / "broken.npz"); }, "cannot be built", "a dimensional record of an invalid system");
}

}  // namespace

int main() {
    fs::path root;
    try {
        root = fs::temp_directory_path() / ("dynsyslab-coordinate-fixes-" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
        int section = 0;
        for (auto* test : {derivedSeries, chainsAndClocks, shorthand, decompositions, tablesAndFields, receivers}) {
            const auto folder = root / std::to_string(section++);
            fs::create_directories(folder);
            test(folder);
        }
        fs::remove_all(root);
        std::cout << "coordinate fixes tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        std::error_code ignored;
        if (!root.empty()) fs::remove_all(root, ignored);
        return 1;
    }
}
