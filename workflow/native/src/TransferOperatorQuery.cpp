// Analytic query operation "transfer_operator": the transfer (Perron-Frobenius) operator of a map on one or more explicitly
// chosen function spaces, its leading eigenvalues with densities and Koopman eigenfunctions, the essential spectral radius
// of each space with the eigenvalues inside it flagged, stability under refinement and noise, residuals and
// pseudospectra in the space's norm; Ruelle-Pollicott resonances from periodic orbits (cycle expansion) cross-checked
// against the discretization; and the L^2 Koopman view by ResDMD (core::fitKoopmanSpectral, Colbrook & Townsend 2024).
// core/TransferOperator.hpp; docs/architecture/TRANSFER_OPERATORS.md.
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"transfer_operator",
//  "map":{"name":"blaschke_circle","parameters":{"r":0.5,"alpha":0.7}},        (or a period map, below)
//  "spaces":[{"kind":"analytic","radius":0.05},{"kind":"l2"}],                  (or "space":{...}; kind bv, analytic, ck,
//                                                                                l2, sobolev, anisotropic; order, radius,
//                                                                                geometry interval|circle)
//  "size":32, "refine":1.5, "noise":0.001, "eigenvalues":16, "vectors":4, "samples":16, "tolerance":0.001,
//  "pseudospectrum":{"box":[-1.2,1.2,-1.2,1.2], "points":31},
//  "cycle_expansion":{"max_period":10}, "resdmd":{"degree":24, "samples":2000}}
// A stroboscopic period map instead of "map": "system":{"name","parameters","driver":{...}} as in stroboscopic_map, with
// "box":[x0,x1,y0,y1], "angle_x":true, "steps_per_period":128, "threads":2 (at most 2); its spaces must be bv (2-D Ulam).
// -> dynsyslab.transfer-operator/v1
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/KoopmanSpectralAnalysis.hpp>
#include <dynsyslab/core/TransferOperator.hpp>

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <thread>
#include <variant>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;

namespace {
using cplx = std::complex<double>;

json::Value numbers(const std::vector<double>& v) {
    json::Value::Array a;
    for (const double x : v) a.push_back(std::isfinite(x) ? json::Value(x) : json::Value());
    return a;
}
json::Value complexes(const std::vector<cplx>& v) {
    std::vector<double> re, im;
    for (const auto z : v) { re.push_back(z.real()); im.push_back(z.imag()); }
    return json::Value::Object{{"real", numbers(re)}, {"imag", numbers(im)}};
}

c::FunctionSpace spaceFrom(const json::Value& s) {
    c::FunctionSpace space{s.at("kind").string("bv"), s.at("order").number(0), s.at("radius").number(0), s.at("geometry").string()};
    (void)c::functionSpaceLabel(space);
    return space;
}

// A stroboscopic period map of a driven system as a planar TransferMap (2-D Ulam), integrated in parallel.
struct PeriodMap {
    std::vector<std::unique_ptr<c::ODESystem>> systems;
    c::TransferMap map;
};
std::shared_ptr<PeriodMap> periodMap(const json::Value& request) {
    const auto& spec = request.at("system");
    c::SystemConfiguration config;
    config.identifier = spec.at("name").string(spec.at("identifier").string());
    config.preset = spec.at("preset").string();
    for (const auto& p : spec.at("parameters").object()) config.parameters[p.first] = p.second.number();
    const auto& driver = spec.at("driver");
    const c::SinusoidalDriver drive{driver.at("amplitude").number(), driver.at("frequency_hz").number(), driver.at("phase_radians").number(0)};
    c::StroboscopicSettings settings;
    settings.stepsPerPeriod = std::size_t(request.at("steps_per_period").number(jobDefault("transfer-operator.steps_per_period")));
    const bool angle = request.at("angle_x").boolean(true);
    if (angle) settings.angles.push_back(0);
    const auto threads = std::size_t(std::clamp(request.at("threads").number(jobDefault("transfer-operator.threads")), 1.0, 2.0));
    auto out = std::make_shared<PeriodMap>();
    for (std::size_t i = 0; i < threads; ++i) out->systems.push_back(c::createSystem(config));
    if (out->systems.front()->descriptor().stateDimension != 2) throw std::invalid_argument("transfer_operator: the period map must be planar");
    const auto& box = request.at("box").array();
    if (box.size() != 4) throw std::invalid_argument("transfer_operator: a period map needs \"box\":[x0,x1,y0,y1]");
    auto& m = out->map;
    m.name = config.identifier; m.kind = "plane"; m.label = "period map of " + config.identifier;
    m.reference = "stroboscopic map (Guckenheimer & Holmes 1983, sec. 1.5), fixed-step DOP853";
    m.box = {box[0].number(), box[1].number(), box[2].number(), box[3].number()};
    m.wrapX = angle;
    for (const auto& [k, v] : config.parameters) m.parameters[k] = v;
    m.parameters["amplitude"] = drive.amplitude;
    std::vector<const c::ODESystem*> workers;
    for (const auto& s : out->systems) workers.push_back(s.get());
    m.batch = [workers, drive, settings](const std::vector<c::Point2>& points) {
        std::vector<std::vector<double>> starts;
        starts.reserve(points.size());
        for (const auto& p : points) starts.push_back({p[0], p[1]});
        const auto images = c::stroboscopicPowers(workers, drive, settings, starts, 1, false).images;
        std::vector<c::Point2> out;
        out.reserve(images.size());
        for (const auto& y : images) out.push_back({y[0], y[1]});
        return out;
    };
    m.step = [](const c::Point2&, double) -> c::Point2 { throw std::logic_error("period map: use batch"); };
    return out;
}

json::Value spectrumJson(const c::TransferSpectrum& s, std::size_t vectors) {
    json::Value::Array pairs;
    for (const auto& p : s.eigenpairs)
        pairs.push_back(json::Value::Object{{"real", p.value.real()}, {"imag", p.value.imag()}, {"modulus", std::abs(p.value)},
                                            {"drift", p.drift >= 0 ? json::Value(p.drift) : json::Value()},
                                            {"noise_shift", p.noiseShift >= 0 ? json::Value(p.noiseShift) : json::Value()},
                                            {"residual", p.residual >= 0 ? json::Value(p.residual) : json::Value()},
                                            {"inside_essential", p.insideEssential}, {"stable", p.stable}});
    const auto vectorsJson = [&](const std::vector<std::vector<cplx>>& list) {
        json::Value::Array out;
        for (std::size_t k = 0; k < std::min(vectors, list.size()); ++k) out.push_back(complexes(list[k]));
        return out;
    };
    json::Value::Object out{
        {"space", json::Value::Object{{"kind", s.space.kind}, {"order", s.space.order}, {"radius", s.space.radius},
                                      {"geometry", s.space.geometry}, {"label", c::functionSpaceLabel(s.space)}}},
        {"discretization", s.discretization}, {"basis", s.basis}, {"size", double(s.size)}, {"dimension", double(s.dimension)},
        {"refined_dimension", double(s.refinedDimension)}, {"noise", s.noise}, {"eigenpairs", pairs},
        {"refined", complexes(s.refinedValues)}, {"noisy", complexes(s.noisyValues)},
        {"essential", json::Value::Object{{"radius", s.essential.radius}, {"status", s.essential.status},
                                          {"formula", s.essential.formula}, {"reference", s.essential.reference},
                                          {"note", s.essential.note}}},
        {"exact_error", s.exactError >= 0 ? json::Value(s.exactError) : json::Value()},
        {"grid_x", numbers(s.gridX)}, {"grid_y", numbers(s.gridY)},
        {"densities", vectorsJson(s.densities)}, {"dual", vectorsJson(s.dual)}, {"dual_meaning", s.dualMeaning}};
    if (s.discretization == "ulam" && !s.gridY.empty())
        out["ulam"] = json::Value::Object{{"active_boxes", double(s.activeBoxes)}, {"closed_classes", double(s.closedClasses)}, {"escape", s.escape}};
    if (s.pseudospectrum) {
        out["pseudospectrum"] = json::Value::Object{{"points", complexes(s.pseudospectrum->grid)}, {"minimum", numbers(s.pseudospectrum->minimum)},
                                                    {"definition", s.pseudospectrum->definition}, {"scope", s.pseudospectrum->scope}};
    }
    json::Value::Array notes;
    for (const auto& n : s.notes) notes.push_back(n);
    out["notes"] = notes;
    return out;
}

// The L^2 Koopman view of a 1-D map by ResDMD on snapshot pairs (x_i, T x_i), x_i the midpoints of a uniform grid, with a
// Chebyshev dictionary: residuals in L^2 of Lebesgue measure (core::fitKoopmanSpectral; Colbrook & Townsend 2024).
json::Value resdmdJson(const c::TransferMap& map, const json::Value& spec, const std::vector<cplx>& grid) {
    const auto samples = std::size_t(std::clamp(spec.at("samples").number(jobDefault("transfer-operator.samples")), 100.0, 20000.0));
    const auto degree = std::size_t(std::clamp(spec.at("degree").number(jobDefault("transfer-operator.degree")), 2.0, 80.0));
    c::KoopmanSnapshotPairs pairs;
    pairs.samples = samples; pairs.dimension = 1;
    for (std::size_t i = 0; i < samples; ++i) {
        const double x = map.lower + (double(i) + 0.5) / double(samples) * (map.upper - map.lower);
        pairs.x.push_back(x); pairs.y.push_back(map.f(x));
    }
    c::SpectralDictionaryOptions d;
    d.kind = "chebyshev"; d.degree = degree;
    d.center = {0.5 * (map.lower + map.upper)}; d.scale = {0.5 * (map.upper - map.lower)};
    const auto dictionary = c::buildSpectralDictionary(pairs.x, 1, d);
    c::KoopmanSpectralOptions o;
    o.method = "resdmd"; o.residualGrid = grid;
    const auto model = c::fitKoopmanSpectral(pairs, dictionary, o);
    const auto& spectrum = model.spectrum();
    const auto values = spectrum.discreteMultipliers(1);
    std::vector<double> residuals;
    for (std::size_t k = 0; k < spectrum.size(); ++k) residuals.push_back(spectrum.residual(k) ? spectrum.residual(k)->value : NAN);
    json::Value::Object out{{"method", "resdmd"}, {"dictionary", "chebyshev degree " + std::to_string(degree)},
                            {"measure", "Lebesgue on the domain (uniform samples)"}, {"eigenvalues", complexes(values)},
                            {"residuals", numbers(residuals)},
                            {"note", "Koopman operator on L^2: residuals measure the eigenpairs in that space; the "
                                     "Lebesgue measure is invariant for the doubling and Blaschke maps"}};
    if (spectrum.pseudospectrum()) out["pseudospectrum"] = json::Value::Object{{"points", complexes(spectrum.pseudospectrum()->grid)},
                                                                                {"minimum", numbers(spectrum.pseudospectrum()->minimum)}};
    return out;
}
}  // namespace

json::Value evaluateTransferOperatorQuery(const json::Value& request) {
    std::shared_ptr<PeriodMap> period;
    c::TransferMap map;
    if (request.at("system").isNull()) {
        const auto& spec = request.at("map");
        std::map<std::string, double> parameters;
        if (const auto* object = std::get_if<json::Value::Object>(&spec.at("parameters").storage()))
            for (const auto& [key, item] : *object) parameters[key] = item.number(NAN);
        map = c::transferMap(spec.at("name").string("doubling_map"), parameters);
        const auto& box = request.at("box").array();
        if (box.size() == 4 && map.kind == "plane") map.box = {box[0].number(), box[1].number(), box[2].number(), box[3].number()};
    } else {
        period = periodMap(request);
        map = period->map;
    }
    std::vector<c::FunctionSpace> spaces;
    for (const auto& s : request.at("spaces").array()) spaces.push_back(spaceFrom(s));
    if (spaces.empty()) spaces.push_back(spaceFrom(request.at("space")));

    c::TransferOptions o;
    o.size = std::size_t(std::clamp(request.at("size").number(map.kind == "torus" ? 8 : 32), 2.0, 2000.0));
    o.refine = request.at("refine").number(jobDefault("transfer-operator.refine"));
    o.noise = request.at("noise").number(jobDefault("transfer-operator.noise"));
    o.count = std::size_t(std::clamp(request.at("eigenvalues").number(jobDefault("transfer-operator.eigenvalues")), 1.0, 400.0));
    o.vectors = std::size_t(std::clamp(request.at("vectors").number(jobDefault("transfer-operator.vectors")), 0.0, 16.0));
    o.samples = std::size_t(std::clamp(request.at("samples").number(jobDefault("transfer-operator.samples_2")), 1.0, 1024.0));
    o.tolerance = request.at("tolerance").number(jobDefault("transfer-operator.tolerance"));
    if (const auto& p = request.at("pseudospectrum"); !p.isNull()) {
        const auto& b = p.at("box").array();
        const double x0 = b.size() == 4 ? b[0].number() : -1.2, x1 = b.size() == 4 ? b[1].number() : 1.2;
        const double y0 = b.size() == 4 ? b[2].number() : -1.2, y1 = b.size() == 4 ? b[3].number() : 1.2;
        const int n = int(std::clamp(p.at("points").number(jobDefault("transfer-operator.points")), 2.0, 121.0));
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) o.grid.emplace_back(x0 + (x1 - x0) * i / (n - 1), y0 + (y1 - y0) * j / (n - 1));
    }

    json::Value::Object mapJson{{"name", map.name}, {"kind", map.kind}, {"label", map.label}, {"reference", map.reference},
                                {"domain", numbers({map.lower, map.upper})},
                                {"box", numbers({map.box[0], map.box[1], map.box[2], map.box[3]})},
                                {"exact_resonances", complexes(map.exactResonances)}, {"exact_source", map.exactSource},
                                {"exact_geometry", map.exactGeometry}};
    json::Value::Object parameters;
    for (const auto& [k, v] : map.parameters) parameters[k] = v;
    mapJson["parameters"] = parameters;
    json::Value::Object out{{"schema", "dynsyslab.transfer-operator/v1"}, {"map", mapJson}};

    json::Value::Array spectra;
    std::vector<c::TransferSpectrum> computed;
    for (const auto& space : spaces) {
        computed.push_back(c::transferSpectrum(map, space, o));
        spectra.push_back(spectrumJson(computed.back(), o.vectors));
    }
    out["spectra"] = spectra;

    if (const auto& cycles = request.at("cycle_expansion"); !cycles.isNull()) {
        const auto maxPeriod = std::size_t(std::clamp(cycles.at("max_period").number(jobDefault("transfer-operator.max_period")), 2.0, 16.0));
        const auto geometry = cycles.at("geometry").string(spaces.front().geometry);
        const auto ce = c::cycleExpansion(map, maxPeriod, geometry);
        // Cross-check: each converged cycle-expansion resonance against the stable eigenvalues of every spectrum.
        json::Value::Array checks;
        for (std::size_t k = 0; k < ce.resonances.size(); ++k) {
            if (ce.drift[k] > 1e-4 || std::abs(ce.resonances[k]) < 1e-3) continue;
            json::Value::Array distances;
            for (const auto& s : computed) {
                double best = INFINITY;
                for (const auto& p : s.eigenpairs) if (p.stable) best = std::min(best, std::abs(p.value - ce.resonances[k]));
                distances.push_back(std::isfinite(best) ? json::Value(best) : json::Value());
            }
            checks.push_back(json::Value::Object{{"real", ce.resonances[k].real()}, {"imag", ce.resonances[k].imag()},
                                                 {"drift", ce.drift[k]}, {"distance_to_stable", distances}});
        }
        out["cycle_expansion"] = json::Value::Object{
            {"max_period", double(ce.traces.size())}, {"orbit_counts", numbers(ce.orbitCounts)}, {"traces", numbers(ce.traces)},
            {"coefficients", numbers(ce.coefficients)}, {"resonances", complexes(ce.resonances)}, {"drift", numbers(ce.drift)},
            {"cross_check", checks}, {"formula", ce.formula}, {"note", ce.note}};
    }
    if (const auto& r = request.at("resdmd"); !r.isNull()) {
        if (!map.f) throw std::invalid_argument("transfer_operator: resdmd needs a one-dimensional map");
        out["resdmd"] = resdmdJson(map, r, o.grid);
    }
    out["references"] = json::Value(json::Value::Array{
        "Ulam 1960; Li 1976, J. Approx. Theory 17:177", "Ruelle 1976, Invent. Math. 34:231",
        "Keller & Liverani 1999, Ann. Sc. Norm. Super. Pisa 28:141", "Blank, Keller & Liverani 2002, Nonlinearity 15:1905",
        "Bandtlow & Jenkinson 2008, Adv. Math. 218:902", "Wormell 2019, Numer. Math. 142:421",
        "Slipantschuk, Bandtlow & Just 2013, Nonlinearity 26:3231", "Slipantschuk, Bandtlow & Just 2017, Nonlinearity 30:2667",
        "Baladi & Tsujii 2007, Ann. Inst. Fourier 57:127", "Gouezel & Liverani 2006, Ergod. Th. Dynam. Sys. 26:189",
        "Faure, Roy & Sjostrand 2008, Open Math. J. 1:35", "Baladi 2018, Dynamical Zeta Functions and Dynamical Determinants",
        "Cvitanovic et al., ChaosBook.org; Christiansen, Cvitanovic & Rugh 1990, J. Phys. A 23:L713",
        "Colbrook & Townsend 2024, Comm. Pure Appl. Math. 77:221"});
    return json::Value(std::move(out));
}

}  // namespace dynsyslab::workflow
