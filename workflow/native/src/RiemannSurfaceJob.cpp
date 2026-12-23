// Job kind "riemann_surface" (RiemannSurfaceJob.hpp).
#include <dynsyslab/core/LongPath.hpp>
#include "RiemannSurfaceJob.hpp"

#include "ObjectPublishing.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/RiemannSurface.hpp>

#include <cmath>
#include <complex>
#include <stdexcept>
#include <string>
#include <vector>

namespace dynsyslab::workflow::detail {
namespace {
namespace c = dynsyslab::core;
using J = json::Value;
using C = std::complex<double>;

std::vector<double> pair(const J& value, const char* what) {
    if (value.isNull() || value.array().size() != 2) throw std::invalid_argument(std::string("riemann_surface: ") + what + " needs two numbers");
    return {value.array()[0].number(), value.array()[1].number()};
}
C complexOf(const J& value, const char* what) {
    const auto v = pair(value, what);
    return {v[0], v[1]};
}
J jsonOf(C z) { return J(J::Array{J(z.real()), J(z.imag())}); }
J jsonOf(const std::vector<C>& values) {
    J::Array out;
    for (const auto z : values) out.push_back(jsonOf(z));
    return J(std::move(out));
}

c::ZChart chartOf(const J& spec) {
    c::ZChart chart;
    if (spec.isNull()) return chart;
    const auto type = spec.at("type").string("cartesian");
    if (type != "cartesian" && type != "polar") throw std::invalid_argument("riemann_surface: chart type is cartesian or polar");
    chart.polar = type == "polar";
    const auto lower = pair(spec.at("lower"), "chart lower"), upper = pair(spec.at("upper"), "chart upper");
    chart.aLower = lower[0]; chart.bLower = lower[1]; chart.aUpper = upper[0]; chart.bUpper = upper[1];
    if (!spec.at("points").isNull()) {
        const auto points = pair(spec.at("points"), "chart points");
        for (const auto n : points)
            if (n < 2 || n > 1001 || n != std::floor(n)) throw std::invalid_argument("riemann_surface: 2 to 1001 points per axis");
        chart.aPoints = std::size_t(points[0]); chart.bPoints = std::size_t(points[1]);
    }
    return chart;
}
}  // namespace

json::Value planRiemannSurface(const json::Value& job) {
    if (job.at("map").string("").empty()) throw std::invalid_argument("riemann_surface needs \"map\": f(z)");
    (void)c::HolomorphicMap(job.at("map").string(), job.at("function").string("z"));
    const auto chart = chartOf(job.at("chart"));
    return J(J::Object{{"schema", J("dynsyslab.compute-plan/v1")}, {"kind", J("riemann_surface")}, {"status", J("planned")},
                       {"points", J(double(chart.aPoints * chart.bPoints))}});
}

RunResult executeRiemannSurface(const json::Value& job, const std::filesystem::path& archiveRoot) {
    (void)planRiemannSurface(job);
    const auto f = job.at("map").string(), g = job.at("function").string("z");
    const auto chart = chartOf(job.at("chart"));
    const auto label = job.at("label").string("riemann surface");
    auto series = c::riemannSurface(f, g, chart, job.at("height").string("re_z"));
    const c::HolomorphicMap map(f, g);

    const auto critical = c::criticalPoints(map, chart);
    std::vector<C> branch;
    for (const auto z : critical) branch.push_back(map(z));
    std::vector<std::vector<C>> lifts;
    J::Array loops;
    if (!job.at("loops").isNull())
        for (const auto& spec : job.at("loops").array()) {
            const auto m = c::monodromy(map, complexOf(spec.at("centre"), "loop centre"), spec.at("radius").number(1), chart);
            J::Array permutation, which;
            for (const auto k : m.permutation) permutation.emplace_back(double(k));
            for (const auto& lift : m.lifts) { which.emplace_back(double(lifts.size())); lifts.push_back(lift); }
            loops.emplace_back(J::Object{{"centre", jsonOf(m.centre)}, {"radius", J(m.radius)}, {"fibre", jsonOf(m.fibre)},
                                         {"permutation", J(std::move(permutation))}, {"lifts", J(std::move(which))}});
        }
    J::Array segments;
    if (!job.at("segments").isNull())
        for (const auto& spec : job.at("segments").array()) {
            if (spec.array().size() != 2) throw std::invalid_argument("riemann_surface: a segment is [[re,im],[re,im]]");
            const C a = complexOf(spec.array()[0], "segment end"), b = complexOf(spec.array()[1], "segment end");
            J::Array which;
            for (auto& lift : c::liftSegment(map, a, b, chart)) { which.emplace_back(double(lifts.size())); lifts.push_back(std::move(lift)); }
            segments.emplace_back(J::Object{{"from", jsonOf(a)}, {"to", jsonOf(b)}, {"lifts", J(std::move(which))}});
        }

    auto& riemann = series.metadata.object().at("riemann").object();
    riemann["critical_points"] = jsonOf(critical);
    riemann["critical_values"] = jsonOf(branch);
    riemann["loops"] = J(std::move(loops));
    riemann["segments"] = J(std::move(segments));
    riemann["lift_count"] = J(double(lifts.size()));
    series.metadata.object()["label"] = J(label);
    auto record = c::gridFieldArchive(series);
    for (std::size_t k = 0; k < lifts.size(); ++k) {
        std::vector<double> values;
        for (const auto z : lifts[k]) { values.push_back(z.real()); values.push_back(z.imag()); }
        record.arrays["riemann_lift_" + std::to_string(k)] = c::NpyArray::fromDoubles({lifts[k].size(), 2}, values);
    }
    namespace publish = dynsyslab::workflow::postprocess_detail;
    publish::stampDataObject(record, c::object_kind::field, "riemann-surface", {});
    std::string name;
    for (const char ch : label) name += std::isalnum(static_cast<unsigned char>(ch)) ? ch : '-';
    const auto folder = publish::kindFolder(archiveRoot, c::object_kind::field);
    std::filesystem::create_directories(dynsyslab::core::extendedLengthPath(folder));
    const auto path = folder / std::filesystem::u8path(name + "__riemann-surface.npz");
    c::writeNpzAtomic(path, record);
    return {"riemann_surface", L"Riemann surface written:\r\n" + path.wstring(), {path}, {}, {"riemann_surface"}};
}

}  // namespace dynsyslab::workflow::detail
