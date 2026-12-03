#include "BilinearCertificateBinding.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/KoopmanBilinearBridge.hpp>
#include <dynsyslab/core/KoopmanSplit.hpp>
#include <dynsyslab/core/ScientificCompatibility.hpp>
#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/workflow/ControlFactory.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow::detail {
namespace {
namespace c = dynsyslab::core;
namespace json = c::json;

std::vector<double> required(const c::NpzRecord& archive, const char* name, std::size_t size) {
    if (!archive.contains(name)) throw std::invalid_argument(std::string("bilinear certificate lacks ") + name);
    auto values = archive.at(name).doubles();
    if (values.size() != size) throw std::invalid_argument(std::string("bilinear certificate array has the wrong size: ") + name);
    return values;
}
}  // namespace

BoundBilinearCertificate bindBilinearCertificate(const json::Value& settings, const c::KoopmanModel& model,
                                                 const std::string& representation) {
    const auto path = settings.at("bilinear_certificate").string();
    if (path.empty()) throw std::invalid_argument("bilinear_certificate must be an archive path");
    const auto archive = c::readNpz(c::wide(path));
    const auto meta = json::parse(archive.metadataJson());
    if (meta.at("bilinear_certificate").isNull())
        throw std::invalid_argument("bilinear_certificate is not a bilinear certificate archive");
    const auto& record = meta.at("bilinear_certificate");
    const auto status = record.at("status").string();
    if (status != "certified" || !record.at("certified").boolean(false))
        throw std::invalid_argument("bilinear_certificate has status '" + status + "' and carries no usable gain");
    if (record.at("model_identity").string() != c::koopmanModelIdentity(model))
        throw std::invalid_argument("bilinear_certificate belongs to a different K-ROM");
    if (record.at("control_representation").string() != representation)
        throw std::invalid_argument("bilinear_certificate was computed for another control_representation");

    const auto split = c::continuousBilinearSplit(model, representation);
    const auto n = split.stateDimension, m = split.inputDimension;
    std::vector<double> operators;
    for (const auto& matrix : split.B) operators.insert(operators.end(), matrix.begin(), matrix.end());
    // A certificate computed when both members of a conjugate pair were states holds on the pair's one block:
    // that block is an invariant subspace of its closed loop (KoopmanSplit.hpp gives the maps).
    const auto stored = model.storedSplitDimension();
    const bool redundant = stored != n && archive.contains("continuous_generator")
        && archive.at("continuous_generator").doubles().size() == stored * stored;
    const auto width = redundant ? stored : n;
    auto generator = required(archive, "continuous_generator", width * width);
    auto offsets = required(archive, "continuous_offsets", width * m);
    auto bilinear = required(archive, "continuous_operators", m * width * width);
    if (redundant) {
        const auto congruent = [&](const std::vector<double>& matrix) {
            return c::splitGain(model, c::splitRows(model, matrix, stored, "certificate matrix"), n, "certificate matrix");
        };
        generator = congruent(generator);
        offsets = c::splitRows(model, offsets, m, "certificate offset");
        std::vector<double> mapped;
        for (std::size_t input = 0; input < m; ++input) {
            const auto from = bilinear.begin() + std::ptrdiff_t(input * stored * stored);
            const auto one = congruent({from, from + std::ptrdiff_t(stored * stored)});
            mapped.insert(mapped.end(), one.begin(), one.end());
        }
        bilinear = std::move(mapped);
    }
    const auto equal = [&](const std::vector<double>& left, const std::vector<double>& right) {
        if (!redundant) return left == right;
        double difference = 0.0, scale = 1.0;
        for (std::size_t k = 0; k < left.size(); ++k) {
            difference = std::max(difference, std::abs(left[k] - right[k]));
            scale = std::max(scale, std::abs(right[k]));
        }
        return difference <= 1e-9 * scale;  // the two layouts add the same numbers in another order
    };
    if (!equal(generator, split.A) || !equal(offsets, split.B0))
        throw std::invalid_argument("bilinear_certificate generator or input offset differs from this K-ROM");
    if (!equal(bilinear, operators))
        throw std::invalid_argument("bilinear_certificate bilinear operators differ from this K-ROM");

    BoundBilinearCertificate bound;
    bound.feedback.gain = c::splitGain(model, required(archive, "certificate_K", m * width), m, "certificate_K");
    bound.feedback.targetLifted = c::splitCoordinates(model, required(archive, "target_lifted", width), "target_lifted");
    bound.feedback.targetInput = required(archive, "target_input", m);
    bound.feedback.sampleTime = record.at("sample_time").number(0.0);
    json::Value::Object evidence{
        {"archive", json::Value(path)}, {"status", json::Value(status)},
        {"control_law", json::Value("u = u* + K (z - z*), z = split(psi)")},
        {"operators", record.at("operators")}, {"sector", record.at("sector")},
        {"input_bounds", record.at("input_bounds")}, {"state_radius", record.at("state_radius")},
        {"contraction", record.at("contraction")}, {"sample_time", record.at("sample_time")},
        {"scope", json::Value(kBilinearCertificateScope)}};
    bound.evidence = json::Value(std::move(evidence));
    return bound;
}

void requireCertifiedActuation(const json::Value& settings, bool sampled, double sampleTime) {
    const auto archive = c::readNpz(c::wide(settings.at("bilinear_certificate").string()));
    const auto meta = json::parse(archive.metadataJson());
    const auto& record = meta.at("bilinear_certificate");
    const double dt = record.at("sample_time").number(0.0);
    if (!sampled || !(std::abs(sampleTime - dt) <= 1e-9 * dt))
        throw std::invalid_argument("bilinear_certificate needs sampled control at its certified sample time");
    if (const auto cap = controlCap(settings.at("control_limit"))) {
        const auto targetInput = archive.at("target_input").doubles();
        const auto& bounds = record.at("input_bounds").array();
        if (targetInput.size() != 1 || bounds.size() != 1)
            throw std::invalid_argument("control_limit with a certificate supports one input");
        const double bound = bounds.front().number();
        if (cap->first > targetInput[0] - bound || cap->second < targetInput[0] + bound)
            throw std::invalid_argument("control_limit cuts into the certified input box, which would void the certificate");
    }
}

}  // namespace dynsyslab::workflow::detail
