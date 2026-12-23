// Post-processing method "observable_spectrum_comparison": H-DMD spectra of different scalar
// observables of the same states, compared pairwise.
//
// Sources are kroms (whole or child) or spectrum archives fitted with identical settings and different
// "observable" (typically one hdmd stage per observable). {"names":[...] (default each archive's observable),
//  "require_identical_settings":true}. Settings that must agree: method, matrix_size, sampling_window,
// rank, sample_stride, delta_t, coordinate system, read from the fit's origin or its metadata; a source that
// records none of them is refused unless require_identical_settings is false. The report holds the spectra (discrete and
// continuous, concatenated, with spectrum_offsets) and the symmetric nearest-neighbour RMS distance
// matrices in both domains (core/SpectrumComparison.hpp). Hankel DMD: Arbabi & Mezic, SIAM J.
// Appl. Dyn. Syst. 16(4), 2096 (2017).
#include <dynsyslab/core/LongPath.hpp>
#include "PostprocessInternal.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/SpectrumComparison.hpp>
#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <optional>
#include <set>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace {
namespace c = dynsyslab::core;
constexpr const char* kSettings[] = {"matrix_size", "sampling_window", "rank", "sample_stride", "delta_t", "coordinate_system"};

// The compared settings of one source: its metadata, else the settings of the fit its eigenpairs come from.
json::Value::Object comparedSettings(const json::Value& metadata, const c::KoopmanModel* model) {
    json::Value::Object out;
    for (const char* key : kSettings) {
        auto value = metadata.at(key);
        if (value.isNull() && model) value = model->origin().settings.at(key);
        if (value.isNull() && model && std::string(key) == "delta_t" && model->spectrum().sampleInterval() > 0)
            value = json::Value(model->spectrum().sampleInterval());
        if (!value.isNull()) out[key] = value;
    }
    if (model && !model->origin().method.empty()) out["method"] = json::Value(model->origin().method);
    return out;
}
}  // namespace

std::filesystem::path runObservableSpectrumComparison(const std::vector<std::filesystem::path>& sources,
                                                      const json::Value& settings, const std::filesystem::path& root,
                                                      const std::string& label) {
    if (sources.size() < 2) throw std::invalid_argument("observable_spectrum_comparison needs at least two spectra");
    std::vector<std::vector<std::complex<double>>> discrete, continuous;
    json::Value::Array names, sizes, differences;
    json::Value reference, referenceSettings;
    std::vector<std::set<std::string>> inputs;  // the training data of each krom, by SHA-256
    const bool identical = settings.at("require_identical_settings").boolean(true);
    for (std::size_t k = 0; k < sources.size(); ++k) {
        const auto record = c::readNpz(sources[k]);
        const auto metadata = record.metadataJson().empty() ? json::Value{} : json::parse(record.metadataJson());
        std::optional<c::KoopmanModel> model;
        if (c::isKrom(record)) model = c::loadKoopmanModel(sources[k]);  // a child's spectrum is its parent's
        if (!model && !record.contains("continuous_eigenvalues")) throw std::invalid_argument("source " + std::to_string(k) + " has no spectrum");
        const auto rates = model ? model->spectrum().continuousRates() : record.at("continuous_eigenvalues").complexDoubles();
        std::vector<std::complex<double>> multipliers;
        if (model) {
            if (model->spectrum().sampleInterval() > 0) multipliers = model->spectrum().discreteMultipliers();
            inputs.emplace_back();
            for (const auto& input : model->origin().inputs) inputs.back().insert(input.sha256);
        } else if (record.contains("discrete_eigenvalues")) multipliers = record.at("discrete_eigenvalues").complexDoubles();
        else if (record.contains("sample_interval"))
            for (const auto& rate : rates) multipliers.push_back(std::exp(rate * record.at("sample_interval").doubles().at(0)));
        continuous.push_back(rates); discrete.push_back(std::move(multipliers));
        const auto& given = settings.at("names").array();
        auto observable = metadata.at("observable").string();
        if (observable.empty() && model) observable = model->origin().settings.at("observable").string();
        if (observable.empty()) observable = "observable " + std::to_string(k);
        names.emplace_back(k < given.size() ? given[k].string() : observable);
        sizes.emplace_back(static_cast<double>(rates.size()));
        const json::Value own = comparedSettings(metadata, model ? &*model : nullptr);
        if (k == 0) { reference = metadata; referenceSettings = own; continue; }
        // What both record (a child krom keeps its fit's settings, not every metadata key of the fit).
        std::size_t common = 0;
        for (const auto& [key, value] : own.object())
            if (!referenceSettings.at(key).isNull() && ++common && json::dump(own.at(key)) != json::dump(referenceSettings.at(key)))
                differences.emplace_back(json::Value::Object{{"setting", json::Value(key)}, {"source", json::Value(static_cast<double>(k))},
                    {"value", own.at(key)}, {"reference", referenceSettings.at(key)}});
        if (!common && identical)
            throw std::invalid_argument("observable_spectrum_comparison: sources 0 and " + std::to_string(k) + " record no common "
                                        "setting to compare; set require_identical_settings false to compare them anyway");
    }
    if (!differences.empty() && identical)
        throw std::invalid_argument("observable_spectrum_comparison: the spectra were fitted with different settings: "
                                    + json::dump(json::Value(differences)));
    for (std::size_t a = 0; a < names.size(); ++a)
        for (std::size_t b = a + 1; b < names.size(); ++b)
            if (names[a].string() == names[b].string()) throw std::invalid_argument("observable names must be unique");
    const std::size_t n = sources.size();
    std::vector<double> discreteRms(n * n, 0.0), continuousRms(n * n, 0.0);
    for (std::size_t a = 0; a < n; ++a)
        for (std::size_t b = a + 1; b < n; ++b) {
            discreteRms[a * n + b] = discreteRms[b * n + a] = discrete[a].empty() || discrete[b].empty()
                ? std::nan("") : c::symmetricNearestRms(discrete[a], discrete[b]);
            continuousRms[a * n + b] = continuousRms[b * n + a] = c::symmetricNearestRms(continuous[a], continuous[b]);
        }
    std::vector<std::complex<double>> allDiscrete, allContinuous;
    std::vector<std::int64_t> offsets{0};
    for (std::size_t k = 0; k < n; ++k) {
        allContinuous.insert(allContinuous.end(), continuous[k].begin(), continuous[k].end());
        auto multipliers = discrete[k];
        multipliers.resize(continuous[k].size(), std::complex<double>(std::nan(""), std::nan("")));
        allDiscrete.insert(allDiscrete.end(), multipliers.begin(), multipliers.end());
        offsets.push_back(static_cast<std::int64_t>(allContinuous.size()));
    }
    // Known only where every source is a krom that records its training data.
    json::Value sameData;
    if (inputs.size() == n && std::none_of(inputs.begin(), inputs.end(), [](const auto& set) { return set.empty(); }))
        sameData = json::Value(std::all_of(inputs.begin(), inputs.end(), [&](const auto& set) { return set == inputs.front(); }));
    c::NpzRecord out;
    out.arrays["continuous_eigenvalues"] = c::NpyArray::fromComplex({allContinuous.size()}, allContinuous);
    out.arrays["discrete_eigenvalues"] = c::NpyArray::fromComplex({allDiscrete.size()}, allDiscrete);
    out.arrays["spectrum_offsets"] = c::NpyArray::fromInt64s({offsets.size()}, offsets);
    out.arrays["pairwise_discrete_nearest_rms"] = c::NpyArray::fromDoubles({n, n}, discreteRms);
    out.arrays["pairwise_continuous_nearest_rms"] = c::NpyArray::fromDoubles({n, n}, continuousRms);
    json::Value::Array sourceList;
    for (const auto& source : sources) sourceList.emplace_back(source.generic_u8string());
    out.arrays["metadata_json"] = c::NpyArray::fromString(json::dump(json::Value(json::Value::Object{
        {"schema", json::Value("dynsyslab.derived/v1")}, {"method", json::Value("observable-spectrum-comparison")},
        {"encoding", json::Value("hdmd-observable-spectrum-comparison/v1")}, {"label", json::Value(label)},
        {"observable_names", json::Value(names)}, {"spectrum_sizes", json::Value(sizes)},
        {"source_archives", json::Value(sourceList)}, {"settings", reference.at("settings")}, {"compared_settings", referenceSettings},
        {"setting_differences", json::Value(differences)}, {"same_state_training_data", sameData}})));
    const auto directory = kindFolder(root, c::object_kind::report);
    std::filesystem::create_directories(dynsyslab::core::extendedLengthPath(directory));
    const auto path = unusedArchivePath(directory, label + "__" + timestamp());
    stampDataObject(out, c::object_kind::report, "observable-spectrum-comparison", {});
    c::writeNpzAtomicNew(path, out);
    return path;
}

}  // namespace dynsyslab::workflow::postprocess_detail
