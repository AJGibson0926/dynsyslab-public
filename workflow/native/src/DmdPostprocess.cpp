#include <dynsyslab/core/LongPath.hpp>
#include "HankelAnalysis.hpp"
#include "OperatorFitSupport.hpp"
#include "PostprocessInternal.hpp"
#include "TimeSeriesSource.hpp"

#include <dynsyslab/core/ExpansionDictionary.hpp>
#include <dynsyslab/core/Extension.hpp>
#include <dynsyslab/core/FunctionExpansion.hpp>
#include <dynsyslab/core/Spectral.hpp>
#include <dynsyslab/core/Text.hpp>

#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {

// DMD (Schmid, J. Fluid Mech. 656, 2010; Tu et al., J. Comput. Dyn. 1, 2014) publishes a krom: its
// eigenfunctions psi = W^-1 U^T x as an expansion in the coordinates, their one-step residuals, and the
// readout of every column, x ~ U W psi(x). The modes (setting "exact") and the operator are properties.
// "time_window" [start, stop] and "sample_stride" k select the snapshots: the rows in the window, every k-th, so
// consecutive snapshots are k samples apart and the eigenvalues are those of the k-step map.
std::filesystem::path runDmd(
    const SourceData& full, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label) {
    namespace c = dynsyslab::core;
    std::size_t first = 0;
    auto source = hankelTimeWindow(full, settings, first);
    if (const auto stride = countSetting(settings, "sample_stride", 1); stride > 1) {
        const auto d = source.dimension();
        std::vector<double> time, values;
        for (std::size_t k = 0; k < source.samples(); k += stride) {
            time.push_back(source.time()[k]);
            values.insert(values.end(), source.values().begin() + std::ptrdiff_t(k * d), source.values().begin() + std::ptrdiff_t((k + 1) * d));
        }
        source = withSeries(source, std::move(time), std::move(values), d);
    }
    c::DMDOptions options;
    options.rank = countSetting(settings, "rank", 0);
    options.singularValueTolerance = settings.at("svd_tolerance").number(0.0);
    options.exactModes = settings.at("exact").boolean(true);
    const auto result = c::dynamicModeDecomposition(
        source.values(), source.samples(), source.dimension(), uniformDeltaTime(source), options);
    const std::size_t n = source.dimension(), r = result.rank;
    c::PolynomialDictionary linear;
    linear.coordinateDimension = n;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) linear.exponents.push_back(i == j ? 1 : 0);
    c::FunctionDomain domain;
    domain.dimension = n;
    if (const auto identified = recordDomain(source)) domain = *identified;
    c::EigenfunctionSamples samples;
    samples.modes = r;
    samples.values = result.coordinates;
    samples.time = source.time();
    for (std::size_t k = 0; k < source.samples(); ++k) samples.sampleIndices.push_back(k);
    c::DataOrigin origin{"dmd", settings, {dataReference(source.path, "time_series")}};
    auto spectrum = result.spectrum;
    spectrum.withOrigin(origin);
    c::KoopmanModel krom(std::move(spectrum), std::move(samples), std::move(origin),
        {std::make_shared<const c::FunctionExpansion>(std::move(linear), result.eigenfunctionCoefficients, std::move(domain))});
    setOneStepResiduals(krom, result.pairResiduals);
    setColumnReadouts(krom, source, result.projectedModes);
    std::map<std::string, c::NpyArray> arrays;
    arrays["modes"] = c::NpyArray::fromComplex({n, r}, result.modes);
    arrays["operator"] = c::NpyArray::fromComplex({r, r}, result.operatorMatrix);
    const auto meta = metadata(source, "dmd", label,
        "\"eigenvalue_domain\":\"discrete-time\",\"delta_t\":" + jsonNumber(result.deltaTime)
        + ",\"rank\":" + std::to_string(r));
    return publishKrom(root, source, krom, "koopman-dmd", withTrainingReferences(meta, {source}), std::move(arrays),
                       source.record.channels);
}

std::filesystem::path runExtensionPostprocess(
    const SourceData& source, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label,
    const std::string& method, const std::string& extension) {
    json::Value::Object request;
    request["schema"] = "dynsyslab.extension-postprocess/v1";
    request["source_archive"] = source.path.generic_u8string();
    request["archive_root"] = root.generic_u8string();
    request["label"] = label;
    request["method"] = method;
    request["settings"] = settings;
    const auto response = json::parse(
        dynsyslab::core::ExtensionRegistry::instance().execute(
            extension, "postprocessor:" + method,
            json::dump(json::Value(std::move(request)))));
    auto output = std::filesystem::path(
        dynsyslab::core::wide(response.at("archive").string()));
    if (output.empty())
        throw std::runtime_error(
            "extension postprocessor did not return an archive path");
    if (output.is_relative()) output = root / output;
    if (!std::filesystem::is_regular_file(dynsyslab::core::extendedLengthPath(output)))
        throw std::runtime_error("extension postprocessor archive does not exist");
    return output;
}

}  // namespace dynsyslab::workflow::postprocess_detail
