#include <optional>
#include <dynsyslab/core/SpectrumArchive.hpp>
#include "ExpansionArchive.hpp"
#include "ObjectPublishing.hpp"
#include "TimeSeriesSource.hpp"
#include "PostprocessInternal.hpp"

#include <dynsyslab/core/Text.hpp>

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/Decomposition.hpp>
#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <chrono>
#include <cctype>
#include <ctime>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace {
dynsyslab::core::SystemConfiguration configuration(const std::string& text) {
    if (text.empty()) throw std::invalid_argument("named decomposition observable requires system metadata");
    const auto metadata=json::parse(text); dynsyslab::core::SystemConfiguration result;
    result.identifier=postprocess_detail::systemIdentifier(metadata.at("system").string());
    result.preset=metadata.at("system_preset").string(metadata.at("preset").string());
    for (const auto& item:metadata.at("system_parameters").object())
        result.parameters.emplace(item.first,item.second.number());
    if (result.identifier.empty()) throw std::invalid_argument("source system is not native");
    return result;
}
std::filesystem::path destination(const std::filesystem::path& root,
    const std::filesystem::path& source,const std::string& method) {
    return postprocess_detail::kindFolder(root, method == "havok" ? dynsyslab::core::object_kind::dynamicalModel : dynsyslab::core::object_kind::krom)/dynsyslab::core::wide(postprocess_detail::safeName(source.stem().u8string()
        +"__"+method+"__"+postprocess_detail::timestamp())+".npz");
}
std::string decompositionMetadata(const std::filesystem::path& source,const std::string& method,
    const std::string& label,const std::string& details) {
    return "{\"schema\":\"dynsyslab.derived/v1\",\"label\":\""+postprocess_detail::escaped(label)
        +"\",\"method\":\""+method+"\",\"source_archive\":\""
        +postprocess_detail::escaped(source.u8string())+"\",\"execution_backend\":{\"name\":\"native-cpp\","
         "\"compiled\":true,\"python_required\":false},"+details+"}";
}
double deltaTime(const std::vector<double>& time) {
    if (time.size()<3) throw std::invalid_argument("decomposition requires three samples");
    const double dt=time[1]-time[0];
    for (std::size_t i=2;i<time.size();++i)
        if (!(dt>0.0)||std::abs((time[i]-time[i-1])-dt)>1.0e-10*std::max(1.0,std::abs(dt)))
            throw std::invalid_argument("decomposition requires uniform time steps");
    return dt;
}
}  // namespace

// The stage's own source (its coordinates, use_previous_output and normalisation applied), as every
// other fit receives it.
std::filesystem::path postprocess_detail::runDecompositionPostprocess(
    const std::string& method,const postprocess_detail::SourceData& input,
    const json::Value& settings,const std::filesystem::path& root,const std::string& label) {
    const auto& sourcePath=input.path;
    const std::string& metadataText=input.metadataJson;
    const auto& states=input.values();
    const auto& time=input.time();
    const std::size_t samples=input.samples(),dimension=input.dimension();
    if (!samples||!dimension) throw std::invalid_argument("decomposition source must be samples by state");
    dynsyslab::core::NpzRecord output; std::string details;
    std::optional<dynsyslab::core::EigenfunctionFitResult> expansion;
    std::optional<dynsyslab::core::SystemConfiguration> expansionSystem;
    std::string expansionReason;
    std::vector<std::complex<double>> expansionValues;  // the eigenfunctions at the samples
    if (method=="edmd") {
        dynsyslab::core::EDMDOptions options;
        options.regularization=settings.at("regularization").number(0.0);
        const std::string kind=settings.at("dictionary").string("polynomial");
        if (kind=="polynomial") {
            options.dictionary.kind=dynsyslab::core::DictionaryKind::polynomial;
            options.dictionary.polynomialDegree=static_cast<std::size_t>(
                settings.at("polynomial_degree").number(2));
            options.dictionary.includeConstant=settings.at("include_constant").boolean(true);
        } else if (kind=="rbf") {
            options.dictionary.kind=dynsyslab::core::DictionaryKind::radialBasis;
            options.dictionary.radialBasisWidth=settings.at("width").number(1.0);
            for (const auto& center:settings.at("centers").array()) {
                if (center.array().size()!=dimension) throw std::invalid_argument("EDMD RBF center dimension mismatch");
                for (const auto& value:center.array()) options.dictionary.radialBasisCenters.push_back(value.number());
                ++options.dictionary.centerCount;
            }
        } else throw std::invalid_argument("EDMD dictionary must be polynomial or rbf");
        const auto result=dynsyslab::core::extendedDynamicModeDecomposition(
            states,samples,dimension,deltaTime(time),options);
        dynsyslab::core::writeSpectrumArrays(output,result.spectrum);
        output.arrays["modes"]=dynsyslab::core::NpyArray::fromComplex(
            {dimension,result.featureCount},result.modes);
        output.arrays["eigenfunction_values"]=dynsyslab::core::NpyArray::fromComplex(
            {samples,result.featureCount},result.eigenfunctionValues);
        expansionValues=result.eigenfunctionValues;
        output.arrays["eigenfunction_coefficients"]=dynsyslab::core::NpyArray::fromComplex(
            {result.featureCount,result.featureCount},result.eigenfunctionCoefficients);
        output.arrays["operator"]=dynsyslab::core::NpyArray::fromDoubles(
            {result.featureCount,result.featureCount},result.operatorMatrix);
        // The fitted eigenfunctions as an expansion in the EDMD dictionary itself.
        std::shared_ptr<const dynsyslab::core::ExpansionDictionary> basis;
        if (kind=="polynomial") {
            dynsyslab::core::PolynomialDictionary d;
            d.coordinateDimension=dimension;
            d.exponents=result.dictionaryExponents;
            basis=std::make_shared<const dynsyslab::core::ExpansionDictionary>(
                dynsyslab::core::ExpansionDictionary::monomials(std::move(d)));
        } else {
            dynsyslab::core::SpectralDictionary d;  // exp(-|x-c|^2/(2 w^2)) = gaussian, amplitude 1
            d.kind="gaussian";d.dimension=dimension;d.constant=false;
            d.nodes=options.dictionary.radialBasisCenters;d.bandwidth=options.dictionary.radialBasisWidth;
            basis=std::make_shared<const dynsyslab::core::ExpansionDictionary>(
                dynsyslab::core::ExpansionDictionary::fromSpectral(d));
        }
        const std::size_t features=result.featureCount;
        std::vector<std::complex<double>> coefficients(features*features);
        for (std::size_t j=0;j<features;++j)
            for (std::size_t k=0;k<features;++k) coefficients[j*features+k]=result.eigenfunctionCoefficients[k*features+j];
        try {
            std::optional<dynsyslab::core::SystemConfiguration> system;
            try { system=configuration(metadataText); } catch (const std::exception&) {}
            expansion.emplace(dynsyslab::core::EigenfunctionFitResult{
                dynsyslab::core::FunctionExpansion(basis,std::move(coefficients),snapshotDomain(metadataText,dimension,system)),
                result.spectrum,{}});
            expansionSystem=system;
        } catch (const std::exception& error) { expansionReason=error.what(); }
        details="\"dictionary\":\""+kind+"\",\"feature_count\":"
            +std::to_string(result.featureCount)+",\"regularization\":"
            +std::to_string(options.regularization)+",\"eigenvalue_domain\":\"discrete-time\"";
    } else if (method=="havok") {
        dynsyslab::core::HAVOKOptions options;
        options.delays=static_cast<std::size_t>(settings.at("delays").number(100));
        options.rank=static_cast<std::size_t>(settings.at("rank").number(15));
        options.observableIndex=static_cast<std::size_t>(settings.at("observable").number());
        options.derivativeOrder=static_cast<std::size_t>(settings.at("derivative_order").number(2));
        const std::string observableName=settings.at("observable").string();
        dynsyslab::core::HAVOKResult result;
        if (observableName.empty())
            result=dynsyslab::core::havokDecomposition(states,time,samples,dimension,options);
        else {
            auto system=dynsyslab::core::createSystem(configuration(metadataText));
            const auto catalog=system->observableCatalog();
            result=dynsyslab::core::havokDecomposition(
                states,time,samples,dimension,catalog.at(observableName),options);
        }
        const std::size_t autonomous=result.rank-1;
        output.arrays["A"]=dynsyslab::core::NpyArray::fromDoubles(
            {autonomous,autonomous},result.generator);
        output.arrays["B"]=dynsyslab::core::NpyArray::fromDoubles({autonomous,1},result.input);
        output.arrays["forcing"]=dynsyslab::core::NpyArray::fromDoubles(
            {result.embeddedSamples},result.forcing);
        output.arrays["coordinates"]=dynsyslab::core::NpyArray::fromDoubles(
            {result.embeddedSamples,result.rank},result.coordinates);
        output.arrays["values"]=output.arrays["coordinates"];
        output.arrays["time"]=dynsyslab::core::NpyArray::fromDoubles(
            {result.embeddedSamples},result.coordinateTime);
        output.arrays["left_singular_vectors"]=dynsyslab::core::NpyArray::fromDoubles(
            {result.delays,result.rank},result.leftSingularVectors);
        output.arrays["singular_values"]=dynsyslab::core::NpyArray::fromDoubles(
            {result.rank},result.singularValues);
        output.arrays["right_singular_vectors"]=dynsyslab::core::NpyArray::fromDoubles(
            {result.rank,result.embeddedSamples},result.rightSingularVectors);
        output.arrays["observable"]=dynsyslab::core::NpyArray::fromDoubles({samples},result.observable);
        details="\"delays\":"+std::to_string(result.delays)+",\"rank\":"
            +std::to_string(result.rank)+",\"derivative_order\":"+std::to_string(options.derivativeOrder)+",\"observable\":\""
            +postprocess_detail::escaped(observableName.empty()?std::to_string(options.observableIndex):observableName)+"\"";
    } else throw std::invalid_argument("unknown decomposition stage");
    const auto meta=decompositionMetadata(sourcePath,method,label,details);
    output.arrays["metadata_json"]=dynsyslab::core::NpyArray::fromString(meta);
    // EDMD (Williams, Kevrekidis & Rowley, J. Nonlinear Sci. 25, 2015) publishes its eigenfunctions as a
    // data object: the spectrum and its expansion in the dictionary; modes and operator are properties.
    std::string kind = method == "havok" ? dynsyslab::core::object_kind::dynamicalModel : dynsyslab::core::object_kind::krom;
    if (expansion) {
        dynsyslab::core::DataOrigin origin{method,settings,{postprocess_detail::dataReference(sourcePath,"time_series")}};
        if (!writeExpansionKrom(output,*expansion,origin,time,expansionValues,{},meta,expansionReason)) expansion.reset();
    }
    if (method == "edmd" && !expansion) {  // no K-ROM: the spectrum, modes and operator as a report
        kind = dynsyslab::core::object_kind::report;
        output.arrays["expansion_contract_skipped"]=dynsyslab::core::NpyArray::fromString(expansionReason);
    }
    auto path=destination(root,sourcePath,method);
    if (kind == dynsyslab::core::object_kind::report)
        path = postprocess_detail::kindFolder(root, kind) / path.filename();
    postprocess_detail::stampDataObject(output, kind, method, {});
    dynsyslab::core::writeNpzAtomic(path,output); return path;
}

}  // namespace dynsyslab::workflow
