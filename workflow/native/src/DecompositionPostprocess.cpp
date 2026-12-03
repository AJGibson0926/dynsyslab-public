#include <optional>
#include "OperatorFitSupport.hpp"
#include "TimeSeriesSource.hpp"
#include "PostprocessInternal.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/Decomposition.hpp>
#include <dynsyslab/core/ExpansionDictionary.hpp>
#include <dynsyslab/core/FunctionExpansion.hpp>
#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <stdexcept>

namespace dynsyslab::workflow {

// The stage's own source (its coordinates, use_previous_output and normalisation applied), as every
// other fit receives it.
std::filesystem::path postprocess_detail::runDecompositionPostprocess(
    const std::string& method,const postprocess_detail::SourceData& input,
    const json::Value& settings,const std::filesystem::path& root,const std::string& label) {
    using postprocess_detail::countSetting;
    const auto& states=input.values();
    const auto& time=input.time();
    const std::size_t samples=input.samples(),dimension=input.dimension();
    if (!samples||!dimension) throw std::invalid_argument("decomposition source must be samples by state");
    dynsyslab::core::NpzRecord output; std::string details;
    std::optional<dynsyslab::core::KoopmanModel> krom;
    if (method=="edmd") {
        if (const auto& dictionary=settings.at("dictionary");
            !dictionary.isNull()&&!std::holds_alternative<std::string>(dictionary.storage()))
            throw std::invalid_argument("edmd takes dictionary \"polynomial\" or \"rbf\"; for a dictionary object "
                "({\"kind\": ...}) use koopman_spectral with \"method\": \"edmd\"");
        dynsyslab::core::EDMDOptions options;
        options.regularization=settings.at("regularization").number(0.0);
        const std::string kind=settings.at("dictionary").string("polynomial");
        if (kind=="polynomial") {
            options.dictionary.kind=dynsyslab::core::DictionaryKind::polynomial;
            if (!settings.at("centers").array().empty())
                throw std::invalid_argument("edmd centers belong to dictionary \"rbf\"");
            options.dictionary.polynomialDegree=countSetting(settings,"polynomial_degree",2,1);
            options.dictionary.includeConstant=settings.at("include_constant").boolean(true);
        } else if (kind=="rbf") {
            options.dictionary.kind=dynsyslab::core::DictionaryKind::radialBasis;
            options.dictionary.radialBasisWidth=settings.at("width").number(1.0);
            for (const auto& center:settings.at("centers").array()) {
                if (center.array().size()!=dimension) throw std::invalid_argument("EDMD RBF center dimension mismatch");
                for (const auto& value:center.array()) {
                    if (!std::holds_alternative<double>(value.storage())) throw std::invalid_argument("EDMD RBF centers must be numbers");
                    options.dictionary.radialBasisCenters.push_back(value.number());
                }
                ++options.dictionary.centerCount;
            }
        } else throw std::invalid_argument("EDMD dictionary must be polynomial or rbf");
        const auto result=dynsyslab::core::extendedDynamicModeDecomposition(
            states,samples,dimension,postprocess_detail::uniformDeltaTime(input),options);
        output.arrays["modes"]=dynsyslab::core::NpyArray::fromComplex(
            {dimension,result.featureCount},result.modes);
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
        dynsyslab::core::FunctionDomain domain;
        domain.dimension=dimension;
        if (const auto identified=postprocess_detail::recordDomain(input)) domain=*identified;
        dynsyslab::core::EigenfunctionSamples sampled;
        sampled.modes=features; sampled.values=result.eigenfunctionValues; sampled.time=time;
        for (std::size_t k=0;k<samples;++k) sampled.sampleIndices.push_back(k);
        dynsyslab::core::DataOrigin origin{method,settings,{postprocess_detail::dataReference(input.path,"time_series")}};
        auto spectrum=result.spectrum;
        spectrum.withOrigin(origin);
        krom.emplace(std::move(spectrum),std::move(sampled),std::move(origin),
            std::vector<std::shared_ptr<const dynsyslab::core::FunctionRepresentation>>{
                std::make_shared<const dynsyslab::core::FunctionExpansion>(basis,std::move(coefficients),std::move(domain))});
        postprocess_detail::setOneStepResiduals(*krom,result.pairResiduals);
        postprocess_detail::setColumnReadouts(*krom,input,result.modes);
        details="\"dictionary\":\""+kind+"\",\"feature_count\":"
            +std::to_string(result.featureCount)+",\"rank\":"+std::to_string(result.featureCount)
            +",\"delta_t\":"+postprocess_detail::jsonNumber(result.deltaTime)+",\"regularization\":"
            +postprocess_detail::jsonNumber(options.regularization)+",\"eigenvalue_domain\":\"discrete-time\"";
    } else if (method=="havok") {
        dynsyslab::core::HAVOKOptions options;
        options.delays=countSetting(settings,"delays",100,2);
        options.rank=countSetting(settings,"rank",15,2);
        options.derivativeOrder=countSetting(settings,"derivative_order",2,1);
        const auto& observable=settings.at("observable");
        const std::string observableName=observable.string();
        if (observableName.empty()&&!std::holds_alternative<std::string>(observable.storage()))
            options.observableIndex=countSetting(settings,"observable",0);
        dynsyslab::core::HAVOKResult result;
        if (observableName.empty())
            result=dynsyslab::core::havokDecomposition(states,time,samples,dimension,options);
        else {
            auto system=dynsyslab::core::createSystem(postprocess_detail::systemConfiguration(input));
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
            +std::to_string(result.rank)+",\"derivative_order\":"+std::to_string(options.derivativeOrder)
            +",\"delta_t\":"+postprocess_detail::jsonNumber(result.deltaTime)+",\"time_label\":\"window start\",\"observable\":\""
            +postprocess_detail::escaped(observableName.empty()?std::to_string(options.observableIndex):observableName)+"\"";
    } else throw std::invalid_argument("unknown decomposition stage");
    const auto meta=postprocess_detail::withTrainingReferences(
        postprocess_detail::metadata(input,method,label,details),{input});
    // EDMD (Williams, Kevrekidis & Rowley, J. Nonlinear Sci. 25, 2015) publishes a krom: the spectrum with its
    // residuals, the expansion in the dictionary and the columns' readouts; modes and operator are properties.
    if (krom) return postprocess_detail::publishKrom(root,input,*krom,method,meta,std::move(output.arrays),input.record.channels);
    output.arrays["metadata_json"]=dynsyslab::core::NpyArray::fromString(meta);
    return postprocess_detail::publishObject(root,input,dynsyslab::core::object_kind::dynamicalModel,method,std::move(output));
}

}  // namespace dynsyslab::workflow
