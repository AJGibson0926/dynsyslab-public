// The koopman_spectral family of post-processing methods (EDMD, ResDMD, mpEDMD, Hermitian, TLS and
// multiplicative DMD, stochastic ResDMD; Williams, Kevrekidis & Rowley 2015; Colbrook & Townsend 2024;
// Colbrook 2023) and SpecRKHS. A fit is published as one krom: its eigenpairs with their residuals, the
// pseudospectrum, its compressed operator, and two representations of the same eigenfunctions, the
// frozen-dictionary expansion and an interpolation over the physical states at the training columns.
// Settings "additional_sources" pool further records of the same system into the fit: each record's
// snapshot pairs carry its transverse weight (settings "source_weights", OrbitAverages.hpp: uniform, a
// list, or canonical area) divided by its number of pairs, so a family of orbits discretizes the
// invariant measure (time averages along each orbit, the weights across them).
#include "HankelAnalysis.hpp"
#include "JobDefaults.hpp"
#include "HdmdObjects.hpp"
#include "OperatorFitSupport.hpp"
#include "SampledDomain.hpp"
#include "TimeSeriesSource.hpp"
#include "OrbitAverages.hpp"
#include <optional>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <algorithm>
#include <cmath>
#include <complex>
#include "KoopmanSpectralSettings.hpp"
namespace dynsyslab::workflow::postprocess_detail {
namespace {
namespace c=dynsyslab::core;
// The domain of the frozen-dictionary eigenfunctions, read from the source record's own metadata (recordDomain).
// Only a one-delay window over all of the record's columns, in order, is a function of the record's
// coordinates; anything else (longer windows, column subsets) is data coordinates (nullopt):
//   a solve's full state                 the physical state;
//   an analytic coordinate change        y = h(x), the domain SINDy gives it (identity, a named
//     (identity, observable, channels)   observable map such as the echo; analyticCoordinateInput);
//   other coordinate records             data coordinates with no state map; a history provider's
//     (history, measured)                frozen transform is the measurement map (coordinateRecordDomain).
std::optional<c::FunctionDomain> spectralDomain(const SourceData& source,const json::Value& window,std::size_t dimension) {
    const auto& channels=window.at("channels");
    bool whole=window.at("delays").number(0)==1&&!channels.isNull()&&channels.array().size()==dimension
        &&dimension==source.dimension();
    for(std::size_t k=0;whole&&k<dimension;++k) {
        const auto& channel=channels.array()[k];
        whole=channel.at("lag_samples").number(0)==0&&channel.at("measurement_column").number(-1)==double(k);
    }
    if(!whole)return std::nullopt;
    return recordDomain(source);
}
// Settings a fit does not read are refused, not dropped.
void checkFitSettings(const json::Value& settings,const std::string& method,const std::string& stage) {
    const auto refuse=[&](const char* key,const char* why) {
        if(!settings.at(key).isNull())throw std::invalid_argument(stage+" does not read "+key+": "+why);
    };
    if(method=="specrkhs") {
        for(const char* key:{"weights","weight_policy","source_weights"})refuse(key,"section norms use no quadrature weights");
        refuse("fixed_eigenvalues","it computes the adjoint's spectrum");
        refuse("eigenfunction_representation","it publishes no eigenfunctions");
    } else {
        refuse("bandwidth","it is the kernel width of specrkhs (a dictionary has its own)");
        if(method!="stochastic_resdmd")
            for(const char* key:{"successor_replicates","replicate_count"})refuse(key,"replicated successors are stochastic_resdmd's");
    }
}
// The interpolation's states at the training columns, record by record, on the domain each record's origin
// leads to (SampledDomain.hpp): the physical state, or the sampled columns of data without one.
SampledDomain trainingDomain(const std::vector<SourceData>& records,const std::vector<std::vector<std::size_t>>& rows,
                             const c::HankelWindowLayout& layout) {
    std::vector<std::size_t> columns;
    for(const auto& channel:layout.channels)
        if(std::find(columns.begin(),columns.end(),channel.input)==columns.end())columns.push_back(channel.input);
    auto out=sampledDomain({},records.front().record,rows.front(),columns);
    for(std::size_t s=1;s<records.size();++s) {
        const auto own=sampledDomain({},records[s].record,rows[s],columns);
        if(own.domain.dimension!=out.domain.dimension||c::domainName(own.domain)!=c::domainName(out.domain))
            throw std::invalid_argument("pooled records give different interpolation domains: "+records[s].path.filename().u8string());
        out.states.insert(out.states.end(),own.states.begin(),own.states.end());
    }
    return out;
}
// The Koopman modes of the channels the fit read, at each window's label: the weighted least-squares
// coefficients on the pairs' eigenfunctions (Williams, Kevrekidis & Rowley 2015).
void channelReadouts(c::KoopmanModel& krom,const std::vector<SourceData>& records,const std::vector<std::vector<std::size_t>>& rows,
                     const c::HankelWindowLayout& layout,const std::vector<std::string>& names,const std::vector<double>& weights) {
    const auto& psi=krom.samples().values;const auto modes=krom.samples().modes,n=krom.samples().samples();
    auto weighted=psi;
    for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<modes;++j)weighted[i*modes+j]*=std::sqrt(weights[i]);
    std::vector<double> values(n*names.size());std::vector<std::complex<double>> targets(n*names.size());
    std::size_t at=0;
    for(std::size_t s=0;s<records.size();++s)for(const auto row:rows[s]) {
        for(std::size_t k=0;k<names.size();++k) {
            const auto& channel=layout.channels[k];
            const double v=records[s].record.series.value(row-channel.lag*layout.window.sampleStride,channel.input);
            values[at*names.size()+k]=v;targets[at*names.size()+k]=v*std::sqrt(weights[at]);
        }
        ++at;
    }
    const auto fitted=c::fitObservableReconstruction(weighted,n,modes,targets,names.size(),0.0,false,c::modesWithoutConjugate(krom));
    for(std::size_t k=0;k<names.size();++k) {
        std::vector<double> channel;for(std::size_t i=0;i<n;++i)channel.push_back(values[i*names.size()+k]);
        krom.setReconstruction(names[k],channelModes({fitted.matrix.begin()+std::ptrdiff_t(k*modes),
            fitted.matrix.begin()+std::ptrdiff_t((k+1)*modes)},psi,channel));
    }
}
}
std::filesystem::path runKoopmanSpectral(const SourceData& source,const json::Value& settings,
    const std::filesystem::path& root,const std::string& label,const std::string& method) {
    namespace c=dynsyslab::core;using namespace spectral_settings;
    if(method!="koopman_spectral"&&!settings.at("method").isNull()&&settings.at("method").string()!=method)
        throw std::invalid_argument(method+" is its own method; use koopman_spectral with \"method\" for another");
    const auto fitMethod=method=="koopman_spectral"?settings.at("method").string("resdmd"):method;
    checkFitSettings(settings,fitMethod,method);
    // Reuse the one shared observable/Hankel sampling contract, including immutable matrix reuse.
    auto sampling=settings;
    if(sampling.at("hankel_archive").isNull()&&sampling.at("observables").isNull()&&sampling.at("observable").isNull()) {
        json::Value::Array components;for(std::size_t i=0;i<source.dimension();++i)components.emplace_back(double(i));
        sampling.at("observables")=components;
    }
    if(sampling.at("hankel_archive").isNull()&&sampling.at("window").isNull())
        sampling.at("window")=json::Value::Object{{"delays",1.}};
    // "time_window": [start, stop] fits only the samples in that window of each record (as H-DMD's);
    // firsts[s] is the window's first sample in record s.
    if(!settings.at("time_window").isNull()&&!settings.at("hankel_archive").isNull())
        throw std::invalid_argument("time_window cannot apply to a stored Hankel matrix");
    // The lead record and any pooled records, each with its Hankel pairs.
    const auto pooled=fitRecords(source,settings,root,label);
    std::vector<std::size_t> firsts;std::vector<HankelAnalysis> inputs;std::vector<c::NpzRecord> matrices;
    for(const auto& record:pooled) {
        std::size_t first=0;const auto windowed=hankelTimeWindow(record,settings,first);firsts.push_back(first);
        inputs.push_back(prepareHankel(windowed,sampling,true,true));
        if(!settings.at("time_window").isNull())inputs.back().provenance.object()["time_window"]=settings.at("time_window");
        if(settings.at("save_matrix").boolean())matrices.push_back(hankelMatrixObject(windowed,inputs.back(),label,first));
    }
    const auto& input=inputs.front();const auto& h=input.matrix;c::KoopmanSnapshotPairs data;
    const double step=uniformDeltaTime(source);
    for(std::size_t s=1;s<pooled.size();++s)
        if(inputs[s].matrix.rows!=h.rows||json::dump(inputs[s].provenance.at("channels"))!=json::dump(input.provenance.at("channels"))
           ||std::abs(uniformDeltaTime(pooled[s])-step)>1e-9*step)
            throw std::invalid_argument("pooled records must give the same delay coordinates on the same clock");
    data.dimension=h.rows;
    // channel_scales shape the dictionary (centres, widths, products) but the functions are of the record's own
    // coordinates: the pairs are in recorded units, and the dictionary below carries the scales.
    std::vector<double> scales(h.rows);
    for(std::size_t j=0;j<h.rows;++j)scales[j]=h.channels[j%h.channels.size()].scale;
    auto shaping=data;  // x in the scaled coordinates
    for(const auto& in:inputs) {
        const auto& m=in.matrix;
        for(std::size_t i=0;i<m.columns;++i)for(std::size_t j=0;j<m.rows;++j) {
            shaping.x.push_back(m.x[j*m.columns+i]);
            data.x.push_back(m.x[j*m.columns+i]*scales[j]);data.y.push_back(m.y[j*m.columns+i]*scales[j]);
        }
        data.samples+=m.columns;
    }
    shaping.samples=data.samples;
    data.weights=numbers(settings.at("weights"));
    const auto policy=settings.at("weight_policy").string("uniform");
    if(pooled.size()>1&&!data.weights.empty())
        throw std::invalid_argument("pooled fits weight records with source_weights, not per-pair weights");
    if(pooled.size()>1&&fitMethod!="specrkhs") {
        // Each record's average (uniform, or the policy's weights along it), times its transverse weight.
        const auto w=recordWeights(settings.at("source_weights"),pooled);
        for(std::size_t s=0;s<inputs.size();++s)
            for(const double along:c::koopmanSampleWeights(inputs[s].matrix.columns,{},policy))data.weights.push_back(w[s]*along);
    }
    // Ticks as rows of the records concatenated in order, like the samples'.
    c::NpzRecord layout;std::vector<std::size_t> offsets;
    {
        HankelAnalysis all;std::size_t offset=0;
        for(std::size_t s=0;s<pooled.size();++s) {
            offsets.push_back(offset);
            for(const auto tick:inputs[s].matrix.starts)all.matrix.starts.push_back(offset+firsts[s]+tick);
            for(const auto tick:inputs[s].matrix.ends)all.matrix.ends.push_back(offset+firsts[s]+tick);
            offset+=pooled[s].samples();
        }
        archiveHankelLayout(layout,all,false);
    }
    const auto publishMatrices=[&] {
        for(std::size_t s=0;s<matrices.size();++s)
            registerAdditionalObject(publishObject(root,pooled[s],c::object_kind::matrix,"hankel_matrix",std::move(matrices[s])));
    };
    if(fitMethod=="specrkhs") {  // adjoint sections, not a forward model: a report
        c::KoopmanSnapshotPairs sections=shaping;  // its kernel's width is in the scaled coordinates
        for(std::size_t i=0;i<data.y.size();++i)sections.y.push_back(data.y[i]/scales[i%h.rows]);
        c::SpectralDiagnostics result;result.rkhsAdjoints.push_back(c::rkhsAdjointSpectrum(sections,settings.at("bandwidth").number(1),
            count(settings.at("rank")),settings.at("svd_tolerance").number(jobDefault("koopman-spectral-postprocess.svd_tolerance")),residualGrid(settings.at("residual_grid"))));
        layout.arrays["spectral_diagnostics_json"]=c::NpyArray::fromString(json::dump(c::spectralDiagnosticsJson(result)));
        auto meta=json::parse(metadata(source,"specrkhs",label,""));
        meta.object()["hankel_window"]=input.provenance;
        meta.object()["delta_t"]=step*double(h.window.sampleStride);
        layout.arrays["metadata_json"]=c::NpyArray::fromString(withTrainingReferences(json::dump(meta),pooled));
        const auto report=publishObject(root, source, dynsyslab::core::object_kind::report, "koopman-specrkhs",std::move(layout));
        publishMatrices();
        return report;
    }
    if(!settings.at("rigged_measures").isNull())
        throw std::invalid_argument("rigged_measures is a stage of its own: add a rigged_measure stage on this krom");
    data.successorReplicates=numbers(settings.at("successor_replicates"));data.replicateCount=count(settings.at("replicate_count"));
    auto fitSettings=settings;fitSettings.at("method")=fitMethod;
    // fixed_eigenvalues {"krom": PATH, "modes": [indices]}: another fit's continuous eigenvalues (all
    // of them when modes is absent), e.g. an H-DMD spectrum for ResDMD's residual-minimizing functions.
    if(const auto& fixed=settings.at("fixed_eigenvalues");std::holds_alternative<json::Value::Object>(fixed.storage())) {
        const auto reference=c::loadKoopmanModel(std::filesystem::u8path(fixed.at("krom").string())).spectrum();
        json::Value::Array chosen;
        auto add=[&](std::size_t j){
            if(j>=reference.size())throw std::invalid_argument("fixed_eigenvalues mode index out of range");
            const auto rate=reference.continuousRate(j);
            if(!rate)throw std::invalid_argument("fixed_eigenvalues: pair "+std::to_string(j)
                +" of that krom has a zero multiplier, which has no continuous rate; list the \"modes\" to take");
            chosen.emplace_back(json::Value::Array{rate->real(),rate->imag()});
        };
        if(fixed.at("modes").isNull())for(std::size_t j=0;j<reference.size();++j)add(j);
        else for(const auto& v:fixed.at("modes").array())add(count(v));
        fitSettings.at("fixed_eigenvalues")=json::Value(std::move(chosen));
    }
    const double dt=step*double(h.window.sampleStride);
    auto fitOptions=options(fitSettings,dt);
    if(!settings.at("sample_interval").isNull()&&std::abs(fitOptions.sampleInterval-dt)>1e-10*fitOptions.sampleInterval)
        throw std::invalid_argument("Spectral sample interval differs from paired Hankel shift");
    if(pooled.size()>1)fitOptions.weightPolicy="uniform";  // the policy is in the weights of each record already
    const auto domain=spectralDomain(pooled.front(),input.provenance,data.dimension);
    c::FunctionDomain unidentified;unidentified.dimension=data.dimension;
    const auto functions=c::dictionaryOfUnscaledCoordinates(dictionary(settings,shaping),scales);
    auto fit=c::fitKoopmanSpectral(data,functions,fitOptions,domain?*domain:unidentified);
    {
        auto compression=*fit.compression();compression.coordinateContract=json::dump(input.provenance);
        if(pooled.size()>1&&policy!="uniform")compression.assumptions+=" Smooth Birkhoff weights along each pooled record.";
        fit.setCompression(std::move(compression));
    }
    // The weights the fit used: the given or pooled ones, else the policy's.
    const auto fitWeights=c::koopmanSampleWeights(data.samples,data.weights,data.weights.empty()?policy:"uniform");
    c::fitFeatureReadout(fit,"coordinates",data.x,data.x,data.dimension,fitWeights);
    // The eigenfunctions' values at the training columns and the physical states there, for the
    // interpolation representation.
    const auto& expansion=c::frozenDictionaryExpansion(fit);
    c::EigenfunctionSamples samples;
    samples.modes=fit.spectrum().size();
    {
        const auto phi=fit.compression()->dictionary.evaluate(data.x);const auto n=fit.compression()->dictionary.size();
        samples.values.assign(data.samples*samples.modes,{});
        for(std::size_t i=0;i<data.samples;++i)for(std::size_t j=0;j<samples.modes;++j)for(std::size_t k=0;k<n;++k)
            samples.values[i*samples.modes+j]+=phi[i*n+k]*expansion.coefficients()[j*n+k];
    }
    // The rows of every training column, record by record (sample indices count across the pooled records in
    // order).
    std::vector<std::vector<std::size_t>> rows(pooled.size());
    for(std::size_t s=0;s<pooled.size();++s) {
        const auto& m=inputs[s].matrix;
        for(std::size_t j=0;j<m.columns;++j) {
            const auto tick=firsts[s]+(inputs[s].alignEnd?m.ends.at(j):m.starts.at(j));
            rows[s].push_back(tick);
            samples.time.push_back(pooled[s].time().at(tick));
            samples.sampleIndices.push_back(offsets[s]+tick);
        }
    }
    const auto window=recordWindowLayout(input,pooled.front().record,input.alignEnd?h.ends.at(0)-h.starts.at(0):0);
    const auto sampled=trainingDomain(pooled,rows,window);
    std::vector<std::shared_ptr<const c::FunctionRepresentation>> representations;
    representations.push_back(std::make_shared<const c::FunctionExpansion>(expansion));
    representations.push_back(c::interpolateSamples(sampled.states,data.samples,sampled.domain,samples.values,{},8,
                                                    method+" eigenfunctions at their training columns"));
    c::DataOrigin origin{method,settings,{dataReference(source.path,"time_series")}};
    for(std::size_t s=1;s<pooled.size();++s)origin.inputs.push_back(dataReference(pooled[s].path,"time_series"));
    // The K-ROM evaluates the first representation. Setting "eigenfunction_representation": "auto"
    // (default) evaluates the frozen expansion when its coordinates are identified (spectralDomain:
    // the state, h(x), or measured/history coordinates), else the interpolation on the physical
    // states; "expansion" requires identified coordinates; "interpolation" always uses the states.
    const auto choice=settings.at("eigenfunction_representation").string("auto");
    if(choice!="auto"&&choice!="expansion"&&choice!="interpolation")
        throw std::invalid_argument("eigenfunction_representation must be auto, expansion or interpolation");
    if(choice=="expansion"&&!domain)
        throw std::invalid_argument("eigenfunction_representation expansion needs identified coordinates: "
                                    "one delay over all of the record's columns");
    if(choice=="interpolation"||!domain)
        std::swap(representations.front(),representations.back());
    // The fit's own spectrum: its pairs (a zero multiplier has no continuous rate), residuals, the pseudospectrum
    // with its minimizers (Colbrook & Townsend 2024).
    auto spectrum=fit.spectrum();
    spectrum.withOrigin(origin);
    c::KoopmanModel krom(std::move(spectrum),std::move(samples),origin,std::move(representations));
    krom.setCompression(*fit.compression());
    krom.setSpectralDiagnostics(fit.spectralDiagnostics());  // invariance, stochastic residuals
    std::vector<std::string> names;  // the columns' names, as in H-DMD's readouts
    for(const auto& channel:input.provenance.at("channels").array()) {
        const auto lag=std::size_t(channel.at("lag_samples").number(0));
        names.push_back(channel.at("base").string(channel.at("name").string())+(lag?"_lag"+std::to_string(lag):""));
    }
    channelReadouts(krom,pooled,rows,window,names,fitWeights);
    auto meta=json::parse(metadata(source,method,label,"\"eigenvalue_domain\":\"discrete-time\",\"delta_t\":"+jsonNumber(dt)
        +",\"rank\":"+std::to_string(fit.compression()->rank)+",\"spectral_method\":\""+fitMethod+"\""));
    meta.object()["hankel_window"]=input.provenance;
    meta.object()["dictionary"]=json::Value::Object{{"kind",functions.kind},{"features",double(functions.size())}};
    if(pooled.size()>1)meta.object()["pooled"]=json::Value::Object{{"trajectories",double(pooled.size())},
        {"columns",double(data.samples)},{"boundaries_preserved",true},
        {"sample_indices","rows of the input records concatenated in origin order"}};
    const auto path=publishKrom(root,source,krom,"koopman-"+method,withTrainingReferences(json::dump(meta),pooled),
        std::move(layout.arrays),source.record.channels);
    publishMatrices();
    return path;
}
}
