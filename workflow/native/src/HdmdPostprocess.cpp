#include "HankelAnalysis.hpp"
#include "JobDefaults.hpp"
#include "HdmdObjects.hpp"
#include "OperatorFitSupport.hpp"
#include "SampledDomain.hpp"
#include "TimeSeriesSource.hpp"
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <algorithm>
#include <dynsyslab/core/Spectral.hpp>
#include <dynsyslab/core/Reconstruction.hpp>
#include <optional>
#include <set>
#include <stdexcept>
namespace dynsyslab::workflow::postprocess_detail {
namespace {
namespace c = dynsyslab::core;

c::HankelDMDOptions hdmdOptions(const json::Value& settings, const std::vector<HdmdMember>& members) {
    const auto& lead=members.front().hankel;
    c::HankelDMDOptions options;
    options.matrixSize=0;
    for(const auto& m:members)options.matrixSize+=m.hankel.matrix.columns;
    options.samplingWindow=lead.matrix.window.delays;
    options.snapshotStride=lead.matrix.window.snapshotStride;
    options.sampleStride=lead.matrix.window.sampleStride;
    options.alignToWindowEnd=lead.alignEnd;
    options.channelScales=lead.scales;
    options.rank=countSetting(settings,"rank",0);
    options.singularValueTolerance=settings.at("svd_tolerance").number(jobDefault("hdmd-postprocess.svd_tolerance"));
    // "rank_rule": "optimal_hard_threshold" (Gavish-Donoho) truncates the noise floor of noisy data
    const auto rule=settings.at("rank_rule").string("tolerance");
    if(rule!="tolerance"&&rule!="optimal_hard_threshold")
        throw std::invalid_argument("hdmd rank_rule must be tolerance or optimal_hard_threshold");
    options.optimalHardThreshold=rule=="optimal_hard_threshold";
    // The terminal amplitude belongs to one trajectory's last window; pooled modes keep DMD order unless asked.
    options.terminalAmplitudeEnergySort=
        settings.at("mode_sort").string(members.size()>1?"none":"terminal-amplitude-energy")!="none";
    return options;
}

// The stretch of a record its matrix reads: matrix_size and sampling_window can cover less of the time window
// than it holds.
json::Value timeRead(const HdmdMember& m) {
    const auto& h=m.hankel.matrix;
    const auto lastRead=h.ends.back()+h.window.sampleStride;
    // A stored matrix's ticks and a windowed stretch's both index `windowed` (the two are never combined).
    return json::Value::Object{{"start",m.windowed.time().at(h.starts.front())},
        {"stop",m.windowed.time().at(std::min(lastRead,m.windowed.samples()-1))},
        {"available_stop",m.windowed.time().back()}};
}

// Readouts of catalogue observables of the state, found through each record's origin, never a copy
// carried by H-DMD.
void observableReadouts(c::KoopmanModel& set, const std::vector<HdmdMember>& members, const json::Value& settings,
                        std::set<std::string>& keys) {
    if(settings.at("reconstruction_observables").array().empty())return;
    std::vector<std::vector<double>> times(members.size());
    for(std::size_t k=0;k<set.samples().samples();++k)
        times[hdmdRow(members,set.samples().sampleIndices[k]).first].push_back(set.samples().time[k]);
    std::vector<double> states;
    std::unique_ptr<c::ODESystem> system;
    for(std::size_t i=0;i<members.size();++i) {
        if(times[i].empty())continue;
        const auto found=statesAtSamples(members[i].view.record,times[i]);
        if(!found)throw std::invalid_argument("reconstruction_observables needs the producing system's states; this input has none");
        if(!system)system=c::createSystem(found->system);
        states.insert(states.end(),found->values.begin(),found->values.end());
    }
    const auto catalog=system->observableCatalog();
    for(const auto& item:settings.at("reconstruction_observables").array()) {
        const auto name=item.string();
        if(!keys.insert(safeArrayKey(name)).second)throw std::invalid_argument("duplicate reconstruction name");
        const auto& observable=catalog.at(name);
        const auto real=observable.evaluateRealBatch(states,set.samples().samples());
        set.setReconstruction(name,c::fitObservableReconstruction(set.samples().values,set.samples().samples(),
            set.samples().modes,std::vector<std::complex<double>>(real.begin(),real.end()),observable.outputDimension(),
            settings.at("reconstruction_ridge").number(),false,c::modesWithoutConjugate(set)));
    }
}
}  // namespace

// H-DMD of one record, or pooled over several ("additional_sources"; HdmdPooled.cpp). Input: one or more time
// series on a common clock, and nothing else.
std::filesystem::path runHdmd(const SourceData& full, const json::Value& settings,
                              const std::filesystem::path& root, const std::string& label) {
    if(!settings.at("interpolation_coordinate_observable").isNull())
        throw std::invalid_argument("hdmd does not read interpolation_coordinate_observable; "
            "name the coordinates in \"interpolation_domain\": [observables]");
    auto members=hdmdMembers(full,settings,root,label);
    const bool pooled=members.size()>1;
    const auto& lead=members.front();
    const auto& record=lead.view.record;
    const auto options=hdmdOptions(settings,members);
    json::Value::Array read;
    std::vector<double> columns;
    for(const auto& m:members){read.push_back(timeRead(m));columns.push_back(double(m.hankel.matrix.columns));}
    // H-DMD publishes data objects only: its K-ROM (spectrum, eigenfunctions, the readouts C of its
    // channels and requested observables) and on request the Hankel matrix of each record it read.
    std::vector<c::NpzRecord> matrices;
    if(settings.at("save_matrix").boolean())
        for(const auto& m:members)matrices.push_back(hankelMatrixObject(m.windowed,m.hankel,label,m.first));
    const std::size_t labelOffset=lead.hankel.alignEnd?lead.hankel.matrix.ends.at(0)-lead.hankel.matrix.starts.at(0):0;
    const double sourceStep=uniformDeltaTime(lead.windowed);
    // The fit consumes the matrix data; each member's window and provenance keep the layout.
    const auto result=c::fitHankelDMD(hdmdPairs(members),lead.hankel.names,sourceStep,options);

    const HdmdFitContext context{&members,labelOffset,&settings};
    std::set<std::string> keys;
    for(const auto& name:result.observableNames)
        if(!keys.insert(safeArrayKey(name)).second)throw std::invalid_argument("observable archive keys collide");
    // Each pair carries its one-step residual on the fit's own pairs, ||psi(y) - mu psi(x)|| / ||psi(x)|| with
    // psi = W^-1 U^T on windows (Eigenpair.hpp; Arbabi & Mezic 2017; the residual of Colbrook & Townsend 2024).
    auto set=hdmdEigenfunctions(result,context);
    std::map<std::string,c::NpyArray> arrays;
    arrays["sample_interval"]=c::NpyArray::fromDoubles({1},{result.deltaTime});
    // Errors of the default representation on its default domain (first in each list).
    arrays["eigenfunction_value_error"]=c::NpyArray::fromDoubles({result.rank},hdmdValueErrors(set,context));
    const json::Value errorBlock=json::Value::Object{{"representation",set.representation().name},
        {"domain",c::domainName(set.representation().function->coordinates())},{"samples",double(set.samples().samples())},
        {"arrays",json::Value::Array{json::Value("eigenfunction_value_error")}},{"residual","eigenpair_residual"}};
    arrays["reconstruction_matrix"]=c::NpyArray::fromComplex({result.observableNames.size(),result.rank},result.reconstructionMatrix);
    observableReadouts(set,members,settings,keys);
    arrays["hankel_singular_values"]=c::NpyArray::fromDoubles({result.singularValues.size()},result.singularValues);
    arrays["terminal_modal_amplitudes"]=c::NpyArray::fromComplex({result.rank},result.modalAmplitudes);
    std::vector<double> indices; for (auto value : result.sourceModeIndices) indices.push_back(static_cast<double>(value));
    arrays["energy_sort_source_indices"]=c::NpyArray::fromDoubles({result.rank},indices);
    if(pooled)arrays["trajectory_columns"]=c::NpyArray::fromDoubles({columns.size()},columns);
    auto meta=json::parse(metadata(lead.windowed, "hankel-dmd", label,
        "\"eigenvalue_domain\":\"discrete-time\",\"full_spectrum_retained\":"
        + std::string(result.rank==result.singularValues.size()?"true":"false")
        + ",\"mode_sort\":\"" + std::string(options.terminalAmplitudeEnergySort ? "terminal-amplitude-energy" : "none")
        + "\",\"matrix_size\":" + std::to_string(options.matrixSize)
        + ",\"observable\":\"" + escaped(result.observableName) + "\""
        + ",\"eigenfunction_representation\":\"scattered-interpolation\""
        + ",\"gradient_backend\":\"finite-difference\",\"interpolation_neighbors\":"
        + std::to_string(countSetting(settings,"interpolation_neighbors",8,1))
        + ",\"gradient_relative_step\":0.000001"
        + ",\"eigenfunction_provenance\":\"H-DMD K-ROM (dynsyslab.krom/v1)\""
        + ",\"hankel_window\":"+json::dump(lead.hankel.provenance)
        + ",\"delta_t\":" + json::dump(json::Value(result.deltaTime))
        + ",\"sampling_window\":" + std::to_string(result.delayCount)
        + ",\"matrix_rows\":" + std::to_string(result.matrixRows)
        + ",\"matrix_columns\":" + std::to_string(result.matrixColumns)
        + ",\"hankel_contract\":\"joint-hankel/v1\",\"row_layout\":\"delay-major\""
        + ",\"observables\":"+jsonStringArray(result.observableNames)
        + ",\"channel_scales\":"+jsonArray(options.channelScales)
        + ",\"snapshot_stride\":"+std::to_string(options.snapshotStride)
        + ",\"reference_delay\":"+std::to_string(result.referenceDelay)
        + ",\"delay_count\":"+std::to_string(result.delayCount)
        + ",\"sample_stride\":"+std::to_string(options.sampleStride)
        + ",\"rank\":" + std::to_string(result.rank)));
    // Without a window the history is shortened to leave matrix_size pairs: the delays asked for, when fewer were used.
    if(const auto requested=countSetting(settings,"sampling_window",result.delayCount,1);requested!=result.delayCount)
        meta.object()["requested_sampling_window"]=double(requested);
    meta.object()["time_read"]=pooled?json::Value(read):read.front();
    if(pooled)meta.object()["pooled"]=json::Value::Object{{"trajectories",double(members.size())},{"columns",double(result.matrixColumns)},
        {"boundaries_preserved",true},{"sample_indices","rows of the input records concatenated in origin order"}};
    meta.object()["eigenfunction_errors"]=errorBlock;
    // Properties of the eigenfunctions as H-DMD produced them (per eigenfunction, except the input's
    // Hankel singular values, which describe the data the method read).
    meta.object()["object_properties"]=json::Value::Object{
        {"per_eigenfunction",json::Value::Array{"eigenfunction_value_error",
                                                 "terminal_modal_amplitudes","energy_sort_source_indices"}},
        {"of_input",json::Value::Array{"hankel_singular_values"}}};
    std::vector<SourceData> training;
    for(const auto& m:members)training.push_back(m.windowed);
    const auto krom=publishKrom(root,lead.windowed,set,pooled?"koopman-hankel-dmd-pooled":"koopman-hankel-dmd",
        withTrainingReferences(json::dump(meta),training),std::move(arrays),record.channels);
    for(std::size_t i=0;i<matrices.size();++i)
        registerAdditionalObject(publishObject(root,members[i].windowed,c::object_kind::matrix,"hankel_matrix",std::move(matrices[i])));
    return krom;
}


}
