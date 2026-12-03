#include "CoordinateChannels.hpp"
#include "OperatorFitSupport.hpp"
#include "PostprocessInternal.hpp"
#include "TimeSeriesSource.hpp"
#include <dynsyslab/core/OneStepResidual.hpp>
#include <dynsyslab/core/SpectrumArchive.hpp>

#include <dynsyslab/core/DmdControl.hpp>
#include <dynsyslab/core/EdmdControl.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/workflow/KromValidationPlan.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

namespace dynsyslab::workflow::postprocess_detail {
namespace {
namespace core=dynsyslab::core;

std::size_t rankSetting(const json::Value& settings,const char* name) {
    const auto& value=settings.at(name);
    const double n=value.number(-1);
    if(value.isNull()) return 0;
    if(!std::isfinite(n)||n<0||n!=std::floor(n)||n>1000000000)
        throw std::invalid_argument(std::string("DMDc ")+name+" must be a nonnegative integer");
    return static_cast<std::size_t>(n);
}

// Retain the selected array's stored units. In particular, never interpret
// two latent/measurement columns as r,v or call a system model to transform them.
SourceData measuredSource(const std::filesystem::path& path,
    const core::NpzRecord& archive,const std::string& snapshotKey) {
    SourceData source; source.path=path; source.metadataJson=archive.metadataJson();
    const auto& time=archive.at("time");
    const auto& data=archive.at(snapshotKey);
    if(time.shape.size()!=1||time.shape[0]<3||data.shape.empty()
        ||data.shape.size()>2||data.shape[0]!=time.shape[0])
        throw std::invalid_argument("DMDc requires time[N] and selected snapshots[N,d] (or [N])");
    auto times=time.doubles();
    if(!std::all_of(times.begin(),times.end(),[](double t){return std::isfinite(t);}))
        throw std::invalid_argument("DMDc time must be finite");
    const std::size_t samples=time.shape[0];
    source.record.series=core::TimeSeries(times,data.doubles(),data.shape.size()==1?1:data.shape[1]);
    const bool interval=archive.contains("control_interval_values");
    if(!interval&&!archive.contains("control_values"))
        throw std::invalid_argument("DMDc requires recorded control_interval_values or control_values");
    const auto& input=archive.at(interval?"control_interval_values":"control_values");
    if(input.shape.empty()||input.shape.size()>2
        ||input.shape[0]!=samples-(interval?1:0))
        throw std::invalid_argument("DMDc inputs must have N-1 interval rows or N sample rows");
    const std::size_t inputDimension=input.shape.size()==1?1:input.shape[1];
    auto inputs=input.doubles();
    inputs.resize((samples-1)*inputDimension);  // one row per interval
    source.record.inputs=inputSeries(times,std::move(inputs),inputDimension,true);
    source.record.inputsOnIntervals=true;
    return source;
}

// A record of the fit: as stored (its units are those of the windows), and as fitted.
struct ControlRecord { SourceData stored,fitted; };
// The kept snapshot pairs, and each source snapshot's time and row in the records concatenated in order.
struct ControlPairs { std::vector<double> x,y,u,time; std::vector<std::size_t> rows; };
} // namespace

std::filesystem::path runDmdControl(const std::filesystem::path& path,
    const json::Value& settings,const std::filesystem::path& root,const std::string& label,bool extended) {
    const auto input=core::readNpz(path);
    const auto key=settings.at("snapshot_array").string(input.contains("values")?"values":"states");
    const bool exports=settings.at("export_krom").boolean(false);
    // Stored units are kept, except for an exported krom: its functions are of the system's state, which a
    // dimensional solve record holds in physical units (normalizeSourceCoordinates).
    auto load=[&](const std::filesystem::path& file) {
        ControlRecord record{measuredSource(file,core::readNpz(file),key),{}};
        record.fitted=record.stored;
        if(exports&&key=="values") normalizeSourceCoordinates(record.fitted);
        return record;
    };
    const auto lead=load(path);
    const auto& source=lead.fitted;
    const auto n=source.dimension(),m=source.inputDimension();
    core::DmdControlOptions options;
    options.rank=rankSetting(settings,"rank");
    options.augmentedRank=rankSetting(settings,"augmented_rank");
    options.singularValueTolerance=settings.at("svd_tolerance").number(0);
    const double dt=uniformDeltaTime(source);
    // Tighter relative test than the legacy helper for very small physical dt.
    for(std::size_t i=1;i<source.samples();++i)
        if(source.time()[i]<=source.time()[i-1]||std::abs((source.time()[i]-source.time()[i-1])-dt)
            >1e-7*dt+16*std::numeric_limits<double>::epsilon()*std::abs(source.time()[i]))
            throw std::invalid_argument("DMDc requires uniform positive sample intervals");
    // Optional pair selection: time_window [t0, t1] and state_window [[lo, hi], ...] per snapshot
    // component. A pair is kept only when both of its snapshots lie inside both windows, so a fit can be
    // restricted to the neighbourhood of an operating point (for example an unstable target).
    // time_window may also name two of the source's metadata keys, {"from_metadata": ["drive_start",
    // "drive_stop"]}, so each record of a bank is fitted on its own active (e.g. forcing) interval.
    const auto& stateWindow=settings.at("state_window");
    if(!stateWindow.isNull()&&stateWindow.array().size()!=n)
        throw std::invalid_argument("DMDc state_window needs one [low, high] pair per snapshot component");
    // Appends the windowed snapshot pairs of one record (every record must match the first's
    // snapshot and input widths and its sample interval).
    auto collect=[&](const ControlRecord& both,ControlPairs& out,std::size_t offset) {
        const auto& record=both.fitted;
        const auto& stored=both.stored;  // the windows are in stored units
        if(record.dimension()!=n||record.inputDimension()!=m||std::abs(uniformDeltaTime(record)-dt)>1e-9*dt)
            throw std::invalid_argument("DMDc pooled and validation records must match the source's widths and sample interval");
        auto timeWindow=settings.at("time_window");
        // (The non-const at() of a JSON array would replace it by an object.)
        if(!std::as_const(timeWindow).at("from_metadata").isNull()) {
            const auto meta=json::parse(stored.metadataJson);
            json::Value::Array bounds;
            for(const auto& name:timeWindow.at("from_metadata").array()) {
                const auto& value=meta.at(name.string());
                if(!std::holds_alternative<double>(value.storage()))
                    throw std::invalid_argument("DMDc time_window: the source metadata has no number "+name.string());
                bounds.push_back(value);
            }
            if(bounds.size()!=2) throw std::invalid_argument("DMDc time_window from_metadata names two keys");
            timeWindow=json::Value(std::move(bounds));
        }
        auto inside=[&](std::size_t k) {
            if(!timeWindow.isNull()&&(stored.time()[k]<timeWindow.array().at(0).number()
                    ||stored.time()[k]>timeWindow.array().at(1).number())) return false;
            if(!stateWindow.isNull()) for(std::size_t j=0;j<n;++j) {
                const double v=stored.values()[k*n+j];
                const auto& b=stateWindow.array().at(j).array();
                if(v<b.at(0).number()||v>b.at(1).number()) return false;
            }
            return true;
        };
        for(std::size_t k=0;k+1<record.samples();++k) {
            if(!inside(k)||!inside(k+1)) continue;
            out.x.insert(out.x.end(),record.values().begin()+k*n,record.values().begin()+(k+1)*n);
            out.y.insert(out.y.end(),record.values().begin()+(k+1)*n,record.values().begin()+(k+2)*n);
            out.u.insert(out.u.end(),record.inputs().begin()+k*m,record.inputs().begin()+(k+1)*m);
            out.time.push_back(record.time()[k]); out.rows.push_back(offset+k);
        }
    };
    ControlPairs kept;
    std::size_t rows=source.samples(),available=source.samples()-1;
    collect(lead,kept,0);
    // pool_sources: further records fitted together with the source (pairs never cross records).
    json::Value::Array pooled;
    std::vector<SourceData> training{source};
    for(const auto& item:settings.at("pool_sources").array()) {
        const auto member=load(std::filesystem::u8path(item.string()));
        collect(member,kept,rows);
        rows+=member.fitted.samples(); available+=member.fitted.samples()-1;
        training.push_back(member.fitted); pooled.push_back(item);
    }
    const auto& x=kept.x; const auto& y=kept.y; const auto& u=kept.u;
    const std::size_t pairs=x.size()/n;
    if(pairs<2) throw std::invalid_argument("DMDc time_window/state_window keep fewer than two snapshot pairs");
    std::optional<core::EdmdControlResult> polynomial;
    core::DmdControlResult linear;
    if(extended) {
        if(settings.at("dictionary").string("polynomial")!="polynomial")
            throw std::invalid_argument("EDMDc currently supports the SINDy polynomial dictionary only");
        core::EdmdControlOptions liftedOptions;
        liftedOptions.regression=options;
        if(!settings.at("polynomial_degree").isNull())
            liftedOptions.polynomialDegree=rankSetting(settings,"polynomial_degree");
        liftedOptions.includeConstant=settings.at("include_constant").boolean(true);
        liftedOptions.normalize=settings.at("normalize").boolean(true);
        polynomial=core::extendedDynamicModeDecompositionWithControl(
            x,y,u,pairs,n,m,dt,liftedOptions);
    } else linear=core::dynamicModeDecompositionWithControl(x,y,u,pairs,n,m,dt,options);
    const auto& fit=polynomial?polynomial->lifted:linear;
    const auto r=fit.rank,features=fit.dimension;
    const std::string method=extended?"edmdc":"dmdc";
    core::NpzRecord archive;
    auto real=[&](const char* name,std::vector<std::size_t> shape,const std::vector<double>& v) {
        archive.arrays[name]=core::NpyArray::fromDoubles(std::move(shape),v);
    };
    auto complex=[&](const char* name,std::vector<std::size_t> shape,
                     const std::vector<std::complex<double>>& v) {
        archive.arrays[name]=core::NpyArray::fromComplex(std::move(shape),v);
    };
    real("operator",{r,r},fit.operatorMatrix);
    real("control_matrix",{r,m},fit.controlMatrix);
    real("projection_basis",{features,r},fit.basis);
    real("augmented_singular_values",{fit.augmentedSingularValues.size()},fit.augmentedSingularValues);
    real("output_singular_values",{fit.outputSingularValues.size()},fit.outputSingularValues);
    const auto& spectrum=fit.spectrum;
    core::writeSpectrumArrays(archive,spectrum);  // a zero multiplier has no finite continuous rate
    const bool continuousRates=spectrum.hasContinuousRates();
    complex("modes",{features,r},fit.modes);
    complex("exact_modes",{features,r},fit.exactModes);
    if(polynomial) {
        const auto& d=polynomial->dictionary;
        archive.arrays["polynomial_exponents"]=core::NpyArray::fromInt64s(
            {features,n},{d.exponents.begin(),d.exponents.end()});
        real("state_center",{n},d.center);
        real("state_scale",{n},d.scale);
    }
    if(fit.hasEigenfunctions) {
        complex("eigenfunction_coefficients",{r,features},fit.eigenfunctionCoefficients);
        complex("modal_input_matrix",{r,m},fit.modalInputMatrix);
        if(settings.at("save_eigenfunction_values").boolean(true)) {
            complex("eigenfunction_values",{source.samples(),r},
                polynomial?core::evaluateEdmdControlEigenfunctions(*polynomial,source.values(),source.samples())
                    :core::evaluateDmdControlEigenfunctions(fit,source.values(),source.samples()));
            real("time",{source.samples()},source.time());
        }
    }
    json::Value::Array warnings;
    if(!fit.fullRowRank) warnings.emplace_back("[X;U] is row-rank deficient: A and B are not separately identifiable in the full supplied space.");
    if(fit.augmentedRank<fit.augmentedNumericalRank) warnings.emplace_back("Augmented SVD was truncated: discarded directions are not identified.");
    if(!fit.hasEigenfunctions) warnings.emplace_back("Ill-conditioned/defective eigenbasis: modal eigenfunctions are omitted; A and B remain usable.");
    if(extended) warnings.emplace_back("Polynomial lifting does not generally preserve additive constant input coupling; validate held-out forced rollouts. No continuous B_psi is inferred.");
    json::Value::Object details{
        {"schema",extended?"dynsyslab.edmdc/v1":"dynsyslab.dmdc/v1"},{"eigenvalue_domain","discrete-time"},
        {"delta_t",dt},{"rank",static_cast<double>(r)},
        {"pairs",static_cast<double>(pairs)},{"available_pairs",static_cast<double>(available)},
        {"augmented_rank",static_cast<double>(fit.augmentedRank)},
        {"augmented_numerical_rank",static_cast<double>(fit.augmentedNumericalRank)},
        {"snapshot_dimension",static_cast<double>(n)},{"input_dimension",static_cast<double>(m)},
        {"feature_count",static_cast<double>(features)},
        {"snapshot_array",key},{"input_array",input.contains("control_interval_values")?"control_interval_values":"control_values"},
        {"input_alignment","row k drives snapshot k to k+1; final sample input unused"},
        {"coordinate_policy",extended?"selected source array; normalization fitted on X only and frozen; no state/EOM access":"selected source array in stored units; no state/EOM access or centering"},
        {"eigenfunction_representation",extended?"analytic-polynomial":"linear-projected-dmdc"},
        {"eigenfunction_independent_variable","selected source snapshot vector q"},
        {"eigenfunctions_available",fit.hasEigenfunctions},{"full_row_rank",fit.fullRowRank},
        {"one_step_relative_error",fit.oneStepRelativeError},
        {"projection_relative_error",fit.projectionRelativeError},
        {"retained_condition_number",fit.retainedConditionNumber},
        {"eigenvector_condition_number",fit.eigenvectorConditionNumber},
        {"error_dataset_role","training; not held-out validation (see validation)"},
        {"continuous_rates_available",continuousRates},
        {"continuous_rate_convention","principal log(mu)/dt; not a continuous input map"},
        {"settings",settings},{"warnings",std::move(warnings)}};
    if(polynomial) {
        details["dictionary"]="polynomial";
        details["polynomial_degree"]=static_cast<double>(polynomial->dictionary.degree);
        details["include_constant"]=polynomial->dictionary.includeConstant;
        details["normalize"]=settings.at("normalize").boolean(true);
        details["dictionary_order"]="SINDy canonical graded total-degree monomials";
        details["operator_coordinates"]="z = P^T Theta(q); modes reconstruct dictionary features";
        details["one_step_error_coordinates"]="normalized polynomial features";
        details["snapshot_one_step_relative_error"]=polynomial->snapshotOneStepRelativeError;
        details["snapshot_decoder"]="center + scale * predicted degree-one dictionary entries";
    }
    if(!pooled.empty()) details["pool_sources"]=json::Value(pooled);
    // validation_sources: one-step prediction of held-out records' windowed pairs, with the fit
    // frozen: ||y_hat - y|| / ||y|| and ||y_hat - y|| / ||y - x|| (error over the increment).
    {
        json::Value::Array scores;
        double sumError=0,sumEnergy=0,sumIncrement=0;
        for(const auto& item:settings.at("validation_sources").array()) {
            ControlPairs held;
            collect(load(std::filesystem::u8path(item.string())),held,0);
            const auto& vx=held.x; const auto& vy=held.y; const auto& vu=held.u;
            const auto count=vx.size()/n;
            if(count<1) throw std::invalid_argument("DMDc validation record keeps no snapshot pairs: "+item.string());
            const auto predicted=polynomial?core::predictEdmdControl(*polynomial,vx,vu,count):core::predictDmdControl(linear,vx,vu,count);
            double e=0,energy=0,increment=0;
            for(std::size_t i=0;i<vy.size();++i){e+=std::pow(predicted[i]-vy[i],2);energy+=vy[i]*vy[i];increment+=std::pow(vy[i]-vx[i],2);}
            sumError+=e;sumEnergy+=energy;sumIncrement+=increment;
            scores.push_back(json::Value::Object{{"source",item},{"pairs",static_cast<double>(count)},
                {"one_step_relative_l2",energy>0?std::sqrt(e/energy):0.0},{"error_over_increment_l2",increment>0?std::sqrt(e/increment):0.0}});
        }
        if(!scores.empty()) details["validation"]=json::Value::Object{{"records",json::Value(std::move(scores))},
            {"one_step_relative_l2",sumEnergy>0?std::sqrt(sumError/sumEnergy):0.0},
            {"error_over_increment_l2",sumIncrement>0?std::sqrt(sumError/sumIncrement):0.0}};
    }
    const auto text=json::dump(json::Value(std::move(details)));
    auto meta=json::parse(withTrainingReferences(metadata(source,method,label,text.substr(1,text.size()-2)),training));
    std::optional<core::KoopmanModel> exportable;
    if(fit.hasEigenfunctions) {
        const auto sourceMeta=json::parse(source.metadataJson);
        // Only a native solution's values have an unambiguous physical-state
        // contract. Arbitrary measured/latent snapshots need their own provider.
        if(key=="values"&&sourceMeta.at("schema").string()=="dynsyslab.solution/v1") {
            auto bank=polynomial?polynomial->eigenfunctionSet():linear.eigenfunctionSet();
            auto coordinates=core::FunctionDomain::physicalState(bank.functions.coordinateDimension());
            coordinates.names=bank.functions.coordinates().names;
            core::KoopmanModel model(bank.functions.withCoordinates(coordinates),bank.spectrum,systemConfiguration(source));
            if(continuousRates) {  // a rollout in continuous time needs the rates
                const auto plan=planAutonomousKoopmanValidation(model,{},root);
                auto refs=core::koopmanDatasetReferencesFromMetadata(meta);
                for(const auto& ref:core::koopmanDatasetReferencesFromMetadata(plan))core::mergeKoopmanDatasetReference(refs,ref);
                meta.object()["dataset_references"]=core::koopmanDatasetReferencesJson(refs);
                meta.object()["autonomous_validation_plan"]=plan;
            }
            if(exports) exportable.emplace(std::move(model));
        } else meta.object()["autonomous_validation_plan"]=json::Value::Object{
            {"status","coordinate-provider-required"},{"simulation_executed",false},
            {"message","Export the KROM with its system and frozen coordinate provider, then run the reuse-first autonomous validation lookup. Do not assume measured snapshots are physical states."}};
    }
    archive.arrays["metadata_json"]=core::NpyArray::fromString(json::dump(meta));
    const auto fitPath=publishObject(root,source,dynsyslab::core::object_kind::dynamicalModel,"koopman-"+method,std::move(archive));  // the controlled linear fit
    if(!exports) return fitPath;
    if(!exportable)
        throw std::invalid_argument("export_krom needs a fit with eigenfunctions on a native solution's state values");
    registerAdditionalObject(fitPath);  // the fit is the step's other object
    // Export the eigenfunction bank as a krom so krom_extract, input_map, KLQE and KLQR can use it. The
    // selected (windowed) training states and the eigenfunctions' values there (its samples) are
    // attached so krom_extract can refit named readouts on exactly the fitted domain.
    const auto values=polynomial?core::evaluateEdmdControlEigenfunctions(*polynomial,x,pairs)
                                :core::evaluateDmdControlEigenfunctions(linear,x,pairs);
    std::map<std::string,core::NpyArray> extra;
    extra["training_states"]=core::NpyArray::fromDoubles({pairs,n},x);
    {
        core::EigenfunctionSamples samples;
        samples.modes=r;
        samples.values=values;
        samples.sampleIndices=kept.rows;  // rows of the records concatenated in order
        samples.time=kept.time;
        exportable->setSamples(std::move(samples));
    }
    {
        core::DataOrigin origin{method,settings,{}};
        for(const auto& record:training) origin.inputs.push_back(dataReference(record.path,"time_series"));
        exportable->setOrigin(std::move(origin));
    }
    auto described=source;
    describeRecord(described);
    {   // The readout of every snapshot component: x ~ P W psi, through the degree-one entries of a lifted fit.
        const auto names=timeSeriesColumnNames(described);
        const std::size_t firstLinear=polynomial&&polynomial->dictionary.includeConstant?1:0;
        for(std::size_t j=0;j<n;++j) {
            const double scale=polynomial?polynomial->dictionary.scale[j]:1.0,center=polynomial?polynomial->dictionary.center[j]:0.0;
            std::vector<std::complex<double>> row;
            for(std::size_t k=0;k<r;++k) row.push_back(scale*fit.modes[((polynomial?firstLinear:0)+j)*r+k]);
            std::vector<double> channel;
            for(std::size_t k=0;k<pairs;++k) channel.push_back(x[k*n+j]);
            exportable->setReconstruction(names.at(j),channelModes(std::move(row),values,channel,center));
        }
    }
    // psi+ = diag(mu) psi + B u: the fit's input matrix on the eigenfunctions.
    if(exportable->inputDimension()==m)
        exportable->setDiscreteInputMap(method,{fit.modalInputMatrix,r,m,dt,
            method+" input matrix on its eigenfunctions (Proctor, Brunton & Kutz 2016; Korda & Mezic 2018)",{}});
    else
        meta.object()["input_map_unavailable"]="the record has "+std::to_string(m)+" inputs and the system "
            +std::to_string(exportable->inputDimension())+"; modal_input_matrix of the fit archive is the map";
    // Per-mode consistency on the fitted pairs: ||psi_j(x+) - mu_j psi_j(x) - b_j u|| / ||psi_j(x+) - psi_j(x)||
    // (ResDMD-style relative residual of the controlled model; Colbrook & Townsend, Comm. Pure Appl.
    // Math. 77, 2024, arXiv:2111.14889). krom_extract's principal rule uses it.
    const auto next=polynomial?core::evaluateEdmdControlEigenfunctions(*polynomial,y,pairs)
                              :core::evaluateDmdControlEigenfunctions(linear,y,pairs);
    std::vector<double> consistency(r,0.0);
    auto undriven=next;  // psi(x+) - b u
    for(std::size_t j=0;j<r;++j) {
        double num=0,den=0;
        for(std::size_t k=0;k<pairs;++k) {
            std::complex<double> drive=0; for(std::size_t i=0;i<m;++i) drive+=fit.modalInputMatrix[j*m+i]*u[k*m+i];
            undriven[k*r+j]-=drive;
            num+=std::norm(next[k*r+j]-fit.spectrum.values()[j]*values[k*r+j]-drive);
            den+=std::norm(next[k*r+j]-values[k*r+j]);
        }
        consistency[j]=den>0?std::sqrt(num/den):0.0;
    }
    setOneStepResiduals(*exportable,core::oneStepResiduals(values,undriven,fit.spectrum.values()),
                        core::residual_definition::oneStepWithInput);
    extra["mode_consistency"]=core::NpyArray::fromDoubles({r},consistency);
    meta.object()["edmdc_fit_archive"]=fitPath.generic_u8string();
    meta.object()["extraction_algorithm"]=method;
    return publishKrom(root,source,*exportable,"koopman-"+method+"-krom",json::dump(meta),std::move(extra),
                       described.record.channels);
}
} // namespace dynsyslab::workflow::postprocess_detail
