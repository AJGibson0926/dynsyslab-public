#include <dynsyslab/core/ScientificCompatibility.hpp>
#include "JobDefaults.hpp"
#include <dynsyslab/workflow/EstimationPostprocess.hpp>
#include "ObservationSource.hpp"
#include "ModelBindingOptions.hpp"
#include "BalancedTruncationSettings.hpp"

#include <dynsyslab/core/Text.hpp>

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/Estimation.hpp>
#include <dynsyslab/core/EstimationRuntime.hpp>
#include <dynsyslab/core/KoopmanSplit.hpp>
#include <dynsyslab/core/ReducedOrderEstimation.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/numerics/MatrixFunctions.hpp>

#include <algorithm>
#include <chrono>
#include <cctype>
#include <cmath>
#include <ctime>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace {

std::string escaped(const std::string& value) {
    std::string result;
    for (const char item:value) {
        if (item=='"' || item=='\\') result.push_back('\\');
        if (item=='\n') result+="\\n"; else if (item!='\r') result.push_back(item);
    }
    return result;
}


std::vector<double> numbers(const json::Value& values) {
    std::vector<double> result;
    for (const auto& value:values.array()) result.push_back(value.number());
    return result;
}

std::vector<double> diagonal(std::size_t size,double scalar,const json::Value& values) {
    std::vector<double> result(size*size,0.0);
    if (!values.array().empty()) {
        if (values.array().size()!=size) throw std::invalid_argument("covariance diagonal has wrong size");
        for (std::size_t i=0;i<size;++i) result[i*size+i]=values.array()[i].number();
    } else for (std::size_t i=0;i<size;++i) result[i*size+i]=scalar;
    return result;
}

// The input applied on each of the record's intervals, in the K-ROM's units (interval x input): u_k held,
// or, when the solver evaluated its command continuously, the mean of the interval's ends. Empty when the
// record carries no input or only zeros.
std::vector<double> intervalInputs(const std::filesystem::path& path,const postprocess_detail::SourceData& observed) {
    if(observed.inputs().empty())return {};
    auto source=observed;
    const auto archive=dynsyslab::core::readNpz(path);
    // The measured-array route keeps the archive's input units; the record's own loader rescales them.
    if(archive.contains("values")||archive.contains("states"))source=postprocess_detail::loadSource(path);
    if(source.samples()!=observed.samples())throw std::invalid_argument("klqe: the record's inputs and measurements differ in samples");
    const auto& u=source.inputs();
    if(std::all_of(u.begin(),u.end(),[](double v){return v==0.0;}))return {};
    const auto meta=source.metadataJson.empty()?json::Value{}:json::parse(source.metadataJson);
    const auto evaluation=meta.at("control_evaluation").string();
    const bool linear=!source.record.inputsOnIntervals&&!evaluation.empty()&&evaluation!="sampled";
    const std::size_t m=source.inputDimension(),intervals=observed.samples()-1;
    std::vector<double> result(intervals*m);
    for(std::size_t k=0;k<intervals;++k)for(std::size_t a=0;a<m;++a)
        result[k*m+a]=linear?0.5*(u[k*m+a]+u[(k+1)*m+a]):u[k*m+a];
    return result;
}

std::string complexJson(const std::vector<std::complex<double>>& values) {
    std::ostringstream out; out<<'[';
    for (std::size_t i=0;i<values.size();++i) {
        if (i) out<<',';
        out<<"{\"real\":"<<std::setprecision(17)<<values[i].real()
           <<",\"imag\":"<<values[i].imag()<<'}';
    }
    out<<']'; return out.str();
}


std::vector<std::size_t> selectedModes(const json::Value& settings) {
    std::vector<std::size_t> result;
    for (const auto& value:settings.at("selected_modes").array())
        result.push_back(static_cast<std::size_t>(value.number()));
    return result;
}

dynsyslab::core::ObservabilityOptions observabilityOptions(
    const json::Value& settings,std::size_t stateDimension) {
    dynsyslab::core::ObservabilityOptions result;
    const std::string method=settings.at("observability_method").string("matrix");
    if (method=="matrix")
        result.method=dynsyslab::core::ObservabilityMethod::classicalMatrix;
    else if (method=="discrete-gramian")
        result.method=dynsyslab::core::ObservabilityMethod::discreteGramian;
    else if (method=="continuous-gramian")
        result.method=dynsyslab::core::ObservabilityMethod::continuousFiniteGramian;
    else if (method=="continuous-infinite-gramian")
        result.method=dynsyslab::core::ObservabilityMethod::continuousInfiniteGramian;
    else throw std::invalid_argument("unknown observability method: "+method);
    const double blocks=settings.at("observability_blocks").number();
    if (blocks!=0.0) {
        if (!std::isfinite(blocks) || blocks<1.0 || std::floor(blocks)!=blocks
            || blocks>9007199254740991.0)
            throw std::invalid_argument("observability_blocks must be a positive integer");
        result.blockCount=static_cast<std::size_t>(blocks);
    } else result.blockCount=stateDimension;
    result.horizon=settings.at("observability_horizon").number(1.0);
    result.sampleTime=settings.at("observability_sample_time").number();
    result.relativeTolerance=settings.at("observability_tolerance").number(jobDefault("estimation-postprocess.observability_tolerance"));
    result.maximumAbsoluteEntry=
        settings.at("observability_maximum_entry").number(jobDefault("estimation-postprocess.observability_maximum_entry"));
    return result;
}

std::string numberJson(double value) {
    if (!std::isfinite(value)) return "null";
    std::ostringstream out; out<<std::setprecision(17)<<value; return out.str();
}

}  // namespace

std::filesystem::path runEstimationPostprocess(
    const std::string& method,const std::filesystem::path& sourcePath,
    const json::Value& settings,const std::filesystem::path& root,const std::string& label) {
    const auto source=dynsyslab::core::readNpz(sourcePath);
    const std::string measurement=postprocess_detail::requiredText(settings,"measurement",method);
    const auto arrayName=settings.at("measurement_array").string(
        source.contains("measurement_values")?"measurement_values":measurement);
    const auto observed=postprocess_detail::loadObservationSource(sourcePath,arrayName,measurement);
    const auto config=postprocess_detail::observationSystem(observed);
    const std::string kromPath=settings.at("krom").string();
    if (kromPath.empty()) throw std::invalid_argument("estimation requires a KROM path");
    auto model=config?dynsyslab::core::loadKoopmanModel(
            dynsyslab::core::wide(kromPath),*config,selectedModes(settings),modelBindingOptions(settings)):
        dynsyslab::core::loadKoopmanModel(dynsyslab::core::wide(kromPath),selectedModes(settings));
    // A measurement with no recorded system (for example laboratory data) may drive a physical K-ROM
    // only when the job says it is external data; the result records that origin.
    const bool externalMeasurement=settings.at("measurement_origin").string()=="external";
    if(!config&&model.hasPhysicalSystem()&&!externalMeasurement)
        throw std::invalid_argument("the measurement source records no physical system, but the KROM does; "
                                    "set measurement_origin \"external\" for measured data");
    const std::string stateName=settings.at("output_reconstruction").string(
        settings.at("state_reconstruction").string(model.hasReconstruction("state")?"state":""));
    const std::size_t n=model.splitDimension();
    if (!model.hasReconstruction(measurement) || (!stateName.empty()&&!model.hasReconstruction(stateName)))
        throw std::invalid_argument("requested KROM reconstruction map is unavailable");
    const std::size_t p=model.reconstruction(measurement).outputs;
    if(observed.dimension()!=p)throw std::invalid_argument("Measurement components differ from the KROM reconstruction");
    const auto Q=dynsyslab::core::splitCovariance(model,numbers(settings.at("process_diagonal")),
        settings.at("process_variance").number(1.0),"process covariance");
    const auto R=diagonal(p,settings.at("measurement_variance").number(jobDefault("estimation-postprocess.measurement_variance")),
                          settings.at("measurement_diagonal"));
    // Observability is a property of (A, C): a pair that is not detectable is analysed without an estimator.
    const auto generator=model.generatorSplit();
    const auto measurementMatrix=dynsyslab::core::reconstructionSplitMatrix(model,model.reconstruction(measurement));
    const bool detectable=dynsyslab::numerics::isDetectable(generator,measurementMatrix,n,p);
    const bool estimator=method=="klqe"||detectable;
    dynsyslab::core::KoopmanLQEDesign design;
    design.generator=generator;design.measurementMatrix=measurementMatrix;
    design.solution.detectable=detectable;
    if(estimator)design=dynsyslab::core::designKoopmanLQEFromMeasurements(
        model,measurement,Q,R,stateName,settings.at("require_detectable").boolean(true));
    std::string reductionJson;
    if(const auto reduction=parseBalancedTruncation(settings.at("balanced_truncation"));reduction&&estimator)
        reductionJson=",\"balanced_truncation\":"+json::dump(balancedTruncationEvidence(
            dynsyslab::core::reduceKoopmanLQEDesign(design,*reduction,Q,R).reduction));
    const auto observability=dynsyslab::core::analyzeObservability(
        design.generator,design.measurementMatrix,n,p,
        observabilityOptions(settings,n));
    dynsyslab::core::NpzRecord output;
    if (!observability.matrix.empty())
        output.arrays["observability_matrix"]=dynsyslab::core::NpyArray::fromDoubles(
            {observability.outputDimension*observability.blockCount,n},observability.matrix);
    output.arrays["observability_gramian"]=dynsyslab::core::NpyArray::fromDoubles(
        {n,n},observability.gramian);
    output.arrays["observability_singular_values"]=dynsyslab::core::NpyArray::fromDoubles(
        {observability.singularValues.size()},observability.singularValues);
    output.arrays["observable_directions"]=dynsyslab::core::NpyArray::fromDoubles(
        {n,n},observability.rightDirections);
    {   // Squared participation of each nonredundant Koopman mode in each observability direction.
        const auto groups=dynsyslab::core::splitModeGroups(model);
        output.arrays["mode_participation"]=dynsyslab::core::NpyArray::fromDoubles(
            {groups.size(),n},dynsyslab::core::observabilityModeParticipation(observability,groups));
    }
    if(estimator) {
        output.arrays["estimator_gain"]=dynsyslab::core::NpyArray::fromDoubles(
            {n,p},design.solution.gain);
        output.arrays["estimator_covariance"]=dynsyslab::core::NpyArray::fromDoubles(
            {n,n},design.solution.covariance);
        output.arrays["observer_poles"]=dynsyslab::core::NpyArray::fromComplex(
            {n},design.solution.observerPoles);
    }
    output.arrays["measurement_matrix"]=dynsyslab::core::NpyArray::fromDoubles(
        {p,n},design.measurementMatrix);
    if(design.outputDimension)output.arrays["state_reconstruction_matrix"]=dynsyslab::core::NpyArray::fromDoubles(
        {design.outputDimension,n},design.stateReconstructionMatrix);
    std::string details="\"krom_identity\":\""+escaped(dynsyslab::core::koopmanModelIdentity(model))
        +"\",\"source_krom\":\""+escaped(kromPath)
        +"\",\"measurement_observable\":\""+escaped(measurement)
        +"\",\"state_reconstruction\":\""+escaped(stateName)
        +"\",\"observability_method\":\""
        +dynsyslab::core::observabilityMethodName(observability.method)
        +"\",\"observability_rank\":"+std::to_string(observability.rank)
        +",\"observability_horizon\":"+numberJson(observability.horizon)
        +",\"observability_condition_number\":"
        +numberJson(observability.conditionNumber)
        +",\"observability_effective_rank\":"
        +numberJson(observability.effectiveRank)
        +",\"observability_rank_tolerance\":"
        +numberJson(observability.rankTolerance)
        +",\"lifted_dimension\":"+std::to_string(n)
        +",\"detectable\":"+(design.solution.detectable?"true":"false")
        +",\"observer_poles\":"+complexJson(design.solution.observerPoles)
        +",\"model_binding_evidence\":"+model.bindingEvidenceJson()
        +",\"measurement_origin\":"+json::dump(json::Value(config?"solve":(externalMeasurement?"external":"unrecorded")))
        +reductionJson;
    if (method=="klqe") {
        const auto sourceMeta=source.metadataJson().empty()?json::Value{}:json::parse(source.metadataJson());
        const auto space=sourceMeta.at("value_space").string();
        const bool stateSpace=space.empty()||space=="physical-state"||space=="dynamical-state";
        const auto stateKey=source.contains("states")?"states":"values";
        const bool hasTruth=config&&stateSpace&&model.physicalStateDimension()&&source.contains(stateKey)
            &&source.at(stateKey).shape==std::vector<std::size_t>{observed.samples(),*model.physicalStateDimension()};
        std::vector<double> initial,truth;
        // initial_estimate: "zero" (no prior knowledge), "truth" (psi at the true first state; benchmark
        // only), or the legacy default (explicit values / initial_state / the system's initial state).
        const auto initialMode=settings.at("initial_estimate").string();
        if(!initialMode.empty()&&initialMode!="zero"&&initialMode!="truth")
            throw std::invalid_argument("initial_estimate must be zero or truth");
        initial=numbers(settings.at("initial_lifted_values"));
        if(!initial.empty())initial=dynsyslab::core::splitCoordinates(model,std::move(initial),"initial_lifted_values");
        if(initialMode=="zero")initial.assign(n,0.0);
        if(initial.empty()&&!settings.at("initial_state").isNull()) {
            std::vector<double> state;for(const auto& value:settings.at("initial_state").array())state.push_back(value.number());
            if(state.size()!=model.stateDimension())throw std::invalid_argument("Initial state dimension differs from KROM");
            initial=model.evaluateSplit(state.data());
        }
        // Optional row selection: time_window [start, stop] and sample_stride.
        std::vector<std::size_t> rows;
        {
            const auto& window=settings.at("time_window").array();
            if(!window.empty()&&window.size()!=2)throw std::invalid_argument("klqe time_window must be [start, stop]");
            const double start=window.empty()?-INFINITY:window[0].number(),stop=window.empty()?INFINITY:window[1].number();
            const double strideValue=settings.at("sample_stride").number(1);
            if(!(strideValue>=1)||std::floor(strideValue)!=strideValue)throw std::invalid_argument("klqe sample_stride must be a positive integer");
            std::size_t kept=0;
            for(std::size_t i=0;i<observed.samples();++i)
                if(observed.time()[i]>=start&&observed.time()[i]<=stop&&(kept++%static_cast<std::size_t>(strideValue))==0)rows.push_back(i);
            if(rows.size()<2)throw std::invalid_argument("klqe row selection leaves fewer than two samples");
        }
        if(initial.empty()&&initialMode=="truth") {
            if(!hasTruth||model.requiresExternalCoordinates())
                throw std::invalid_argument("initial_estimate truth needs physical truth and a state-evaluable KROM");
            const auto physical=postprocess_detail::loadSource(sourcePath);
            initial=model.evaluateSplit(physical.values().data()+rows.front()*physical.dimension());
        }
        if(initial.empty()&&hasTruth&&!model.requiresExternalCoordinates()) {
            const auto system=dynsyslab::core::createSystem(*config);
            initial=model.evaluateSplit(system->initialState().data());
        }
        if(initial.empty())initial.assign(n,0.0);
        if(stateName=="state"&&hasTruth) {
            const auto physical=postprocess_detail::loadSource(sourcePath);
            if(physical.time()!=observed.time())throw std::invalid_argument("Truth and measurement clocks differ; explicitly normalize measurements first");
            truth=physical.values();
        }
        std::vector<double> time,measurements,selectedTruth;
        for(const auto i:rows) {
            time.push_back(observed.time()[i]);
            measurements.insert(measurements.end(),observed.values().begin()+i*observed.dimension(),
                                observed.values().begin()+(i+1)*observed.dimension());
            if(!truth.empty()) {
                const auto width=truth.size()/observed.samples();
                selectedTruth.insert(selectedTruth.end(),truth.begin()+i*width,truth.begin()+(i+1)*width);
            }
        }
        truth=std::move(selectedTruth);
        // A record driven by an input is estimated with the stored map that says how it acts.
        const auto inputs=intervalInputs(sourcePath,observed);
        const auto controlMap=settings.at("control_map").string();
        if(!inputs.empty()&&controlMap.empty())
            throw std::invalid_argument("klqe: the record carries an input; name the K-ROM's input map in \"control_map\", "
                                        "or \"none\" to estimate it as if it were free");
        std::vector<double> held;  // per kept row after the first: the input since the previous kept row
        if(!inputs.empty()&&controlMap!="none") {
            const std::size_t m=inputs.size()/(observed.samples()-1);
            if(m!=model.inputDimension())throw std::invalid_argument("klqe: the record's inputs differ from the K-ROM's");
            for(std::size_t i=1;i<rows.size();++i) {
                for(std::size_t k=rows[i-1]+1;k<rows[i];++k)for(std::size_t a=0;a<m;++a)
                    if(inputs[k*m+a]!=inputs[rows[i-1]*m+a])
                        throw std::invalid_argument("klqe: the input changes between the kept samples; use sample_stride 1");
                held.insert(held.end(),inputs.begin()+rows[i-1]*m,inputs.begin()+(rows[i-1]+1)*m);
            }
        }
        const auto run=held.empty()
            ?dynsyslab::core::runKoopmanLQEFromLifted(model,design,time,measurements,initial,truth)
            :dynsyslab::core::runKoopmanLQEWithInput(model,design,controlMap,time,measurements,held,initial,truth);
        output.arrays["time"]=dynsyslab::core::NpyArray::fromDoubles({run.samples},run.time);
        output.arrays["values"]=dynsyslab::core::NpyArray::fromDoubles(
            {run.samples,run.stateDimension?run.stateDimension:run.liftedDimension},
            run.stateDimension?run.stateEstimate:run.liftedEstimate);
        if(!truth.empty())output.arrays["true_states"]=dynsyslab::core::NpyArray::fromDoubles(
            {run.samples,run.stateDimension},truth);
        output.arrays["lifted_estimate"]=dynsyslab::core::NpyArray::fromDoubles(
            {run.samples,run.liftedDimension},run.liftedEstimate);
        output.arrays["measurement_values"]=dynsyslab::core::NpyArray::fromDoubles(
            {run.samples,run.measurementDimension},measurements);
        output.arrays["measurement_estimate"]=dynsyslab::core::NpyArray::fromDoubles(
            {run.samples,run.measurementDimension},run.measurementEstimate);
        output.arrays["innovation"]=dynsyslab::core::NpyArray::fromDoubles(
            {run.samples,run.measurementDimension},run.innovation);
        if(!run.stateError.empty()) {
            output.arrays["state_error"]=dynsyslab::core::NpyArray::fromDoubles(
                {run.samples,run.stateDimension},run.stateError);
            std::vector<double> norms(run.samples,0.0);  // Euclidean ||x - xhat|| per sample
            for(std::size_t i=0;i<run.samples;++i){
                for(std::size_t j=0;j<run.stateDimension;++j)
                    norms[i]+=run.stateError[i*run.stateDimension+j]*run.stateError[i*run.stateDimension+j];
                norms[i]=std::sqrt(norms[i]);
            }
            output.arrays["state_error_norm"]=dynsyslab::core::NpyArray::fromDoubles({run.samples},norms);
        }
        output.arrays["state_rmse"]=dynsyslab::core::NpyArray::fromDoubles(
            {run.stateDimension},run.stateRmse);
        output.arrays["innovation_rmse"]=dynsyslab::core::NpyArray::fromDoubles(
            {run.measurementDimension},run.innovationRmse);
        details+=",\"integration\":\"exact-zero-order-held-measurement\"";
        details+=",\"input_model\":"+json::dump(json::Value(held.empty()?"none":controlMap));
        details+=std::string(",\"recorded_input\":")+(inputs.empty()?"false":"true");
        details+=",\"value_space\":\""+std::string(run.stateDimension?"reconstructed-output":"real-lifted")+"\"";
    }
    output.arrays["metadata_json"]=dynsyslab::core::NpyArray::fromString(
        postprocess_detail::metadata(observed,method,label,details));
    return postprocess_detail::publishObject(root,observed,method=="klqe"?dynsyslab::core::object_kind::timeSeries
        :dynsyslab::core::object_kind::report,method,std::move(output));
}

}  // namespace dynsyslab::workflow
