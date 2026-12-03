#include <dynsyslab/core/LongPath.hpp>
#include "MeasurementMap.hpp"
#include "PostprocessInternal.hpp"
#include "ObservationSource.hpp"
#include "KromDatasetSupport.hpp"
#include "CoordinateChangeKinds.hpp"
#include "CoordinateChannels.hpp"
#include "CoordinateDiagnostics.hpp"
#include "CoordinateInverse.hpp"
#include "MethodCatalog.hpp"
#include <dynsyslab/core/AcousticReceiver.hpp>
#include <dynsyslab/core/CoordinateTransform.hpp>
#include <dynsyslab/core/HistoryObservationArchive.hpp>
#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <iterator>
#include <optional>
#include <set>
#include <stdexcept>
#include <variant>

namespace dynsyslab::workflow::postprocess_detail {
namespace {
core::Observable receiverMap(const SourceData& source, const json::Value& settings, json::Value& meta) {
    const auto& spec=settings.at("receiver");
    const auto& pos=spec.at("position_m").array();
    if(pos.size()!=3)throw std::invalid_argument("receiver.position_m needs three offsets in metres");
    const double missing=std::numeric_limits<double>::quiet_NaN();
    const core::AcousticReceiver receiver{{pos[0].number(missing),pos[1].number(missing),pos[2].number(missing)},
        spec.at("sound_speed_m_s").number(missing)};
    const auto system=core::createSystem(systemConfiguration(source));
    const auto catalog=core::rpeReceiverPressures(*system,receiver);
    const auto name=settings.at("observable").string();
    const auto& map=catalog.at(name);
    const double range=receiver.rangeMetres();
    const double radius0=system->configuration().parameters.at("equilibrium_radius_m");
    if(source.dimension()!=2)throw std::invalid_argument("Receiver pressures require RPE radius and velocity");
    for(std::size_t row=0;row<source.samples();++row) {
        const double radius=radius0*source.values()[row*2];
        if(!(radius>0 && radius<range))
            throw std::invalid_argument("Receiver must be outside the bubble at every recorded state");
    }
    auto saved=spec;
    saved.object()["term"]=name;
    saved.object()["range_m"]=range;
    saved.object()["travel_time_s"]=receiver.travelTimeSeconds();
    saved.object()["clock"]="emission-time";
    meta.object()["acoustic_receiver"]=std::move(saved);
    return map;
}
}
namespace {
// One coordinate change computed in memory: the full archive (arrays and metadata) and the settings
// that recompute it (a fitted history basis is pinned to its stored transform archive).
// `read` lists the archives it read besides its source.
struct CoordinateStep {
    dynsyslab::core::NpzRecord archive;
    json::Value recorded;
    bool replayable{true};
    std::vector<std::filesystem::path> read{};
};

// The archives a coordinate step's settings name (a basis, a K-ROM observable, ...).
void namedArchives(const json::Value& value,std::vector<std::filesystem::path>& out) {
    if(const auto* text=std::get_if<std::string>(&value.storage())) {
        if(text->size()>4&&text->compare(text->size()-4,4,".npz")==0)out.push_back(std::filesystem::u8path(*text));
    }
    for(const auto& item:value.array())namedArchives(item,out);
    for(const auto& [key,item]:value.object())if(key!="chain_inputs")namedArchives(item,out);
}

CoordinateStep computeCoordinateStep(const SourceData& source,const json::Value& settings,
    const std::filesystem::path& root,const std::string& label) {
    namespace c=dynsyslab::core;
    auto recorded=settings;
    bool replayable=true;
    std::vector<std::filesystem::path> read;
    const auto kind=settings.at("kind").string("identity");
    const bool modelRates=settings.at("system_derivatives").boolean(false);
    const bool integral=kind=="window_integral";
    const bool mapped=!settings.at("observable").isNull()||!settings.at("definition").isNull();
    if(integral&&modelRates)
        throw std::invalid_argument("Window integration produces coordinate values only");
    if(integral&&mapped&&!settings.at("measurement_array").isNull())
        throw std::invalid_argument("Choose either a measured array or an analytic observable for window integration");
    const auto original=source.metadataJson.empty()?json::Value{}:json::parse(source.metadataJson);
    const bool physicalSource=isStateRecord(original);
    const bool receiver=!settings.at("receiver").isNull();
    if(receiver&&((kind!="observable"&&!integral)||settings.at("observable").string().empty()||
       !settings.at("definition").isNull()||!settings.at("measurement_array").isNull()||
       !physicalSource))
        throw std::invalid_argument("A receiver requires one named acoustic term and a physical state source");
    if(integral&&mapped&&!physicalSource)
        throw std::invalid_argument("Use the scalar measurement array on a transformed trajectory");
    const bool eigenfunction=kind=="observable"&&!settings.at("eigenfunction").isNull();
    if(eigenfunction&&(mapped||receiver))
        throw std::invalid_argument("Choose either an eigenfunction or an observable (definition, receiver), not both");
    if(kind=="observable"&&!receiver&&!eigenfunction&&settings.at("definition").isNull()&&!physicalSource)
        throw std::invalid_argument("A catalog observable maps the physical state; put this step first in the chain or use a column of the input");
    if(modelRates&&(eigenfunction||(kind!="identity"&&kind!="observable"&&kind!="channels"&&kind!="columns"&&kind!="history")))
        throw std::invalid_argument("system_derivatives is not available for "+std::string(eigenfunction?"an eigenfunction":kind)
            +": it carries no exact derivatives");
    if(modelRates&&datasetDynamics(source)!="unforced")
        throw std::invalid_argument("Autonomous derivative reference requires confirmed unforced data");
    // History coordinates of an earlier coordinate archive take its stored exact rates.
    if(modelRates&&!physicalSource&&kind!="history")
        throw std::invalid_argument("System derivatives require physical-state source data");
    const auto q=c::TimeSeries::view(source.time(),source.values().data(),source.samples(),source.dimension());
    std::optional<c::TimeSeries> rates;
    if(modelRates&&physicalSource)rates=c::TimeSeries(source.time(),exactVelocities(source,false),source.dimension());
    auto result=c::CoordinateSeries{q,rates};
    auto meta=json::parse(metadata(source,"coordinate-transform",label,""));
    meta.object()["coordinate_provider"]="measured";
    meta.object()["value_space"]="observation-coordinates";
    {   // keep forcing provenance through coordinate changes so later stages can check data roles
        const auto dynamics=datasetDynamics(source);
        meta.object()["forcing_type"]=dynamics=="unforced"?"free":dynamics=="forced"?"forced":"unknown";
    }
    meta.object()["derivative_evidence"]=modelRates?"system-rhs/chain-rule":"none";
    if(!settings.at("names").isNull())meta.object()["coordinate_names"]=settings.at("names");
    if(kind=="channels")result=channelCoordinates(source,settings,meta);
    if(kind=="columns")result=selectedColumns(source,settings,original,meta,rates?&*rates:nullptr);
    if(kind=="measured_derivatives")result=measuredDerivativeCoordinates(source,settings,meta,physicalSource);
    if(kind=="resample")result=resampledCoordinates(source,settings,meta);
    if(kind=="delay_taps")result=delayTapCoordinates(source,settings,meta);
    std::optional<c::Observable> analyticMap;  // for the closure diagnostic
    if(eigenfunction) {
        // An eigenfunction is an observable: {"object": krom archive, "mode": j,
        // "representation": "interpolation" | "expansion"}, evaluated along the series by
        // Observable::evaluate (at each state, or at each sample's window for a window map).
        const auto& spec=settings.at("eigenfunction");
        const auto objectPath=std::filesystem::u8path(spec.at("object").string());
        const double modeIndex=spec.at("mode").number(0);
        if(!(modeIndex>=0)||modeIndex!=std::floor(modeIndex))throw std::invalid_argument("eigenfunction.mode must be a mode index");
        const auto mode=std::size_t(modeIndex);
        std::optional<c::ObservableCatalog> catalog;
        try{catalog=c::createSystem(systemConfiguration(source))->observableCatalog();}catch(const std::exception&){}
        const auto representation=spec.at("representation").string();
        const auto all=c::loadKoopmanModel(objectPath).eigenfunction(mode,catalog?&*catalog:nullptr);
        const auto psi=representation.empty()?all:all.as(representation);
        result=c::CoordinateSeries{psi.evaluate(q),std::nullopt};
        replayable=false;  // values depend on the eigenfunctions object as well as the source: keep them
        if(settings.at("names").isNull())
            meta.object()["coordinate_names"]=json::Value::Array{"Re psi_"+std::to_string(mode),"Im psi_"+std::to_string(mode)};
        meta.object()["eigenfunction"]=json::Value::Object{{"object",std::filesystem::absolute(objectPath).generic_u8string()},
            {"mode",double(mode)},{"representation",spec.at("representation").string()},
            {"eigenvalue",json::Value::Array{psi.eigenvalue().continuous.real(),psi.eigenvalue().continuous.imag()}}};
        meta.object()["value_space"]="observable-values";
    } else if(kind=="observable"||(integral&&mapped)) {
        auto map=[&] {
            if(receiver)return receiverMap(source,settings,meta);
            if(!settings.at("definition").isNull())return c::Observable::fromExpressionDefinition(settings.at("definition"));
            const auto catalog=c::createSystem(systemConfiguration(source))->observableCatalog();
            const auto name=settings.at("observable").string();
            return catalog.coordinatePresets().count(name)?catalog.coordinatePreset(name):catalog.at(name);
        }();
        result=c::transformCoordinates(q,map,rates?&*rates:nullptr);
        meta.object()["coordinate_definition"]=map.expressionDefinition();
        if(kind=="observable"&&!receiver&&physicalSource)analyticMap=map;
        // Name the analytic map so model fits can re-attach its exact Jacobian.
        if(!receiver&&settings.at("definition").isNull()&&kind=="observable")
            meta.object()["coordinate_observable"]=settings.at("observable").string();
        const auto& outputs=map.descriptor().outputNames;
        if(settings.at("names").isNull()&&outputs.size()==result.coordinates.componentCount()&&kind=="observable") {
            json::Value::Array names,labels;
            const auto catalog=c::createSystem(systemConfiguration(source))->observableCatalog();
            for(const auto& n:outputs) {
                names.emplace_back(n);
                std::string label;  // display label (TeX) beside the identifier
                try{label=catalog.at(n).descriptor().label;}catch(const std::exception&){}
                labels.emplace_back(label.empty()?n:label);
            }
            meta.object()["coordinate_names"]=std::move(names);
            meta.object()["coordinate_labels"]=std::move(labels);
        }
    }
    if(integral) {
        const double duration=settings.at("window_duration").number();
        result.coordinates=c::windowIntegralCoordinates(result.coordinates,duration);
        json::Value::Object definition{{"kind","window_integral"},{"window_duration",duration},
            {"quadrature","piecewise-linear"},{"alignment","trailing-complete"}};
        if(mapped) definition["observable"]=meta.at("coordinate_definition");
        else {
            definition["measurement_array"]=settings.at("measurement_array").string("values");
            for(const auto key:{"coordinate_definition","coordinate_transform_identity","coordinate_names"})
                if(!original.at(key).isNull())definition[key]=original.at(key);
        }
        for(const auto key:{"measurement_units","measurement_time_units","model_time_units"})
            if(!original.at(key).isNull())definition[key]=original.at(key);
        meta.object()["coordinate_provider"]="causal-history";
        meta.object()["value_space"]="history-coordinates";
        meta.object()["coordinate_definition"]=definition;
        meta.object()["coordinate_transform_identity"]=json::dump(definition);
        meta.object()["history_span"]=duration;
        if(settings.at("names").isNull())
            meta.object()["coordinate_names"]=json::Value::Array{"signal","window_integral"};
    } else if(kind=="history"&&settings.at("transform_archive").string().empty()) {
        // The history basis is part of this coordinate change, never a separate stage.
        auto fitted=fitHistoryCoordinates(source,settings,root,label);
        replayable=false;  // a fitted basis decimates its measurement: keep these values (see header)
        meta.object()["derivative_evidence"]=modelRates?"frozen-projection-of-exact-measurement-rate":"none";
        result=std::move(fitted.series);
        meta.object()["coordinate_provider"]="causal-history";
        meta.object()["value_space"]="history-coordinates";
        meta.object()["coordinate_transform_identity"]=fitted.transform.identity();
        meta.object()["coordinate_transform_archive"]=std::filesystem::absolute(fitted.transformArchive).generic_u8string();
        meta.object()["history_span"]=double(fitted.transform.basis().rows-1)*fitted.transform.sampleInterval();
        meta.object()["warmup_samples"]=double(fitted.transform.basis().rows-1);
        meta.object()["controller_kind"]="none";
        meta.object()["input_history_source"]=std::filesystem::absolute(source.path).generic_u8string();
        json::Value::Array names,labels;
        for(std::size_t j=1;j<=result.coordinates.componentCount();++j) {
            names.emplace_back("xi_"+std::to_string(j));
            labels.emplace_back("\\xi_{"+std::to_string(j)+"}");
        }
        if(settings.at("names").isNull())meta.object()["coordinate_names"]=std::move(names);
        meta.object()["coordinate_labels"]=std::move(labels);
    } else if(kind=="history") {
        const auto path=historyTransformArchive(std::filesystem::u8path(settings.at("transform_archive").string()));
        read.push_back(path);
        const auto transform=readMeasurementMap(path);
        const auto observable=settings.at("observable").string(settings.at("measurement").string(transform.measurement()));
        if(physicalSource&&observable!=transform.measurement()) {
            const auto system=c::createSystem(systemConfiguration(source));
            if(system->observableCatalog().at(observable).descriptor().name!=
                system->observableCatalog().at(transform.measurement()).descriptor().name)
                throw std::invalid_argument("Measurement differs from the frozen history transform");
        }
        for(const auto& pair:std::vector<std::pair<std::string,std::string>>{
            {"measurement_time_units",transform.timeUnits()},{"measurement_units",transform.observationUnits()}})
            if(!original.at(pair.first).isNull()&&original.at(pair.first).string()!=pair.second)
                throw std::invalid_argument("History measurement units differ from the frozen transform");
        std::optional<HistoryMeasurement> column;  // a column of an earlier coordinate change
        if(!physicalSource) {
            auto pick=settings; if(pick.at("measurement").isNull())pick.at("measurement")=transform.measurement();
            column=historyMeasurement(source.path,pick,modelRates);
            if(column->name!=transform.measurement())
                throw std::invalid_argument("Measurement column differs from the frozen history transform");
        }
        // The stored array of the observable's name if there is one, else the analytic observable: as the fit reads it.
        const auto measured=column?column->series
            :loadObservationSource(source.path,settings.at("measurement_array").string(observable),observable);
        auto measurement=c::TimeSeries::view(measured.time(),measured.values().data(),measured.samples(),measured.dimension());
        std::optional<c::TimeSeries> measurementRates;
        if(column&&column->rates)measurementRates=c::TimeSeries(measured.time(),*column->rates,1);
        else if(modelRates) {
            const auto map=c::createSystem(systemConfiguration(source))->observableCatalog().at(observable);
            // Exact reference is meaningful only when samples are this analytic observable.
            const auto analytic=c::transformCoordinates(q,map,&*rates);
            if(analytic.coordinates.componentCount()!=1||measurement.componentCount()!=1)
                throw std::invalid_argument("History transform requires one scalar observable");
            for(std::size_t k=0;k<measurement.sampleCount();++k)
                if(std::abs(measurement.value(k,0)-analytic.coordinates.value(k,0))>
                    1e-10*std::max(1.,std::abs(analytic.coordinates.value(k,0))))
                    throw std::invalid_argument("Measured signal differs from requested analytic derivative reference");
            measurementRates=analytic.derivatives;
        }
        result=c::transformHistoryCoordinates(measurement,transform,measurementRates?&*measurementRates:nullptr);
        meta.object()["coordinate_provider"]="causal-history";
        meta.object()["value_space"]="history-coordinates";
        meta.object()["coordinate_transform_identity"]=transform.identity();
        meta.object()["coordinate_transform_archive"]=std::filesystem::absolute(path).generic_u8string();
        meta.object()["history_span"]=double(transform.basis().rows-1)*transform.sampleInterval();
        meta.object()["derivative_evidence"]=modelRates?"frozen-projection-of-analytic-measurement-rate":"none";
        meta.object()["warmup_samples"]=double(transform.basis().rows-1);
        json::Value::Array names,labels;
        for(std::size_t j=1;j<=result.coordinates.componentCount();++j) {
            names.emplace_back("xi_"+std::to_string(j));labels.emplace_back("\\xi_{"+std::to_string(j)+"}");}
        if(settings.at("names").isNull())meta.object()["coordinate_names"]=std::move(names);
        meta.object()["coordinate_labels"]=std::move(labels);
    } else if(kind!="identity"&&kind!="observable"&&kind!="channels"&&kind!="columns"&&kind!="measured_derivatives"&&kind!="resample"&&kind!="delay_taps")throw std::invalid_argument("Unknown coordinate transform kind");
    const auto& z=result.coordinates;const auto n=z.sampleCount(),d=z.componentCount();
    if(!settings.at("names").isNull()&&settings.at("names").array().size()!=d)
        throw std::invalid_argument("Coordinate names need one entry per coordinate ("+std::to_string(d)+")");
    if(!result.derivatives&&meta.at("derivative_evidence").string()=="system-rhs/chain-rule")meta.object()["derivative_evidence"]="none";
    c::NpzRecord archive;
    archive.arrays["time"]=c::NpyArray::fromDoubles({n},{z.timeData(),z.timeData()+n});
    archive.arrays["values"]=c::NpyArray::fromDoubles({n,d},{z.valuesData(),z.valuesData()+n*d});
    const auto states=alignedSourceStates(source,z);
    if(states)
        archive.arrays["source_states"]=c::NpyArray::fromDoubles({n,states->size()/std::max<std::size_t>(n,1)},*states);
    appendCoordinateDiagnostics(source,settings,result,states,analyticMap?&*analyticMap:nullptr,meta,archive);
    // Retain the inverse when one exists (see CoordinateInverse.hpp).
    if(kind=="identity")recordCoordinateInverse(source,"exact","identity",z,meta,archive);
    else if(kind=="history")recordCoordinateInverse(source,"readout","",z,meta,archive);
    else if(kind=="resample")recordCoordinateInverse(source,"none","resampling changes the clock; the source archive keeps the original samples",z,meta,archive);
    else {
        const auto& found=meta.at("coordinate_diagnostics").at("crossings").at("noninjective_witnesses");
        recordCoordinateInverse(source,"none",kind=="columns"?"a column subset discards the other coordinates"
            :!found.isNull()&&found.number()>0?"the diagnostics found distinct states with equal coordinates (not one-to-one)"
            :"no inverse is implemented for this map",z,meta,archive);
    }
    // The coordinates of a forced record keep its inputs, so input_map and dmdc can regress on them.
    carryInputs(source,{z.timeData(),z.timeData()+n},archive,meta);
    if(result.derivatives)archive.arrays["coordinate_derivatives"]=c::NpyArray::fromDoubles({n,d},
        {result.derivatives->valuesData(),result.derivatives->valuesData()+n*d});
    // Optional display labels (TeX), one per coordinate, e.g. ["e","e'"].
    if(const auto& labels=settings.at("labels");!labels.isNull()) {
        if(labels.array().size()!=result.coordinates.componentCount())
            throw std::invalid_argument("Coordinate labels need one entry per coordinate");
        meta.object()["coordinate_labels"]=labels;
    }
    meta.object()["coordinate_transform_kind"]=kind;
    if(!settings.at("chain_inputs").isNull())meta.object()["coordinate_chain"]=settings.at("chain_inputs");
    meta.object()["coordinate_dimension"]=double(d);
    meta.object()["delta_t"]=n>1&&z.uniformTimeSteps()?z.deltaTime():0;
    archive.arrays["metadata_json"]=c::NpyArray::fromString(json::dump(meta));
    namedArchives(settings,read);
    return {std::move(archive),std::move(recorded),replayable,std::move(read)};
}

// A record written before its inputs were listed, as the version that wrote it read its settings.
json::Value earlierSettings(json::Value settings) {
    auto& s=settings.object();
    const auto kind=settings.at("kind").string("identity");
    s.erase("names");  // their length was not checked; the stored metadata keeps them
    if(kind=="resample"||kind=="delay_taps"||kind=="measured_derivatives")s.erase("system_derivatives");  // was ignored
    if(kind=="history"&&settings.at("measurement_array").isNull())s["measurement_array"]="echo_values";
    if(kind=="delay_taps")
        for(const auto key:{"columns","jet"})if(s.count(key))
            for(auto& item:s[key].array())if(!std::holds_alternative<double>(item.storage()))item=json::Value(0.);
    return settings;
}

constexpr const char* kCoordinateRecordSchema="dynsyslab.coordinate-record/v1";

// The archive a coordinate step publishes: by default only its metadata and the record that
// recomputes it (source path and SHA-256, settings, the arrays the replay produces); with
// "store_values": true, or when the step cannot be replayed exactly, the computed arrays.
std::filesystem::path runCoordinateStep(const SourceData& source,const json::Value& settings,
    const std::filesystem::path& root,const std::string& label) {
    namespace c=dynsyslab::core;
    auto step=computeCoordinateStep(source,settings,root,label);
    if(settings.at("store_values").boolean(false)||!step.replayable)
        return publishObject(root, source, dynsyslab::core::object_kind::timeSeries, "coordinate-transform",std::move(step.archive));
    auto meta=json::parse(step.archive.metadataJson());
    json::Value::Array arrays;
    for(const auto& [name,array]:step.archive.arrays)if(name!="metadata_json")arrays.emplace_back(name);
    const auto sourcePath=std::filesystem::absolute(source.path);
    json::Value::Array inputs;  // every other archive the values depend on
    std::set<std::filesystem::path> listed;
    for(const auto& item:step.read) {
        const auto path=std::filesystem::absolute(item).lexically_normal();
        if(std::filesystem::is_regular_file(c::extendedLengthPath(path))&&listed.insert(path).second)
            inputs.emplace_back(json::Value::Object{{"path",path.generic_u8string()},{"sha256",c::sha256File(path)}});
    }
    meta.object()["recorded_archive"]=json::Value::Object{{"schema",kCoordinateRecordSchema},{"arrays",arrays},{"inputs",inputs},
        {"source",json::Value::Object{{"path",sourcePath.generic_u8string()},{"sha256",c::sha256File(sourcePath)}}},
        {"settings",step.recorded},{"label",label}};
    c::NpzRecord record;
    record.arrays["metadata_json"]=c::NpyArray::fromString(json::dump(meta));
    return publishObject(root, source, dynsyslab::core::object_kind::timeSeries, "coordinate-transform",std::move(record));
}

// Replays a recorded coordinate change: checks that its source is unchanged, loads it (replaying it
// in turn when it is itself recorded) and recomputes the step; the stored metadata is kept.
dynsyslab::core::NpzRecord replayCoordinateRecord(const std::filesystem::path& path,dynsyslab::core::NpzRecord stored) {
    namespace c=dynsyslab::core;
    const auto meta=json::parse(stored.metadataJson());
    const auto& record=meta.at("recorded_archive");
    const auto sourcePath=std::filesystem::u8path(record.at("source").at("path").string());
    if(!std::filesystem::is_regular_file(c::extendedLengthPath(sourcePath)))
        throw std::runtime_error(path.u8string()+": its source archive is missing: "+sourcePath.u8string());
    if(c::sha256File(sourcePath)!=record.at("source").at("sha256").string())
        throw std::runtime_error(path.u8string()+": its source archive changed since it was recorded: "+sourcePath.u8string());
    for(const auto& input:record.at("inputs").array()) {
        const auto inputPath=std::filesystem::u8path(input.at("path").string());
        if(!std::filesystem::is_regular_file(c::extendedLengthPath(inputPath)))
            throw std::runtime_error(path.u8string()+": an archive it was computed from is missing: "+inputPath.u8string());
        if(c::sha256File(inputPath)!=input.at("sha256").string())
            throw std::runtime_error(path.u8string()+": an archive it was computed from changed since it was recorded: "+inputPath.u8string());
    }
    const auto settings=record.at("inputs").isNull()?earlierSettings(record.at("settings")):record.at("settings");
    auto step=computeCoordinateStep(loadCoordinateInput(sourcePath,settings),settings,{},record.at("label").string());
    if(record.at("inputs").isNull()) {  // exactly the arrays it listed
        std::set<std::string> arrays;
        for(const auto& name:record.at("arrays").array())arrays.insert(name.string());
        for(auto it=step.archive.arrays.begin();it!=step.archive.arrays.end();)
            it=arrays.count(it->first)?std::next(it):step.archive.arrays.erase(it);
    }
    step.archive.arrays["metadata_json"]=stored.arrays.at("metadata_json");
    return std::move(step.archive);
}
const bool coordinateRecordRegistered=(dynsyslab::core::registerRecordedArchiveReader(kCoordinateRecordSchema,replayCoordinateRecord),true);
}  // namespace

SourceData loadCoordinateInput(const std::filesystem::path& path,const json::Value& settings) {
    const bool measuredIntegral=settings.at("kind").string()=="window_integral"
        && settings.at("observable").isNull() && settings.at("definition").isNull();
    if(!measuredIntegral)return loadSource(path);
    const auto array=settings.at("measurement_array").string("values");
    auto source=loadObservationSource(path,array);
    if(array!="values"&&array!="states"&&isStateRecord(source)) {  // a signal measured along the record, not its state
        auto meta=source.metadataJson.empty()?json::Value(json::Value::Object{}):json::parse(source.metadataJson);
        meta.object()["value_space"]="measurement";
        if(source.dimension()==1)meta.object()["coordinate_names"]=json::Value::Array{array};
        source.metadataJson=json::dump(meta);
    }
    return source;
}


// One coordinate change, or a chain of them: each step reads the previous
// step's output, so (r,v) -> (e,e') -> xi(e) is one stage. Intermediate
// coordinates are archived for provenance; the stage's output is the last.
std::filesystem::path runCoordinateTransform(const SourceData& source,const json::Value& settings,
    const std::filesystem::path& root,const std::string& label) {
    if(settings.at("kind").string()!="chain")return runCoordinateStep(source,settings,root,label);
    const auto& steps=settings.at("steps").array();
    if(steps.empty())throw std::invalid_argument("A coordinate chain needs a nonempty steps array");
    std::optional<SourceData> current;
    json::Value::Array produced;
    std::filesystem::path output;
    for(std::size_t k=0;k<steps.size();++k) {
        if(steps[k].at("kind").string()=="chain")throw std::invalid_argument("Nest coordinate chains by listing their steps");
        methods::checkSettings("coordinate_transform",steps[k]);
        auto step=steps[k];
        if(!produced.empty())step.at("chain_inputs")=produced;
        // Chain-level diagnostics apply to every step that sets none of its own.
        if(step.at("diagnostics").isNull()&&!settings.at("diagnostics").isNull())step.at("diagnostics")=settings.at("diagnostics");
        // So does store_values; names and labels are those of the last step's coordinates.
        if(step.at("store_values").isNull()&&!settings.at("store_values").isNull())step.at("store_values")=settings.at("store_values");
        if(k+1==steps.size())for(const auto key:{"names","labels"})
            if(step.at(key).isNull()&&!settings.at(key).isNull())step.at(key)=settings.at(key);
        output=runCoordinateStep(current?*current:source,step,root,label+" / step "+std::to_string(k+1));
        produced.emplace_back(std::filesystem::absolute(output).generic_u8string());
        if(k+1<steps.size())current=loadSource(output);
    }
    return output;
}
}
