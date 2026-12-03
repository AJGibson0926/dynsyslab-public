#include "PostprocessInternal.hpp"
#include <cmath>
#include <memory>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
// An archive stored in physical units of a system that integrates in dimensionless form (its descriptor
// prefers dimensionless coordinates and its CoordinateScaling declares the physical value of one model
// unit of time, of every state and of the input) is read in the model's own coordinates: the bubble
// models' R0, R0/T and p0, or any other system that declares them.
bool storedInDimensionalUnits(const json::Value& meta) {
    if(!isStateRecord(meta))return false;  // derived from a record already read in model units
    const auto stored=meta.at("archive_coordinate_system").string(
        meta.at("stored_coordinate_system").string());
    return stored=="dimensional";
}

namespace {
// The native system a dimensional record is converted against; null when it has none (an extension system, a
// system that integrates in physical units). A native system that cannot be built is an error: returning
// would leave SI values where every other record is in model units.
std::unique_ptr<dynsyslab::core::ODESystem> scalingSystem(const SourceData& source) {
    dynsyslab::core::SystemConfiguration configuration;
    try { configuration=systemConfiguration(source); }
    catch(const std::exception&) { return nullptr; }  // not a native system
    std::unique_ptr<dynsyslab::core::ODESystem> system;
    try { system=dynsyslab::core::createSystem(configuration); }
    catch(const std::exception& error) {
        throw std::invalid_argument(source.path.filename().u8string()+" is stored in dimensional units, but its system \""
            +configuration.identifier+"\" cannot be built to convert them ("+error.what()
            +"); \"analysis_coordinates\": \"archive\" reads the stored values");
    }
    const auto scaling=system->coordinates();
    if(system->descriptor().preferredCoordinates!="dimensionless"||!scaling.physicalTimeAvailable
        ||scaling.physicalStatePerModelState.size()!=system->descriptor().stateDimension)return nullptr;
    return system;
}
double timeScaleOf(const json::Value& meta,double secondsPerModelTime) {
    // Not the archive's time_scale_to_seconds: a solve in physical units writes 1 there (its clock is in seconds).
    const double scale=meta.at("nondimensionalization").at("time_scale_s").number(secondsPerModelTime);
    if(!(scale>0)||!std::isfinite(scale))throw std::invalid_argument("the archive lacks a valid time scale");
    return scale;
}
// The recorded inputs in the model's input units.
std::vector<double> modelInputs(const SourceData& source,const json::Value& meta,
                                const dynsyslab::core::CoordinateScaling& scaling) {
    auto inputs=source.inputs();
    const auto& history=meta.at("control_history");
    const auto convention=history.at("coordinate_system").string(meta.at("control_coordinate_system").string());
    const auto units=history.at("units").string(meta.at("control_units").string());
    if(convention=="dimensional"||(scaling.physicalInputAvailable&&units==scaling.physicalInputUnits)) {
        if(!scaling.physicalInputAvailable)throw std::invalid_argument("the system declares no physical input scale");
        for(auto& input:inputs)input/=scaling.physicalInputPerModelInput;
    } else if(convention!="dimensionless"&&units!=scaling.modelInputUnits)
        throw std::invalid_argument("a controlled archive must declare its input units");
    return inputs;
}
}  // namespace

void normalizeObservationClock(SourceData& source) {
    if(source.metadataJson.empty())return;
    auto meta=json::parse(source.metadataJson);
    // An array that declares its own time units keeps them.
    if(!meta.at("measurement_time_units").isNull()||!storedInDimensionalUnits(meta))return;
    const auto system=scalingSystem(source);
    if(!system)return;
    const auto scaling=system->coordinates();
    const double timeScale=timeScaleOf(meta,scaling.secondsPerModelTime);
    auto time=source.time();
    for(auto& t:time)t/=timeScale;
    if(source.record.inputs)
        source.record.inputs=inputSeries(time,modelInputs(source,meta,scaling),source.inputDimension(),source.record.inputsOnIntervals);
    source.record.series=dynsyslab::core::TimeSeries(std::move(time),source.values(),source.dimension());
    meta.at("system")=system->descriptor().identifier;
    meta.at("source_archive_coordinate_system")="dimensional";
    meta.at("archive_coordinate_system")="dimensionless";
    meta.at("integration_form")="dimensionless";
    if(source.record.inputs) {  // converted with the states
        meta.object().erase("control_history");
        meta.at("control_coordinate_system")="dimensionless";
        meta.at("control_units")=scaling.modelInputUnits;
    }
    source.metadataJson=json::dump(meta);
}

double storedTimeScale(const SourceData& source) {
    if(source.metadataJson.empty())return 1;
    const auto meta=json::parse(source.metadataJson);
    if(!storedInDimensionalUnits(meta))return 1;
    const auto system=scalingSystem(source);
    return system?timeScaleOf(meta,system->coordinates().secondsPerModelTime):1;
}

void normalizeSourceCoordinates(SourceData& source) {
    if(source.metadataJson.empty())return;
    auto meta=json::parse(source.metadataJson);
    if(!storedInDimensionalUnits(meta))return;
    const auto system=scalingSystem(source);
    if(!system)return;
    const auto scaling=system->coordinates();
    if(source.dimension()!=scaling.physicalStatePerModelState.size())
        throw std::invalid_argument("a dimensional archive must store the full state to be converted");
    const auto& stateScale=scaling.physicalStatePerModelState;
    const double timeScale=timeScaleOf(meta,scaling.secondsPerModelTime);
    for(const double v:stateScale)if(!(v>0)||!std::isfinite(v))
        throw std::invalid_argument("the system declares an invalid physical state scale");
    auto time=source.time();auto values=source.values();
    const std::size_t d=source.dimension();
    for(auto& t:time)t/=timeScale;
    for(std::size_t row=0;row<source.samples();++row)
        for(std::size_t j=0;j<d;++j)values[d*row+j]/=stateScale[j];
    if(source.record.inputs) {
        auto inputs=modelInputs(source,meta,scaling);
        source.record.inputs=inputSeries(time,std::move(inputs),source.inputDimension(),source.record.inputsOnIntervals);
    }
    source.record.series=dynsyslab::core::TimeSeries(std::move(time),std::move(values),source.dimension());
    meta.at("system")=system->descriptor().identifier;
    meta.at("source_archive_coordinate_system")="dimensional";
    meta.at("archive_coordinate_system")="dimensionless";
    meta.at("integration_form")="dimensionless";
    if(source.record.inputs) {  // converted with the states
        meta.object().erase("control_history");
        meta.at("control_coordinate_system")="dimensionless";
        meta.at("control_units")=scaling.modelInputUnits;
    }
    meta.at("source_coordinate_transform")=json::Value::Object{
        {"schema","dynsyslab.coordinate-transform/v1"},{"time_multiplier",1/timeScale},
        {"state_multipliers",[&]{json::Value::Array m;for(const double v:stateScale)m.emplace_back(1/v);return json::Value(std::move(m));}()}};
    json::Value::Object resolved;
    for(const auto& item:system->configuration().parameters)resolved[item.first]=item.second;
    meta.at("resolved_system_parameters")=std::move(resolved);
    meta.at("system_preset")=system->configuration().preset;
    source.metadataJson=json::dump(meta);
}
}  // namespace dynsyslab::workflow::postprocess_detail
