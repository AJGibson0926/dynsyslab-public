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
    if(meta.at("value_space").string()=="history-coordinates"||
        meta.at("coordinate_provider").string()=="measured")return false;
    const auto stored=meta.at("archive_coordinate_system").string(
        meta.at("stored_coordinate_system").string());
    return stored=="dimensional";
}

void normalizeSourceCoordinates(SourceData& source) {
    if(source.metadataJson.empty())return;
    auto meta=json::parse(source.metadataJson);
    if(!storedInDimensionalUnits(meta))return;
    std::unique_ptr<dynsyslab::core::ODESystem> system;
    try { system=dynsyslab::core::createSystem(systemConfiguration(source)); }
    catch(const std::exception&) { return; }  // not a native system: nothing to convert against
    const auto scaling=system->coordinates();
    if(system->descriptor().preferredCoordinates!="dimensionless"||!scaling.physicalTimeAvailable
        ||scaling.physicalStatePerModelState.size()!=system->descriptor().stateDimension)return;
    if(source.dimension()!=scaling.physicalStatePerModelState.size())
        throw std::invalid_argument("a dimensional archive must store the full state to be converted");
    const auto& stateScale=scaling.physicalStatePerModelState;
    const double timeScale=meta.at("nondimensionalization").at("time_scale_s").number(
        meta.at("time_scale_to_seconds").number(scaling.secondsPerModelTime));
    for(const double v:stateScale)if(!(v>0)||!std::isfinite(v))
        throw std::invalid_argument("the system declares an invalid physical state scale");
    if(!(timeScale>0)||!std::isfinite(timeScale))
        throw std::invalid_argument("the archive lacks a valid time scale");
    auto time=source.time();auto values=source.values();
    const std::size_t d=source.dimension();
    for(auto& t:time)t/=timeScale;
    for(std::size_t row=0;row<source.samples();++row)
        for(std::size_t j=0;j<d;++j)values[d*row+j]/=stateScale[j];
    if(source.record.inputs) {
        auto inputs=source.inputs();
        const auto& history=meta.at("control_history");
        const auto convention=history.at("coordinate_system").string();
        const auto units=history.at("units").string();
        if(convention=="dimensional"||(scaling.physicalInputAvailable&&units==scaling.physicalInputUnits)) {
            if(!scaling.physicalInputAvailable)throw std::invalid_argument("the system declares no physical input scale");
            for(auto& input:inputs)input/=scaling.physicalInputPerModelInput;
        } else if(convention!="dimensionless"&&units!=scaling.modelInputUnits)
            throw std::invalid_argument("a controlled archive must declare its input units");
        source.record.inputs=inputSeries(time,std::move(inputs),source.inputDimension(),source.record.inputsOnIntervals);
    }
    source.record.series=dynsyslab::core::TimeSeries(std::move(time),std::move(values),source.dimension());
    meta.at("system")=system->descriptor().identifier;
    meta.at("source_archive_coordinate_system")="dimensional";
    meta.at("archive_coordinate_system")="dimensionless";
    meta.at("integration_form")="dimensionless";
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
