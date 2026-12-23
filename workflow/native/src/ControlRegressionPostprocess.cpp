// control_regression: constant and bilinear input maps B_psi of a krom regressed from controlled records
// (core/ControlRegression.hpp); moved from Postprocess.cpp, which only dispatches.
#include "KromTools.hpp"
#include "JobDefaults.hpp"
#include "TimeSeriesSource.hpp"
#include <dynsyslab/core/EigenfunctionFit.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/workflow/Postprocess.hpp>
#include <dynsyslab/workflow/EstimationPostprocess.hpp>
#include <dynsyslab/workflow/EchoHistoryKoopman.hpp>
#include <dynsyslab/workflow/HistoryPostprocess.hpp>
#include "HankelShorthand.hpp"
#include "MethodCatalog.hpp"
#include "CoordinateChangeKinds.hpp"
#include "PostprocessInternal.hpp"
#include "HeldInputRecords.hpp"
#include "KromDatasetSupport.hpp"
#include "HankelAnalysis.hpp"
#include "ObservationSource.hpp"
#include "KromEvidence.hpp"
#include "FieldModelPostprocess.hpp"
#include "PulseControlPostprocess.hpp"
#include "GeometryPostprocess.hpp"
#include "ReceiverPostprocess.hpp"
#include "TrajectoryKernelsPostprocess.hpp"
#include "DelayDiagnosticsPostprocess.hpp"
#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/numerics/Svd.hpp>
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/ControlRegression.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/Spectral.hpp>
#include <dynsyslab/core/SINDy.hpp>
#include <dynsyslab/core/System.hpp>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <optional>
#include <windows.h>

namespace dynsyslab::workflow::postprocess_detail {

std::filesystem::path runControlRegression(
    const SourceData& source, const json::Value& settings,
    const std::filesystem::path& root, const std::string& label) {
    const std::string kromPath = settings.at("krom").string();
    if (kromPath.empty()) throw std::invalid_argument("control regression requires a KROM path");
    std::vector<std::size_t> selected;
    for (const auto value : settings.at("selected_modes").array())
        selected.push_back(static_cast<std::size_t>(value.number()));
    auto model = dynsyslab::core::loadKoopmanModel(   // the K-ROM this step adds input maps B to
            dynsyslab::core::wide(kromPath), systemConfiguration(source), selected, composedBinding(settings));
    std::vector<SourceData> sources{source};
    const auto referenceConfiguration=systemConfiguration(source);
    const auto referenceFingerprint=dynsyslab::core::equationsFingerprint(
        dynsyslab::core::createSystem(referenceConfiguration)->configuration());
    for(const auto& value:settings.at("additional_sources").array()){
        const auto path=std::filesystem::absolute(
            std::filesystem::u8path(value.string()));
        if(std::any_of(sources.begin(),sources.end(),[&](const SourceData& item){
            return std::filesystem::absolute(item.path)==path;}))continue;
        auto additional=loadSource(path);
        const auto configuration=systemConfiguration(additional);
        const auto fingerprint=dynsyslab::core::equationsFingerprint(
            dynsyslab::core::createSystem(configuration)->configuration());
        if(additional.dimension()!=source.dimension()||fingerprint!=referenceFingerprint)
            throw std::invalid_argument(
                "all control-regression trajectories must share identical dynamics");
        sources.push_back(std::move(additional));
    }
    std::vector<dynsyslab::core::TimeSeriesRecord> data;
    std::vector<dynsyslab::core::InputBetweenSamples> between;
    for(const auto& item:sources) {
        data.push_back(item.record);
        between.push_back(item.inputs().empty()?dynsyslab::core::InputBetweenSamples::held:inputBetween(item,uniformDeltaTime(item)));
    }
    const double ridge = settings.at("ridge").number(0.0);
    const bool conjugate = settings.at("conjugate_complete").boolean(false);
    const std::string constantMethod=settings.at("constant_method").string(
        "multistep-output");
    const std::string bilinearMethod=settings.at("bilinear_method").string(
        "controlled-residual");
    const double strideValue=settings.at("map_sample_stride").number(1);
    if(!std::isfinite(strideValue)||strideValue<1.0||std::floor(strideValue)!=strideValue)
        throw std::invalid_argument("map_sample_stride must be a positive integer");
    const std::size_t stride=static_cast<std::size_t>(strideValue);
    std::vector<double> mapStates;
    for(const auto& item:sources)for(std::size_t sample=0;sample<item.samples();sample+=stride)
        mapStates.insert(mapStates.end(),item.values().begin()+sample*item.dimension(),
                         item.values().begin()+(sample+1)*item.dimension());
    if(mapStates.size()<3*source.dimension())
        throw std::invalid_argument("control-map regression needs at least three sampled states");
    std::string reconstruction;
    const auto constant=[&]{
        if(constantMethod=="exact-map")return dynsyslab::core::fitConstantExactControlMap(
            model,mapStates,mapStates.size()/source.dimension(),ridge);
        if(std::any_of(sources.begin(),sources.end(),[](const SourceData& item){
            return item.inputs().empty();}))throw std::invalid_argument(
            "selected constant regression requires an archived control history");
        if(constantMethod=="controlled-residual")
            return dynsyslab::core::fitConstantControlResidual(model,data,ridge,between);
        if(constantMethod!="multistep-output")throw std::invalid_argument(
            "constant_method must be multistep-output, controlled-residual, or exact-map");
        reconstruction=settings.at("reconstruction").string("state");
        if(reconstruction.empty()&&!model.reconstructions().empty())
            reconstruction=model.reconstructions().begin()->first;
        if(!model.hasReconstruction(reconstruction))throw std::invalid_argument(
            "multistep output regression requires the selected KROM reconstruction C");
        auto system=dynsyslab::core::createSystem(model.systemConfiguration());
        return dynsyslab::core::fitConstantControlMultistepOutput(model,data,
            system->observableCatalog().at(reconstruction),
            model.reconstruction(reconstruction),ridge,between);
    }();
    const auto bilinear=[&]{
        if(bilinearMethod=="exact-map")return dynsyslab::core::fitBilinearExactControlMap(
            model,mapStates,mapStates.size()/source.dimension(),ridge,conjugate);
        if(bilinearMethod!="controlled-residual")throw std::invalid_argument(
            "bilinear_method must be controlled-residual or exact-map");
        if(std::any_of(sources.begin(),sources.end(),[](const SourceData& item){
            return item.inputs().empty();}))throw std::invalid_argument(
            "controlled-residual bilinear regression requires an archived control history");
        return dynsyslab::core::fitBilinearControlResidual(model,data,ridge,conjugate,between);
    }();
    model.setControlMap("constant", constant.representation);
    model.setControlMap("bilinear", bilinear.representation);
    // The error maps compare with the exact map over two state components; a fit without either stands alone.
    std::string noErrorMap;
    if (source.dimension() < 2) noErrorMap = "the record has one state component";
    else if (!model.hasControlMap("exact") || (model.scatteredEigenfunctions() && !model.scatteredEigenfunctions()->coordinateObservable.empty()))
        noErrorMap = "this K-ROM has no exact input map";
    std::size_t columns = 0, rows = 0;
    dynsyslab::core::ControlMapErrorGrid constantError, bilinearError;
    if (noErrorMap.empty()) {
        double x0 = source.values()[0], x1 = x0, y0 = source.values()[1], y1 = y0;
        for(const auto& item:sources)for(std::size_t sample=0;sample<item.samples();++sample){
            x0=std::min(x0,item.values()[sample*item.dimension()]);
            x1=std::max(x1,item.values()[sample*item.dimension()]);
            y0=std::min(y0,item.values()[sample*item.dimension()+1]);
            y1=std::max(y1,item.values()[sample*item.dimension()+1]);
        }
        const auto bounds = settings.at("bounds").array();
        if (bounds.size() == 4) {
            x0 = bounds[0].number(); x1 = bounds[1].number();
            y0 = bounds[2].number(); y1 = bounds[3].number();
        } else {
            const double xPad = std::max(1e-9, 0.05 * (x1-x0));
            const double yPad = std::max(1e-9, 0.05 * (y1-y0));
            x0 -= xPad; x1 += xPad; y0 -= yPad; y1 += yPad;
        }
        columns = static_cast<std::size_t>(settings.at("grid_columns").number(jobDefault("control-regression-postprocess.grid_columns")));
        rows = static_cast<std::size_t>(settings.at("grid_rows").number(jobDefault("control-regression-postprocess.grid_rows")));
        constantError = dynsyslab::core::evaluateControlMapError2D(
            model, "constant", x0, x1, y0, y1, columns, rows);
        bilinearError = dynsyslab::core::evaluateControlMapError2D(
            model, "bilinear", x0, x1, y0, y1, columns, rows);
    }
    std::map<std::string, dynsyslab::core::NpyArray> extra;
    const auto sourceKromArchive=dynsyslab::core::readNpz(
        dynsyslab::core::wide(kromPath));
    const auto sourceModes=inheritedSourceModes(
        sourceKromArchive,model,selected);
    std::vector<double> encodedSourceModes;
    for (const auto index:sourceModes)
        encodedSourceModes.push_back(static_cast<double>(index));
    extra["source_mode_indices"]=dynsyslab::core::NpyArray::fromDoubles(
        {encodedSourceModes.size()},encodedSourceModes);
    if (noErrorMap.empty()) {
        extra["control_error_axis0"] = dynsyslab::core::NpyArray::fromDoubles({columns}, constantError.axis0);
        extra["control_error_axis1"] = dynsyslab::core::NpyArray::fromDoubles({rows}, constantError.axis1);
        extra["constant_absolute_error"] = dynsyslab::core::NpyArray::fromDoubles({rows,columns}, constantError.absoluteError);
        extra["constant_relative_error"] = dynsyslab::core::NpyArray::fromDoubles({rows,columns}, constantError.relativeError);
        extra["bilinear_absolute_error"] = dynsyslab::core::NpyArray::fromDoubles({rows,columns}, bilinearError.absoluteError);
        extra["bilinear_relative_error"] = dynsyslab::core::NpyArray::fromDoubles({rows,columns}, bilinearError.relativeError);
    }
    const auto directory = kindFolder(root, dynsyslab::core::object_kind::krom);
    const auto path = unusedArchivePath(directory, source.path.stem().u8string()
        + "__control-regression__" + timestamp());
    const std::string details = "\"source_krom\":\"" + escaped(kromPath)
        + "\",\"constant_regression_method\":\""+escaped(constantMethod)
        + "\",\"bilinear_regression_method\":\""+escaped(bilinearMethod)
        + "\",\"reconstruction_observable\":\""
        + escaped(reconstruction)
        + "\",\"controlled_trajectory_count\":"+std::to_string(sources.size())
        + ",\"constant_relative_residual\":" + std::to_string(constant.diagnostics.relativeResidual)
        + ",\"bilinear_relative_residual\":" + std::to_string(bilinear.diagnostics.relativeResidual)
        + (noErrorMap.empty() ? ",\"constant_error_mean\":" + std::to_string(constantError.relativeMean)
            + ",\"bilinear_error_mean\":" + std::to_string(bilinearError.relativeMean)
            + ",\"constant_error_p95\":" + std::to_string(constantError.relativeP95)
            + ",\"bilinear_error_p95\":" + std::to_string(bilinearError.relativeP95)
            : ",\"error_map_not_evaluated\":\"" + escaped(noErrorMap) + "\"")
        + ",\"control_map_time_domain\":\"continuous-time\"";
    dynsyslab::core::saveKoopmanModel(path, model, withDataObject(
        metadata(source, "koopman-control-regression", label, details), dynsyslab::core::object_kind::krom, {}), std::move(extra));
    return path;
}

}  // namespace dynsyslab::workflow::postprocess_detail
