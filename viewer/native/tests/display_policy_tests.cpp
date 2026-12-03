#include "dynsyslab_viewer/NativePayload.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"

#include <dynsyslab/core/Archive.hpp>

#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
void require(bool condition,const char* message){if(!condition)throw std::runtime_error(message);}

void highDimensionalTrajectoryViews(){const auto path=std::filesystem::temp_directory_path()
    /"dynsyslab-native-high-dimensional-view-test.npz";dynsyslab::core::NpzRecord archive;
    archive.arrays["time"]=dynsyslab::core::NpyArray::fromDoubles({8},
        {0.0,0.5,1.0,1.5,2.0,2.5,3.0,3.5});std::vector<double> values(8*12);
    for(std::size_t index=0;index<values.size();++index)values[index]=static_cast<double>(index);
    archive.arrays["values"]=dynsyslab::core::NpyArray::fromDoubles({8,12},values);
    archive.arrays["metadata_json"]=dynsyslab::core::NpyArray::fromString(
        R"({"label":"Reddy-Szeri trajectory","system":"reddy_szeri","integration_form":"dimensionless"})");
    dynsyslab::core::writeNpzAtomic(path,archive);const auto time=dsl::buildNativePayload(path,"time");
    require(time.figures.size()==12,"all high-dimensional state components are visible");
    require(time.figures[0].title=="r = \\frac{R}{R_{0}} versus time","native state-component labels");
    const auto three=dsl::buildNativePayload(path,"three_d");require(three.figures.size()==1
        &&!three.figures[0].traces[0].z.empty()
        &&three.figures[0].xLabel.find("r = \\frac{R}{R_{0}}")!=std::string::npos
        &&three.figures[0].yLabel.find("\\dot{r}")!=std::string::npos,
        "native three-state trajectory projection and scientific labels");
    const auto fourier=dsl::buildNativePayload(path,"fourier");require(fourier.figures.size()==12
        &&fourier.figures[0].xLabel.find("tau")!=std::string::npos
        &&fourier.figures[0].yLabel=="amplitude",
        "native all-component Fourier view");std::error_code ignored;std::filesystem::remove(path,ignored);}

void automaticDetailInset(){dsl::Figure transient{"time","control","time","control",false};
    dsl::Trace trace;trace.label="u";for(int index=0;index<1000;++index){trace.x.push_back(index*.01);
        trace.y.push_back(index<5?1000.0:std::sin(index*.03));}transient.traces.push_back(trace);
    // A short start-up spike: the inset zooms onto the spike at full scale and the
    // main panel keeps the meaningful range, so neither panel is flat.
    const auto inset=dsl::automaticDetailInset(transient);require(inset&&inset->automatic
        &&inset->transientWindow&&inset->xMin<=0.0&&inset->xMax<1.0&&inset->yMax>=1000.0
        &&inset->mainYMax<5.0&&inset->mainYMin>-5.0,"native automatic transient inset");
    require(inset->symmetricLog,"a spike decades above the settled level uses a symmetric-log inset");
    // The episode includes the settling after the spike: a second trace rings until x ~ 1.
    dsl::Figure ringing=transient;dsl::Trace reference;reference.label="exact";
    for(int index=0;index<1000;++index){reference.x.push_back(index*.01);reference.y.push_back(std::sin(index*.03));
        if(index>=5&&index<100)ringing.traces[0].y[index]+=0.8*std::sin(index*0.9);}
    ringing.traces.push_back(reference);
    const auto episode=dsl::automaticDetailInset(ringing);
    require(episode&&episode->transientWindow&&episode->xMax>0.9&&episode->xMax<2.5,
        "the inset window covers the ringing that follows the spike");
    const auto mainLimits=dsl::automaticAxisLimits(transient);
    require(mainLimits.yMax<5.0&&mainLimits.yMin>-5.0&&mainLimits.xMax>9.0,
        "main panel keeps the meaningful range when a transient moves to the inset");
    dsl::Figure plain=transient;plain.automaticInset=false;
    require(!dsl::automaticDetailInset(plain)&&dsl::automaticAxisLimits(plain).yMax>=1000.0,
        "without the automatic inset the main panel keeps its full range");
    // Recurring bursts across the record stay on the main panel; the inset keeps the robust range.
    dsl::Figure bursts=transient;for(std::size_t index=0;index<bursts.traces[0].y.size();++index)
        bursts.traces[0].y[index]=index%400<2?1000.0:std::sin(index*.03);
    const auto recurring=dsl::automaticDetailInset(bursts);require(recurring&&!recurring->transientWindow
        &&recurring->yMax<5.0&&recurring->yMin>-5.0&&dsl::automaticAxisLimits(bursts).yMax>=1000.0,
        "recurring bursts keep the full-range main panel");
    dsl::Figure ordinary=transient;for(std::size_t index=0;index<ordinary.traces[0].y.size();++index)
        ordinary.traces[0].y[index]=std::sin(index*.03);require(!dsl::automaticDetailInset(ordinary),
        "ordinary signal should not get an inset");ordinary.kind="phase";ordinary.traces.push_back(trace);
    require(!dsl::automaticDetailInset(ordinary),"phase figures should not get time insets");}

void allDecompositionModesRemainVisible(){const auto path=std::filesystem::temp_directory_path()
    /"dynsyslab-native-decomposition-display-test.npz";dynsyslab::core::NpzRecord archive;
    archive.arrays["time"]=dynsyslab::core::NpyArray::fromDoubles({3},{0.0,1.0,2.0});
    archive.arrays["singular_values"]=dynsyslab::core::NpyArray::fromDoubles(
        {6},{6.0,5.0,4.0,3.0,2.0,1.0});std::vector<double> scores(18);
    for(std::size_t index=0;index<scores.size();++index)scores[index]=static_cast<double>(index);
    archive.arrays["scores"]=dynsyslab::core::NpyArray::fromDoubles({3,6},scores);
    archive.arrays["metadata_json"]=dynsyslab::core::NpyArray::fromString(
        R"({"label":"six-mode PCA","method":"pca"})");
    dynsyslab::core::writeNpzAtomic(path,archive);
    const auto payload=dsl::buildNativePayload(path,"data_overview");
    require(payload.figures.size()>=2&&payload.figures.back().traces.size()==6,
        "decomposition display silently truncated retained modes");
    std::error_code ignored;std::filesystem::remove(path,ignored);}
}

int main(){try{highDimensionalTrajectoryViews();automaticDetailInset();
        allDecompositionModesRemainVisible();
        std::cout<<"dynsyslab_viewer_display_policy_tests: PASS\n";return 0;}
    catch(const std::exception& error){std::cerr<<"dynsyslab_viewer_display_policy_tests: FAIL: "
        <<error.what()<<'\n';return 1;}}
