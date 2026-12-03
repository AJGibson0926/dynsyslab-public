#include <dynsyslab/core/BoundaryEigenfunctions.hpp>
#include <dynsyslab/numerics/LeastSquares.hpp>
#include <dynsyslab/numerics/Product.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>

namespace dynsyslab::core {
namespace {

std::vector<std::vector<std::size_t>> groups(
    std::size_t modes,std::size_t outputs,
    std::vector<std::vector<std::size_t>> requested) {
    if(requested.empty()){
        if(outputs!=1)throw std::invalid_argument(
            "multi-output boundary fitting requires one mode group per output");
        requested.resize(1);requested[0].resize(modes);
        for(std::size_t mode=0;mode<modes;++mode)requested[0][mode]=mode;
    }
    if(requested.size()!=outputs)throw std::invalid_argument(
        "boundary mode-group count does not match observable outputs");
    std::set<std::size_t> unique;
    for(const auto& group:requested){
        if(group.empty())throw std::invalid_argument("boundary mode groups cannot be empty");
        for(const auto mode:group)
            if(mode>=modes||!unique.insert(mode).second)
                throw std::invalid_argument("boundary mode groups must partition the spectrum");
    }
    if(unique.size()!=modes)throw std::invalid_argument(
        "boundary mode groups must include every supplied eigenvalue");
    return requested;
}

void validate(const KoopmanTrajectoryEnsemble& source,const Observable& observable,
              double deltaTime,double tolerance) {
    if(source.samples<2||!source.trajectories||!source.stateDimension
        ||source.time.size()!=source.samples
        ||source.states.size()!=source.samples*source.trajectories*source.stateDimension
        ||observable.stateDimension()!=source.stateDimension
        ||!(deltaTime>0.0)||!(tolerance>=0.0))
        throw std::invalid_argument("boundary eigenfunction inputs are inconsistent");
    for(std::size_t index=1;index<source.samples;++index)
        if(!(source.time[index]>source.time[index-1])
            ||std::abs((source.time[index]-source.time[index-1])-deltaTime)
                >1.0e-9*std::max(1.0,deltaTime))
            throw std::invalid_argument(
                "boundary eigenfunction trajectories require one uniform time grid");
}

// Initial states on a sampled orbit (its own later part included): how many, the largest difference between the
// two values of psi there over the observable's RMS, and where it occurs. A state is on an orbit when it lies
// within 1% of a segment's length of that segment (or within rounding of the data's range).
struct Recurrence { std::size_t count{};double mismatch{};std::size_t start{},orbit{}; };
Recurrence recurrence(const KoopmanTrajectoryEnsemble& source,const std::vector<std::complex<double>>& values,
                      std::size_t modes,const std::vector<double>& rmsByMode) {
    const std::size_t d=source.stateDimension,n=source.samples;
    std::vector<double> lower(d,std::numeric_limits<double>::infinity()),upper(d,-std::numeric_limits<double>::infinity());
    for(std::size_t index=0;index<source.states.size();++index){
        lower[index%d]=std::min(lower[index%d],source.states[index]);
        upper[index%d]=std::max(upper[index%d],source.states[index]);}
    double range=0.0;
    for(std::size_t axis=0;axis<d;++axis)range+=(upper[axis]-lower[axis])*(upper[axis]-lower[axis]);
    range=std::sqrt(range);
    Recurrence out;
    for(std::size_t start=0;start<source.trajectories;++start){
        const double* point=source.states.data()+start*n*d;
        for(std::size_t orbit=0;orbit<source.trajectories;++orbit){
            const double* path=source.states.data()+orbit*n*d;
            for(std::size_t k=orbit==start?1:0;k+1<n;++k){
                const double* a=path+k*d;const double* b=a+d;
                double length=0.0,along=0.0,distance=0.0;
                for(std::size_t axis=0;axis<d;++axis){
                    length+=(b[axis]-a[axis])*(b[axis]-a[axis]);
                    along+=(point[axis]-a[axis])*(b[axis]-a[axis]);}
                const double fraction=length>0.0?std::clamp(along/length,0.0,1.0):0.0;
                for(std::size_t axis=0;axis<d;++axis){
                    const double gap=point[axis]-a[axis]-fraction*(b[axis]-a[axis]);distance+=gap*gap;}
                if(std::sqrt(distance)>std::max(1.0e-9*range,0.01*std::sqrt(length)))continue;
                ++out.count;
                for(std::size_t mode=0;mode<modes;++mode){
                    const auto left=values[(orbit*n+k)*modes+mode],right=values[(orbit*n+k+1)*modes+mode];
                    const double gap=std::abs(values[start*n*modes+mode]-left-fraction*(right-left))
                        /std::max(rmsByMode[mode],std::numeric_limits<double>::min());
                    if(gap>out.mismatch){out.mismatch=gap;out.start=start;out.orbit=orbit;}}
                break;  // one hit per orbit is enough
            }
        }
    }
    return out;
}

}  // namespace

BoundaryEigenfunctionResult fitBoundaryEigenfunctions(
    const std::vector<std::complex<double>>& continuousEigenvalues,
    double deltaTime,const KoopmanTrajectoryEnsemble& ensemble,
    const Observable& observable,const BoundaryEigenfunctionOptions& options) {
    validate(ensemble,observable,deltaTime,options.singularValueTolerance);
    if(continuousEigenvalues.empty())throw std::invalid_argument(
        "boundary eigenfunction fitting requires eigenvalues");
    const auto modeGroups=groups(continuousEigenvalues.size(),
        observable.outputDimension(),options.modeGroups);
    const std::size_t modes=continuousEigenvalues.size();
    const std::size_t flattened=ensemble.samples*ensemble.trajectories;
    std::vector<double> states(flattened*ensemble.stateDimension);
    std::vector<double> observed(flattened*observable.outputDimension());
    for(std::size_t trajectory=0;trajectory<ensemble.trajectories;++trajectory)
        for(std::size_t sample=0;sample<ensemble.samples;++sample){
            const std::size_t source=(trajectory*ensemble.samples+sample)
                *ensemble.stateDimension;
            const std::size_t target=(trajectory*ensemble.samples+sample)
                *ensemble.stateDimension;
            std::copy_n(ensemble.states.begin()+static_cast<std::ptrdiff_t>(source),
                ensemble.stateDimension,states.begin()+static_cast<std::ptrdiff_t>(target));
            const auto value=observable.evaluateReal(ensemble.states.data()+source);
            std::copy(value.begin(),value.end(),observed.begin()+static_cast<std::ptrdiff_t>(
                (trajectory*ensemble.samples+sample)*observable.outputDimension()));
        }
    std::vector<std::complex<double>> functionValues(flattened*modes);
    std::vector<double> residuals,rmsByMode(modes);
    KoopmanModes reconstruction;
    reconstruction.outputs=observable.outputDimension();reconstruction.modes=modes;
    reconstruction.matrix.assign(reconstruction.outputs*modes,{});
    for(std::size_t output=0;output<observable.outputDimension();++output){
        const auto& assigned=modeGroups[output];
        std::vector<std::complex<double>> powers(ensemble.samples*assigned.size());
        for(std::size_t sample=0;sample<ensemble.samples;++sample)
            for(std::size_t column=0;column<assigned.size();++column)
                powers[sample*assigned.size()+column]=
                    std::exp(continuousEigenvalues[assigned[column]]
                        *deltaTime*static_cast<double>(sample));
        std::vector<std::complex<double>> measurement(
            ensemble.samples*ensemble.trajectories);
        for(std::size_t trajectory=0;trajectory<ensemble.trajectories;++trajectory)
            for(std::size_t sample=0;sample<ensemble.samples;++sample)
                measurement[sample*ensemble.trajectories+trajectory]=observed[
                        (trajectory*ensemble.samples+sample)*observable.outputDimension()+output];
        numerics::LeastSquaresOptions solveOptions;
        solveOptions.method=numerics::LeastSquaresMethod::divideAndConquerSvd;
        solveOptions.singularValueTolerance=options.singularValueTolerance;
        const auto boundary=numerics::solveLeastSquares(
            powers,ensemble.samples,assigned.size(),measurement,
            ensemble.trajectories,solveOptions);
        const auto prediction=numerics::multiply(
            powers,ensemble.samples,assigned.size(),boundary,
            ensemble.trajectories);
        double residualSquared=0.0,measurementSquared=0.0;
        for(std::size_t sample=0;sample<ensemble.samples;++sample)
            for(std::size_t trajectory=0;trajectory<ensemble.trajectories;++trajectory) {
                const auto measured=measurement[sample*ensemble.trajectories+trajectory];
                residualSquared+=std::norm(measured
                    -prediction[sample*ensemble.trajectories+trajectory]);
                measurementSquared+=std::norm(measured);
            }
        residuals.push_back(std::sqrt(residualSquared)/std::max(
            std::sqrt(measurementSquared),std::numeric_limits<double>::min()));
        for(const auto mode:assigned)rmsByMode[mode]=std::sqrt(measurementSquared/static_cast<double>(flattened));
        for(std::size_t local=0;local<assigned.size();++local){
            const std::size_t mode=assigned[local];
            reconstruction.matrix[output*modes+mode]=1.0;
            for(std::size_t trajectory=0;trajectory<ensemble.trajectories;++trajectory)
                for(std::size_t sample=0;sample<ensemble.samples;++sample)
                    functionValues[(trajectory*ensemble.samples+sample)*modes+mode]=
                        powers[sample*assigned.size()+local]
                        *boundary[local*ensemble.trajectories+trajectory];
        }
    }
    const auto overlap=recurrence(ensemble,functionValues,modes,rmsByMode);
    if(overlap.mismatch>options.recurrenceTolerance)throw std::invalid_argument(
        "boundary eigenfunctions: trajectory "+std::to_string(overlap.start)+" starts on the orbit of trajectory "
        +std::to_string(overlap.orbit)+", where the fits give two values of psi that differ by "
        +std::to_string(overlap.mismatch)+" of the observable's RMS (recurrence_tolerance "
        +std::to_string(options.recurrenceTolerance)+"); use initial states on a non-recurrent set");
    InterpolationData functions;
    functions.trainingStates=std::move(states);
    functions.trainingValues=std::move(functionValues);
    functions.samples=flattened;functions.stateDimension=ensemble.stateDimension;
    functions.neighbors=options.interpolationNeighbors;
    functions.finiteDifferenceRelativeStep=options.gradientRelativeStep;
    functions.provenance="fitted boundary values with scattered state interpolation";
    reconstruction.relativeResidual=*std::max_element(residuals.begin(),residuals.end());
    return {std::move(functions),continuousEigenvalues,std::move(reconstruction),std::move(residuals),
        modeGroups,overlap.count,overlap.mismatch};
}

}  // namespace dynsyslab::core
