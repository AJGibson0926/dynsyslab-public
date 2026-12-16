#include <dynsyslab/core/Reconstruction.hpp>

#include <dynsyslab/core/KoopmanModel.hpp>
#include <dynsyslab/core/Observable.hpp>
#include <dynsyslab/numerics/LeastSquares.hpp>
#include <dynsyslab/numerics/Product.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {

KoopmanModes fitObservableReconstruction(
    const std::vector<std::complex<double>>& psiValues,
    std::size_t samples, std::size_t modes,
    const std::vector<std::complex<double>>& observableValues,
    std::size_t outputs, double ridge, bool intercept, const std::vector<std::size_t>& unpaired) {
    if (!samples || !modes || !outputs || psiValues.size()!=samples*modes
        || observableValues.size()!=samples*outputs || ridge<0.0 || !std::isfinite(ridge))
        throw std::invalid_argument("invalid observable-reconstruction inputs");
    numerics::LeastSquaresOptions options;
    options.ridge=ridge;
    options.method=numerics::LeastSquaresMethod::divideAndConquerSvd;
    // With an intercept the columns are centred: C is fitted on the deviations and the offset restores the means.
    auto design=psiValues,target=observableValues;
    const bool completed=!unpaired.empty()&&std::all_of(target.begin(),target.end(),[](const auto& v){return v.imag()==0.0;});
    const std::size_t columns=modes+(completed?unpaired.size():0);
    if(completed) {
        design.clear();design.reserve(samples*columns);
        for(std::size_t sample=0;sample<samples;++sample) {
            const auto* row=psiValues.data()+sample*modes;
            design.insert(design.end(),row,row+modes);
            for(const auto mode:unpaired) {
                if(mode>=modes)throw std::invalid_argument("an unpaired mode is out of range");
                design.push_back(std::conj(row[mode]));
            }
        }
    }
    std::vector<std::complex<double>> designMean(columns),targetMean(outputs);
    const auto centre=[samples](std::vector<std::complex<double>>& values,std::vector<std::complex<double>>& mean) {
        const auto width=mean.size();
        for(std::size_t k=0;k<values.size();++k)mean[k%width]+=values[k]/double(samples);
        for(std::size_t k=0;k<values.size();++k)values[k]-=mean[k%width];
    };
    if(intercept){centre(design,designMean);centre(target,targetMean);}
    const auto coefficients=numerics::solveLeastSquares(
        design,samples,columns,target,outputs,options);
    KoopmanModes result;
    result.outputs=outputs; result.modes=modes;
    result.matrix.resize(outputs*modes);
    for (std::size_t output=0;output<outputs;++output)
        for (std::size_t mode=0;mode<modes;++mode)
            result.matrix[output*modes+mode]=coefficients[mode*outputs+output];
    if(completed)for(std::size_t output=0;output<outputs;++output)for(std::size_t k=0;k<unpaired.size();++k)
        result.matrix[output*modes+unpaired[k]]+=std::conj(coefficients[(modes+k)*outputs+output]);
    const auto predicted=numerics::multiply(
        design,samples,columns,coefficients,outputs);
    std::vector<double> imaginary(outputs,0.0);  // of the offset, which is stored real
    if(intercept)for(std::size_t output=0;output<outputs;++output) {
        auto offset=targetMean[output];
        for(std::size_t column=0;column<columns;++column)offset-=coefficients[column*outputs+output]*designMean[column];
        result.offset.push_back(offset.real());imaginary[output]=offset.imag();
    }
    double residualSquared=0.0,valueSquared=0.0;
    for(std::size_t sample=0;sample<samples;++sample)
        for(std::size_t output=0;output<outputs;++output) {
            const double residual=std::abs(
                predicted[sample*outputs+output]-std::complex<double>(0.0,imaginary[output])
                    -target[sample*outputs+output]);
            result.residualMaximum=std::max(result.residualMaximum,residual);
            residualSquared+=residual*residual;
            valueSquared+=std::norm(target[sample*outputs+output]);
        }
    result.residualRms=std::sqrt(
        residualSquared/static_cast<double>(samples*outputs));
    result.relativeResidual=std::sqrt(residualSquared)
        /std::max(std::sqrt(valueSquared),1.0e-30);
    return result;
}

KoopmanModes fitObservableReconstruction(
    const KoopmanModel& model, const std::vector<double>& states,
    std::size_t samples, const Observable& observable, double ridge, bool intercept) {
    if (observable.stateDimension()!=model.stateDimension()
        || states.size()!=samples*model.stateDimension())
        throw std::invalid_argument("KROM observable-projection state shape mismatch");
    std::vector<std::complex<double>> psi(samples*model.liftedDimension());
    std::vector<std::complex<double>> values(samples*observable.outputDimension());
    for (std::size_t sample=0;sample<samples;++sample) {
        const double* state=states.data()+sample*model.stateDimension();
        const auto lifted=model.evaluate(state), observed=observable.evaluate(state);
        std::copy(lifted.begin(),lifted.end(),psi.begin()+sample*model.liftedDimension());
        std::copy(observed.begin(),observed.end(),
                  values.begin()+sample*observable.outputDimension());
    }
    return fitObservableReconstruction(psi,samples,model.liftedDimension(),values,
                                       observable.outputDimension(),ridge,intercept,modesWithoutConjugate(model));
}

KoopmanModes fitObservableReconstructionThrough(
    const KoopmanModel& model, const std::vector<double>& states, std::size_t samples,
    const Observable& observable, const std::vector<double>& anchor, double ridge) {
    if (anchor.size()!=model.stateDimension()||observable.stateDimension()!=model.stateDimension()
        || states.size()!=samples*model.stateDimension())
        throw std::invalid_argument("KROM observable-projection state shape mismatch");
    const auto at=observable.evaluate(anchor.data());
    const std::size_t outputs=observable.outputDimension(),modes=model.liftedDimension();
    std::vector<std::complex<double>> psi(samples*modes),values(samples*outputs);
    for (std::size_t sample=0;sample<samples;++sample) {
        const double* state=states.data()+sample*model.stateDimension();
        const auto lifted=model.evaluate(state),observed=observable.evaluate(state);
        std::copy(lifted.begin(),lifted.end(),psi.begin()+sample*modes);
        for(std::size_t output=0;output<outputs;++output)values[sample*outputs+output]=observed[output]-at[output];
    }
    auto result=fitObservableReconstruction(psi,samples,modes,values,outputs,ridge,false,modesWithoutConjugate(model));
    result.offset.clear();
    for(const auto& value:at)result.offset.push_back(value.real());
    return result;
}

std::vector<std::size_t> modesWithoutConjugate(const KoopmanModel& model) {
    std::vector<std::size_t> result;
    for(const auto& block:model.splitModes())
        if(!block.real&&!block.partner&&!model.spectrum().conjugate(block.mode))result.push_back(block.mode);
    return result;
}

std::vector<std::complex<double>> reconstructObservable(
    const KoopmanModes& reconstruction,
    const std::vector<std::complex<double>>& psiValues,
    std::size_t samples) {
    if (!samples || reconstruction.matrix.size()!=reconstruction.outputs*reconstruction.modes
        || psiValues.size()!=samples*reconstruction.modes
        || (!reconstruction.offset.empty() && reconstruction.offset.size()!=reconstruction.outputs))
        throw std::invalid_argument("observable reconstruction shape mismatch");
    for(double value:reconstruction.offset)
        if(!std::isfinite(value))throw std::invalid_argument("observable reconstruction offset must be finite");
    std::vector<std::complex<double>> coefficients(
        reconstruction.modes*reconstruction.outputs);
    for(std::size_t mode=0;mode<reconstruction.modes;++mode)
        for(std::size_t output=0;output<reconstruction.outputs;++output)
            coefficients[mode*reconstruction.outputs+output]=
                reconstruction.matrix[output*reconstruction.modes+mode];
    auto result=numerics::multiply(psiValues,samples,reconstruction.modes,
                                  coefficients,reconstruction.outputs);
    if(!reconstruction.offset.empty())
        for(std::size_t sample=0;sample<samples;++sample)
            for(std::size_t output=0;output<reconstruction.outputs;++output)
                result[sample*reconstruction.outputs+output]+=reconstruction.offset[output];
    return result;
}

KoopmanModes fitAndSetObservableReconstruction(KoopmanModel& model,
    const std::string& name,const std::vector<std::complex<double>>& psi,
    std::size_t samples,const std::vector<std::complex<double>>& values,
    std::size_t outputs,double ridge,bool intercept) {
    auto result=fitObservableReconstruction(psi,samples,model.liftedDimension(),values,outputs,ridge,intercept,modesWithoutConjugate(model));
    model.setReconstruction(name,result);return result;
}

KoopmanModes fitAndSetObservableReconstruction(KoopmanModel& model,
    const std::string& name,const std::vector<double>& states,std::size_t samples,
    const Observable& observable,double ridge,bool intercept) {
    auto result=fitObservableReconstruction(model,states,samples,observable,ridge,intercept);
    model.setReconstruction(name,result);return result;
}

}  // namespace dynsyslab::core
