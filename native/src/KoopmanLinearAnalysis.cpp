#include <dynsyslab/core/KoopmanModel.hpp>
#include <dynsyslab/core/Observability.hpp>
#include <cmath>
#include <stdexcept>
namespace dynsyslab::core {
std::vector<double> reconstructionSplitMatrix(
    const KoopmanModel& model,const KoopmanModes& reconstruction) {
    if(reconstruction.modes!=model.liftedDimension()
        ||reconstruction.matrix.size()!=reconstruction.outputs*reconstruction.modes)
        throw std::invalid_argument("reconstruction does not match KROM");
    std::vector<double> result(reconstruction.outputs*model.splitDimension());
    for(std::size_t output=0;output<reconstruction.outputs;++output) {
        const auto* row=reconstruction.matrix.data()+output*reconstruction.modes;
        for(const auto& block:model.splitModes()) {
            // Re(C_j psi_j + C_k ratio conj(psi_j)) = Re((C_j + conj(ratio C_k)) psi_j)
            auto coefficient=row[block.mode];
            if(block.partner)coefficient+=std::conj(block.ratio*row[*block.partner]);
            if(block.real)coefficient*=block.phase;
            const auto column=output*model.splitDimension()+block.coordinate;
            result[column]=coefficient.real();
            if(!block.real)result[column+1]=-coefficient.imag();
        }
    }
    return result;
}


ObservabilityResult analyzeObservability(const KoopmanModel& model,
    const std::string& name,const ObservabilityOptions& options) {
    const bool discrete=options.method==ObservabilityMethod::discreteGramian
        ||options.method==ObservabilityMethod::discreteInfiniteGramian;
    if(discrete&&!(options.sampleTime>0.0))
        throw std::invalid_argument("KROM discrete observability requires sampleTime");
    const auto& map=model.reconstruction(name);
    return analyzeObservability(model.generatorSplit(),reconstructionSplitMatrix(model,map),
        model.splitDimension(),map.outputs,options);
}
} // namespace dynsyslab::core
