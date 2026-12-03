#include <dynsyslab/core/ControlRegression.hpp>
#include <dynsyslab/core/HeldInputKernel.hpp>
#include <dynsyslab/numerics/LeastSquares.hpp>
#include <dynsyslab/numerics/Product.hpp>
#include <dynsyslab/numerics/Svd.hpp>

#include "FlatMatrix.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

using Complex=std::complex<double>;
using CMatrix=detail::FlatMatrix<std::complex<double>>;

CMatrix product(const CMatrix& left,const CMatrix& right) {
    return {numerics::multiply(left.values,left.rows,left.columns,
        right.values,right.columns),left.rows,right.columns};
}

// What a regression reads from a record: states (sample x state) and inputs (sample x input, or
// interval x input when the record holds inputs on intervals).
struct Controlled {
    const std::vector<double> &time, &states, &inputs;
    std::size_t samples{}, stateDimension{}, inputDimension{};
    bool onIntervals{};
    bool linear{};  // the input runs linearly to the next sample's value
    // u on interval k: its value at the interval's start and its change across it.
    double start(std::size_t k, std::size_t input) const { return inputs[k * inputDimension + input]; }
    double change(std::size_t k, std::size_t input) const {
        return linear ? inputs[(k + 1) * inputDimension + input] - start(k, input) : 0.0;
    }
};

Controlled controlled(const TimeSeriesRecord& r) {
    static const std::vector<double> none;
    return {r.series.timeVector(), r.series.valueVector(), r.inputs ? r.inputs->valueVector() : none,
            r.series.sampleCount(), r.series.componentCount(), r.inputs ? r.inputs->componentCount() : 0,
            r.inputsOnIntervals};
}

std::vector<Controlled> controlled(const std::vector<TimeSeriesRecord>& records,
                                   const std::vector<InputBetweenSamples>& between) {
    if (!between.empty() && between.size() != records.size())
        throw std::invalid_argument("control regression needs one input interpolation per record");
    std::vector<Controlled> result;
    for (const auto& record : records) {
        auto data = controlled(record);
        if (!between.empty() && between[result.size()] == InputBetweenSamples::linear) {
            if (data.inputs.size() != data.samples * data.inputDimension)
                throw std::invalid_argument("an interval input is held; it cannot run linearly between samples");
            data.linear = true;
        }
        result.push_back(data);
    }
    return result;
}

void validateStates(const KoopmanModel& model, const std::vector<double>& states,
                    std::size_t samples) {
    if (samples < 2 || states.size() != samples * model.stateDimension())
        throw std::invalid_argument("control regression state array is inconsistent");
}

CMatrix lifts(const KoopmanModel& model, const std::vector<double>& states,
              std::size_t samples) {
    validateStates(model, states, samples);
    CMatrix result(samples,model.liftedDimension());
    for (std::size_t row = 0; row < samples; ++row) {
        const auto value = model.evaluate(states.data() + row * model.stateDimension());
        for (std::size_t column = 0; column < value.size(); ++column)
            result(row,column)=value[column];
    }
    return result;
}

CMatrix exactMaps(const KoopmanModel& model, const std::vector<double>& states,
                  std::size_t samples) {
    const std::size_t modes = model.liftedDimension(), inputs = model.inputDimension();
    CMatrix result(samples, modes * inputs);
    for (std::size_t sample = 0; sample < samples; ++sample) {
        const auto value = model.exactControlMap(states.data() + sample * model.stateDimension());
        for (std::size_t index = 0; index < value.size(); ++index)
            result(sample,index)=value[index];
    }
    return result;
}

CMatrix ridgeSolve(const CMatrix& design, const CMatrix& target, double ridge) {
    if (ridge < 0.0 || !std::isfinite(ridge)) throw std::invalid_argument("ridge must be nonnegative");
    numerics::LeastSquaresOptions options;
    options.method=numerics::LeastSquaresMethod::divideAndConquerSvd;
    options.ridge=ridge;
    return {numerics::solveLeastSquares(design.values,design.rows,design.columns,
        target.values,target.columns,options),design.columns,target.columns};
}

ControlRegressionDiagnostics diagnostics(const char* method, const CMatrix& design,
                                         const CMatrix& target, const CMatrix& predicted) {
    if(predicted.rows!=target.rows||predicted.columns!=target.columns)
        throw std::invalid_argument("regression diagnostic shapes do not match");
    const auto singular=numerics::singularValues(
        design.values,design.rows,design.columns);
    const double maximum=singular.empty()?0.0:singular.front();
    std::size_t rank = 0; double minimum = std::numeric_limits<double>::infinity();
    for (const double value:singular)
        if (value > std::max(1.0, maximum) * 1e-12) {
            ++rank; minimum = std::min(minimum,value);
        }
    double residualSquared=0.0,targetSquared=0.0;
    for(std::size_t index=0;index<target.values.size();++index) {
        residualSquared+=std::norm(predicted.values[index]-target.values[index]);
        targetSquared+=std::norm(target.values[index]);
    }
    return {method,design.rows,design.columns,rank,
        minimum < std::numeric_limits<double>::infinity() ? maximum / minimum
                                                          : std::numeric_limits<double>::infinity(),
        std::sqrt(residualSquared/std::max<std::size_t>(1,target.values.size())),
        std::sqrt(residualSquared)/std::max(std::sqrt(targetSquared),
            std::numeric_limits<double>::min())};
}

BilinearControlFit bilinearFit(const KoopmanModel& model, const CMatrix& lift,
                               const CMatrix& target, double ridge,
                               bool conjugateComplete, const char* method) {
    const std::size_t modes = model.liftedDimension(), inputs = model.inputDimension();
    const std::size_t features = modes * (conjugateComplete ? 2 : 1) + 1;
    CMatrix design(lift.rows,features);
    for(std::size_t row=0;row<lift.rows;++row)
        for(std::size_t mode=0;mode<modes;++mode)design(row,mode)=lift(row,mode);
    std::size_t cursor = modes;
    if (conjugateComplete) {
        for(std::size_t row=0;row<lift.rows;++row)
            for(std::size_t mode=0;mode<modes;++mode)
                design(row,cursor+mode)=std::conj(lift(row,mode));
        cursor += modes;
    }
    for(std::size_t row=0;row<lift.rows;++row)design(row,cursor)=1.0;
    BilinearControlMap map{{}, {}, {}, modes, inputs, method};
    map.operators.resize(inputs * modes * modes); map.offsets.resize(modes * inputs);
    if (conjugateComplete) map.conjugateOperators.resize(map.operators.size());
    CMatrix predicted(target.rows,target.columns);
    for (std::size_t input = 0; input < inputs; ++input) {
        CMatrix block(target.rows,modes);
        for (std::size_t mode = 0; mode < modes; ++mode)
            for(std::size_t row=0;row<target.rows;++row)
                block(row,mode)=target(row,mode*inputs+input);
        const CMatrix coefficient = ridgeSolve(design, block, ridge);
        const CMatrix prediction=product(design,coefficient);
        for (std::size_t row = 0; row < modes; ++row) {
            map.offsets[row*inputs+input]=coefficient(cursor,row);
            for (std::size_t column = 0; column < modes; ++column) {
                const auto at = (input * modes + row) * modes + column;
                map.operators[at]=coefficient(column,row);
                if (conjugateComplete) map.conjugateOperators[at] =
                    coefficient(modes+column,row);
            }
            for(std::size_t sample=0;sample<target.rows;++sample)
                predicted(sample,row*inputs+input)=prediction(sample,row);
        }
    }
    return {std::move(map), diagnostics(method, design, target, predicted)};
}

void validateControlled(const KoopmanModel& model, const Controlled& data) {
    validateStates(model, data.states, data.samples);
    if (data.stateDimension != model.stateDimension() || data.inputDimension != model.inputDimension()
        || data.time.size() != data.samples
        // Inputs are held per sample or per interval; either count is accepted, as before the
        // record carried the alignment flag (the regressions index both the same way).
        || (data.inputs.size() != data.samples * data.inputDimension
            && data.inputs.size() != (data.samples - 1) * data.inputDimension))
        throw std::invalid_argument("controlled dataset dimensions do not match KROM");
    for (std::size_t index = 1; index < data.time.size(); ++index)
        if (!(data.time[index] > data.time[index - 1]))
            throw std::invalid_argument("controlled dataset time must increase");
}

// One sample interval of one record.
struct Interval { double h{}; std::size_t record{}, sample{}; };

struct IntervalData {
    std::vector<CMatrix> lift;        // one per record
    std::vector<Interval> intervals;
};

IntervalData intervalData(const KoopmanModel& model, const std::vector<Controlled>& datasets) {
    if (datasets.empty()) throw std::invalid_argument("control regression ensemble is empty");
    IntervalData result;
    for (const auto& data : datasets) {
        validateControlled(model, data);
        result.lift.push_back(lifts(model, data.states, data.samples));
        for (std::size_t k = 0; k + 1 < data.samples; ++k)
            result.intervals.push_back({data.time[k + 1] - data.time[k], result.lift.size() - 1, k});
    }
    return result;
}

Complex forcingWeight(Complex rate, double h) {
    const auto phi = heldInputKernel(rate, 0.0, h);
    if (!(std::abs(phi) > 1e-12 * h))
        throw std::invalid_argument("a held input does not move this mode over one sample (aliased sample time)");
    return phi;
}

// The residual diagnostics of a fit solved mode by mode.
struct FitTally {
    std::size_t rows{}, columns{}, rank{std::numeric_limits<std::size_t>::max()}, targets{};
    double condition{}, residual{}, energy{};
    void add(const CMatrix& design, const CMatrix& target, const CMatrix& predicted) {
        const auto one = diagnostics("", design, target, predicted);
        rows = design.rows; columns = design.columns;
        rank = std::min(rank, one.rank); condition = std::max(condition, one.conditionNumber);
        for (std::size_t i = 0; i < target.values.size(); ++i) {
            residual += std::norm(predicted.values[i] - target.values[i]);
            energy += std::norm(target.values[i]);
        }
        targets += target.values.size();
    }
    ControlRegressionDiagnostics result(const char* method) const {
        return {method, rows, columns, rank, condition, std::sqrt(residual / double(std::max<std::size_t>(1, targets))),
                std::sqrt(residual) / std::max(std::sqrt(energy), std::numeric_limits<double>::min())};
    }
};

double uniformStep(const Controlled& data) {
    const double step=data.time[1]-data.time[0];
    if (!(step>0.0) || !std::isfinite(step))
        throw std::invalid_argument("multistep control regression requires positive sample time");
    for(std::size_t index=2;index<data.time.size();++index)
        if(std::abs((data.time[index]-data.time[index-1])-step)
            >1.0e-10*std::max(1.0,std::abs(step)))
            throw std::invalid_argument("multistep control regression requires uniform sample time");
    return step;
}

// The readout over the split modes, Re(offset + sum c z): a conjugate pair's two columns of C act on one
// oscillator, c = C_mode + conj(ratio C_partner).
CMatrix splitReadout(const KoopmanModel& model, const KoopmanModes& reconstruction) {
    if(reconstruction.modes!=model.liftedDimension()
        ||reconstruction.matrix.size()!=reconstruction.outputs*reconstruction.modes
        ||(!reconstruction.offset.empty()&&reconstruction.offset.size()!=reconstruction.outputs))
        throw std::invalid_argument("multistep reconstruction does not match KROM");
    CMatrix result(reconstruction.outputs,model.splitModes().size());
    for(std::size_t output=0;output<reconstruction.outputs;++output)
        for(std::size_t j=0;j<model.splitModes().size();++j) {
            const auto& block=model.splitModes()[j];
            const auto at=[&](std::size_t mode){return reconstruction.matrix[output*reconstruction.modes+mode];};
            auto c=at(block.mode);
            if(block.partner)c+=std::conj(block.ratio*at(*block.partner));
            result(output,j)=block.real?Complex((c*block.phase).real()):c;
        }
    return result;
}

}  // namespace

ConstantControlFit fitConstantExactControlMap(const KoopmanModel& model,
                                               const std::vector<double>& states,
                                               std::size_t samples, double ridge) {
    validateStates(model, states, samples); const CMatrix target = exactMaps(model, states, samples);
    CMatrix design(samples,1);std::fill(design.values.begin(),design.values.end(),1.0);
    const CMatrix coefficient=ridgeSolve(design,target,ridge);
    ConstantControlMap map{{}, model.liftedDimension(), model.inputDimension(), "pointwise exact-map mean"};
    map.matrix=coefficient.values;
    return {std::move(map), diagnostics("pointwise-constant-exact-map/v1",
        design,target,product(design,coefficient))};
}

BilinearControlFit fitBilinearExactControlMap(const KoopmanModel& model,
                                               const std::vector<double>& states,
                                               std::size_t samples, double ridge,
                                               bool conjugateComplete) {
    const auto lift = lifts(model, states, samples); const auto target = exactMaps(model, states, samples);
    return bilinearFit(model, lift, target, ridge, conjugateComplete,
        conjugateComplete ? "pointwise-widely-linear-exact-map/v1" : "pointwise-bilinear-exact-map/v1");
}

ConstantControlFit fitConstantControlResidual(const KoopmanModel& model,
                                               const TimeSeriesRecord& data, double ridge) {
    return fitConstantControlResidual(model,std::vector<TimeSeriesRecord>{data},ridge);
}

ConstantControlFit fitConstantControlResidual(const KoopmanModel& model,
    const std::vector<TimeSeriesRecord>& records,double ridge,const std::vector<InputBetweenSamples>& between) {
    const auto datasets = controlled(records, between);
    const auto data = intervalData(model, datasets);
    const std::size_t modes = model.liftedDimension(), inputs = model.inputDimension(), rows = data.intervals.size();
    ConstantControlMap map{{}, modes, inputs, "continuous controlled residual"};
    FitTally tally;
    for (std::size_t mode = 0; mode < modes; ++mode) {
        const auto rate = model.continuousEigenvalues()[mode];
        CMatrix design(rows, inputs), target(rows, 1);
        for (std::size_t r = 0; r < rows; ++r) {
            const auto& interval = data.intervals[r];
            const auto& lift = data.lift[interval.record];
            const auto& record = datasets[interval.record];
            const auto phi = forcingWeight(rate, interval.h);
            target(r, 0) = (lift(interval.sample + 1, mode) - std::exp(rate * interval.h) * lift(interval.sample, mode)) / phi;
            const auto ramp = record.linear ? heldInputKernel(rate, 0.0, interval.h, 1) / phi : Complex{};
            for (std::size_t input = 0; input < inputs; ++input)
                design(r, input) = record.start(interval.sample, input) + ramp * record.change(interval.sample, input);
        }
        const CMatrix coefficient = ridgeSolve(design, target, ridge);
        map.matrix.insert(map.matrix.end(), coefficient.values.begin(), coefficient.values.end());
        tally.add(design, target, product(design, coefficient));
    }
    return {std::move(map), tally.result("held-input-constant-lifted-residual/v2")};
}

ConstantControlFit fitConstantControlMultistepOutput(
    const KoopmanModel& model,const TimeSeriesRecord& data,
    const Observable& observable,const KoopmanModes& reconstruction,
    double ridge) {
    return fitConstantControlMultistepOutput(model,
        std::vector<TimeSeriesRecord>{data},observable,reconstruction,ridge);
}

ConstantControlFit fitConstantControlMultistepOutput(
    const KoopmanModel& model,const std::vector<TimeSeriesRecord>& records,
    const Observable& observable,const KoopmanModes& reconstruction,
    double ridge,const std::vector<InputBetweenSamples>& between) {
    const auto datasets = controlled(records, between);
    if(datasets.empty())throw std::invalid_argument("multistep regression ensemble is empty");
    for(const auto& data:datasets)validateControlled(model,data);
    if(observable.stateDimension()!=model.stateDimension()
        ||observable.outputDimension()!=reconstruction.outputs)
        throw std::invalid_argument("multistep observable and reconstruction do not match");
    const double step=uniformStep(datasets.front());
    for(const auto& data:datasets)if(std::abs(uniformStep(data)-step)
        >1.0e-10*std::max(1.0,std::abs(step)))
        throw std::invalid_argument("multistep trajectories must share one sample time");
    const CMatrix C=splitReadout(model,reconstruction);
    const auto& blocks=model.splitModes();
    const std::size_t lifted=model.splitDimension(),inputs=model.inputDimension(),outputs=reconstruction.outputs;
    std::vector<Complex> transition,integral,ramp;  // per split mode
    for(const auto& block:blocks) {
        const auto rate=model.continuousEigenvalues()[block.mode];
        transition.push_back(std::exp(rate*step));
        integral.push_back(forcingWeight(rate,step));
        ramp.push_back(heldInputKernel(rate,0.0,step,1)/integral.back());
    }
    std::size_t rows=0;for(const auto& data:datasets)rows+=(data.samples-1)*outputs;
    CMatrix design(rows,lifted*inputs),target(rows,1);
    std::size_t outputRow=0;
    for(const auto& data:datasets) {
        const auto observed=observable.evaluateRealBatch(data.states,data.samples);
        const auto psi=model.evaluate(data.states.data());
        std::vector<Complex> free,response(blocks.size()*inputs);  // z without input; z per unit B_d
        for(const auto& block:blocks)free.push_back(block.real?Complex((std::conj(block.phase)*psi[block.mode]).real()):psi[block.mode]);
        for(std::size_t sample=1;sample<data.samples;++sample) {
            for(std::size_t j=0;j<blocks.size();++j) {
                free[j]*=transition[j];
                for(std::size_t input=0;input<inputs;++input)
                    response[j*inputs+input]=transition[j]*response[j*inputs+input]
                        +data.start(sample-1,input)+ramp[j]*data.change(sample-1,input);
            }
            for(std::size_t output=0;output<outputs;++output,++outputRow) {
                double value=reconstruction.offset.empty()?0.0:reconstruction.offset[output];
                for(std::size_t j=0;j<blocks.size();++j) {
                    value+=(C(output,j)*free[j]).real();
                    const auto column=blocks[j].coordinate;
                    for(std::size_t input=0;input<inputs;++input) {
                        const auto weight=C(output,j)*response[j*inputs+input];
                        design(outputRow,input*lifted+column)=weight.real();
                        if(!blocks[j].real)design(outputRow,input*lifted+column+1)=-weight.imag();
                    }
                }
                target(outputRow,0)=observed[sample*outputs+output]-value;
            }
        }
    }
    const CMatrix coefficient=ridgeSolve(design,target,ridge);
    ConstantControlMap map{{},model.liftedDimension(),inputs,
        "Korda-Mezic multistep observable-output regression",{},step};
    map.matrix.resize(model.liftedDimension()*inputs);
    map.discreteMatrix.resize(model.liftedDimension()*inputs);
    for(std::size_t j=0;j<blocks.size();++j)for(std::size_t input=0;input<inputs;++input) {
        const auto column=input*lifted+blocks[j].coordinate;
        const Complex discrete(coefficient(column,0).real(),blocks[j].real?0.0:coefficient(column+1,0).real());
        const auto continuous=discrete/integral[j];
        const auto phase=blocks[j].real?blocks[j].phase:Complex(1.0);
        map.discreteMatrix[blocks[j].mode*inputs+input]=phase*discrete;
        map.matrix[blocks[j].mode*inputs+input]=phase*continuous;
        if(!blocks[j].partner)continue;
        map.discreteMatrix[*blocks[j].partner*inputs+input]=blocks[j].ratio*std::conj(discrete);
        map.matrix[*blocks[j].partner*inputs+input]=blocks[j].ratio*std::conj(continuous);
    }
    return {std::move(map),diagnostics("korda-mezic-multistep-output/v2",
        design,target,product(design,coefficient))};
}

BilinearControlFit fitBilinearControlResidual(const KoopmanModel& model,
                                               const TimeSeriesRecord& data, double ridge,
                                               bool conjugateComplete) {
    return fitBilinearControlResidual(model,std::vector<TimeSeriesRecord>{data},
                                      ridge,conjugateComplete);
}

BilinearControlFit fitBilinearControlResidual(const KoopmanModel& model,
    const std::vector<TimeSeriesRecord>& records,double ridge,bool conjugateComplete,
    const std::vector<InputBetweenSamples>& between) {
    const auto datasets = controlled(records, between);
    const auto data = intervalData(model, datasets);
    const std::size_t modes = model.liftedDimension(), inputs = model.inputDimension(), rows = data.intervals.size();
    const std::size_t block = modes * (conjugateComplete ? 2 : 1) + 1;
    const auto& rates = model.continuousEigenvalues();
    BilinearControlMap map{{}, {}, {}, modes, inputs, "continuous controlled residual"};
    map.operators.resize(inputs * modes * modes); map.offsets.resize(modes * inputs);
    if (conjugateComplete) map.conjugateOperators.resize(map.operators.size());
    FitTally tally;
    for (std::size_t mode = 0; mode < modes; ++mode) {
        CMatrix features(rows, inputs * block), target(rows, 1);
        for (std::size_t r = 0; r < rows; ++r) {
            const auto& interval = data.intervals[r];
            const auto& lift = data.lift[interval.record];
            const auto& record = datasets[interval.record];
            const auto k = interval.sample;
            const auto phi = forcingWeight(rates[mode], interval.h);
            target(r, 0) = (lift(k + 1, mode) - std::exp(rates[mode] * interval.h) * lift(k, mode)) / phi;
            // The integral of u(s) times a factor running from p0 to p1 in the frame of `rate`.
            const auto term = [&](Complex rate, Complex p0, Complex p1, std::size_t input) {
                const auto dp = std::exp(-rate * interval.h) * p1 - p0;
                const double u = record.start(k, input), du = record.change(k, input);
                auto value = p0 * u * heldInputKernel(rates[mode], rate, interval.h)
                    + (p0 * du + dp * u) * heldInputKernel(rates[mode], rate, interval.h, 1);
                if (du != 0.0) value += dp * du * heldInputKernel(rates[mode], rate, interval.h, 2);
                return value / phi;
            };
            for (std::size_t input = 0; input < inputs; ++input) {
                auto* row = &features(r, input * block);
                for (std::size_t i = 0; i < modes; ++i) {
                    row[i] = term(rates[i], lift(k, i), lift(k + 1, i), input);
                    if (conjugateComplete)
                        row[modes + i] = term(std::conj(rates[i]), std::conj(lift(k, i)), std::conj(lift(k + 1, i)), input);
                }
                row[block - 1] = term(0.0, 1.0, 1.0, input);
            }
        }
        const CMatrix coefficient = ridgeSolve(features, target, ridge);
        for (std::size_t input = 0; input < inputs; ++input) {
            for (std::size_t i = 0; i < modes; ++i) {
                map.operators[(input * modes + mode) * modes + i] = coefficient(input * block + i, 0);
                if (conjugateComplete)
                    map.conjugateOperators[(input * modes + mode) * modes + i] = coefficient(input * block + modes + i, 0);
            }
            map.offsets[mode * inputs + input] = coefficient(input * block + block - 1, 0);
        }
        tally.add(features, target, product(features, coefficient));
    }
    return {std::move(map), tally.result("held-input-bilinear-lifted-residual/v2")};
}

}  // namespace dynsyslab::core
