#include <dynsyslab/core/LQR.hpp>
#include <dynsyslab/core/ControlDesign.hpp>
#include <dynsyslab/core/ReducedOrderControl.hpp>
#include <dynsyslab/core/ScientificCompatibility.hpp>

#include <dynsyslab/numerics/Control.hpp>
#include <dynsyslab/numerics/LeastSquares.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace dynsyslab::core {
namespace {
// `known` is a target value and `lifted` its lifted values; both are replaced when the target has another value.
std::vector<double> referenceValues(const KoopmanModel& model,const StateTargetFunction& target,
    KoopmanTargetSpace space,double time,std::vector<double>* known=nullptr,std::vector<double>* lifted=nullptr) {
    if(!std::isfinite(time))throw std::invalid_argument("Controller time must be finite");
    if(!target)return std::vector<double>(model.splitDimension());
    const auto values=target(time);
    const auto dimension=space==KoopmanTargetSpace::realLiftedValues?model.splitDimension():
        space==KoopmanTargetSpace::observableCoordinates?model.coordinateDimension():model.stateDimension();
    if(values.size()!=dimension)throw std::invalid_argument("Koopman target dimension differs from declared target space");
    for(double v:values)if(!std::isfinite(v))throw std::invalid_argument("Koopman target must be finite");
    if(space==KoopmanTargetSpace::realLiftedValues)return values;
    if(known&&!lifted->empty()&&*known==values)return *lifted;
    auto result=space==KoopmanTargetSpace::observableCoordinates?model.evaluateCoordinatesSplit(values.data()):
        model.evaluateSplit(values.data());
    if(known){*known=values;*lifted=result;}
    return result;
}
}

numerics::ContinuousLqrResult solveContinuousLQR(
    const std::vector<double>& generator,const std::vector<double>& input,
    const std::vector<double>& statePenalty,
    const std::vector<double>& inputPenalty,
    std::size_t states,std::size_t inputs,const std::vector<double>* nearby) {
    // The Riccati solve of designLQR (ControlDesign), without its state-space wrapper: a scheduled gain is solved at
    // every evaluation of the feedback.
    return numerics::solveContinuousLqr(generator,input,statePenalty,inputPenalty,states,inputs,nearby);
}

KoopmanLQRController::KoopmanLQRController(
    std::shared_ptr<const KoopmanModel> model,std::vector<double> statePenalty,
    std::vector<double> inputPenalty,StateTargetFunction target,
    std::string controlRepresentation,KoopmanTargetSpace targetSpace)
    : model_(std::move(model)),statePenalty_(std::move(statePenalty)),
      inputPenalty_(std::move(inputPenalty)),target_(std::move(target)),
      targetSpace_(targetSpace),representation_(std::move(controlRepresentation)) {
    if(!model_)throw std::invalid_argument("KLQR requires a KROM");
    if(representation_=="external") {
        if(!model_->spectrum().hasContinuousRates())
            throw std::invalid_argument("Continuous controller requires finite continuous rates");
    } else requireContinuousControlModel(*model_,representation_);
    if(statePenalty_.size()!=model_->splitDimension()*model_->splitDimension()
        ||inputPenalty_.size()!=model_->inputDimension()*model_->inputDimension())
        throw std::invalid_argument("KLQR Q/R dimensions do not match KROM");
}

std::vector<double> KoopmanLQRController::valueFromLiftedWithMap(double time,
    const std::vector<std::complex<double>>& values,
    const std::vector<std::complex<double>>& inputMap) const {
    if(inputMap.size()!=model_->liftedDimension()*model_->inputDimension())
        throw std::invalid_argument("External KLQR input map has the wrong dimension");
    return feedback(time,model_->splitValues(values),model_->realControlMap(inputMap));
}

std::vector<double> KoopmanLQRController::value(
    double time,const double* modelState) const {
    const auto at=lifted(modelState);
    return feedback(time,at.z,at.B,at.generator.empty()?nullptr:&at.generator);
}

KoopmanLQRController::Lifted KoopmanLQRController::lifted(const double* modelState) const {
    std::vector<std::complex<double>> psi,B;
    if(representation_=="exact") {
        std::vector<std::complex<double>> jacobian;
        model_->evaluateWithJacobian(modelState,psi,jacobian);
        B=model_->controlMapFromStateJacobian(modelState,jacobian);
    } else {
        psi=model_->evaluate(modelState);
        B=model_->controlMapFromLifted(psi,representation_);
    }
    if(!twist_)return {model_->splitValues(psi),model_->realControlMap(B),{}};
    const auto c=twistAt(modelState);
    const auto m=model_->inputDimension();
    std::vector<std::complex<double>> rates=model_->continuousEigenvalues();
    for(std::size_t j=0;j<psi.size();++j) {
        const bool conjugate=rates[j].imag()<0;
        const auto of=[&](std::complex<double> v){return conjugate?std::conj(v):v;};
        for(std::size_t a=0;a<m;++a)B[j*m+a]=(B[j*m+a]-psi[j]*of(c.input[a])/of(c.value))/of(c.value);
        psi[j]/=of(c.value);
        rates[j]-=of(c.drift)/of(c.value);
    }
    return {model_->splitValues(psi),model_->realControlMap(B),model_->splitDiagonal(rates)};
}

std::pair<std::complex<double>, std::complex<double>> KoopmanLQRController::feedbackPair(const double* x) const {
    const auto at=lifted(x);
    if(at.z.size()!=2)throw std::invalid_argument("the feedback acts on more than one conjugate pair");
    const auto m=model_->inputDimension();
    return {{at.z[0],at.z[1]},{at.B[0],at.B[m]}};
}

void KoopmanLQRController::refuseMoving(const char* option) const {
    if(moving_)throw std::invalid_argument(std::string("KLQR moving_target: set ")+option+" before it, if the two can be combined");
}

void KoopmanLQRController::setFeedforward(bool on) {
    refuseMoving("feedforward");
    if(on&&certified_)throw std::invalid_argument("KLQR feedforward cannot be added to a certified gain");
    if(on&&(targetSpace_==KoopmanTargetSpace::realLiftedValues||!target_))
        throw std::invalid_argument("KLQR feedforward needs a target in the state or in the K-ROM's coordinates");
    if(on&&targetSpace_==KoopmanTargetSpace::observableCoordinates&&representation_=="exact")
        throw std::invalid_argument("KLQR feedforward on a target in measured coordinates needs a fitted input map: the exact one is a function of the state");
    if(on&&representation_=="external")throw std::invalid_argument("KLQR feedforward needs an input map of the K-ROM");
    feedforward_=on;
}

void KoopmanLQRController::setLoopRate(double low,double high) {
    refuseMoving("loop_rate");
    if(certified_)throw std::invalid_argument("KLQR loop_rate cannot be added to a certified gain");
    if(!(low>=0.0)||!(high>=low)||!(high>0.0)||!std::isfinite(high))
        throw std::invalid_argument("KLQR loop_rate must be positive, or [low, high] with 0 <= low <= high");
    loopRate_=std::make_pair(low,high);
    last_={};cachedInputMap_.clear();
}

std::vector<double> KoopmanLQRController::inputPenaltyFor(const std::vector<double>& B) const {
    if(!loopRate_)return inputPenalty_;
    const auto n=model_->splitDimension(),m=model_->inputDimension();
    std::vector<double> product(m*m);  // B' Q B
    for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j)
        for(std::size_t a=0;a<m;++a)for(std::size_t b=0;b<m;++b)
            product[a*m+b]+=B[i*m+a]*statePenalty_[i*n+j]*B[j*m+b];
    const auto scaled=m==1?std::vector<double>{product[0]/inputPenalty_[0]}
        :numerics::solveLeastSquares(inputPenalty_,m,m,product,m);
    double square=0;
    for(std::size_t a=0;a<m;++a)square+=scaled[a*m+a];
    const double rate=std::sqrt(std::max(square,0.0)),wanted=std::clamp(rate,loopRate_->first,loopRate_->second);
    if(wanted==rate)return inputPenalty_;
    if(!(rate>0.0)||!std::isfinite(rate))throw std::runtime_error("KLQR loop_rate: the input does not act on the weighted coordinates here");
    auto R=inputPenalty_;
    for(double& v:R)v*=(rate/wanted)*(rate/wanted);
    return R;
}

void KoopmanLQRController::setTwist(KoopmanTwist twist) {
    refuseMoving("twist");
    if(certified_||integral_||(pid_&&!pidLaw())||reduction_)
        throw std::invalid_argument("KLQR twist cannot be combined with a certified gain, integral action, PID or balanced_truncation");
    if(representation_!="exact")throw std::invalid_argument("KLQR twist needs control_representation exact");
    if(targetSpace_==KoopmanTargetSpace::observableCoordinates||targetSpace_==KoopmanTargetSpace::realLiftedValues)
        throw std::invalid_argument("KLQR twist needs a dynamical-state target");
    const auto rates=model_->continuousEigenvalues();
    if(model_->splitDimension()!=2||rates.empty()||rates[0].imag()==0)
        throw std::invalid_argument("KLQR twist applies to one conjugate pair");
    if(!twist.plant||!twist.factor||twist.factor->stateDimension()!=model_->stateDimension()
        ||twist.real>=twist.factor->outputDimension()||twist.imag>=twist.factor->outputDimension())
        throw std::invalid_argument("KLQR twist must be a function of the state");
    targetMemo_={};
    twist_=std::move(twist);
    last_={};cachedInputMap_.clear();
}

KoopmanLQRController::TwistAt KoopmanLQRController::twistAt(const double* x) const {
    const auto n=twist_->factor->stateDimension(),m=model_->inputDimension();
    std::vector<double> values,J;
    twist_->factor->evaluateWithJacobian(x,values,J);
    TwistAt out;
    out.value={values[twist_->real],values[twist_->imag]};
    if(!(std::abs(out.value)>0))throw std::runtime_error("KLQR twist vanishes at this state");
    std::vector<double> f(n);
    twist_->plant->rhsWithInput(0.0,x,0.0,f.data());
    const auto G=model_->additiveInputMatrix().empty()?twist_->plant->inputMatrix(x):model_->additiveInputMatrix();
    out.input.assign(m,0.0);
    for(std::size_t i=0;i<n;++i) {
        const std::complex<double> d(J[twist_->real*n+i],J[twist_->imag*n+i]);
        out.drift+=d*f[i];
        for(std::size_t a=0;a<m;++a)out.input[a]+=d*G[i*m+a];
    }
    return out;
}

std::vector<double> KoopmanLQRController::feedforwardInput(double time) const {
    const auto x=target_(time);
    const auto n=x.size(),r=model_->splitDimension(),m=model_->inputDimension();
    const double h=1e-5*std::max(1.0,std::abs(time));
    const double from=time>=h?time-h:time;  // a target may not be defined before its start
    const auto high=target_(time+h),low=target_(from);
    std::vector<double> rate(n),key=x;
    for(std::size_t a=0;a<n;++a)rate[a]=(high[a]-low[a])/(time+h-from);
    key.insert(key.end(),rate.begin(),rate.end());
    // A stored map may be replaced in the model later; the exact one is fixed by the eigenfunctions.
    if(representation_=="exact"&&!targetMemo_.input.empty()&&targetMemo_.feedforward==key)return targetMemo_.input;
    std::vector<std::complex<double>> values,jacobian;
    if(targetSpace_==KoopmanTargetSpace::observableCoordinates) {
        // From the K-ROM and its fitted input map alone: z_d' = A z_d + B u along the target read through the eigenfunctions.
        values=model_->evaluateCoordinates(x.data());
        const auto ahead=model_->evaluateCoordinatesSplit(high.data()),behind=model_->evaluateCoordinatesSplit(low.data());
        const auto z=model_->splitValues(values),A=model_->generatorSplit();
        std::vector<double> wanted(r);
        for(std::size_t i=0;i<r;++i) {
            wanted[i]=(ahead[i]-behind[i])/(time+h-from);
            for(std::size_t j=0;j<r;++j)wanted[i]-=A[i*r+j]*z[j];
        }
        return numerics::solveLeastSquares(model_->realControlMap(model_->controlMapFromLifted(values,representation_)),r,m,wanted,1);
    }
    model_->evaluateWithJacobian(x.data(),values,jacobian);
    const auto B=model_->realControlMap(representation_=="exact"?model_->controlMapFromStateJacobian(x.data(),jacobian)
        :model_->controlMapFromLifted(values,representation_));
    std::vector<std::complex<double>> along(values.size());  // grad psi . x'
    for(std::size_t j=0;j<values.size();++j)for(std::size_t a=0;a<n;++a)along[j]+=jacobian[j*n+a]*rate[a];
    const auto psi=model_->splitValues(values),A=model_->generatorSplit();
    auto wanted=model_->splitValues(along);
    for(std::size_t i=0;i<r;++i)for(std::size_t j=0;j<r;++j)wanted[i]-=A[i*r+j]*psi[j];
    targetMemo_.feedforward=std::move(key);
    return targetMemo_.input=numerics::solveLeastSquares(B,r,m,wanted,1);
}

std::vector<double> KoopmanLQRController::valueFromCoordinates(double time,const double* q) const {
    return valueFromLifted(time,model_->evaluateCoordinates(q));
}
std::vector<double> KoopmanLQRController::valueFromLifted(double time,
    const std::vector<std::complex<double>>& values) const {
    if(twist_)throw std::invalid_argument("KLQR twist needs the state, not lifted values");
    const auto lifted=model_->splitValues(values);
    return feedback(time,lifted,model_->realControlMap(model_->controlMapFromLifted(values,representation_)));
}
numerics::ContinuousLqrResult solveContinuousLQI(
    const std::vector<double>& A,const std::vector<double>& B,const std::vector<double>& C,
    const std::vector<double>& Q,const std::vector<double>& Qi,const std::vector<double>& R,
    std::size_t n,std::size_t m,std::size_t p) {
    if(A.size()!=n*n||B.size()!=n*m||C.size()!=p*n||Q.size()!=n*n||Qi.size()!=p*p||R.size()!=m*m||!p)
        throw std::invalid_argument("LQI dimensions are inconsistent");
    const std::size_t N=n+p;
    std::vector<double> Aa(N*N,0.0),Ba(N*m,0.0),Qa(N*N,0.0);
    for(std::size_t i=0;i<n;++i){
        for(std::size_t j=0;j<n;++j){Aa[i*N+j]=A[i*n+j];Qa[i*N+j]=Q[i*n+j];}
        for(std::size_t a=0;a<m;++a)Ba[i*m+a]=B[i*m+a];
    }
    for(std::size_t r=0;r<p;++r){
        for(std::size_t j=0;j<n;++j)Aa[(n+r)*N+j]=C[r*n+j];  // q' = C x (+ reference terms)
        for(std::size_t s=0;s<p;++s)Qa[(n+r)*N+n+s]=Qi[r*p+s];
    }
    return solveContinuousLQR(Aa,Ba,Qa,R,N,m);
}

namespace {
void checkChannel(const LiftedOutputChannel& c,std::size_t n,std::size_t targetDimension,const char* name) {
    const auto p=c.targetComponents.size();
    if(!p||c.outputMatrix.size()!=p*n||c.outputOffset.size()!=p)
        throw std::invalid_argument(std::string(name)+": output channel dimensions are inconsistent");
    for(auto k:c.targetComponents)if(k>=targetDimension)
        throw std::invalid_argument(std::string(name)+": target component is out of range");
}
std::vector<double> channelError(const LiftedOutputChannel& c,const std::vector<double>& lifted,
    const std::vector<double>& target) {  // y(z) - y_target
    const auto p=c.targetComponents.size(),n=lifted.size();
    std::vector<double> e(p);
    for(std::size_t r=0;r<p;++r){
        double y=c.outputOffset[r];
        for(std::size_t j=0;j<n;++j)y+=c.outputMatrix[r*n+j]*lifted[j];
        e[r]=y-target[c.targetComponents[r]];
    }
    return e;
}
}

void KoopmanLQRController::setIntegralAction(KoopmanIntegralAction action) {
    refuseMoving("integral_action");
    if(certified_)throw std::invalid_argument("KLQR integral action cannot be added to a certified gain");
    if(targetSpace_!=KoopmanTargetSpace::dynamicalState||!target_)
        throw std::invalid_argument("KLQR integral action needs a dynamical-state target");
    if(reduction_)throw std::invalid_argument("KLQR integral action and balanced_truncation cannot be combined");
    const auto n=model_->splitDimension(),p=action.channel.targetComponents.size();
    checkChannel(action.channel,n,model_->stateDimension(),"KLQR integral action");
    if(action.penalty.size()!=p*p)throw std::invalid_argument("KLQR integral action penalty must be outputs x outputs");
    if(!action.integratorLimit.empty()&&action.integratorLimit.size()!=p)
        throw std::invalid_argument("KLQR integral action limit needs one value per output");
    integral_=std::move(action);integralState_.assign(p,0.0);integralStarted_=false;
    last_={};cachedInputMap_.clear();
}

void KoopmanLQRController::setPIDCorrection(KoopmanPIDCorrection c) {
    refuseMoving("pid_correction");
    if(certified_)throw std::invalid_argument("KLQR PID correction cannot be added to a certified gain");
    if(targetSpace_!=KoopmanTargetSpace::dynamicalState||!target_)
        throw std::invalid_argument("KLQR PID correction needs a dynamical-state target");
    const auto n=model_->splitDimension(),p=c.channel.targetComponents.size(),m=model_->inputDimension();
    checkChannel(c.channel,n,model_->stateDimension(),"KLQR PID correction");
    PIDOptions options;
    options.derivativeFilterTime=c.derivativeFilterTime;options.integratorLimit=c.integratorLimit;
    options.outputMinimum=c.outputMinimum;options.outputMaximum=c.outputMaximum;
    options.conditionalIntegration=c.conditionalIntegration;
    pid_.emplace(c.proportional,c.integral,c.derivative,p,m,options);
    pidTerms_=std::move(c);
}

void KoopmanLQRController::setPIDLaw(KoopmanPIDLaw law) {
    refuseMoving("the PID law");
    if(certified_||integral_||pid_||reduction_||loopRate_)
        throw std::invalid_argument("KPID replaces the KLQR gain: no certified gain, integral action, PID correction, balanced_truncation or loop_rate");
    for(double v:{law.proportional,law.integral,law.derivative,law.derivativeFilterTime,law.integratorLimit})
        if(!(v>=0.0)||!std::isfinite(v))throw std::invalid_argument("KPID gains must be nonnegative");
    if(!(law.proportional+law.integral+law.derivative>0.0))throw std::invalid_argument("KPID needs a positive gain");
    const auto m=model_->inputDimension();
    const auto diagonal=[&](double v){std::vector<double> d(m*m,0.0);for(std::size_t a=0;a<m;++a)d[a*m+a]=v;return d;};
    KoopmanPIDCorrection terms;
    terms.proportional=diagonal(law.proportional);terms.integral=diagonal(law.integral);terms.derivative=diagonal(law.derivative);
    terms.derivativeFilterTime=law.derivativeFilterTime;
    PIDOptions options;
    options.derivativeFilterTime=law.derivativeFilterTime;
    if(law.integratorLimit>0)options.integratorLimit.assign(m,law.integratorLimit);
    pid_.emplace(terms.proportional,terms.integral,terms.derivative,m,m,options);
    pidTerms_=std::move(terms);
    last_={};cachedInputMap_.clear();
}

std::vector<double> KoopmanLQRController::feedback(double time,const std::vector<double>& lifted,
    const std::vector<double>& inputMap,const std::vector<double>* generator) const {
    auto reference=referenceValues(*model_,target_,targetSpace_,time,&targetMemo_.reference,&targetMemo_.lifted);
    if(twist_&&target_) {
        auto x=target_(time);
        if(targetMemo_.twisted.empty()||targetMemo_.twistTarget!=x) {
            auto psi=model_->evaluate(x.data());
            const auto c=twistAt(x.data()).value;
            const auto& rates=model_->continuousEigenvalues();
            for(std::size_t j=0;j<psi.size();++j)psi[j]/=rates[j].imag()<0?std::conj(c):c;
            targetMemo_.twisted=model_->splitValues(psi);
            targetMemo_.twistTarget=std::move(x);
        }
        reference=targetMemo_.twisted;
    }
    if(certified_) {
        // u = u* + K (z - z*). A target that moves away from z* leaves the certificate.
        const auto& c=*certified_;
        const auto n=lifted.size(),m=model_->inputDimension();
        if(target_)for(std::size_t i=0;i<n;++i)
            if(std::abs(reference[i]-c.targetLifted[i])>1e-9*std::max(1.0,std::abs(c.targetLifted[i])))
                throw std::invalid_argument("KLQR target differs from the certified bilinear target");
        auto result=c.targetInput;
        for(std::size_t input=0;input<m;++input)for(std::size_t i=0;i<n;++i)
            result[input]+=c.gain[input*n+i]*(lifted[i]-c.targetLifted[i]);
        return result;
    }
    const bool constant=representation_!="exact"&&representation_!="external"&&
        std::holds_alternative<ConstantControlMap>(model_->storedControlMap(representation_));
    // Compare B as well as its representation: a mutable alias to the model may
    // replace a constant map after construction. Never reuse a stale gain.
    if(moving_) {
        solveMovingGain(time,inputMap);
        ++gainSolveCount_;
    } else if(!constant||last_.gain.empty()||cachedInputMap_!=inputMap) {
        solveGain(inputMap,generator);
        cachedInputMap_=constant?inputMap:std::vector<double>{};
        ++gainSolveCount_;
    }
    std::vector<double> result(model_->inputDimension());
    const std::size_t columns=lifted.size()+(integral_?integralState_.size():0);
    if(pidLaw()) {
        for(std::size_t input=0;input<result.size();++input)for(std::size_t i=0;i<lifted.size();++i)
            result[input]-=inputInverse_[input*columns+i]*(lifted[i]-reference[i]);  // sigma
        result=pid_->update(time,result);
    } else for(std::size_t input=0;input<model_->inputDimension();++input)
        for(std::size_t state=0;state<lifted.size();++state)
            result[input]-=last_.gain[input*columns+state]
                *(lifted[state]-reference[state]);
    if(feedforward_) {
        const auto u=feedforwardInput(time);
        for(std::size_t input=0;input<result.size();++input)result[input]+=u[input];
    }
    if(integral_||(pid_&&!pidLaw())) {
        const auto target=target_(time);
        if(integral_) {
            // q' = y(z) - y_target, rectangular rule on the sampled clock.
            const auto e=channelError(integral_->channel,lifted,target);
            if(integralStarted_) {
                if(time<integralTime_)throw std::invalid_argument("KLQR integral action needs monotonic sample times");
                const double dt=time-integralTime_;
                for(std::size_t r=0;r<e.size();++r) {
                    integralState_[r]+=dt*e[r];
                    if(!integral_->integratorLimit.empty())integralState_[r]=std::clamp(integralState_[r],
                        -integral_->integratorLimit[r],integral_->integratorLimit[r]);
                }
            }
            integralTime_=time;integralStarted_=true;
            for(std::size_t input=0;input<model_->inputDimension();++input)
                for(std::size_t r=0;r<integralState_.size();++r)
                    result[input]-=last_.gain[input*columns+lifted.size()+r]*integralState_[r];
        }
        if(pid_) {
            auto e=channelError(pidTerms_->channel,lifted,target);
            for(double& v:e)v=-v;  // PID acts on y_target - y
            const auto correction=pid_->update(time,e);
            for(std::size_t input=0;input<result.size();++input)result[input]+=correction[input];
        }
    }
    return result;
}

void KoopmanLQRController::setCertifiedFeedback(CertifiedKoopmanFeedback feedback) {
    refuseMoving("bilinear_certificate");
    const auto n=model_->splitDimension(),m=model_->inputDimension();
    if(feedforward_||twist_||loopRate_)
        throw std::invalid_argument("A certified gain cannot be combined with feedforward, a twist or loop_rate");
    if(integral_||pid_||reduction_)
        throw std::invalid_argument("A certified gain cannot be combined with integral action, PID or balanced_truncation");
    if(feedback.gain.size()!=m*n||feedback.targetLifted.size()!=n||feedback.targetInput.size()!=m
        ||!(feedback.sampleTime>0.0)||!std::isfinite(feedback.sampleTime))
        throw std::invalid_argument("Certified KLQR feedback has inconsistent dimensions or sample time");
    const auto finite=[](const std::vector<double>& v){
        return std::all_of(v.begin(),v.end(),[](double x){return std::isfinite(x);});};
    if(!finite(feedback.gain)||!finite(feedback.targetLifted)||!finite(feedback.targetInput))
        throw std::invalid_argument("Certified KLQR feedback must be finite");
    certified_=std::move(feedback);
}

void KoopmanLQRController::setBalancedReduction(BalancedReductionOptions options) {
    refuseMoving("balanced_truncation");
    if(certified_)throw std::invalid_argument("balanced_truncation cannot replace a certified gain");
    if(integral_)throw std::invalid_argument("KLQR integral action and balanced_truncation cannot be combined");
    reduction_=options;
    last_={};cachedInputMap_.clear();
}

void KoopmanLQRController::solveGain(const std::vector<double>& inputMap,const std::vector<double>* generator) const {
    const auto n=model_->splitDimension(),m=model_->inputDimension();
    if(pidLaw()) {  // B^+ = argmin |B u - dz|, and the proportional gain Kp B^+ for the record
        std::vector<double> identity(n*n,0.0);
        for(std::size_t i=0;i<n;++i)identity[i*n+i]=1.0;
        if(std::all_of(inputMap.begin(),inputMap.end(),[](double b){return b==0.0;}))
            throw std::runtime_error("KPID: the input does not act on the selected eigenfunctions here");
        inputInverse_=numerics::solveLeastSquares(inputMap,n,m,identity,n);
        last_={};last_.gain=inputInverse_;
        for(double& k:last_.gain)k*=pidTerms_->proportional.front();
        return;
    }
    const auto R=inputPenaltyFor(inputMap);
    if(integral_) {
        const auto p=integral_->channel.targetComponents.size();
        last_=solveContinuousLQI(model_->generatorSplit(),inputMap,integral_->channel.outputMatrix,
            statePenalty_,integral_->penalty,R,n,m,p);
        return;
    }
    if(!reduction_) {
        last_=solveContinuousLQR(generator?*generator:model_->generatorSplit(),inputMap,statePenalty_,R,n,m,&last_.riccati);
        return;
    }
    std::vector<double> identity(n*n,0.0);
    for(std::size_t i=0;i<n;++i)identity[i*n+i]=1.0;
    const auto plant=makeStateSpace(model_->generatorSplit(),inputMap,identity,{},n,m,n);
    auto reduced=designReducedLQR(plant,*reduction_,statePenalty_,R);
    if(!reduced.liftedClosedLoopStable)
        throw std::runtime_error("balanced_truncation: the order-"+std::to_string(reduced.reduction.order)
            +" KLQR gain does not stabilize the full KROM; raise balanced_truncation.order");
    numerics::ContinuousLqrResult result;
    result.gain=std::move(reduced.liftedGain);
    result.closedLoopPoles=std::move(reduced.liftedClosedLoopPoles);
    result.relativeResidual=reduced.regulator.relativeResidual;
    last_=std::move(result);
    lastReducedOrder_=reduced.reduction.order;
    lastReductionErrorBound_=reduced.reduction.errorBound;
}

const numerics::ContinuousLqrResult& KoopmanLQRController::lastSolution() const noexcept {
    return last_;
}

const std::string& KoopmanLQRController::controlRepresentation() const noexcept {
    return representation_;
}

KoopmanMPCController::KoopmanMPCController(
    std::shared_ptr<const KoopmanModel> model,std::vector<double> statePenalty,
    std::vector<double> inputPenalty,StateTargetFunction target,std::size_t horizon,
    double sampleTime,std::string representation,std::vector<double> limits,KoopmanTargetSpace targetSpace)
    : model_(std::move(model)),statePenalty_(std::move(statePenalty)),
      inputPenalty_(std::move(inputPenalty)),target_(std::move(target)),
      targetSpace_(targetSpace),horizon_(horizon),sampleTime_(sampleTime),
      representation_(std::move(representation)),controlLimits_(std::move(limits)) {
    if(!model_||!model_->hasControlMap(representation_)||!horizon_
        ||!(sampleTime_>0.0)||!std::isfinite(sampleTime_))
        throw std::invalid_argument("invalid Koopman MPC configuration");
    requireContinuousControlModel(*model_,representation_);
    const std::size_t states=model_->splitDimension();
    const std::size_t inputs=model_->inputDimension();
    if(statePenalty_.size()!=states*states||inputPenalty_.size()!=inputs*inputs
        ||(!controlLimits_.empty()&&controlLimits_.size()!=1
            &&controlLimits_.size()!=inputs))
        throw std::invalid_argument("Koopman MPC matrix dimensions are inconsistent");
    for(const double limit:controlLimits_)
        if(!(limit>0.0)||!std::isfinite(limit))
            throw std::invalid_argument("Koopman MPC limits must be positive");
}

std::vector<double> KoopmanMPCController::value(
    double time,const double* state) const {
    return feedback(time,model_->evaluateSplit(state),model_->controlMapSplit(state,representation_));
}
std::vector<double> KoopmanMPCController::valueFromCoordinates(double time,const double* q) const {
    return valueFromLifted(time,model_->evaluateCoordinates(q));
}
std::vector<double> KoopmanMPCController::valueFromLifted(double time,
    const std::vector<std::complex<double>>& values) const {
    const auto lifted=model_->splitValues(values);
    return feedback(time,lifted,model_->realControlMap(model_->controlMapFromLifted(values,representation_)));
}
std::vector<double> KoopmanMPCController::feedback(double time,const std::vector<double>& lifted,
    const std::vector<double>& inputMap) const {
    const std::size_t states=model_->splitDimension();
    const std::size_t inputs=model_->inputDimension();
    auto solved=numerics::solveFiniteHorizonLqr(
        model_->generatorSplit(),inputMap,
        statePenalty_,inputPenalty_,states,inputs,horizon_,sampleTime_);
    lastGain_=std::move(solved.gain);
    const auto reference=referenceValues(*model_,target_,targetSpace_,time);
    std::vector<double> result(inputs);
    for(std::size_t input=0;input<inputs;++input) {
        for(std::size_t index=0;index<states;++index)
            result[input]-=lastGain_[input*states+index]
                *(lifted[index]-reference[index]);
        if(!controlLimits_.empty()) {
            const double limit=controlLimits_.size()==1
                ?controlLimits_.front():controlLimits_[input];
            result[input]=std::clamp(result[input],-limit,limit);
        }
    }
    return result;
}

const std::vector<double>& KoopmanMPCController::lastGain() const noexcept {
    return lastGain_;
}

}  // namespace dynsyslab::core
