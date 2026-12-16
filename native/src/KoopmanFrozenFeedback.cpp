// The Koopman feedback of KoopmanLQRController frozen at one time and state, for Nyquist, Bode, margins and poles
// (LoopAnalysis.hpp): the static part by central differences, the integrators and derivative filters as states.
#include <dynsyslab/core/LQR.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {

FrozenKoopmanFeedback KoopmanLQRController::frozenFeedback(double time,const std::vector<double>& x,double filter) const {
    const auto n=model_->stateDimension(),m=model_->inputDimension(),r=model_->splitDimension();
    if(x.size()!=n)throw std::invalid_argument("frozenFeedback: the state has the wrong length");
    FrozenKoopmanFeedback out;
    out.D.assign(m*n,0.0);
    // A copy at rest: its first evaluation holds the static terms and the proportional action only.
    auto rest=*this;
    rest.integralStarted_=false;
    std::fill(rest.integralState_.begin(),rest.integralState_.end(),0.0);
    if(rest.pid_)rest.pid_->reset();
    auto at=rest;
    out.input=at.value(time,x.data());  // the gain or B^+ at x
    std::vector<double> dz(r*n);
    for(std::size_t j=0;j<n;++j) {
        const double h=1e-5*std::max(1.0,std::abs(x[j]));
        auto up=x,down=x;up[j]+=h;down[j]-=h;
        auto first=rest,second=rest;
        const auto high=first.value(time,up.data()),low=second.value(time,down.data());
        for(std::size_t a=0;a<m;++a)out.D[a*n+j]=-(high[a]-low[a])/(2*h);
        const auto zUp=lifted(up.data()).z,zDown=lifted(down.data()).z;
        for(std::size_t i=0;i<r;++i)dz[i*n+j]=(zUp[i]-zDown[i])/(2*h);
    }
    // Rows: channels of the K-ROM read by an integrator or a filter, as linear functions of dx.
    const auto rows=[&](const std::vector<double>& matrix,std::size_t count) {
        std::vector<double> y(count*n,0.0);
        for(std::size_t k=0;k<count;++k)for(std::size_t i=0;i<r;++i)for(std::size_t j=0;j<n;++j)
            y[k*n+j]+=matrix[k*r+i]*dz[i*n+j];
        return y;
    };
    struct State { double pole; std::vector<double> input, output; };  // q' = pole q + input dx, u -= output q
    std::vector<State> states;
    const auto row=[&](const std::vector<double>& y,std::size_t k,double scale) {
        std::vector<double> v(y.begin()+std::ptrdiff_t(k*n),y.begin()+std::ptrdiff_t((k+1)*n));
        for(double& a:v)a*=scale;
        return v;
    };
    if(integral_) {
        const auto p=integral_->channel.targetComponents.size();
        const auto y=rows(integral_->channel.outputMatrix,p);
        const auto columns=r+p;
        for(std::size_t k=0;k<p;++k) {
            State q{0.0,row(y,k,1.0),std::vector<double>(m)};
            for(std::size_t a=0;a<m;++a)q.output[a]=at.last_.gain[a*columns+r+k];
            states.push_back(std::move(q));
        }
    }
    if(pid_) {
        const auto& terms=*pidTerms_;
        const bool law=pidLaw();
        const auto p=law?m:terms.channel.targetComponents.size();
        const auto y=rows(law?at.inputInverse_:terms.channel.outputMatrix,p);
        const auto column=[&](const std::vector<double>& gain,std::size_t k,double scale) {
            std::vector<double> v(m);
            for(std::size_t a=0;a<m;++a)v[a]=scale*gain[a*p+k];
            return v;
        };
        const auto any=[](const std::vector<double>& v){return std::any_of(v.begin(),v.end(),[](double a){return a!=0.0;});};
        const double tau=terms.derivativeFilterTime>0?terms.derivativeFilterTime:filter;
        for(std::size_t k=0;k<p;++k) {
            if(const auto i=column(terms.integral,k,1.0);any(i))states.push_back({0.0,row(y,k,1.0),i});
            if(const auto d=column(terms.derivative,k,1.0);any(d)) {
                if(!(tau>0))throw std::invalid_argument("frozenFeedback: a derivative term needs a filter time");
                // Kd s / (tau s + 1) = (Kd / tau) (1 - 1 / (tau s + 1))
                for(std::size_t a=0;a<m;++a)for(std::size_t j=0;j<n;++j)out.D[a*n+j]+=d[a]/tau*y[k*n+j];
                states.push_back({-1.0/tau,row(y,k,1.0/tau),column(terms.derivative,k,-1.0/tau)});
            }
        }
    }
    out.states=states.size();
    out.A.assign(out.states*out.states,0.0);
    out.C.assign(m*out.states,0.0);
    for(std::size_t k=0;k<out.states;++k) {
        out.A[k*out.states+k]=states[k].pole;
        out.B.insert(out.B.end(),states[k].input.begin(),states[k].input.end());
        for(std::size_t a=0;a<m;++a)out.C[a*out.states+k]=states[k].output[a];
    }
    return out;
}

}  // namespace dynsyslab::core
