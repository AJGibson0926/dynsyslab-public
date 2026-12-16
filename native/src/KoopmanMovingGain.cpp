// KLQR whose gain knows that the target moves (KoopmanLQRController::setMovingTarget; docs/architecture/MOVING_TARGET_GAIN.md).
//
// In the lifted coordinates z the K-ROM is z' = G(x) z + B(x) u. The error e = z(x) - z(x_d) obeys, to first order about the target
// under the law's own input u_d there,
//
//     e' = A(t) e + B_d u,   A(t) = G_d + D J^+,   D = d/dx [(G(x) - G_d) z_d + B(x) u_d] at x_d,   J = dz/dx at x_d,
//
// so A holds what a frozen design leaves out: how the rate (with a twist) and the input map change with the state. Along one
// pair it is lambda less the turning of b along the target. P(t) is the moving Riccati solution of (A, B_d, Q, R_d), and the law is
// u = u_d - R(x)^-1 B(x)' P(t) (z - z_d): with B at the state, V = e'Pe never grows through the feedback, wherever the state is.
#include <dynsyslab/core/LQR.hpp>
#include <dynsyslab/core/MovingRiccati.hpp>

#include <dynsyslab/numerics/LeastSquares.hpp>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace dynsyslab::core {

void KoopmanLQRController::setMovingTarget(double period,double periodicFrom) {
    if(!target_||targetSpace_!=KoopmanTargetSpace::dynamicalState)
        throw std::invalid_argument("KLQR moving_target needs a target in the states");
    if(representation_=="external"||certified_||integral_||pid_||reduction_)
        throw std::invalid_argument("KLQR moving_target cannot be combined with a certified gain, integral action, PID, balanced_truncation or a measured input map");
    moving_.reset();
    const auto source=std::make_shared<const KoopmanLQRController>(*this);   // this law as it is set now, for the schedule alone
    const auto r=model_->splitDimension(),n=model_->stateDimension(),m=model_->inputDimension();
    const auto design=[source,r,m](const std::vector<double>& B) {   // R^-1 B' at this input map
        const auto R=source->inputPenaltyFor(B);
        std::vector<double> transposed(m*r);
        for(std::size_t i=0;i<r;++i)for(std::size_t a=0;a<m;++a)transposed[a*r+i]=B[i*m+a];
        return numerics::solveLeastSquares(R,m,m,transposed,r);
    };
    MovingRiccatiProblem problem;
    problem.dimension=r;problem.statePenalty=statePenalty_;
    problem.period=period;problem.periodicFrom=periodicFrom;
    const auto side=std::make_shared<std::atomic<int>>(0);   // of the coordinates on the target, from the first time looked at
    problem.at=[source,design,side,r,n,m](double time) {
        const auto x=source->target_(time);
        const auto here=source->lifted(x.data());
        const auto G=here.generator.empty()?source->model_->generatorSplit():here.generator;
        const auto u=source->feedforward_?source->feedforwardInput(time):std::vector<double>(m,0.0);
        std::vector<double> J(n*r),D(n*r);   // transposed: one row for each state
        for(std::size_t k=0;k<n;++k) {
            const double h=1e-5*std::max(1.0,std::abs(x[k]));
            auto up=x,down=x;up[k]+=h;down[k]-=h;
            const auto a=source->lifted(up.data()),b=source->lifted(down.data());
            for(std::size_t i=0;i<r;++i) {
                J[k*r+i]=(a.z[i]-b.z[i])/(2*h);
                for(std::size_t c=0;c<m;++c)D[k*r+i]+=(a.B[i*m+c]-b.B[i*m+c])/(2*h)*u[c];
                if(!a.generator.empty())for(std::size_t j=0;j<r;++j)D[k*r+i]+=(a.generator[i*r+j]-b.generator[i*r+j])/(2*h)*here.z[j];
            }
        }
        if(r==2&&n==2) {   // beyond a fold z is another coordinate, and P means nothing across it
            const int now=J[0]*J[3]>J[1]*J[2]?1:-1;
            int first=0;
            if(!side->compare_exchange_strong(first,now)&&first!=now)
                throw std::runtime_error("KLQR moving_target: the eigenfunctions fold on the target at t = "+std::to_string(time));
        }
        RiccatiInstant out;
        out.A=G;
        if(std::any_of(D.begin(),D.end(),[](double v){return v!=0.0;})) {
            numerics::LeastSquaresOptions options;
            if(r!=n)options.method=numerics::LeastSquaresMethod::divideAndConquerSvd;
            const auto X=numerics::solveLeastSquares(J,n,r,D,r,options);   // J' X' = D'
            double left=0,all=0;
            for(std::size_t k=0;k<n;++k)for(std::size_t i=0;i<r;++i) {
                double v=-D[k*r+i];
                for(std::size_t j=0;j<r;++j)v+=J[k*r+j]*X[j*r+i];
                left+=v*v;all+=D[k*r+i]*D[k*r+i];
            }
            if(r>=n&&left>1e-8*all)throw std::runtime_error("KLQR moving_target: the eigenfunctions fold on the target at t = "+std::to_string(time));
            for(std::size_t i=0;i<r;++i)for(std::size_t j=0;j<r;++j)out.A[i*r+j]+=X[j*r+i];
        }
        const auto K=design(here.B);
        out.S.assign(r*r,0.0);
        for(std::size_t i=0;i<r;++i)for(std::size_t j=0;j<r;++j)for(std::size_t a=0;a<m;++a)out.S[i*r+j]+=here.B[i*m+a]*K[a*r+j];
        return out;
    };
    problem.end=[source,r,m](double time) {
        const auto here=source->lifted(source->target_(time).data());
        RiccatiEnd out;
        try {
            const auto solved=solveContinuousLQR(here.generator.empty()?source->model_->generatorSplit():here.generator,here.B,
                source->statePenalty_,source->inputPenaltyFor(here.B),r,m);
            out.guess=solved.riccati;
            out.slowest=-solved.closedLoopPoles.front().real();
            for(const auto& pole:solved.closedLoopPoles)out.slowest=std::min(out.slowest,-pole.real());
        } catch(const std::runtime_error&) {   // no frozen design there: any positive definite end serves
            out.guess=source->statePenalty_;
            for(std::size_t i=0;i<r;++i)out.guess[i*r+i]+=1.0;
        }
        return out;
    };
    moving_=std::make_shared<const MovingRiccati>(std::move(problem));
    last_={};cachedInputMap_.clear();
}

// R(x)^-1 B(x)' P(t).
void KoopmanLQRController::solveMovingGain(double time,const std::vector<double>& B) const {
    const auto r=model_->splitDimension(),m=model_->inputDimension();
    const auto P=moving_->at(time);
    std::vector<double> right(m*r);
    for(std::size_t i=0;i<r;++i)for(std::size_t a=0;a<m;++a)for(std::size_t j=0;j<r;++j)right[a*r+j]+=B[i*m+a]*P[i*r+j];
    last_={};
    last_.gain=numerics::solveLeastSquares(inputPenaltyFor(B),m,m,right,r);
    last_.riccati=P;
}

}  // namespace dynsyslab::core
