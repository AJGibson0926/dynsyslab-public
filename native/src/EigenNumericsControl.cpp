#include <dynsyslab/numerics/Control.hpp>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <Eigen/SVD>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace dynsyslab::numerics {
namespace {

using Matrix=Eigen::Matrix<double,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor>;
using Vector=Eigen::VectorXd;
using CMatrix=Eigen::Matrix<std::complex<double>,Eigen::Dynamic,Eigen::Dynamic>;

Matrix mapped(const std::vector<double>& values,std::size_t rows,
              std::size_t columns,const char* name) {
    if(!rows||!columns||values.size()!=rows*columns)
        throw std::invalid_argument(std::string(name)+" dimensions are inconsistent");
    Matrix result=Eigen::Map<const Matrix>(values.data(),rows,columns);
    if(!result.allFinite())
        throw std::invalid_argument(std::string(name)+" must be finite");
    return result;
}

Matrix careResidual(const Matrix& A,const Matrix& gram,const Matrix& Q,
                    const Matrix& P) {
    return A.transpose()*P+P*A-P*gram*P+Q;
}

double residualRatio(const Matrix& A,const Matrix& gram,const Matrix& Q,
                     const Matrix& P) {
    const Matrix residual=careResidual(A,gram,Q,P);
    const double scale=std::max({A.norm()*P.norm(),(P*gram*P).norm(),
                                 Q.norm(),1.0});
    return residual.norm()/scale;
}

bool stable(const Matrix& matrix) {
    Eigen::EigenSolver<Matrix> eigenvalues(matrix,false);
    return eigenvalues.info()==Eigen::Success
        && eigenvalues.eigenvalues().real().maxCoeff()<-1.0e-10;
}

void refineRiccati(const Matrix& A,const Matrix& gram,const Matrix& Q,
                   Matrix& P) {
    const std::size_t states=static_cast<std::size_t>(A.rows());
    const std::size_t unknowns=states*states;
    for(std::size_t iteration=0;iteration<10;++iteration) {
        const double current=residualRatio(A,gram,Q,P);
        if(current<=1.0e-11)return;
        const Matrix closed=A-gram*P;
        if(!stable(closed))return;
        Matrix operation=Matrix::Zero(
            static_cast<Eigen::Index>(unknowns),static_cast<Eigen::Index>(unknowns));
        Vector right(static_cast<Eigen::Index>(unknowns));
        const Matrix residual=careResidual(A,gram,Q,P);
        for(std::size_t row=0;row<states;++row)
            for(std::size_t column=0;column<states;++column) {
                const auto equation=static_cast<Eigen::Index>(row*states+column);
                right[equation]=-residual(static_cast<Eigen::Index>(row),
                                          static_cast<Eigen::Index>(column));
                for(std::size_t inner=0;inner<states;++inner) {
                    operation(equation,static_cast<Eigen::Index>(inner*states+column))
                        +=closed(static_cast<Eigen::Index>(inner),
                                 static_cast<Eigen::Index>(row));
                    operation(equation,static_cast<Eigen::Index>(row*states+inner))
                        +=closed(static_cast<Eigen::Index>(inner),
                                 static_cast<Eigen::Index>(column));
                }
            }
        Eigen::FullPivLU<Matrix> factor(operation);
        if(!factor.isInvertible())return;
        const Vector correctionValues=factor.solve(right);
        Matrix correction(static_cast<Eigen::Index>(states),
                          static_cast<Eigen::Index>(states));
        for(std::size_t row=0;row<states;++row)
            for(std::size_t column=0;column<states;++column)
                correction(static_cast<Eigen::Index>(row),
                           static_cast<Eigen::Index>(column))=
                    correctionValues[static_cast<Eigen::Index>(row*states+column)];
        correction=0.5*(correction+correction.transpose()).eval();
        bool accepted=false;
        for(double step=1.0;step>=1.0/128.0;step*=0.5) {
            Matrix candidate=P+step*correction;
            candidate=0.5*(candidate+candidate.transpose()).eval();
            if(candidate.allFinite()&&stable(A-gram*candidate)
                &&residualRatio(A,gram,Q,candidate)<current) {
                P=std::move(candidate);accepted=true;break;
            }
        }
        if(!accepted)return;
    }
}

// Newton's method (Kleinman 1968) from a nearby solution, on the stack: each step solves the Lyapunov equation of the
// closed loop for the n(n+1)/2 entries of a symmetric correction. A stabilizing solution of the Riccati equation is unique,
// so a small residual and a stable closed loop at the end are the whole check.
constexpr std::size_t nearbyStates=6,nearbyUnknowns=nearbyStates*(nearbyStates+1)/2;
using Small=std::array<double,nearbyStates*nearbyStates>;

// x with M x = right, by elimination with partial pivoting; both are overwritten.
bool eliminate(double (&M)[nearbyUnknowns][nearbyUnknowns],double (&right)[nearbyUnknowns],std::size_t n) {
    for(std::size_t k=0;k<n;++k) {
        std::size_t pivot=k;
        for(std::size_t i=k+1;i<n;++i)if(std::abs(M[i][k])>std::abs(M[pivot][k]))pivot=i;
        if(!(std::abs(M[pivot][k])>0.0))return false;
        if(pivot!=k) {
            for(std::size_t j=k;j<n;++j)std::swap(M[k][j],M[pivot][j]);
            std::swap(right[k],right[pivot]);
        }
        for(std::size_t i=k+1;i<n;++i) {
            const double factor=M[i][k]/M[k][k];
            if(factor==0.0)continue;
            for(std::size_t j=k+1;j<n;++j)M[i][j]-=factor*M[k][j];
            right[i]-=factor*right[k];
        }
    }
    for(std::size_t k=n;k-->0;) {
        for(std::size_t j=k+1;j<n;++j)right[k]-=M[k][j]*right[j];
        right[k]/=M[k][k];
    }
    return true;
}

bool newtonFromNearby(const std::vector<double>& A,const std::vector<double>& B,const std::vector<double>& Q,
                      const std::vector<double>& R,std::size_t n,std::size_t m,const std::vector<double>& nearby,
                      ContinuousLqrResult& result) {
    if(!n||n>nearbyStates||!m||A.size()!=n*n||B.size()!=n*m||Q.size()!=n*n||R.size()!=m*m||nearby.size()!=n*n)return false;
    const auto product=[n](const double* a,const double* b,double* out) {
        for(std::size_t i=0;i<n;++i) {
            for(std::size_t j=0;j<n;++j)out[i*n+j]=0.0;
            for(std::size_t k=0;k<n;++k)for(std::size_t j=0;j<n;++j)out[i*n+j]+=a[i*n+k]*b[k*n+j];
        }
    };
    const auto norm=[n](const double* a){double s=0.0;for(std::size_t k=0;k<n*n;++k)s+=a[k]*a[k];return std::sqrt(s);};
    std::vector<double> scaled(m*n);        // R^{-1} B'
    if(m==1) {
        if(!(R[0]>0.0))return false;
        for(std::size_t i=0;i<n;++i)scaled[i]=B[i]/R[0];
    } else {
        Eigen::LDLT<Matrix> factor(Eigen::Map<const Matrix>(R.data(),m,m));
        if(factor.info()!=Eigen::Success||!factor.isPositive())return false;
        const Matrix solved=factor.solve(Eigen::Map<const Matrix>(B.data(),n,m).transpose());
        std::copy(solved.data(),solved.data()+solved.size(),scaled.begin());
    }
    Small P{},G{},PA{},PG{},quadratic{},closed{},residual{};
    for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j) {
        P[i*n+j]=0.5*(nearby[i*n+j]+nearby[j*n+i]);
        for(std::size_t a=0;a<m;++a)G[i*n+j]+=B[i*m+a]*scaled[a*n+j];
    }
    std::size_t index[nearbyStates][nearbyStates],unknowns=0;
    for(std::size_t i=0;i<n;++i)for(std::size_t j=i;j<n;++j)index[i][j]=index[j][i]=unknowns++;
    const double normA=norm(A.data()),normQ=norm(Q.data());
    const auto evaluate=[&] {               // residual and closed loop A - G P
        product(P.data(),A.data(),PA.data());
        product(P.data(),G.data(),PG.data());
        product(PG.data(),P.data(),quadratic.data());
        for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j) {
            residual[i*n+j]=PA[i*n+j]+PA[j*n+i]-quadratic[i*n+j]+Q[i*n+j];
            closed[i*n+j]=A[i*n+j]-PG[j*n+i];
        }
        return norm(residual.data())/std::max({normA*norm(P.data()),norm(quadratic.data()),normQ,1.0});
    };
    double ratio=evaluate();
    for(int iteration=0;;++iteration) {
        if(!std::isfinite(ratio)||iteration==12)return false;
        const bool last=ratio<=1.0e-8;       // quadratic convergence: the next step is exact to rounding
        double operation[nearbyUnknowns][nearbyUnknowns],step[nearbyUnknowns];
        for(std::size_t i=0;i<n;++i)for(std::size_t j=i;j<n;++j) {
            const auto row=index[i][j];
            for(std::size_t k=0;k<unknowns;++k)operation[row][k]=0.0;
            step[row]=-residual[i*n+j];
            for(std::size_t k=0;k<n;++k) {
                operation[row][index[k][j]]+=closed[k*n+i];
                operation[row][index[i][k]]+=closed[k*n+j];
            }
        }
        if(!eliminate(operation,step,unknowns))return false;
        for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j)P[i*n+j]+=step[index[i][j]];
        ratio=evaluate();
        if(last)break;
    }
    if(!(ratio<=1.0e-11))return false;
    result.closedLoopPoles.resize(n);
    if(n==2) {
        const double half=0.5*(closed[0]+closed[3]),determinant=closed[0]*closed[3]-closed[1]*closed[2];
        const std::complex<double> root=std::sqrt(std::complex<double>(half*half-determinant));
        result.closedLoopPoles={half+root,half-root};
    } else {
        Eigen::EigenSolver<Matrix> poles(Eigen::Map<const Matrix>(closed.data(),n,n),false);
        if(poles.info()!=Eigen::Success)return false;
        for(std::size_t i=0;i<n;++i)result.closedLoopPoles[i]=poles.eigenvalues()[static_cast<Eigen::Index>(i)];
    }
    for(const auto pole:result.closedLoopPoles)if(!(pole.real()<-1.0e-10))return false;
    result.riccati.assign(P.begin(),P.begin()+static_cast<std::ptrdiff_t>(n*n));
    result.gain.assign(m*n,0.0);
    for(std::size_t a=0;a<m;++a)for(std::size_t k=0;k<n;++k)for(std::size_t j=0;j<n;++j)
        result.gain[a*n+j]+=scaled[a*n+k]*P[k*n+j];
    result.relativeResidual=ratio;
    return true;
}

}  // namespace

ContinuousLqrResult solveContinuousLqr(
    const std::vector<double>& generator,const std::vector<double>& input,
    const std::vector<double>& statePenalty,
    const std::vector<double>& inputPenalty,
    std::size_t states,std::size_t inputs,const std::vector<double>* nearby) {
    if(nearby&&!nearby->empty()) {
        ContinuousLqrResult result;
        if(newtonFromNearby(generator,input,statePenalty,inputPenalty,states,inputs,*nearby,result))return result;
    }
    const Matrix A=mapped(generator,states,states,"continuous LQR A");
    const Matrix B=mapped(input,states,inputs,"continuous LQR B");
    const Matrix Q=mapped(statePenalty,states,states,"continuous LQR Q");
    const Matrix R=mapped(inputPenalty,inputs,inputs,"continuous LQR R");
    Eigen::LDLT<Matrix> rFactor(R);
    if(rFactor.info()!=Eigen::Success||!rFactor.isPositive())
        throw std::invalid_argument("continuous LQR R must be positive definite");
    const Matrix inverseR=rFactor.solve(Matrix::Identity(inputs,inputs));
    const Matrix gram=B*inverseR*B.transpose();
    const double gramNorm=gram.norm(),qNorm=Q.norm();
    const double pScale=(gramNorm>std::numeric_limits<double>::min()
        &&qNorm>std::numeric_limits<double>::min())
        ?std::sqrt(qNorm/gramNorm):1.0;
    Matrix hamiltonian(2*states,2*states);
    hamiltonian.topLeftCorner(states,states)=A;
    hamiltonian.topRightCorner(states,states)=-pScale*gram;
    hamiltonian.bottomLeftCorner(states,states)=-Q/pScale;
    hamiltonian.bottomRightCorner(states,states)=-A.transpose();
    hamiltonian/=std::max(hamiltonian.cwiseAbs().maxCoeff(),1.0);
    Eigen::ComplexEigenSolver<Matrix> decomposition(hamiltonian);
    if(decomposition.info()!=Eigen::Success)
        throw std::runtime_error("continuous LQR Hamiltonian eigensolve failed");
    std::vector<Eigen::Index> stableIndices;
    for(Eigen::Index index=0;index<decomposition.eigenvalues().size();++index)
        if(decomposition.eigenvalues()[index].real()<-1.0e-10)
            stableIndices.push_back(index);
    if(stableIndices.size()!=states)
        throw std::runtime_error(
            "continuous LQR has no unique stabilizing invariant subspace");
    CMatrix upper(states,states),lower(states,states);
    for(std::size_t column=0;column<states;++column) {
        upper.col(static_cast<Eigen::Index>(column))=decomposition.eigenvectors()
            .col(stableIndices[column]).head(static_cast<Eigen::Index>(states));
        lower.col(static_cast<Eigen::Index>(column))=decomposition.eigenvectors()
            .col(stableIndices[column]).tail(static_cast<Eigen::Index>(states));
    }
    Eigen::FullPivLU<CMatrix> upperFactor(upper);
    if(!upperFactor.isInvertible())
        throw std::runtime_error("continuous LQR stable subspace is singular");
    Eigen::JacobiSVD<CMatrix> upperSvd(upper);
    const double largest=upperSvd.singularValues()[0];
    const double smallest=upperSvd.singularValues()[upperSvd.singularValues().size()-1];
    const double reciprocalCondition=smallest/
        std::max(largest,std::numeric_limits<double>::min());
    const CMatrix complexP=lower*upperFactor.inverse();
    const double imaginaryRatio=complexP.imag().norm()/
        std::max(complexP.real().norm(),std::numeric_limits<double>::min());
    if(imaginaryRatio>1.0e-6)
        throw std::runtime_error("continuous LQR Riccati solution is not real");
    Matrix P=pScale*complexP.real();
    P=0.5*(P+P.transpose()).eval();
    refineRiccati(A,gram,Q,P);
    const Matrix K=inverseR*B.transpose()*P;
    const Matrix residual=careResidual(A,gram,Q,P);
    const double scale=std::max({A.norm()*P.norm(),(P*gram*P).norm(),
                                 Q.norm(),1.0});
    Eigen::EigenSolver<Matrix> closedLoop(A-B*K,false);
    if(closedLoop.info()!=Eigen::Success)
        throw std::runtime_error("closed-loop pole solve failed");
    const double tolerance=std::clamp(
        std::numeric_limits<double>::epsilon()/
            std::max(reciprocalCondition*reciprocalCondition,
                     std::numeric_limits<double>::epsilon()),
        1.0e-6,1.0e-2);
    const double relativeResidual=residual.norm()/scale;
    if(closedLoop.eigenvalues().real().maxCoeff()>=-1.0e-10)
        throw std::runtime_error("continuous LQR solution is not stabilizing");
    if(relativeResidual>tolerance)
        throw std::runtime_error("continuous LQR Riccati residual exceeds tolerance");
    ContinuousLqrResult result;
    result.riccati.assign(P.data(),P.data()+P.size());
    result.gain.assign(K.data(),K.data()+K.size());
    result.closedLoopPoles.assign(closedLoop.eigenvalues().data(),
                                  closedLoop.eigenvalues().data()+states);
    result.relativeResidual=relativeResidual;
    return result;
}

}  // namespace dynsyslab::numerics
