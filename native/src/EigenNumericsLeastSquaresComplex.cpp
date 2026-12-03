#include <dynsyslab/numerics/LeastSquares.hpp>

#include <Eigen/Dense>
#include <Eigen/QR>
#include <Eigen/SVD>

#include <cmath>
#include <complex>
#include <stdexcept>

namespace dynsyslab::numerics {

std::vector<std::complex<double>> solveLeastSquares(
    const std::vector<std::complex<double>>& values,std::size_t rows,
    std::size_t columns,
    const std::vector<std::complex<double>>& rhsValues,std::size_t outputs,
    const LeastSquaresOptions& options) {
    if(!std::isfinite(options.ridge)||options.ridge<0.0
        ||!std::isfinite(options.singularValueTolerance)
        ||options.singularValueTolerance<0.0)
        throw std::invalid_argument(
            "least-squares tolerances must be finite and nonnegative");
    if(!rows||!columns||!outputs||values.size()!=rows*columns
        ||rhsValues.size()!=rows*outputs)
        throw std::invalid_argument("least-squares matrix shapes are inconsistent");
    using Scalar=std::complex<double>;
    using Matrix=Eigen::Matrix<Scalar,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor>;
    const auto matrix=Eigen::Map<const Matrix>(values.data(),rows,columns);
    const auto rhs=Eigen::Map<const Matrix>(rhsValues.data(),rows,outputs);
    Matrix result;
    if(options.ridge>0.0) {
        // min |A x - b|^2 + ridge |x|^2 (Hoerl & Kennard, Technometrics 12, 1970). The normal equations would
        // square the condition number, so solve with the requested factorization: SVD filter factors
        // s/(s^2+ridge) (Hansen, SIAM 1998), or the QR of [A; sqrt(ridge) I] (Golub & Van Loan, sec. 6.1.4).
        if(options.method==LeastSquaresMethod::divideAndConquerSvd) {
            Eigen::BDCSVD<Matrix,Eigen::ComputeThinU|Eigen::ComputeThinV> svd(matrix);
            const Eigen::VectorXd s=svd.singularValues();
            const double floor=options.singularValueTolerance*(s.size()?s[0]:0.0);
            const Eigen::VectorXd filter=(s.array()>floor).select(s.array()/(s.array().square()+options.ridge),0.0).matrix();
            result=svd.matrixV()*(filter.asDiagonal()*(svd.matrixU().adjoint()*rhs).eval());
        } else {
            Matrix stacked(rows+columns,columns),target=Matrix::Zero(rows+columns,outputs);
            stacked.topRows(rows)=matrix;
            stacked.bottomRows(columns)=Matrix::Identity(columns,columns)*std::sqrt(options.ridge);
            target.topRows(rows)=rhs;
            result=stacked.colPivHouseholderQr().solve(target);
        }
    } else if(options.method==LeastSquaresMethod::divideAndConquerSvd) {
        Eigen::BDCSVD<Matrix,Eigen::ComputeThinU|Eigen::ComputeThinV> svd(matrix);
        if(options.singularValueTolerance>0.0)
            svd.setThreshold(options.singularValueTolerance);
        result=svd.solve(rhs);
    } else result=matrix.colPivHouseholderQr().solve(rhs);
    return {result.data(),result.data()+result.size()};
}

}  // namespace dynsyslab::numerics
