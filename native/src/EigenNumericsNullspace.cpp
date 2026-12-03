#include <dynsyslab/numerics/Nullspace.hpp>

#include <Eigen/Dense>
#include <Eigen/SVD>

#include <stdexcept>

namespace dynsyslab::numerics {

std::vector<std::complex<double>> smallestRightSingularVector(
    const std::vector<std::complex<double>>& values,std::size_t rows,
    std::size_t columns) {
    if(!rows||!columns||values.size()!=rows*columns)
        throw std::invalid_argument("complex SVD matrix shape does not match its data");
    using Matrix=Eigen::Matrix<std::complex<double>,Eigen::Dynamic,
        Eigen::Dynamic,Eigen::RowMajor>;
    const auto source=Eigen::Map<const Matrix>(values.data(),rows,columns);
    // With fewer rows than columns the null space lies outside the thin V.
    const auto last=[](const auto& v){return Eigen::VectorXcd(v.col(v.cols()-1));};
    const Eigen::VectorXcd vector=rows<columns
        ?last(Eigen::JacobiSVD<Matrix,Eigen::ComputeFullV>(source).matrixV())
        :last(Eigen::JacobiSVD<Matrix,Eigen::ComputeThinV>(source).matrixV());
    return {vector.data(),vector.data()+vector.size()};
}

}  // namespace dynsyslab::numerics
