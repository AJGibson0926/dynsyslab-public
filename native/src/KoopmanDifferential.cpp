#include <dynsyslab/core/KoopmanModel.hpp>
#include <stdexcept>

namespace dynsyslab::core {
// Chain rule on the existing frozen observable and polynomial contracts.
// See Goswami/Paley (CDC 2017), lifted input map; no new derivative backend.
void KoopmanModel::evaluateWithJacobian(
    const double *x, std::vector<std::complex<double>> &values,
    std::vector<std::complex<double>> &jacobian) const {
  if (requiresExternalCoordinates())
    throw std::invalid_argument(
        "Instantaneous state Jacobian is unavailable for history coordinates");
  if (scattered_) {
    if (!scattered_->data().coordinateObservable.empty())
      throw std::logic_error("an observable-bound scattered KROM has no state Jacobian");
    values = evaluate(x);
    jacobian = scattered_->gradient(x);
    return;
  }
  const auto d = stateDimension(), k = coordinateDimension(), m = liftedDimension();
  if (coordinates().isPhysicalState()) {
    expansion().evaluate(x, values, jacobian);
    return;
  }
  std::vector<double> q, h;
  coordinateObservable().evaluateWithJacobian(x, q, h);
  std::vector<std::complex<double>> rows;
  expansion().evaluate(q.data(), values, rows);
  jacobian.assign(m * d, {});
  for (std::size_t i = 0; i < m; ++i)
    for (std::size_t b = 0; b < k; ++b)
      for (std::size_t a = 0; a < d; ++a)
        jacobian[i * d + a] += rows[i * k + b] * h[b * d + a];
}
std::vector<std::complex<double>>
KoopmanModel::stateJacobian(const double *x) const {
  std::vector<std::complex<double>> values, jacobian;
  evaluateWithJacobian(x, values, jacobian);
  return jacobian;
}
std::vector<double> KoopmanModel::stateJacobianSplit(const double *x) const {
  const auto complex = stateJacobian(x);
  const auto d = stateDimension(), m = liftedDimension(), n = splitDimension();
  std::vector<double> out(n * d);
  for (std::size_t a = 0; a < d; ++a) {
    std::vector<std::complex<double>> column(m);
    for (std::size_t i = 0; i < m; ++i)
      column[i] = complex[i * d + a];
    const auto real = splitValues(column);
    for (std::size_t i = 0; i < n; ++i)
      out[i * d + a] = real[i];
  }
  return out;
}
} // namespace dynsyslab::core
