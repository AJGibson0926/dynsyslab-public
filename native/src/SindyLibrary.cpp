// Shared pieces of the Koopman SINDy fits (SINDy.cpp, SindyEigenvalues.cpp): the polynomial library
// Theta and its rate along the dynamics Gamma, their Gram blocks, and sparse null vectors.
// SINDy: Brunton, Proctor & Kutz, PNAS 113:3932 (2016). Koopman eigenfunctions as null vectors of
// (Gamma - lambda Theta): Kaiser, Kutz & Brunton, Mach. Learn.: Sci. Technol. 2:035023 (2021). The null
// vector minimizes the residual relative to the function, ||(Gamma - lambda Theta) xi|| / ||Theta xi||, by
// the SVD form of that generalized problem (Golub & Van Loan, Matrix Computations, 4th ed., 2013, sec. 8.7).
// Scaling the columns of Gamma - lambda Theta by their own norms instead would hide the very terms that
// satisfy the equation, since those columns are the small ones.
#include "SindyLibrary.hpp"
#include "PolynomialEvaluation.hpp"
#include <dynsyslab/numerics/Nullspace.hpp>
#include <dynsyslab/numerics/StreamingQr.hpp>
#include <dynsyslab/numerics/Svd.hpp>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace dynsyslab::core::sindy_detail {
namespace {
// Directions of the library whose values on the data are this much smaller than its largest are noise.
constexpr double kCollinear = 1e-10;

double power(double value, std::size_t exponent) {
    double result = 1.0;
    for (std::size_t index = 0; index < exponent; ++index) result *= value;
    return result;
}
}  // namespace

std::vector<double> featureMatrix(
    const std::vector<double>& states,std::size_t samples,std::size_t dimension,
    const std::vector<std::size_t>& exponents,
    const std::vector<double>& center,const std::vector<double>& scale) {
    const std::size_t features = exponents.size() / dimension;
    std::vector<double> result(samples*features);
    for (std::size_t row = 0; row < samples; ++row)
        for (std::size_t feature = 0; feature < features; ++feature) {
            double value = 1.0;
            for (std::size_t axis = 0; axis < dimension; ++axis)
                value *= power((states[row*dimension+axis] - center[axis]) / scale[axis],
                               exponents[feature * dimension + axis]);
            result[row*features+feature] = value;
        }
    return result;
}

std::vector<double> finiteDifference(
    const std::vector<double>& values,std::size_t samples,std::size_t columns,
    const std::vector<double>& time) {
    std::vector<double> result(values.size());
    const std::size_t last = samples - 1;
    const double firstStep = time[1] - time[0], lastStep = time[time.size()-1] - time[time.size()-2];
    for(std::size_t column=0;column<columns;++column) {
        result[column]=(-3.0*values[column]+4.0*values[columns+column]
            -values[2*columns+column])/(2.0*firstStep);
        result[last*columns+column]=(3.0*values[last*columns+column]
            -4.0*values[(last-1)*columns+column]
            +values[(last-2)*columns+column])/(2.0*lastStep);
    }
    for (std::size_t row = 1; row < last; ++row) {
        const double backward = time[row] - time[row-1];
        const double forward = time[row+1] - time[row];
        for(std::size_t column=0;column<columns;++column)
            result[row*columns+column]=
                (-forward/(backward*(backward+forward)))*values[(row-1)*columns+column]
                +((forward-backward)/(backward*forward))*values[row*columns+column]
                +(backward/(forward*(backward+forward)))*values[(row+1)*columns+column];
    }
    return result;
}

std::vector<double> featureDerivative(
    const std::vector<double>& states,const std::vector<double>& velocities,
    std::size_t samples,std::size_t dimension,
    const std::vector<std::size_t>& exponents,
    const std::vector<double>& center,const std::vector<double>& scale) {
    const std::size_t features = exponents.size() / dimension;
    std::vector<double> result(samples*features);
    for (std::size_t row = 0; row < samples; ++row)
        for (std::size_t feature = 0; feature < features; ++feature)
            for (std::size_t differentiated = 0; differentiated < dimension; ++differentiated) {
                const std::size_t count = exponents[feature * dimension + differentiated];
                if (!count) continue;
                double derivative = static_cast<double>(count) / scale[differentiated];
                for (std::size_t axis = 0; axis < dimension; ++axis) {
                    std::size_t exponent = exponents[feature * dimension + axis];
                    if (axis == differentiated) --exponent;
                    derivative *= power((states[row*dimension+axis] - center[axis])
                                        / scale[axis], exponent);
                }
                result[row*features+feature] += derivative
                    * velocities[row*dimension+differentiated];
            }
    return result;
}

ReducedPair reducePair(const std::vector<double>& theta, const std::vector<double>& gamma, std::size_t rows,
                       std::size_t n) {
    const std::size_t width = 2 * n + 1;
    numerics::WeightedQrAccumulator qr(width);
    const std::size_t block = std::max<std::size_t>(4096, 8 * n);
    for (std::size_t first = 0; first < rows; first += block) {
        const std::size_t count = std::min(block, rows - first);
        std::vector<double> stacked(count * width, 1.0);
        for (std::size_t k = 0; k < count; ++k) {
            std::copy_n(theta.begin() + std::ptrdiff_t((first + k) * n), n, stacked.begin() + std::ptrdiff_t(k * width + 1));
            std::copy_n(gamma.begin() + std::ptrdiff_t((first + k) * n), n, stacked.begin() + std::ptrdiff_t(k * width + 1 + n));
        }
        qr.append(stacked, count);
    }
    ReducedPair out{{}, {}, {}, qr.rows(), n};
    for (std::size_t k = 0; k < out.rows; ++k) {
        out.ones.push_back(qr.factor()[k * width]);
        const auto row = qr.factor().begin() + std::ptrdiff_t(k * width + 1);
        out.theta.insert(out.theta.end(), row, row + std::ptrdiff_t(n));
        out.gamma.insert(out.gamma.end(), row + std::ptrdiff_t(n), row + std::ptrdiff_t(2 * n));
    }
    return out;
}

std::vector<std::complex<double>> sparseNullVector(const ReducedPair& pair, std::complex<double> lambda,
                                                   double threshold, std::size_t maximumIterations) {
    using Complex = std::complex<double>;
    const std::size_t rows = pair.rows, n = pair.n;
    std::vector<double> scales(n);  // ||theta_j|| over the rows: a term's size is the size of its contribution
    std::vector<bool> varies(n);    // whether theta_j is more than a constant on the data
    double total = 0.0;
    for (const double value : pair.ones) total += value * value;
    std::vector<std::size_t> active;
    for (std::size_t column = 0; column < n; ++column) {
        double sum = 0.0;
        for (std::size_t row = 0; row < rows; ++row) sum += pair.theta[row*n+column] * pair.theta[row*n+column];
        scales[column] = std::sqrt(sum);
        double mean = 0.0, variation = 0.0;
        for (std::size_t row = 0; row < rows; ++row) mean += pair.theta[row*n+column] * pair.ones[row] / total;
        for (std::size_t row = 0; row < rows; ++row) {
            const double value = pair.theta[row*n+column] - mean * pair.ones[row];
            variation += value * value;
        }
        varies[column] = variation > 1e-20 * sum;
        if (scales[column] > 1e-300) active.push_back(column);  // a term that vanishes on the data has no residual
    }
    if (active.empty()) throw std::runtime_error("SINDy library vanishes on the training data");
    std::vector<Complex> scaled;  // scales[j] * xi_j of the active terms
    const auto solve = [&] {
        const std::size_t k = active.size();
        std::vector<double> block(rows * k);
        for (std::size_t row = 0; row < rows; ++row)
            for (std::size_t a = 0; a < k; ++a) block[row*k+a] = pair.theta[row*n+active[a]] / scales[active[a]];
        // Theta_s = U S V^T; with z = S V^T xi_s the ratio is ||(Gamma_s V S^-1 - lambda U) z|| / ||z||.
        // Combinations that vanish on the data to rounding are dropped: their ratio is 0/0.
        auto svd = numerics::singularValueDecomposition(block, rows, k, 0, kCollinear);
        // k0: the combination Theta_s k0 = 1, when the active terms hold the constant.
        std::vector<double> unit(k), projected(rows);
        for (std::size_t c = 0; c < svd.rank; ++c) {
            double part = 0.0;
            for (std::size_t row = 0; row < rows; ++row) part += svd.left[row*svd.rank+c] * pair.ones[row];
            for (std::size_t row = 0; row < rows; ++row) projected[row] += part * svd.left[row*svd.rank+c];
            for (std::size_t a = 0; a < k; ++a) unit[a] += svd.rightTranspose[c*k+a] * part / svd.singularValues[c];
        }
        double outside = 0.0, rates = 0.0, constantSize = 0.0;
        for (std::size_t row = 0; row < rows; ++row) outside += (projected[row] - pair.ones[row]) * (projected[row] - pair.ones[row]);
        std::vector<Complex> constant(rows);  // (Gamma_s - lambda Theta_s) k0
        for (std::size_t row = 0; row < rows; ++row) {
            for (std::size_t a = 0; a < k; ++a) {
                const double gamma = pair.gamma[row*n+active[a]] / scales[active[a]];
                constant[row] += (gamma - lambda * block[row*k+a]) * unit[a];
                rates += gamma * gamma;
            }
            constantSize += std::norm(constant[row]);
        }
        const bool held = outside <= 1e-16 * total && constantSize > 1e-20 * (rates / double(k) + std::norm(lambda)) * total
            && std::any_of(active.begin(), active.end(), [&](std::size_t a) { return varies[a]; });
        if (held) {  // the size of psi is its variation
            for (std::size_t a = 0; a < k; ++a) {
                double mean = 0.0;
                for (std::size_t row = 0; row < rows; ++row) mean += block[row*k+a] * pair.ones[row] / total;
                for (std::size_t row = 0; row < rows; ++row) block[row*k+a] -= mean * pair.ones[row];
            }
            svd = numerics::singularValueDecomposition(block, rows, k, 0, kCollinear);
        }
        const std::size_t r = svd.rank;
        std::vector<double> whiten(k * r);
        for (std::size_t a = 0; a < k; ++a)
            for (std::size_t c = 0; c < r; ++c) whiten[a*r+c] = svd.rightTranspose[c*k+a] / svd.singularValues[c];
        std::vector<Complex> residual(rows * r);
        for (std::size_t row = 0; row < rows; ++row)
            for (std::size_t c = 0; c < r; ++c) {
                double rate = 0.0, size = 0.0;
                for (std::size_t a = 0; a < k; ++a) {
                    rate += pair.gamma[row*n+active[a]] / scales[active[a]] * whiten[a*r+c];
                    size += pair.theta[row*n+active[a]] / scales[active[a]] * whiten[a*r+c];
                }
                residual[row*r+c] = rate - lambda * size;
            }
        const auto onConstant = [&](std::size_t c) {  // <constant, residual column c> / ||constant||^2
            Complex part{};
            for (std::size_t row = 0; row < rows; ++row) part += std::conj(constant[row]) * residual[row*r+c];
            return part / constantSize;
        };
        std::vector<Complex> shift(held ? r : 0);
        for (std::size_t c = 0; c < shift.size(); ++c) {  // the best constant of each direction
            shift[c] = onConstant(c);
            for (std::size_t row = 0; row < rows; ++row) residual[row*r+c] -= shift[c] * constant[row];
        }
        const auto least = numerics::complexSingularValueDecomposition(residual, rows, r);
        scaled.assign(k, Complex{});
        for (std::size_t a = 0; a < k; ++a)
            for (std::size_t c = 0; c < r; ++c)
                scaled[a] += (whiten[a*r+c] - (held ? shift[c] * unit[a] : Complex{})) * least.right[c*least.rank+least.rank-1];
    };
    for (std::size_t iteration = 0; iteration < maximumIterations; ++iteration) {
        solve();
        double largest = 0.0, varying = 0.0;
        for (std::size_t a = 0; a < active.size(); ++a) {
            largest = std::max(largest, std::abs(scaled[a]));
            if (varies[active[a]]) varying = std::max(varying, std::abs(scaled[a]));
        }
        const bool constantSolves = std::abs(lambda) == 0.0;  // then the constant is an eigenfunction like any other
        std::vector<std::size_t> retained;
        for (std::size_t a = 0; a < active.size(); ++a)
            if (std::abs(scaled[a]) >= threshold * (varies[active[a]] && !constantSolves ? varying : largest)) retained.push_back(active[a]);
        if (retained.empty())  // a threshold above one
            retained.push_back(active[std::size_t(std::max_element(scaled.begin(), scaled.end(),
                [](auto x, auto y) { return std::abs(x) < std::abs(y); }) - scaled.begin())]);
        if (retained == active) break;
        active = std::move(retained);
    }
    solve();
    std::vector<Complex> result(n);
    double norm = 0.0;
    for (std::size_t a = 0; a < active.size(); ++a) {
        result[active[a]] = scaled[a] / scales[active[a]];
        norm += std::norm(result[active[a]]);
    }
    norm = std::sqrt(norm);
    if (!(norm > 0.0) || !std::isfinite(norm)) throw std::runtime_error("SINDy null vector vanished");
    for (auto& value : result) value /= norm;
    return result;
}

GramBlocks gramBlocks(const std::vector<double>& theta, const std::vector<double>& gamma,
                      std::size_t rows, std::size_t n) {
    GramBlocks g{std::vector<double>(n*n), std::vector<double>(n*n), std::vector<double>(n*n), n};
    for (std::size_t r = 0; r < rows; ++r) {
        const double* t = theta.data() + r*n; const double* d = gamma.data() + r*n;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) {
                g.A[i*n+j] += t[i]*t[j]; g.B[i*n+j] += d[i]*t[j]; g.C[i*n+j] += d[i]*d[j];
            }
    }
    return g;
}

bool conjugatePartner(std::complex<double> left, std::complex<double> right) {
    return std::abs(right - std::conj(left)) <= 1e-9 + 1e-7 * std::abs(left);
}


std::vector<std::complex<double>> solveDense(std::vector<std::complex<double>> matrix,
                                             std::vector<std::complex<double>> rhs, std::size_t n) {
    for (std::size_t column = 0; column < n; ++column) {  // Gaussian elimination, partial pivoting
        std::size_t pivot = column;
        for (std::size_t row = column + 1; row < n; ++row)
            if (std::abs(matrix[row*n+column]) > std::abs(matrix[pivot*n+column])) pivot = row;
        if (std::abs(matrix[pivot*n+column]) < 1e-300) throw std::runtime_error("anchored SINDy system is singular");
        if (pivot != column) {
            for (std::size_t k = 0; k < n; ++k) std::swap(matrix[pivot*n+k], matrix[column*n+k]);
            std::swap(rhs[pivot], rhs[column]);
        }
        for (std::size_t row = column + 1; row < n; ++row) {
            const auto factor = matrix[row*n+column] / matrix[column*n+column];
            if (factor == std::complex<double>{}) continue;
            for (std::size_t k = column; k < n; ++k) matrix[row*n+k] -= factor * matrix[column*n+k];
            rhs[row] -= factor * rhs[column];
        }
    }
    std::vector<std::complex<double>> x(n);
    for (std::size_t row = n; row-- > 0;) {
        auto value = rhs[row];
        for (std::size_t k = row + 1; k < n; ++k) value -= matrix[row*n+k] * x[k];
        x[row] = value / matrix[row*n+row];
    }
    return x;
}

std::vector<std::complex<double>> anchoredVector(const std::vector<double>& anchorGram, const GramBlocks& g,
                                                 std::complex<double> lambda,
                                                 const std::vector<std::complex<double>>& rhs, double weight,
                                                 double threshold, std::size_t maximumIterations) {
    const std::size_t n = g.n;
    std::vector<std::complex<double>> G(n*n);
    const double magnitude = std::norm(lambda);
    double traceAnchor = 0.0, traceGenerator = 0.0;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            G[i*n+j] = g.C[i*n+j] - lambda*g.B[i*n+j] - std::conj(lambda)*g.B[j*n+i] + magnitude*g.A[i*n+j];
    for (std::size_t i = 0; i < n; ++i) { traceAnchor += anchorGram[i*n+i]; traceGenerator += G[i*n+i].real(); }
    const double w = traceGenerator > 0 ? weight * traceAnchor / traceGenerator : 0.0;
    std::vector<std::complex<double>> M(n*n);
    for (std::size_t k = 0; k < n*n; ++k) M[k] = anchorGram[k] + w * G[k];
    std::vector<std::size_t> active(n); std::iota(active.begin(), active.end(), std::size_t{0});
    auto solve = [&]() {
        const std::size_t k = active.size();
        std::vector<std::complex<double>> sub(k*k), b(k);
        for (std::size_t a = 0; a < k; ++a) {
            b[a] = rhs[active[a]];
            for (std::size_t c = 0; c < k; ++c) sub[a*k+c] = M[active[a]*n+active[c]];
        }
        return solveDense(std::move(sub), std::move(b), k);
    };
    std::vector<std::complex<double>> vector;
    for (std::size_t iteration = 0; iteration < maximumIterations; ++iteration) {  // sequential thresholding
        vector = solve(); double largest = 0.0;
        for (const auto value : vector) largest = std::max(largest, std::abs(value));
        std::vector<std::size_t> retained;
        for (std::size_t index = 0; index < active.size(); ++index)
            if (std::abs(vector[index]) >= threshold * largest) retained.push_back(active[index]);
        if (retained.empty() || retained == active) break;
        active = std::move(retained);
    }
    vector = solve();
    std::vector<std::complex<double>> result(n);
    for (std::size_t index = 0; index < active.size(); ++index) result[active[index]] = vector[index];
    return result;
}

void normalization(const std::vector<double>& states, std::size_t samples, std::size_t dimension,
                   const KoopmanSINDyOptions& options, std::vector<double>& center, std::vector<double>& scale) {
    center.assign(dimension, 0.0); scale.assign(dimension, 1.0);
    if (!options.center.empty()) {
        if (options.center.size() != dimension) throw std::invalid_argument("SINDy center needs one value per component");
        center = options.center;
    }
    if (!options.normalizeStates) return;
    for (std::size_t axis = 0; axis < dimension; ++axis) {
        double mean = 0.0, squared = 0.0;
        for (std::size_t sample = 0; sample < samples; ++sample) mean += states[sample*dimension+axis];
        if (options.center.empty()) center[axis] = mean / static_cast<double>(samples);
        for (std::size_t sample = 0; sample < samples; ++sample) {
            const double value = states[sample*dimension+axis] - center[axis];
            squared += value * value;
        }
        scale[axis] = std::sqrt(squared / static_cast<double>(samples));
        if (scale[axis] <= 1e-15) scale[axis] = 1.0;
    }
}

Library::Library(const std::vector<double>& states, std::size_t samples, std::size_t width,
                 const KoopmanSINDyOptions& options) : dictionary(options.dictionary), dimension(width) {
    if (dictionary) {
        if (dictionary->dimension() != dimension)
            throw std::invalid_argument("SINDy dictionary dimension differs from the coordinates");
        features = dictionary->size();
        return;
    }
    normalization(states, samples, dimension, options, center, scale);
    if (!options.rescale.empty()) {  // q' = (q - c) / s * m, stored as the scale s / m
        if (options.rescale.size() != 1 && options.rescale.size() != dimension)
            throw std::invalid_argument("SINDy rescale needs one value or one per component");
        for (std::size_t i = 0; i < dimension; ++i) {
            const double factor = options.rescale[options.rescale.size() == 1 ? 0 : i];
            if (!(factor > 0) || !std::isfinite(factor)) throw std::invalid_argument("SINDy rescale must be positive and finite");
            scale[i] /= factor;
        }
    }
    exponents = polynomialExponentTable(dimension, options.polynomialDegree, options.includeConstant);
    features = exponents.size() / dimension;
}

std::vector<double> Library::theta(const std::vector<double>& q, std::size_t rows) const {
    if (!dictionary) return featureMatrix(q, rows, dimension, exponents, center, scale);
    std::vector<double> out(rows * features);
    for (std::size_t k = 0; k < rows; ++k) {
        const auto row = dictionary->evaluate(q.data() + k * dimension);
        std::copy(row.begin(), row.end(), out.begin() + std::ptrdiff_t(k * features));
    }
    return out;
}

std::vector<double> Library::gamma(const std::vector<double>& q, const std::vector<double>& v, std::size_t rows,
                          const KoopmanSINDyOptions& options) const {
    if (options.directionalDerivative == "finite-difference") {
        // Directional central difference along the vector field (step relative to the state size).
        std::vector<double> plus(q.size()), minus(q.size()), steps(rows);
        for (std::size_t k = 0; k < rows; ++k) {
            double largest = 1.0;
            for (std::size_t i = 0; i < dimension; ++i) largest = std::max(largest, std::abs(q[k*dimension+i]));
            steps[k] = options.directionalStep * largest;
            for (std::size_t i = 0; i < dimension; ++i) {
                plus[k*dimension+i] = q[k*dimension+i] + steps[k] * v[k*dimension+i];
                minus[k*dimension+i] = q[k*dimension+i] - steps[k] * v[k*dimension+i];
            }
        }
        auto out = theta(plus, rows);
        const auto low = theta(minus, rows);
        for (std::size_t k = 0; k < rows; ++k)
            for (std::size_t f = 0; f < features; ++f)
                out[k*features+f] = (out[k*features+f] - low[k*features+f]) / (2.0 * steps[k]);
        return out;
    }
    if (options.directionalDerivative != "analytic")
        throw std::invalid_argument("SINDy directional derivative must be analytic or finite-difference");
    if (!dictionary) return featureDerivative(q, v, rows, dimension, exponents, center, scale);
    std::vector<double> out(rows * features);
    for (std::size_t k = 0; k < rows; ++k) {
        const auto g = dictionary->gradient(q.data() + k * dimension);  // features x dimension
        for (std::size_t f = 0; f < features; ++f)
            for (std::size_t i = 0; i < dimension; ++i) out[k*features+f] += g[f*dimension+i] * v[k*dimension+i];
    }
    return out;
}

std::vector<std::complex<double>> nullVector(const ReducedPair& pair, std::complex<double> lambda,
                                             const KoopmanSINDyOptions& options) {
    if (options.sparsification != "single-absolute")
        return sparseNullVector(pair, lambda, options.threshold, options.maximumIterations);
    // "single-absolute": the smallest right singular vector of the unnormalized generator, entries below the
    // absolute threshold zeroed (one SVD, no refit).
    std::vector<std::complex<double>> generator(pair.rows * pair.n);
    for (std::size_t index = 0; index < generator.size(); ++index)
        generator[index] = pair.gamma[index] - lambda * pair.theta[index];
    auto vector = numerics::smallestRightSingularVector(generator, pair.rows, pair.n);
    for (auto& value : vector) if (std::abs(value) < options.threshold) value = 0.0;
    if (std::all_of(vector.begin(), vector.end(), [](auto z) { return z == std::complex<double>{}; }))
        throw std::invalid_argument("single-absolute SINDy threshold removed every coefficient");
    return vector;
}

}  // namespace dynsyslab::core::sindy_detail
