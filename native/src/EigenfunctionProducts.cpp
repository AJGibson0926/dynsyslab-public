#include <dynsyslab/core/EigenfunctionProducts.hpp>

#include <algorithm>
#include <complex>
#include <map>
#include <numeric>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

using Complex = std::complex<double>;
using Polynomial = std::map<std::vector<std::size_t>, Complex>;  // exponents -> coefficient
constexpr std::size_t kMaximumTerms = 60000;

Polynomial multiply(const Polynomial& a, const Polynomial& b) {
    Polynomial out;
    for (const auto& [left, x] : a)
        for (const auto& [right, y] : b) {
            auto power = left;
            for (std::size_t k = 0; k < power.size(); ++k) power[k] += right[k];
            out[power] += x * y;
            if (out.size() > kMaximumTerms) throw std::invalid_argument("the product of these eigenfunctions has too many terms; choose a lower power");
        }
    return out;
}

}  // namespace

FunctionExpansion expansionProducts(const FunctionExpansion& functions, const std::vector<std::vector<std::size_t>>& powers) {
    if (!functions.monomial()) throw std::invalid_argument("products of eigenfunctions need a polynomial (or power series) representation");
    if (powers.empty()) throw std::invalid_argument("give at least one product of eigenfunctions");
    const auto& table = functions.monomialTable();
    const auto dimension = table.coordinateDimension, terms = functions.dictionary().size(), outputs = functions.outputCount();
    std::vector<Polynomial> factor(outputs), product;
    const auto factorOf = [&](std::size_t j) -> const Polynomial& {
        if (factor[j].empty())
            for (std::size_t i = 0; i < terms; ++i)
                if (const auto c = functions.coefficients()[j * terms + i]; c != Complex{})
                    factor[j][{table.exponents.begin() + std::ptrdiff_t(i * dimension), table.exponents.begin() + std::ptrdiff_t((i + 1) * dimension)}] += c;
        return factor[j];
    };
    std::map<std::vector<std::size_t>, std::size_t> index;
    for (const auto& n : powers) {
        if (n.size() != outputs) throw std::invalid_argument("a product of eigenfunctions needs one power per eigenfunction");
        if (std::accumulate(n.begin(), n.end(), std::size_t{0}) == 0) throw std::invalid_argument("a product of eigenfunctions needs a positive power");
        Polynomial value{{std::vector<std::size_t>(dimension, 0), Complex(1)}};
        for (std::size_t j = 0; j < outputs; ++j)
            for (std::size_t k = 0; k < n[j]; ++k) value = multiply(value, factorOf(j));
        for (const auto& item : value) index.emplace(item.first, 0);
        product.push_back(std::move(value));
    }
    std::vector<std::size_t> exponents;
    std::size_t position = 0;
    for (auto& [power, at] : index) { at = position++; exponents.insert(exponents.end(), power.begin(), power.end()); }
    std::vector<Complex> coefficients(product.size() * index.size());
    for (std::size_t j = 0; j < product.size(); ++j)
        for (const auto& [power, c] : product[j]) coefficients[j * index.size() + index.at(power)] = c;
    return FunctionExpansion(PolynomialDictionary{dimension, std::move(exponents), table.center, table.scale}, std::move(coefficients),
                             functions.coordinates());
}

KoopmanModel extractWithProducts(const KoopmanModel& model, const std::vector<std::size_t>& modes,
                                 const std::vector<std::vector<std::size_t>>& members) {
    const auto& spectrum = model.spectrum();
    const auto size = spectrum.size();
    std::vector<std::vector<std::size_t>> powers;
    std::vector<std::size_t> ids;
    for (const auto j : modes) {
        if (j >= size) throw std::out_of_range("a selected mode is outside the spectrum");
        powers.emplace_back(size, 0);
        powers.back()[j] = 1;
        ids.push_back(spectrum.modeId(j));
    }
    const auto known = spectrum.modeIds();
    std::size_t next = known.empty() ? size : *std::max_element(known.begin(), known.end()) + 1;
    for (const auto& n : members) { powers.push_back(n); ids.push_back(next++); }
    auto functions = expansionProducts(model.expansion(), powers);
    const bool discrete = spectrum.domain() == EigenvalueDomain::discreteTime;
    std::vector<Complex> rates, multipliers;
    for (const auto& n : powers) {
        Complex rate = 0, multiplier = 1;
        for (std::size_t j = 0; j < size; ++j) {
            if (!n[j]) continue;
            rate += double(n[j]) * spectrum.continuousRates().at(j);
            if (discrete) multiplier *= std::pow(spectrum.values()[j], double(n[j]));
        }
        rates.push_back(rate);
        multipliers.push_back(multiplier);
    }
    auto chosen = discrete ? Spectrum::fromDiscrete(multipliers, rates, spectrum.sampleInterval(), spectrum.origin())
                           : Spectrum::fromContinuousRates(rates, spectrum.sampleInterval()).withOrigin(spectrum.origin());
    chosen.setModeIds(ids);
    for (std::size_t k = 0; k < modes.size(); ++k) if (const auto& r = spectrum.residual(modes[k])) chosen.setResidual(k, r);
    for (const auto& region : spectrum.regions()) chosen.addRegion(region);
    KoopmanModel result = model.hasPhysicalSystem()
        ? KoopmanModel(EigenfunctionFitResult{std::move(functions), std::move(chosen), {}}, model.systemConfiguration())
        : KoopmanModel(EigenfunctionFitResult{std::move(functions), std::move(chosen), {}}, model.inputDimension());
    if (!model.additiveInputMatrix().empty()) result.setAdditiveInputMatrix(model.additiveInputMatrix());
    for (const auto& reference : model.datasetReferences()) result.addDatasetReference(reference);
    for (const auto& [name, readout] : model.reconstructions()) {
        auto kept = readout;
        kept.modes = powers.size();
        kept.matrix.assign(readout.outputs * kept.modes, Complex{});
        for (std::size_t r = 0; r < readout.outputs; ++r)
            for (std::size_t k = 0; k < modes.size(); ++k) kept.matrix[r * kept.modes + k] = readout.matrix[r * readout.modes + modes[k]];
        result.setReconstruction(name, std::move(kept));
    }
    return result;
}

}  // namespace dynsyslab::core
