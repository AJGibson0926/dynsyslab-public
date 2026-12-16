// The expansion dictionary: exact conversion of every spectral family, gradients of a mixed
// dictionary, the expression parser, and a K-ROM archive round trip with a mixed dictionary.
#include <dynsyslab/core/AnalyticExpression.hpp>
#include <dynsyslab/core/EigenfunctionFit.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>

#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace {
namespace c = dynsyslab::core;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}
bool near(double a, double b, double tolerance = 1e-9) { return std::abs(a - b) <= tolerance * (1 + std::abs(b)); }

std::vector<double> finiteGradient(const c::ExpansionDictionary& d, const double* q) {
    std::vector<double> out(d.size() * d.dimension()), point(q, q + d.dimension());
    for (std::size_t i = 0; i < d.dimension(); ++i) {
        const double h = 1e-6;
        point[i] = q[i] + h;
        const auto high = d.evaluate(point.data());
        point[i] = q[i] - h;
        const auto low = d.evaluate(point.data());
        point[i] = q[i];
        for (std::size_t k = 0; k < d.size(); ++k) out[k * d.dimension() + i] = (high[k] - low[k]) / (2 * h);
    }
    return out;
}

}  // namespace

int main() {
    try {
        const double q[]{1.3, 0.4};

        // Every spectral dictionary family converts to dictionary terms with identical values.
        for (const char* kind : {"linear", "polynomial", "chebyshev", "laguerre", "hermite", "fourier_hermite",
                                 "gaussian", "laplacian", "lorentzian", "matern", "partition"}) {
            c::SpectralDictionary s;
            s.kind = kind; s.dimension = 2; s.center = {0.2, -0.1}; s.scale = {1.5, 0.8}; s.bandwidth = 0.7;
            if (std::string(kind) == "linear") s.constant = true;
            else if (std::string(kind) == "polynomial" || std::string(kind) == "chebyshev" || std::string(kind) == "laguerre"
                     || std::string(kind) == "hermite" || std::string(kind) == "fourier_hermite")
                s.exponents = {0, 0, 1, 0, 0, 1, 2, 1, 1, 3};
            else s.nodes = {0, 0, 1, -1, 2, 0.5};
            if (std::string(kind) == "fourier_hermite") { s.center.clear(); s.scale.clear(); }  // raw angle by contract
            const auto expected = s.evaluate({q[0], q[1]});
            const auto converted = c::ExpansionDictionary::fromSpectral(s).evaluate(q);
            require(expected.size() == converted.size(), std::string(kind) + ": term count");
            for (std::size_t k = 0; k < expected.size(); ++k)
                require(expected[k] == converted[k], std::string(kind) + ": values differ");
        }

        // A mixed dictionary: monomial, exponential, cosine, gaussian and an expression.
        std::vector<c::DictionaryTerm> terms(5);
        terms[0].kind = "monomial"; terms[0].orders = {2, 1}; terms[0].center = {0.5, -1}; terms[0].scale = {2, 1};
        terms[1].kind = "exponential"; terms[1].vector = {-0.3, 0.7};
        terms[2].kind = "cosine"; terms[2].vector = {1.5, -2}; terms[2].phase = 0.2;
        terms[3].kind = "gaussian"; terms[3].vector = {1, 0}; terms[3].width = 0.6;
        terms[4].kind = "expression";
        terms[4].expression = std::make_shared<const c::AnalyticExpression>(
            c::AnalyticExpression::parse("r^2*cos(v) - 0.5*exp(-v) + sqrt(r)", {"r", "v"}));
        const auto mixed = std::make_shared<const c::ExpansionDictionary>(2, terms);
        require(mixed->exactGradient() && !mixed->monomialTable(), "mixed dictionary flags");
        const auto phi = mixed->evaluate(q);
        require(near(phi[1], std::exp(-0.3 * 1.3 + 0.7 * 0.4)), "exponential term");
        require(near(phi[4], 1.69 * std::cos(0.4) - 0.5 * std::exp(-0.4) + std::sqrt(1.3)), "expression term");
        const auto exact = mixed->gradient(q), numeric = finiteGradient(*mixed, q);
        for (std::size_t k = 0; k < exact.size(); ++k) require(near(exact[k], numeric[k], 1e-6), "mixed gradient");
        bool refused = false;
        try { (void)c::AnalyticExpression::parse("r + w", {"r", "v"}); } catch (const std::invalid_argument&) { refused = true; }
        require(refused, "unknown variables are refused");

        // A K-ROM with the mixed dictionary survives the archive.
        std::vector<std::complex<double>> coefficients{{1, 0.5}, {-0.2, 0.1}, {0.3, -0.4}, {0.1, 0}, {0, 0.2},
                                                       {1, -0.5}, {-0.2, -0.1}, {0.3, 0.4}, {0.1, 0}, {0, -0.2}};
        c::EigenfunctionFitResult bank{c::FunctionExpansion(mixed, coefficients, c::FunctionDomain::physicalState(2)), c::Spectrum::fromContinuousRates({{-0.1, 1.0}, {-0.1, -1.0}}), {}};
        c::SystemConfiguration duffing;
        duffing.identifier = "duffing"; duffing.preset = "double_well_reference";
        const c::KoopmanModel model(bank, duffing);
        require(model.eigenfunctionRepresentation() == "expansion", "representation name");
        const auto path = std::filesystem::temp_directory_path()
            / ("dynsyslab-expansion-" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()) + ".npz");
        c::saveKoopmanModel(path, model, "{}");
        const auto loaded = c::loadKoopmanModel(path);
        std::filesystem::remove(path);
        const auto before = model.evaluate(q), after = loaded.evaluate(q);
        for (std::size_t j = 0; j < 2; ++j) require(std::abs(before[j] - after[j]) < 1e-12, "mixed K-ROM round trip");
        std::complex<double> expected{};
        for (std::size_t k = 0; k < 5; ++k) expected += coefficients[k] * phi[k];
        require(std::abs(before[0] - expected) < 1e-12, "expansion is the coefficient-weighted dictionary");
        // A monomial table gives the bits of multiplying every power out, in value and gradient.
        c::PolynomialDictionary table{2, {}, {0.3, -0.1}, {1.7, 0.9}};
        std::vector<std::complex<double>> weights;
        for (std::size_t a = 0; a <= 12; ++a) for (std::size_t b = 0; a + b <= 12; ++b) {
            table.exponents.insert(table.exponents.end(), {a, b});
            weights.emplace_back(std::cos(double(a + 3 * b)), std::sin(double(2 * a + b)));
        }
        const double z[2]{(q[0] - table.center[0]) / table.scale[0], (q[1] - table.center[1]) / table.scale[1]};
        const auto power = [&](std::size_t axis, std::size_t n) { double v = 1; while (n--) v *= z[axis]; return v; };
        std::complex<double> value{}, slope[2]{};
        for (std::size_t k = 0; k < weights.size(); ++k) {
            const std::size_t n[2]{table.exponents[2 * k], table.exponents[2 * k + 1]};
            value += weights[k] * (power(0, n[0]) * power(1, n[1]));
            if (n[0]) slope[0] += weights[k] * (double(n[0]) / table.scale[0] * power(0, n[0] - 1) * power(1, n[1]));
            if (n[1]) slope[1] += weights[k] * (double(n[1]) / table.scale[1] * power(0, n[0]) * power(1, n[1] - 1));
        }
        const auto dictionary = c::ExpansionDictionary::monomials(table);
        require(dictionary.combine(weights.data(), q) == value, "polynomial value");
        const auto gradient = dictionary.combineGradient(weights.data(), q);
        require(gradient[0] == slope[0] && gradient[1] == slope[1], "polynomial gradient");
        // Evaluating a whole bank in one pass (values and gradients, repeated columns, three and four coordinates, every
        // product basis) gives the sums term by term.
        for (const std::string kind : {"monomial", "chebyshev", "hermite", "laguerre"})
            for (const std::size_t d : {std::size_t{1}, std::size_t{2}, std::size_t{4}}) {
                std::vector<c::DictionaryTerm> products;
                for (std::size_t a = 0; a <= 9; ++a)
                    for (std::size_t b = 0; b + a <= 9 && (d > 1 || !b); ++b)
                        for (std::size_t e = 0; e < (d > 2 ? 2u : 1u); ++e) {
                            c::DictionaryTerm term;
                            term.kind = kind;
                            term.orders = d == 1 ? std::vector<std::size_t>{a}
                                : d == 2 ? std::vector<std::size_t>{b, a} : std::vector<std::size_t>{e, a, 1 - e, b};
                            term.center.assign(d, 0.2); term.scale.assign(d, 1.4);
                            products.push_back(std::move(term));
                        }
                const auto count = products.size();
                const auto basis = std::make_shared<const c::ExpansionDictionary>(d, products);
                std::vector<std::complex<double>> bank3(3 * count);
                for (std::size_t k = 0; k < count; ++k) {
                    bank3[k] = {std::sin(1.0 + double(k)), k % 3 ? std::cos(double(k)) : 0.0};
                    bank3[count + k] = std::conj(bank3[k]);
                    bank3[2 * count + k] = -bank3[k].real();
                }
                const c::FunctionExpansion functions(basis, bank3, [&] { c::FunctionDomain q4; q4.dimension = d; return q4; }());
                const double at[]{0.7, -0.4, 1.1, 0.9};
                std::vector<std::complex<double>> values, partials;
                functions.evaluate(at, values, partials);
                const auto alone = functions.evaluate(at);
                for (std::size_t r = 0; r < 3; ++r) {
                    const auto v = basis->combine(bank3.data() + r * count, at);
                    const auto g = basis->combineGradient(bank3.data() + r * count, at);
                    require(std::abs(values[r] - v) < 1e-10 * (1 + std::abs(v)) && std::abs(alone[r] - v) < 1e-10 * (1 + std::abs(v)),
                            "one-pass values of a product bank");
                    for (std::size_t axis = 0; axis < d; ++axis)
                        require(std::abs(partials[r * d + axis] - g[axis]) < 1e-9 * (1 + std::abs(g[axis])), "one-pass gradients of a product bank");
                }
            }
        std::cout << "eigenfunction expansion tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
