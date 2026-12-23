// Post-processing methods that derive a new K-ROM archive from an existing one.
//
// krom_recenter  {"target_state":[...], "equilibrium_tolerance":0.05}: psi_new(x) = psi(x) - psi(x*), by exact
//   re-expansion of the polynomial eigenfunctions about x* (in their own coordinates) with the constant dropped.
//   psi - c is an eigenfunction only where lambda c = 0, as at an equilibrium x*, where exact eigenfunctions of
//   nonzero rate vanish (Mauroy, Mezic & Moehlis, Physica D 261, 2013). x* must be an equilibrium of the bound
//   system, or |psi(x*)| of every mode with a nonzero rate at most equilibrium_tolerance times its size.
//   Readout intercepts absorb the constant, h0' = h0 + C psi(x*), and so do bilinear input maps,
//   b0' = b0 + sum_i B_i c_i; constant maps are unchanged. Residuals and the compressed operator describe the
//   old functions and are dropped.
// krom_readout   {"readouts":[{"name":N,"kind":"lifted_split"}]}: adds a named linear readout.
//   lifted_split is the real split of the lifted state, [Re psi_1, Im psi_1, Re psi_2, ...], each mode with its
//   conjugate partner psi_p = ratio conj(psi) (KoopmanModel::splitModes); an unpaired complex mode is refused.
//   {"name":N,"kind":"fit","observable":catalog name (default N),"states":...,"intercept":"rest"|true|false,"ridge":1e-10}
//   fits the system's observable as h(x) ~= h0 + C psi(x) by least squares over states the plant visits
//   (KromReadoutStates.hpp): an echo readout for a K-ROM of exact eigenfunctions, so that KLQE can measure it.
//   "rest" (the default when every eigenfunction vanishes at the rest state x*) fixes h0 = h(x*), so a settled
//   estimate decodes to the rest state exactly; true fits h0 freely, false sets it to zero.
#include <dynsyslab/core/LongPath.hpp>
#include "PostprocessInternal.hpp"
#include "JobDefaults.hpp"
#include "KromReadoutStates.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/Reconstruction.hpp>
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <map>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace {

namespace c = dynsyslab::core;
using Complex = std::complex<double>;

double binomial(std::int64_t n, std::int64_t k) {
    double out = 1.0;
    for (std::int64_t j = 1; j <= k; ++j) out = out * static_cast<double>(n - k + j) / static_cast<double>(j);
    return std::round(out);
}

// Complex-by-real product written as (a + ib)(w + 0i).
Complex timesReal(const Complex& a, double w) {
    return {a.real() * w - a.imag() * 0.0, a.real() * 0.0 + a.imag() * w};
}

// Writes an edited K-ROM (a child of `source` when `model` was loaded from it, else a whole krom),
// stamped as made by this edit from `source`.
std::filesystem::path publish(const c::KoopmanModel& model, const std::filesystem::path& source, const std::filesystem::path& root,
                              const char* folder, const char* suffix, json::Value provenance, const std::string& label) {
    auto metadata = json::parse(c::readNpz(source).metadataJson());
    // A new object, made by this edit from `source`: what described the step that made the source goes.
    for (const char* key : {"data_object", "timing", "reconstruction_quality", "validated", "refit_reconstructions",
                            "mode_selection_report", "input_map"})
        metadata.object().erase(key);
    metadata.object()["extraction_algorithm"] = json::Value(
        metadata.at("extraction_algorithm").string(metadata.at("method").string()));
    metadata.object()["method"] = json::Value(folder);
    metadata.object()["label"] = json::Value(label);
    metadata.object()["source_krom"] = json::Value(source.generic_u8string());
    metadata.object()["krom_edit"] = std::move(provenance);
    auto record = c::makeKoopmanArchive(model, json::dump(metadata));
    stampDataObject(record, c::object_kind::krom, folder, {source});
    const auto directory = kindFolder(root, c::object_kind::krom);
    std::filesystem::create_directories(dynsyslab::core::extendedLengthPath(directory));
    const auto path = unusedArchivePath(directory, source.stem().u8string() + suffix + timestamp());
    c::writeNpzAtomicNew(path, record);
    return path;
}

// The input maps of `from` for psi - c: constant maps keep their values, bilinear ones absorb the constant.
void carryMaps(const c::KoopmanModel& from, c::KoopmanModel& to, const std::vector<Complex>& constant) {
    if (!from.additiveInputMatrix().empty()) to.setAdditiveInputMatrix(from.additiveInputMatrix());
    for (const auto& item : from.controlMaps()) {
        auto map = item.second;
        if (auto* bilinear = std::get_if<c::BilinearControlMap>(&map)) {
            const auto m = bilinear->modes;
            for (std::size_t input = 0; input < bilinear->inputs; ++input)
                for (std::size_t row = 0; row < m; ++row)
                    for (std::size_t column = 0; column < m; ++column) {
                        const auto at = (input * m + row) * m + column;
                        auto& offset = bilinear->offsets[row * bilinear->inputs + input];
                        offset += bilinear->operators[at] * constant[column];
                        if (!bilinear->conjugateOperators.empty())
                            offset += bilinear->conjugateOperators[at] * std::conj(constant[column]);
                    }
        }
        std::visit([](auto& value) { value.modelIdentity.clear(); value.provenance += "; recentred eigenfunctions"; }, map);
        to.setControlMap(item.first, std::move(map));
    }
    for (const auto& item : from.discreteInputMaps()) {
        auto map = item.second;
        map.modelIdentity.clear();
        to.setDiscreteInputMap(item.first, std::move(map));
    }
}

// Is x* (in the eigenfunctions' coordinates) an equilibrium of the bound system?
bool systemEquilibrium(const c::KoopmanModel& model, const std::vector<double>& target) {
    if (!model.hasPhysicalSystem() || !model.coordinates().isPhysicalState()) return false;
    const auto system = c::createSystem(model.systemConfiguration());
    std::vector<double> velocity(target.size());
    system->rhs(0.0, target.data(), velocity.data());
    double speed = 0.0, size = 1.0;
    for (const double v : velocity) speed = std::max(speed, std::abs(v));
    for (const double v : target) size = std::max(size, std::abs(v));
    return speed <= 1e-6 * size;
}

}  // namespace

std::filesystem::path runKromRecenter(const std::vector<std::filesystem::path>& sources, const json::Value& settings,
                                      const std::filesystem::path& root, const std::string& label) {
    if (sources.size() != 1) throw std::invalid_argument("krom_recenter takes one K-ROM source");
    const auto model = c::loadKoopmanModel(sources.front());
    if (model.scatteredEigenfunctions() || !model.expansion().monomial())
        throw std::invalid_argument("krom_recenter needs a polynomial K-ROM");
    std::vector<double> target;
    for (const auto& value : settings.at("target_state").array()) target.push_back(value.number());
    const auto& polynomial = model.expansion();
    const auto& table = polynomial.monomialTable();
    const auto& center = table.center;
    const auto& scale = table.scale;
    const auto dimension = center.size();
    if (target.size() != dimension) throw std::invalid_argument("krom_recenter: target_state dimension differs from the K-ROM");
    const auto modes = model.liftedDimension(), features = polynomial.dictionary().size();
    const auto& coefficients = polynomial.coefficients();
    std::vector<std::int64_t> exponents;
    for (const auto value : table.exponents) exponents.push_back(std::int64_t(value));
    std::vector<double> shift(dimension);
    for (std::size_t k = 0; k < dimension; ++k) shift[k] = (target[k] - center[k]) / scale[k];
    std::map<std::vector<std::int64_t>, std::size_t> index;
    for (std::size_t i = 0; i < features; ++i)
        index[std::vector<std::int64_t>(exponents.begin() + std::ptrdiff_t(i * dimension),
                                        exponents.begin() + std::ptrdiff_t((i + 1) * dimension))] = i;
    std::vector<Complex> updated(coefficients.size()), constant(modes);
    for (std::size_t i = 0; i < features; ++i) {
        const std::vector<std::int64_t> power(exponents.begin() + std::ptrdiff_t(i * dimension),
                                              exponents.begin() + std::ptrdiff_t((i + 1) * dimension));
        std::vector<std::int64_t> lower(dimension, 0);
        while (true) {  // every monomial below this one in each variable
            double weight = 1.0;
            for (std::size_t k = 0; k < dimension; ++k) weight = weight * binomial(power[k], lower[k]);
            for (std::size_t k = 0; k < dimension; ++k)
                weight = weight * std::pow(shift[k], static_cast<double>(power[k] - lower[k]));
            const bool isConstant = std::all_of(lower.begin(), lower.end(), [](std::int64_t v) { return v == 0; });
            if (isConstant) {
                for (std::size_t m = 0; m < modes; ++m) constant[m] += timesReal(coefficients[m * features + i], weight);
            } else {
                const auto found = index.find(lower);
                if (found == index.end()) throw std::invalid_argument("krom_recenter: the exponent set is not downward closed");
                for (std::size_t m = 0; m < modes; ++m)
                    updated[m * features + found->second] += timesReal(coefficients[m * features + i], weight);
            }
            std::size_t digit = dimension;
            while (digit > 0) {
                --digit;
                if (lower[digit] < power[digit]) { ++lower[digit]; break; }
                lower[digit] = 0;
                if (digit == 0) { digit = dimension + 1; break; }
            }
            if (digit > dimension) break;
        }
    }
    // Where psi(x*) is not (nearly) zero, psi - psi(x*) obeys z' = lambda z + lambda c, which no K-ROM states.
    const double tolerance = settings.at("equilibrium_tolerance").number(jobDefault("krom-editing.equilibrium_tolerance"));
    if (!systemEquilibrium(model, target)) {
        const auto& values = model.spectrum().values();
        const bool discrete = model.spectrum().domain() == c::EigenvalueDomain::discreteTime;
        for (std::size_t m = 0; m < modes; ++m) {
            const auto drift = discrete ? std::abs(values[m] - 1.0) : std::abs(values[m]);
            if (drift <= 1e-12) continue;  // a conserved function may be shifted
            double size = 0.0;             // the function's coefficient size on the normalized monomials
            for (std::size_t i = 0; i < features; ++i) size += std::norm(coefficients[m * features + i]);
            if (std::abs(constant[m]) > tolerance * std::sqrt(size))
                throw std::invalid_argument("krom_recenter: target_state is not an equilibrium (|psi(x*)| of mode " + std::to_string(m)
                    + " is " + std::to_string(std::abs(constant[m])) + "), so psi - psi(x*) is not an eigenfunction there; "
                    "raise equilibrium_tolerance to accept it");
        }
    }
    // The re-expanded eigenfunctions (a new eigenfunctions object); readout intercepts absorb psi(x*).
    c::PolynomialDictionary recentred{dimension, table.exponents, target, scale};
    c::FunctionExpansion functions(std::move(recentred), std::move(updated), polynomial.coordinates());
    const bool moved = std::any_of(constant.begin(), constant.end(), [](Complex value) { return value != Complex{}; });
    auto spectrum = model.spectrum();
    if (moved) {
        spectrum.setResiduals({}, "", "");
        spectrum.setCompression(nullptr);
    }
    c::KoopmanModel edited = model.hasPhysicalSystem()
        ? c::KoopmanModel(c::EigenfunctionFitResult{std::move(functions), std::move(spectrum), {}}, model.systemConfiguration())
        : c::KoopmanModel(c::EigenfunctionFitResult{std::move(functions), std::move(spectrum), {}}, model.inputDimension());
    for (const auto& ref : model.datasetReferences()) edited.addDatasetReference(ref);
    carryMaps(model, edited, constant);
    for (const auto& item : model.reconstructions()) {
        auto readout = item.second;
        if (readout.modes != modes) throw std::invalid_argument("krom_recenter: readout width differs from the mode count");
        if (readout.offset.empty()) readout.offset.assign(readout.outputs, 0.0);
        for (std::size_t r = 0; r < readout.outputs; ++r) {
            Complex sum{};
            for (std::size_t k = 0; k < modes; ++k) sum += readout.matrix[r * modes + k] * constant[k];
            readout.offset[r] += sum.real();
        }
        edited.setReconstruction(item.first, std::move(readout));
    }
    json::Value::Array removed, star;
    for (const auto& value : constant) removed.push_back(json::Value(json::Value::Array{json::Value(value.real()), json::Value(value.imag())}));
    for (const double value : target) star.emplace_back(value);
    return publish(edited, sources.front(), root, "krom_recenter", "__recentred__",
                   json::Value(json::Value::Object{{"operation", json::Value("krom_recenter")},
                       {"target_state", json::Value(std::move(star))}, {"psi_at_target_removed", json::Value(std::move(removed))}}), label);
}

std::filesystem::path runKromReadout(const std::vector<std::filesystem::path>& sources, const json::Value& settings,
                                     const std::filesystem::path& root, const std::string& label) {
    if (sources.size() != 1) throw std::invalid_argument("krom_readout takes one K-ROM source");
    const auto& requested = settings.at("readouts").array();
    if (requested.empty()) throw std::invalid_argument("krom_readout lists no readouts");
    auto model = c::loadKoopmanModel(sources.front());  // the same eigenfunctions; only readouts are added
    const auto& eigenvalues = model.spectrum().values();
    const auto m = eigenvalues.size();
    json::Value::Array fits;
    for (const auto& readout : requested) {
        const auto name = readout.at("name").string();
        if (name.empty() || name.find('\n') != std::string::npos) throw std::invalid_argument("krom_readout needs a single-line name");
        if (model.hasReconstruction(name)) throw std::invalid_argument("krom_readout: readout already exists: " + name);
        if (readout.at("kind").string() == "fit") {  // h(x) ~= h0 + C psi(x) over states the plant visits
            const auto states = readoutStates(readout.at("states"), model);
            const auto observable = c::createSystem(model.systemConfiguration())->observableCatalog().at(readout.at("observable").string(name));
            const auto rest = c::createSystem(model.systemConfiguration())->controlledInitialState();
            const auto& choice = readout.at("intercept");
            bool through = std::holds_alternative<std::string>(choice.storage()) && choice.string() == "rest";
            if (choice.isNull()) {   // through the rest state when the eigenfunctions vanish there
                double largest = 0.0;
                for (const auto& value : model.evaluate(rest.data())) largest = std::max(largest, std::abs(value));
                through = largest < 1e-9;
            }
            const double ridge = readout.at("ridge").number(jobDefault("krom-editing.ridge"));
            auto fitted = through ? c::fitObservableReconstructionThrough(model, states.values, states.samples, observable, rest, ridge)
                : c::fitObservableReconstruction(model, states.values, states.samples, observable, ridge, choice.boolean(true));
            fits.emplace_back(json::Value::Object{{"name", json::Value(name)}, {"states", states.evidence},
                {"intercept", json::Value(through ? "rest" : choice.boolean(true) ? "fitted" : "none")},
                {"relative_residual", json::Value(fitted.relativeResidual)}, {"residual_rms", json::Value(fitted.residualRms)}});
            model.setReconstruction(name, std::move(fitted));
            continue;
        }
        if (readout.at("kind").string() != "lifted_split")
            throw std::invalid_argument("krom_readout: unknown readout kind: " + readout.at("kind").string());
        const double relative = readout.at("pair_relative_tolerance").number(jobDefault("krom-editing.pair_relative_tolerance"));
        const double absolute = readout.at("pair_absolute_tolerance").number(jobDefault("krom-editing.pair_absolute_tolerance"));
        std::vector<Complex> rows(2 * m * m);
        // conj(psi_k) as `weight` times the pair's other mode.
        const auto write = [&](std::size_t k, std::size_t partner, Complex weight) {
            auto* re = &rows[2 * k * m];
            auto* im = &rows[(2 * k + 1) * m];
            re[k] = 0.5; im[k] = Complex(-0.0, -0.5);
            re[partner] = 0.5 * weight; im[partner] = Complex(0.0, 0.5) * weight;
        };
        for (const auto& block : model.splitModes()) {
            if (block.real) {  // psi = phase z: Re psi = Re(phase) z, Im psi = Im(phase) z
                rows[2 * block.mode * m + block.mode] = block.phase.real() * std::conj(block.phase);
                rows[(2 * block.mode + 1) * m + block.mode] = block.phase.imag() * std::conj(block.phase);
                continue;
            }
            const auto wanted = std::conj(eigenvalues[block.mode]);
            if (!block.partner || std::abs(eigenvalues[*block.partner] - wanted) > absolute + relative * std::abs(wanted))
                throw std::invalid_argument("krom_readout lifted_split: complex mode " + std::to_string(block.mode)
                    + " has no conjugate partner in this K-ROM, so Re psi and Im psi are not linear readouts of it");
            const bool unit = block.ratio == Complex(1.0, 0.0);
            write(block.mode, *block.partner, unit ? block.ratio : 1.0 / block.ratio);
            write(*block.partner, block.mode, unit ? block.ratio : std::conj(block.ratio));
        }
        c::KoopmanModes lifted{std::move(rows), 2 * m, m, 0.0, 0.0, 0.0};
        lifted.offset.assign(2 * m, 0.0);
        model.setReconstruction(name, std::move(lifted));
    }
    return publish(model, sources.front(), root, "krom_readout", "__readout__",
                   json::Value(json::Value::Object{{"operation", json::Value("krom_readout")}, {"readouts", settings.at("readouts")},
                       {"fits", json::Value(std::move(fits))}}), label);
}

}  // namespace dynsyslab::workflow::postprocess_detail
