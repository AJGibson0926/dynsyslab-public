#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/ControlRegression.hpp>
#include <dynsyslab/core/EigenfunctionMeasures.hpp>
#include <dynsyslab/core/EigenfunctionProducts.hpp>
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/KoopmanValidation.hpp>
#include <dynsyslab/core/KromScreening.hpp>
#include <dynsyslab/core/LQR.hpp>

#include <cmath>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>

namespace {

dynsyslab::core::KoopmanModel velocityModel() {
    auto fit = dynsyslab::core::polynomialEigenfunctions(2, {0, 1}, {{1.0, 0.0}},
        dynsyslab::core::Spectrum::fromContinuousRates({{-1.0, 0.0}}), {0.0, 0.0}, {1.0, 1.0});
    dynsyslab::core::SystemConfiguration system;
    system.identifier = "duffing"; system.preset = "double_well_reference";
    return {std::move(fit), std::move(system)};
}

dynsyslab::core::KoopmanModel energyCoordinateModel() {
    auto domain=dynsyslab::core::FunctionDomain::fromCatalog({"total_energy"},1);
    domain.physicalStateDimension=2;
    auto fit=dynsyslab::core::polynomialEigenfunctions(1,{1},{{1.0,0.0}},
        dynsyslab::core::Spectrum::fromContinuousRates({{-1.0,0.0}}),{0.0},{1.0},std::move(domain));
    dynsyslab::core::SystemConfiguration system;
    system.identifier="duffing"; system.preset="double_well_reference";
    return {std::move(fit),std::move(system)};
}

dynsyslab::core::KoopmanModel screeningModel() {
    auto fit=dynsyslab::core::polynomialEigenfunctions(2,{0,0,1,0,0,1},
        {{0.0,0.0},{0.0,0.0},{1.0,0.0},{0.0,0.0},{1.0,0.0},{0.0,0.0}},
        dynsyslab::core::Spectrum::fromContinuousRates({{-1.0,0.0},{-2.0,0.0}}),{0.0,0.0},{1.0,1.0});
    dynsyslab::core::SystemConfiguration system;
    system.identifier="duffing";system.preset="double_well_reference";
    return {std::move(fit),std::move(system)};
}

void close(double actual, double expected, double tolerance, const char* message) {
    if (std::abs(actual - expected) > tolerance) throw std::runtime_error(message);
}

void approximateControlMapLoading() {
    namespace core=dynsyslab::core;
    const auto root=std::filesystem::temp_directory_path()
        / "dynsyslab-native-control-map-test";
    std::filesystem::remove_all(root); std::filesystem::create_directories(root);
    // One complex mode psi = x + i y on the plane, eigenvalue -0.5 + i.
    core::PolynomialDictionary monomials{2,{1,0,0,1},{0.0,0.0},{1.0,1.0}};
    core::KoopmanModel imported(core::FunctionExpansion(std::move(monomials),{{1.0,0.0},{0.0,1.0}},
        core::FunctionDomain::physicalState(2)),core::Spectrum::fromContinuousRates({{-0.5,1.0}}),1);
    const double point[]{0.25,-0.5};
    const auto psi=imported.evaluate(point);
    close(psi[0].real(),0.25,1e-12,"polynomial KROM real evaluation");
    close(psi[0].imag(),-0.5,1e-12,"polynomial KROM imaginary evaluation");

    const auto mapsPath=root/"legacy-control-maps.npz";
    core::NpzRecord maps;
    maps.arrays["evaluation_0_matrix"]=core::NpyArray::fromComplex(
        {1,1},{{0.2,0.3}});
    maps.arrays["evaluation_1_operators"]=core::NpyArray::fromComplex(
        {1,1,1},{{0.1,0.0}});
    maps.arrays["evaluation_1_offsets"]=core::NpyArray::fromComplex(
        {1,1},{{0.2,0.3}});
    maps.arrays["evaluation_1_conjugate_operators"]=core::NpyArray::fromComplex(
        {1,1,1},{{0.0,0.1}});
    core::writeNpzAtomic(mapsPath,maps);
    imported.setControlMap("constant",core::loadApproximateControlMap(
        mapsPath,"evaluation_0",1,1));
    imported.setControlMap("bilinear",core::loadApproximateControlMap(
        mapsPath,"evaluation_1",1,1));
    const auto constant=imported.controlMapSplit(point,"constant");
    close(constant[0],0.2,1e-12,"legacy constant control map real");
    close(constant[1],0.3,1e-12,"legacy constant control map imaginary");
    const auto bilinear=imported.controlMapSplit(point,"bilinear");
    if (bilinear.size()!=2 || !std::isfinite(bilinear[0])
        || !std::isfinite(bilinear[1]))
        throw std::runtime_error("legacy bilinear control map evaluation");
    std::filesystem::remove_all(root);
}

void selfContainedArchiveRoundTrip() {
    namespace core=dynsyslab::core;
    const auto root=std::filesystem::temp_directory_path()
        / "dynsyslab-native-self-contained-krom-test";
    std::filesystem::remove_all(root); std::filesystem::create_directories(root);
    const auto path=root/"independent-krom.npz";
    auto model=velocityModel();
    core::ConstantControlMap constant{{{2.0,0.5}},1,1,"round-trip test"};
    constant.discreteMatrix={{0.2,0.05}};constant.sampleTime=0.1;
    model.setControlMap("constant",std::move(constant));
    model.setReconstruction("state",{{{1.0,0.0},{0.0,1.0}},2,1,0.0,0.0,0.0});
    core::saveKoopmanModel(path,model,R"({"label":"Independent KROM"})");
    const auto metadata=core::json::parse(core::readNpz(path).metadataJson());
    if (metadata.at("system_configuration").at("identifier").string()!="duffing"
        || metadata.at("krom_mode_count").number()!=1.0)
        throw std::runtime_error("self-contained KROM system metadata");
    const auto loaded=core::loadKoopmanModel(path);
    if (loaded.systemConfiguration().identifier!="duffing"
        || loaded.systemConfiguration().parameters.empty()
        || !loaded.hasControlMap("constant") || !loaded.hasReconstruction("state"))
        throw std::runtime_error("self-contained KROM round trip");
    const auto& restored=std::get<core::ConstantControlMap>(
        loaded.storedControlMap("constant"));
    if(restored.discreteMatrix.size()!=1||restored.sampleTime!=0.1)
        throw std::runtime_error("constant control map time-domain evidence round trip");
    std::filesystem::remove_all(root);
}

void scatteredArchiveStoresOneValueArray() {
    namespace core=dynsyslab::core;
    const auto root=std::filesystem::temp_directory_path()
        / "dynsyslab-native-scattered-krom-deduplication-test";
    std::filesystem::remove_all(root);std::filesystem::create_directories(root);
    const auto path=root/"scattered-krom.npz";
    core::InterpolationData fit;
    fit.trainingStates={-1.0,0.0,0.0,0.5,1.0,0.0};
    fit.trainingValues={{-1.0,0.0},{0.0,0.5},{1.0,0.0}};
    fit.samples=3;fit.stateDimension=2;fit.neighbors=2;
    core::SystemConfiguration system;
    system.identifier="duffing";system.preset="double_well_reference";
    core::saveKoopmanModel(path,core::KoopmanModel(std::move(fit),core::Spectrum::fromContinuousRates({{-0.5,0.25}}),std::move(system)));
    // One krom: the sampled values are stored once, as its samples; the interpolation keeps its points.
    const auto archive=core::readNpz(path);
    if(!archive.contains("eigenfunction_values")||!archive.contains("interpolation_points")
        ||archive.contains("training_eigenfunction_values")||std::filesystem::exists(root/"scattered-krom.eigenfunctions.npz"))
        throw std::runtime_error("scattered KROM duplicated its sampled value array");
    const auto loaded=core::loadKoopmanModel(path);
    const double state[]{0.0,0.5};
    const auto value=loaded.evaluate(state);
    if(value.size()!=1||std::abs(value.front()-std::complex<double>{0.0,0.5})>1e-12)
        throw std::runtime_error("deduplicated scattered KROM did not round trip");
    std::filesystem::remove_all(root);
}

void semigroupValidation() {
    auto fit=dynsyslab::core::polynomialEigenfunctions(2,{0,0},{{1.0,0.0}},
        dynsyslab::core::Spectrum::fromContinuousRates({{0.0,0.0}}),{0.0,0.0},{1.0,1.0});
    dynsyslab::core::SystemConfiguration configuration;
    configuration.identifier="duffing"; configuration.preset="double_well_reference";
    dynsyslab::core::KoopmanModel model(std::move(fit),std::move(configuration));
    const std::vector<double> time{0.0,0.1,0.25,0.5};
    const std::vector<double> states{-1.0,0.0,-0.8,0.2,0.1,-0.4,1.2,0.0};
    const auto result=dynsyslab::core::validateKoopmanSemigroup(
        model,time,states,4,2,{0.1,0.25},{-1.0,-0.5},{1.0,0.5});
    if(result.modes.size()!=1||result.modes[0].horizons.size()!=2
        ||result.outsideTrainingSamples!=1)
        throw std::runtime_error("Koopman semigroup validation shape");
    close(result.modes[0].oneStep.relativeL2,0.0,1e-14,
          "constant eigenfunction one-step error");
    close(result.modes[0].anchoredLongTerm.relativeL2,0.0,1e-14,
          "constant eigenfunction anchored error");
    close(result.modes[0].generator.relativeL2,0.0,1e-14,
          "constant eigenfunction generator error");
    if(result.modes[0].oneStepChangeDefined)
        throw std::runtime_error("constant observable has no nonzero change normalization");
    const auto wrong=dynsyslab::core::KoopmanModel::fromPolynomialCoefficients(
        model.systemConfiguration(),2,{1,0},{{1.,0.}},{{0.,0.}});
    const auto changes=dynsyslab::core::validateKoopmanSemigroup(wrong,
        {0.,.1,.2},{1.,0.,2.,0.,4.,0.},3,2,{.1});
    close(changes.modes[0].oneStepChangeRelativeL2,1.,1e-14,
        "identity prediction error equals actual change for wrong constant-rate mode");
    const auto exact=dynsyslab::core::KoopmanModel::fromPolynomialCoefficients(
        model.systemConfiguration(),2,{1,0},{{1.,0.}},{{std::log(2.)/.1,0.}});
    const auto perfect=dynsyslab::core::validateKoopmanSemigroup(exact,
        {0.,.1,.2},{1.,0.,2.,0.,4.,0.},3,2,{.1});
    close(perfect.modes[0].oneStepChangeRelativeL2,0.,1e-14,"exact exponential change-relative error");
}

// KLQR adapters on a scalar KROM psi = x0 (lambda = -1), constant B = 1, readout "state".
void klqrIntegralAndPidAdapters() {
    namespace core = dynsyslab::core;
    core::SystemConfiguration system;
    system.identifier = "duffing"; system.preset = "double_well_reference";
    auto build = [&] {
        auto model = std::make_shared<core::KoopmanModel>(core::KoopmanModel::fromPolynomialCoefficients(
            system, 2, {1, 0}, {{1.0, 0.0}}, {{-1.0, 0.0}}));
        core::KoopmanModes state{{{1.0, 0.0}, {0.0, 0.0}}, 2, 1};
        state.offset = {0.0, 0.0};
        model->setReconstruction("state", state);
        model->setControlMap("constant", core::ConstantControlMap{{{1.0, 0.0}}, 1, 1, "adapter test"});
        return model;
    };
    const auto target = [](double) { return std::vector<double>{1.0, 0.0}; };
    core::LiftedOutputChannel channel{{1.0}, {0.0}, {0}};
    core::KoopmanLQRController plain(build(), {10.0}, {1.0}, target, "constant");
    core::KoopmanLQRController integral(build(), {10.0}, {1.0}, target, "constant");
    integral.setIntegralAction({channel, {10.0}, {}});
    core::KoopmanPIDCorrection pid{channel, {0.0}, {2.0}, {0.0}};
    core::KoopmanLQRController corrected(build(), {10.0}, {1.0}, target, "constant");
    corrected.setPIDCorrection(pid);
    if (!integral.stateful() || !corrected.stateful() || plain.stateful())
        throw std::runtime_error("KLQR augmentation flags");
    // Plant psi' = -psi + u + d (an input disturbance the KROM does not know).
    const double d = 0.5, dt = 1e-3;
    double a = 0.0, b = 0.0, c = 0.0;
    for (int k = 0; k < 40000; ++k) {
        const double t = k * dt;
        const double ua = plain.valueFromLifted(t, {{a, 0.0}}).front();
        const double ub = integral.valueFromLifted(t, {{b, 0.0}}).front();
        const double uc = corrected.valueFromLifted(t, {{c, 0.0}}).front();
        a += dt * (-a + ua + d); b += dt * (-b + ub + d); c += dt * (-c + uc + d);
    }
    if (std::abs(a - 1.0) < 0.05) throw std::runtime_error("plain KLQR should keep an offset");
    close(b, 1.0, 1e-5, "KLQR integral action removes the offset");
    close(c, 1.0, 1e-5, "KLQR PID correction removes the offset");
    if (integral.lastSolution().gain.size() != 2) throw std::runtime_error("LQI gain on the augmented KROM");
}

}  // namespace

// Products of eigenfunctions are eigenfunctions with summed rates: values, rates, exact input map and readout of the K-ROM.
void eigenfunctionProducts() {
    namespace c = dynsyslab::core;
    dynsyslab::core::SystemConfiguration system;
    system.identifier = "duffing"; system.preset = "double_well_reference";
    c::KoopmanModel parent(c::polynomialEigenfunctions(2, {1, 0, 0, 1, 2, 0}, {{0, 0}, {1, 0.5}, {0.5, 0}, {1, 0}, {0, 0}, {0, 0}},
        c::Spectrum::fromContinuousRates({{-1.0, 2.0}, {-0.5, 0.0}}), {0.1, -0.2}, {2.0, 0.5}), system);
    parent.setReconstruction("state", {{{1, 0}, {2, 0}}, 1, 2, 0.0, 0.0, 0.0});
    const auto child = c::extractWithProducts(parent, {1}, {{1, 2}, {3, 0}});
    const double point[]{0.7, -0.4};
    const auto p = parent.evaluate(point), q = child.evaluate(point);
    const auto gradient = parent.exactControlMap(point), mapped = child.exactControlMap(point);
    close(std::abs(q.at(0) - p[1]), 0, 1e-12, "the kept pair");
    close(std::abs(q.at(1) - p[0] * p[1] * p[1]), 0, 1e-12, "psi_0 psi_1^2");
    close(std::abs(q.at(2) - p[0] * p[0] * p[0]), 0, 1e-12, "psi_0^3");
    close(std::abs(mapped.at(2) - 3.0 * p[0] * p[0] * gradient[0]), 0, 1e-11, "the product rule gives the input map");
    const auto& rates = child.spectrum().continuousRates();
    close(std::abs(rates[1] - std::complex<double>(-2.0, 2.0)), 0, 1e-14, "rates add");
    const auto ids = child.spectrum().modeIds();
    if (ids[0] != 1 || ids[1] != 2 || ids[2] != 3) throw std::runtime_error("the kept pair keeps its id, products get new ones");
    close(std::abs(child.reconstruction("state").matrix[0] - 2.0), 0, 1e-14, "the readout of the kept pair");
    close(std::abs(child.reconstruction("state").matrix[2]), 0, 1e-14, "a product adds nothing to the readout");
    bool refused = false;
    try { (void)c::extractWithProducts(parent, {}, {{0, 0}}); } catch (const std::invalid_argument&) { refused = true; }
    if (!refused) throw std::runtime_error("the constant function is no pair to extract");
}

// The measures of grad psi, against their definitions by hand, on a pair of an arbitrary linear psi = (a, b) . (x, v).
void eigenfunctionMeasures() {
    namespace c = dynsyslab::core;
    using Z = std::complex<double>;
    c::SystemConfiguration system;
    system.identifier = "duffing"; system.preset = "double_well_reference";
    const Z a(1.2, 0.5), b(0.5, -0.8), rate(-0.3, 2.0);
    const c::KoopmanModel model(c::polynomialEigenfunctions(2, {1, 0, 0, 1}, {a, {1, 0}, b, {0, 0}}, c::Spectrum::fromContinuousRates({rate, {-0.5, 0.0}}), {0, 0}, {1, 1}), system);
    const double x[]{0.7, -0.4};
    const auto psi = model.evaluate(x);
    const auto J = model.stateJacobian(x);
    const c::EigenfunctionMeasures measures(model, {0.7, -0.4});
    for (const auto& m : measures.measures()) if (!m.available) throw std::runtime_error(m.id + ": " + m.reason);
    const std::vector<c::EigenfunctionFactors> members{{{0, 1}}, {{1, 1}}, {{0, 2}}};
    const auto at = [&](const char* id, std::size_t k) { return measures.evaluate(id, members, x).at(k); };
    close(at("gradient", 0), std::sqrt(std::norm(J[0]) + std::norm(J[1])), 1e-12, "|grad psi|");
    close(at("gradient", 2), 2 * std::abs(psi[0]) * at("gradient", 0), 1e-12, "the product rule");
    close(at("input", 0), std::abs(model.exactControlMap(x)[0]), 1e-12, "|grad psi . B|");
    close(at("alignment", 0), std::abs(J[1]) / at("gradient", 0), 1e-12, "B is along the velocity");
    close(at("alignment", 1), 0, 1e-12, "the second pair is the position, out of the input's reach");
    const Z chi = J[0] / J[1];
    close(at("slow_rate", 0), chi.real() + (std::abs(rate) + 0.3) / 2.0 * chi.imag(), 1e-12, "the slow rate of TRACKING_PREDICTION statement 4");
    if (!std::isnan(at("slow_rate", 1)) || !std::isnan(at("fold", 1))) throw std::runtime_error("a real pair has no slow rate and no fold");
    close(at("fold", 0), 2 * (J[0].real() * J[1].imag() - J[0].imag() * J[1].real()) / (std::norm(J[0]) + std::norm(J[1])), 1e-12, "the determinant");
    const auto plant = c::createSystem(system);
    double f[2];
    plant->rhsWithInput(0, x, 0, f);
    close(at("feedforward", 0), std::abs((J[0] * f[0] + J[1] * f[1] - rate * psi[0]) / model.exactControlMap(x)[0]), 1e-12, "the defect in input units");
    // Without the equations the derivative is still known, what needs B or f is not.
    const c::KoopmanModel data(c::polynomialEigenfunctions(2, {1, 0, 0, 1}, {a, {1, 0}, b, {0, 0}}, c::Spectrum::fromContinuousRates({rate, {-0.5, 0.0}}), {0, 0}, {1, 1}), {});
    for (const auto& m : c::EigenfunctionMeasures(data, {0.7, -0.4}).measures())
        if (m.available != (m.id == "value" || m.id == "gradient" || m.id == "fold") || m.available == !m.reason.empty())
            throw std::runtime_error("availability of " + m.id + " without equations");
}

int main() {
    try {
        eigenfunctionMeasures();
        eigenfunctionProducts();
        klqrIntegralAndPidAdapters();
        auto model = velocityModel(); const double point[]{0.25, -0.5};
        approximateControlMapLoading();
        selfContainedArchiveRoundTrip();
        scatteredArchiveStoresOneValueArray();
        semigroupValidation();
        close(model.evaluate(point)[0].real(), -0.5, 1e-12, "eigenfunction evaluation");
        close(model.exactControlMap(point)[0].real(), 1.0, 1e-12, "exact B_psi");
        auto energy=energyCoordinateModel();
        close(energy.evaluate(point)[0].real(),
              0.5*point[1]*point[1]-0.5*point[0]*point[0]+0.25*std::pow(point[0],4),
              1e-12,"observable-coordinate eigenfunction");
        close(energy.exactControlMap(point)[0].real(),point[1],1e-12,
              "observable-coordinate B_psi chain rule");
        energy.setReconstruction("energy",{{{1.0,0.0}},1,1,0.0,0.0,0.0});
        close(energy.reconstruct("energy",point)[0].real(),energy.evaluate(point)[0].real(),
              1e-12,"KROM observable reconstruction");
        const std::vector<double> samples{-1,-1, 0,0, 1,1, 0.5,-0.5};
        const auto constant = dynsyslab::core::fitConstantExactControlMap(model, samples, 4);
        close(constant.representation.matrix[0].real(), 1.0, 1e-12, "constant exact fit");
        const std::size_t controlledSamples=8;
        const double step=0.1,transition=std::exp(-step),integral=1.0-transition;
        std::vector<double> controlledTime,controlledStates;
        double velocity=0.3;
        for(std::size_t index=0;index<controlledSamples;++index){
            controlledTime.push_back(index*step);controlledStates.push_back(0.0);
            controlledStates.push_back(velocity);velocity=transition*velocity+integral*2.0;
        }
        dynsyslab::core::TimeSeriesRecord controlled;
        controlled.inputs=dynsyslab::core::TimeSeries(
            std::vector<double>(controlledTime.begin(),controlledTime.end()-1),
            std::vector<double>(controlledSamples-1,2.0),1);
        controlled.inputsOnIntervals=true;
        controlled.series=dynsyslab::core::TimeSeries(std::move(controlledTime),std::move(controlledStates),2);
        auto system=dynsyslab::core::createSystem(model.systemConfiguration());
        const auto multistep=dynsyslab::core::fitConstantControlMultistepOutput(
            model,controlled,system->observableCatalog().at("state_1"),
            {{{1.0,0.0}},1,1,0.0,0.0,0.0});
        close(multistep.representation.matrix[0].real(),1.0,1e-10,
              "multistep continuous control fit");
        close(multistep.representation.discreteMatrix[0].real(),integral,1e-10,
              "multistep discrete control fit");
        close(multistep.representation.sampleTime,step,1e-14,
              "multistep sample time");
        model.setControlMap("constant", constant.representation);
        const auto bilinear = dynsyslab::core::fitBilinearExactControlMap(model, samples, 4);
        model.setControlMap("bilinear", bilinear.representation);
        const auto errors = dynsyslab::core::evaluateControlMapError2D(
            model, "bilinear", -1, 1, -1, 1, 7, 7);
        if (errors.absoluteMaximum > 1e-10) throw std::runtime_error("bilinear error grid");
        const auto candidates=dynsyslab::core::rankKromControlCandidates(
            screeningModel(),{0.0,0.0},{0.0,1.0},{2,20,3,2});
        if(candidates.size()!=3||candidates.front().modeIndices!=std::vector<std::size_t>{0}
            ||candidates.front().minimumExactInputAuthority<=0.0)
            throw std::runtime_error("native KROM candidate screening");
        const auto reduced = model.extract({0});
        if (!reduced.hasControlMap("constant") || !reduced.hasControlMap("bilinear"))
            throw std::runtime_error("sub-KROM control map inheritance");
        const auto care = dynsyslab::core::solveContinuousLQR(
            {0.0}, {1.0}, {1.0}, {1.0}, 1, 1);
        close(care.riccati[0], 1.0, 1e-10, "scalar CARE");
        close(care.gain[0], 1.0, 1e-10, "scalar LQR gain");
        auto shared = std::make_shared<dynsyslab::core::KoopmanModel>(std::move(model));
        {   // Feedforward from a fitted map: a target in the K-ROM's coordinates gives what the same target in the state gives.
            using Space = dynsyslab::core::KoopmanTargetSpace;
            const auto moving = [](double t) { return std::vector<double>{std::sin(t), std::cos(t)}; };
            const double here[]{0.3, 0.2};
            std::vector<double> weight(shared->splitDimension() * shared->splitDimension());
            for (std::size_t i = 0; i < shared->splitDimension(); ++i) weight[i * shared->splitDimension() + i] = 1.0;
            dynsyslab::core::KoopmanLQRController state(shared, weight, {1.0}, moving, "constant"),
                measured(shared, weight, {1.0}, moving, "constant", Space::observableCoordinates),
                exact(shared, weight, {1.0}, moving, "exact", Space::observableCoordinates);
            const double before = measured.valueFromCoordinates(0.7, here)[0];
            state.setFeedforward(true); measured.setFeedforward(true);
            close(state.value(0.7, here)[0], measured.valueFromCoordinates(0.7, here)[0], 1e-7, "feedforward in measured coordinates");
            if (std::abs(measured.valueFromCoordinates(0.7, here)[0] - before) < 1e-3) throw std::runtime_error("feedforward adds nothing");
            bool refused = false;
            try { exact.setFeedforward(true); } catch (const std::invalid_argument&) { refused = true; }
            if (!refused) throw std::runtime_error("exact-map feedforward needs the state");
        }
        dynsyslab::core::KoopmanLQRController controller(shared, {1.0}, {1.0},
            [](double) { return std::vector<double>{0.0, 0.0}; }, "exact");
        const auto input = controller.value(0.0, point);
        if (input.size() != 1 || !std::isfinite(input[0])) throw std::runtime_error("KLQR value");
        dynsyslab::core::KoopmanMPCController mpc(shared,{1.0},{1.0},
            [](double) { return std::vector<double>{0.0,0.0}; },12,0.01,"exact");
        const auto mpcInput=mpc.value(0.0,point);
        if (mpcInput.size()!=1||!std::isfinite(mpcInput[0])||mpc.lastGain().size()!=1)
            throw std::runtime_error("Koopman MPC value");
        std::cout << "dynsyslab_koopman_control_tests: PASS\n"; return 0;
    } catch (const std::exception& error) {
        std::cerr << "dynsyslab_koopman_control_tests: FAIL: " << error.what() << '\n'; return 1;
    }
}
