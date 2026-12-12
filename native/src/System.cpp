#include <dynsyslab/core/System.hpp>
#include <dynsyslab/core/SystemLabels.hpp>
#include <dynsyslab/core/Extension.hpp>

#include "SystemSupport.hpp"
#include "DynamicalKnowledgeInternal.hpp"

#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <mutex>

namespace dynsyslab::core {
namespace {

std::mutex& providerMutex() {
    static std::mutex value;
    return value;
}

std::vector<SystemCatalogProvider>& catalogProviders() {
    static std::vector<SystemCatalogProvider> value;
    return value;
}

}  // namespace

namespace {
void requirePositiveScale(double value, const char* name) {
    if (!std::isfinite(value) || value <= 0.0)
        throw std::invalid_argument(std::string(name) + " must be finite and positive");
}
}  // namespace

double CoordinateScaling::physicalTime(double modelTimeValue) const {
    requirePositiveScale(secondsPerModelTime, "secondsPerModelTime");
    return modelTimeValue * secondsPerModelTime;
}

double CoordinateScaling::modelTime(double physicalTimeValue) const {
    requirePositiveScale(secondsPerModelTime, "secondsPerModelTime");
    return physicalTimeValue / secondsPerModelTime;
}

double CoordinateScaling::physicalInput(double modelInputValue) const {
    requirePositiveScale(physicalInputPerModelInput, "physicalInputPerModelInput");
    return modelInputValue * physicalInputPerModelInput;
}

double CoordinateScaling::modelInput(double physicalInputValue) const {
    requirePositiveScale(physicalInputPerModelInput, "physicalInputPerModelInput");
    return physicalInputValue / physicalInputPerModelInput;
}

CoordinateScaling ODESystem::coordinates() const {
    CoordinateScaling result = configuration().coordinateScaling;
    if (descriptor().preferredCoordinates == "dimensionless") {
        if (result.modelTimeUnits == "system time") result.modelTimeUnits = "dimensionless time";
        if (result.modelInputUnits == "system input")
            result.modelInputUnits = "dimensionless system input";
    } else {
        if (result.modelTimeUnits == "system time") result.modelTimeUnits = "s";
        result.physicalTimeAvailable = true;
    }
    requirePositiveScale(result.secondsPerModelTime, "secondsPerModelTime");
    requirePositiveScale(result.physicalInputPerModelInput,
                         "physicalInputPerModelInput");
    return result;
}

double ODESystem::configuredInput(double time) const {
    const auto driver = configuration().driver;
    if (driver.amplitude == 0.0) return 0.0;
    const auto scaling = coordinates();
    const double physical = driver.value(scaling.physicalTimeAvailable ? scaling.physicalTime(time) : time);
    return scaling.physicalInputAvailable ? scaling.modelInput(physical) : physical;
}

std::vector<double> ODESystem::jacobianWithInput(double time, const double* state, double input) const {
    auto result = jacobian(time, state);
    const double shift = input - configuredInput(time);
    if (shift == 0.0) return result;
    // jacobian() differentiates f(x) + c(t) B(x) with the configured input c(t); the integrated field is
    // f(x) + u B(x), so add (u - c(t)) dB/dx. Central differences; a state-independent B adds zero.
    const std::size_t n = descriptor().stateDimension;
    if (result.size() != n * n) throw std::runtime_error("system Jacobian shape mismatch");
    std::vector<double> x(state, state + n);
    for (std::size_t j = 0; j < n; ++j) {
        const double h = 1.0e-6 * (1.0 + std::abs(x[j]));
        x[j] = state[j] + h; const auto up = inputMatrix(x.data());
        x[j] = state[j] - h; const auto down = inputMatrix(x.data());
        x[j] = state[j];
        if (up.size() < n || down.size() < n) throw std::runtime_error("system input matrix shape mismatch");
        const std::size_t inputs = up.size() / n;   // rhsWithInput drives the first input column
        for (std::size_t i = 0; i < n; ++i)
            result[i * n + j] += shift * (up[i * inputs] - down[i * inputs]) / (2.0 * h);
    }
    return result;
}

ObservableCatalog ODESystem::observableCatalog() const {
    const auto& description = descriptor();
    std::vector<std::string> names = description.stateNames;
    std::vector<std::string> labels = description.stateLabels;
    if (names.size() != description.stateDimension) {
        names.resize(description.stateDimension);
        for (std::size_t index = 0; index < names.size(); ++index)
            if (names[index].empty()) names[index] = "state_" + std::to_string(index);
    }
    if (labels.size() != description.stateDimension) labels = names;
    std::vector<Observable> result;
    result.reserve(description.stateDimension + 1);
    for (std::size_t index = 0; index < description.stateDimension; ++index)
        result.push_back(Observable::stateComponent(description.stateDimension, index,
            names[index], labels[index], description.preferredCoordinates));
    result.push_back(Observable::identity(description.stateDimension, names, labels,
                                          description.preferredCoordinates));
    auto extras = modelObservables();
    result.insert(result.end(), std::make_move_iterator(extras.begin()),
                  std::make_move_iterator(extras.end()));
    auto aliases = observableAliases();
    for (std::size_t index = 0; index < names.size(); ++index) {
        aliases.emplace("x[" + std::to_string(index) + "]", names[index]);
        aliases.emplace("state_" + std::to_string(index), names[index]);
    }
    return {std::move(result), std::move(aliases), observableCoordinatePresets(), description.observableTimeDerivatives};
}

double SinusoidalDriver::value(double time) const {
    constexpr double pi = 3.141592653589793238462643383279502884;
    return amplitude * std::cos(2.0 * pi * frequencyHz * time + phaseRadians);
}

const std::vector<SystemDescriptor>& systemCatalog() {
    static const std::vector<SystemDescriptor> systems = [] {
        const auto shortNames = [](std::vector<SystemDescriptor> catalog) {   // titles' short names
            for (auto& d : catalog) {
                if (d.identifier == "rpe") d.shortLabel = "RPE";
                if (d.identifier == "rayleigh-plesset-dimensional-baseline") d.shortLabel = "RPE (dimensional)";
            }
            return catalog;
        };
        std::vector<SystemDescriptor> catalog{
        {"harmonic_oscillator", "Harmonic oscillator", 2, "dimensional", {"position", "velocity"},
         {"x", "dx/dt"}, {{"undamped", "Undamped"}, {"damped", "Damped"}}},
        {"rpe", "Rayleigh-Plesset", 2, "dimensionless", {"radius", "radial_velocity"},
         {"r = R/R0", "dr/dtau"}, {{"air_water_0c", "Air in water at 0 C"},
         {"air_water_20c", "Air in water at 20 C"}, {"air_water_37c", "Air in water at 37 C"},
         {"air_saline_37c", "Air in saline at 37 C"}, {"air_blood_37c", "Air in blood at 37 C"},
         {"air_glycerol_20c", "Air in glycerol at 20 C"},
         {"air_glycerol_water_50pct_20c", "Air in 50% glycerol-water at 20 C"},
         {"air_silicone_oil_100cst_25c", "Air in 100 cSt silicone oil at 25 C"},
         {"co2_water_20c", "CO2 in water at 20 C"}, {"co2_honey_25c", "CO2 in honey at 25 C"}}},
        // The frozen dimensional baseline: the RPE model integrated in SI units
        // (SystemsRPEBaseline.cpp).
        {"rayleigh-plesset-dimensional-baseline", "Rayleigh-Plesset (dimensional baseline)", 2,
         "dimensional", {"radius", "radial_velocity"}, {"R [m]", "dR/dt [m/s]"},
         {{"air_water_20c", "Air in water at 20 C"}}},
        {"duffing", "Duffing", 2, "dimensionless", {"position", "velocity"},
         {"x", "dx/dt"}, {{"double_well_reference", "Canonical double well"},
         {"hardening_single_well", "Hardening single well"},
         {"gibson_undamped_klqr_2022", "Undamped KLQR benchmark"},
         {"gibson_undamped_vdp_tracking_2022", "Undamped tracking benchmark"},
         {"gibson_damped_stabilization_2022", "Damped stabilization benchmark"},
         {"korda_mezic_optimal_2020", "Koopman MPC benchmark"}}},
        {"triple_well_duffing", "Triple-well Duffing", 2, "dimensionless", {"position", "velocity"},
         {"x_1", "x_2 = dx_1/dt"}, {{"conservative_chain", "Conservative three-well chain"},
         {"left_libration", "Left well"}, {"right_libration", "Right well"},
         {"exterior_orbit", "Exterior orbit"}, {"equal_depth_wells", "Equal-depth wells"}}},
        {"three_leaf_hamiltonian_clover", "Three-leaf Hamiltonian clover", 2, "dimensionless",
         {"x_1", "x_2"}, {"x_1", "x_2"}, {{"right_leaf", "Right leaf"},
         {"upper_left_leaf", "Upper-left leaf"}, {"lower_left_leaf", "Lower-left leaf"},
         {"exterior_orbit", "Exterior orbit"}, {"separatrix", "Homoclinic petal"}}},
        {"morse_oscillator", "Morse oscillator", 2, "dimensionless", {"position","momentum"}, {"q","p"}, {{"regular_bounded","Bound Morse orbit"}}},
        {"isotonic_oscillator", "Isotonic oscillator", 2, "dimensionless", {"position","momentum"}, {"q","p"}, {{"regular_bounded","Positive isochronous orbit"}}},
        {"poschl_teller", "Attractive Poeschl-Teller oscillator", 2, "dimensionless", {"position","momentum"}, {"q","p"}, {{"regular_bounded","Bound hyperbolic potential orbit"}}},
        {"cosh_oscillator", "Cosh oscillator (Toda relative coordinate)", 2, "dimensionless", {"position","momentum"}, {"q","p"}, {{"regular_bounded","Bound elliptic orbit"}}},
        {"radial_twist", "Hamiltonian radial twist oscillator", 2, "dimensionless", {"position","momentum"}, {"q","p"}, {{"regular_bounded","Amplitude-dependent rotation"}}},
        {"kepler_planar", "Planar Kepler problem", 4, "dimensionless", {"q_1","q_2","p_1","p_2"}, {"q_1","q_2","p_1","p_2"}, {{"regular_bounded","Bound noncollision ellipse"}}},
        {"euler_top", "Free Euler top", 3, "dimensionless", {"M_1","M_2","M_3"}, {"M_1","M_2","M_3"}, {{"regular_bounded","Regular momentum orbit"}}},
        {"coupled_duffing_hamiltonian", "Coupled Hamiltonian Duffing pair", 4, "dimensionless", {"q_1","q_2","p_1","p_2"}, {"q_1","q_2","p_1","p_2"}, {{"regular_bounded","Separable pair at zero coupling"}}},
        {"marmottant", "Marmottant", 2, "dimensionless", {"radius", "radial_velocity"},
         {"r", "dr/dtau"}, {{"matlab_cleanup_linear", "Cleanup-suite linear shell"},
         {"matlab_cleanup_long", "Cleanup-suite long response"}}},
        {"reddy_szeri", "Reddy-Szeri", 12, "dimensionless",
         {"radius","radial_velocity","translation","translation_velocity",
          "shape_2","shape_2_velocity","shape_3","shape_3_velocity",
          "shape_4","shape_4_velocity","shape_5","shape_5_velocity"},
         {"r = R/R0","dr/dtau","x/R0","dx/dtau","a2","da2/dtau",
          "a3","da3/dtau","a4","da4/dtau","a5","da5/dtau"},
         {{"matlab_cleanup_reference", "Cleanup-suite reference"},
         {"matlab_cleanup_control", "Cleanup-suite control case"}}},
        {"liu", "Liu (coated, viscous shape modes)", 14, "dimensionless",
         {"radius","radial_velocity","shape_2","shape_2_velocity","tangential_2","tangential_2_velocity",
          "shape_3","shape_3_velocity","tangential_3","tangential_3_velocity",
          "shape_4","shape_4_velocity","tangential_4","tangential_4_velocity"},
         {"r = R/R0","dr/dtau","a2/R0","da2/dtau","b2/R0","db2/dtau","a3/R0","da3/dtau","b3/R0","db3/dtau",
          "a4/R0","da4/dtau","b4/R0","db4/dtau"},
         {{"liu_wang_2016_case_a", "Liu & Wang (2016) Table II case (a)"}}},
        {"van_der_pol", "Van der Pol", 2, "dimensional", {"position", "velocity"},
         {"x", "dx/dt"}, {{"weakly_nonlinear", "Weakly nonlinear"},
         {"relaxation_oscillation", "Relaxation oscillation"}}},
        {"quadratic_saddle_node", "Quadratic saddle-node unfolding", 1, "dimensionless",
         {"state"}, {"x"}, {{"exact_fold", "Exact quadratic fold"}}},
        {"cubic_bifurcation", "Cubic bifurcation unfolding", 1, "dimensionless",
         {"state"}, {"x"}, {{"symmetric_pitchfork", "Reflection-symmetric pitchfork"},
         {"imperfect_pitchfork", "Imperfect pitchfork / cusp slice"}}},
        {"radial_limit_cycle", "Radial attracting limit cycle", 2, "dimensionless",
         {"x", "y"}, {"x", "y"}, {{"unit_cycle", "Exact unit attracting cycle"}}},
        {"rossler", "Rossler", 3, "dimensional", {"x", "y", "z"}, {"x", "y", "z"},
         {{"classic_chaos", "Classic chaos"}, {"common_alternative", "Common alternative"},
         {"brunton_shavok_2021", "HAVOK reference"}, {"funnel_chaos_2021", "Funnel chaos"},
         {"b045_chaos_2013", "b=0.45 reference"}}},
        {"lorenz", "Lorenz", 3, "dimensional", {"x", "y", "z"}, {"x", "y", "z"},
         {{"lorenz_1963", "Lorenz 1963"}, {"arbabi_mezic_hdmd_2017", "HDMD reference"},
         {"near_classic_transition", "Near transition"}}},
        {"chua", "Chua circuit", 3, "dimensional", {"x", "y", "z"}, {"x", "y", "z"},
         {{"canonical_double_scroll", "Canonical double scroll"},
         {"double_scroll_seed_left", "Left-lobe seed"}}},
        {"henon_heiles", "Henon-Heiles", 4, "dimensional", {"q_1", "q_2", "p_1", "p_2"}, {"q_1", "q_2", "p_1", "p_2"},
         {{"low_energy", "Low energy"}, {"near_escape_energy", "Near escape energy"}}},
        {"hindmarsh_rose", "Hindmarsh-Rose", 3, "dimensional", {"x", "y", "z"},
         {"x", "y", "z"}, {{"canonical_bursting", "Canonical bursting"},
         {"standard_spiking", "Standard spiking"}}},
        {"hodgkin_huxley", "Hodgkin-Huxley", 4, "dimensional", {"V", "m", "h", "n"},
         {"V", "m", "h", "n"}, {{"squid_axon_rest", "Squid axon rest"},
         {"tonic_firing_10", "Tonic firing at input 10"}}},
        {"fput", "FPUT", 32, "dimensional", {}, {}, {{"alpha_fput_32", "Alpha FPUT"},
         {"beta_fput_32", "Beta FPUT"}}},
        {"toda_lattice", "Toda lattice", 6, "dimensionless",
         {"q_1","q_2","q_3","p_1","p_2","p_3"}, {"q_1","q_2","q_3","p_1","p_2","p_3"},
         {{"periodic","Periodic chain"},{"open","Open chain"}}},
        {"kuramoto", "Kuramoto", 16, "dimensional", {}, {}, {{"weak_coupling", "Weak coupling"},
         {"synchronizing", "Synchronizing coupling"}}},
        {"nonlinear_pendulum", "Nonlinear pendulum", 2, "dimensional", {"angle", "velocity"},
         {R"(\theta)", R"(\frac{d\theta}{dt})"}, {{"earth_small_angle", "Earth small angle"},
         {"large_angle_low_damping", "Large angle, low damping"},
         {"driven_damped", "Driven damped"}, {"holmes_chaotic", "Holmes chaotic"}}},
        {"double_pendulum", "Double pendulum", 4, "dimensional", {"angle_1", "velocity_1", "angle_2", "velocity_2"},
         {R"(\theta_1)", R"(\frac{d\theta_1}{dt})", R"(\theta_2)", R"(\frac{d\theta_2}{dt})"},
         {{"equal_arm_demo", "Equal-arm demonstration"},
         {"classic_chaotic_release", "Classic chaotic release"},
         {"unequal_lab_rig", "Unequal laboratory rig"}}},
        {"spring_coupled_pendulums", "Spring-coupled pendulums", 4, "dimensional",
         {"angle_1", "velocity_1", "angle_2", "velocity_2"},
         {R"(\theta_1)", R"(\frac{d\theta_1}{dt})", R"(\theta_2)", R"(\frac{d\theta_2}{dt})"},
         {{"symmetric_weak_coupling", "Symmetric weak coupling"},
         {"strong_nonlinear_coupling", "Strong nonlinear coupling"},
         {"detuned_energy_exchange", "Detuned energy exchange"}}},
        {"quadratic_triangular", "Quadratic triangular Koopman benchmark", 2, "dimensionless",
         {"x_1", "x_2"}, {"x_1", "x_2"},
         {{"gradient_closed_reference", "Exact gradient closure: a=-1, b=-3, c=1"},
          {"brunton_2016", "Brunton quadratic example: a=-0.05, b=-1, c=1"},
          {"kaiser_2021", "Kaiser quadratic example: a=-0.1, b=-1, c=1"},
          {"infinite_closure_saddle", "Nonlinear saddle with an infinite derivative extension"}}},
        };
        for (auto& descriptor : catalog) {
            auto& rates=descriptor.observableTimeDerivatives;
            const auto& id=descriptor.identifier;
            if (id=="quadratic_triangular") {
                rates["x_1"]={"x_1_dot",true};
                rates["x_2"]={"x_2_dot",true};
                rates["eta"]={"eta_dot",true};
            }
            if (id=="harmonic_oscillator" || id=="duffing" || id=="van_der_pol")
                rates["position"]={"velocity",false};
            if (id=="nonlinear_pendulum") rates["angle"]={"velocity",false};
            if (id=="double_pendulum" || id=="spring_coupled_pendulums") {
                rates["state_0"]={"state_1",false};
                rates["state_2"]={"state_3",false};
            }
            if (id=="duffing") rates["velocity"]={"force",true};
            if (id=="triple_well_duffing") {
                rates["position"]={"velocity",false};
                rates["velocity"]={"force",true};
                rates["total_energy"]={"energy_dot",true};
                rates["position_squared"]={"position_squared_dot",false};
            }
            if (id=="three_leaf_hamiltonian_clover") {
                rates["x_1"]={"x_1_dot",false};
                rates["x_2"]={"x_2_dot",true};
                rates["total_energy"]={"energy_dot",true};
                rates["radius_squared"]={"radius_squared_dot",true};
            }
            if (id=="rpe" || id=="marmottant" || id=="reddy_szeri" || id=="liu")
                rates["radius"]={"radial_velocity",false};
            if (id=="rpe") {
                rates["far_field_acoustic_echo"]={"far_field_acoustic_echo_dot",true};
                rates["far_field_acoustic_echo_dot"]={"far_field_acoustic_echo_ddot",true};
            }
            if (id=="liu") {
                for (int n=2;n<=4;++n) {
                    const auto k=std::to_string(n);
                    rates["shape_"+k]={"shape_"+k+"_velocity",false};
                    rates["tangential_"+k]={"tangential_"+k+"_velocity",false};
                }
            }
            if (id=="reddy_szeri") {
                for (int n=2;n<=5;++n) {
                    const auto shape="shape_"+std::to_string(n);
                    rates[shape]={shape+"_velocity",false};
                }
            }
            descriptor.research.papers = detail::builtInResearchPapers(descriptor.identifier);
            detail::attachPresetMetadata(descriptor);
            if (descriptor.identifier == "kuramoto")
                descriptor.stateLabels = systemStateLabels(descriptor, descriptor.stateDimension);
        }
        return shortNames(std::move(catalog));
    }();
    return systems;
}

std::vector<SystemDescriptor> availableSystems() {
    std::vector<SystemDescriptor> result = systemCatalog();
    {
        std::lock_guard<std::mutex> lock(providerMutex());
        for (const auto provider : catalogProviders()) {
            auto supplied = provider();
            result.insert(result.end(), std::make_move_iterator(supplied.begin()),
                          std::make_move_iterator(supplied.end()));
        }
    }
    auto extensionSystems = ExtensionRegistry::instance().systems();
    result.insert(result.end(), std::make_move_iterator(extensionSystems.begin()),
                  std::make_move_iterator(extensionSystems.end()));
    std::sort(result.begin(), result.end(), [](const auto& left, const auto& right) {
        return left.identifier < right.identifier;
    });
    const auto duplicate = std::adjacent_find(result.begin(), result.end(),
        [](const auto& left, const auto& right) {
            return left.identifier == right.identifier;
        });
    if (duplicate != result.end())
        throw std::runtime_error("duplicate system identifier: " + duplicate->identifier);
    return result;
}

void registerSystemCatalogProvider(SystemCatalogProvider provider) {
    if (!provider) throw std::invalid_argument("system catalog provider is null");
    std::lock_guard<std::mutex> lock(providerMutex());
    if (std::find(catalogProviders().begin(), catalogProviders().end(), provider)
        == catalogProviders().end())
        catalogProviders().push_back(provider);
}

std::unique_ptr<ODESystem> createSystem(const SystemConfiguration& configuration) {
    SystemConfiguration resolved = configuration;
    if (resolved.equationsVersion.empty())
        resolved.equationsVersion = "dynsyslab." + resolved.identifier + (resolved.identifier == "reddy_szeri" ? "/2" : "/1");
    using Factory = std::unique_ptr<ODESystem> (*)(const SystemConfiguration&);
    for (const Factory factory : {detail::makeBasicSystem, detail::makeMultiwellSystem, detail::makeIntegrableSystem, detail::makeTodaSystem, detail::makeMechanicalSystem,
                                  detail::makeBiologicalSystem, detail::makeBubbleSystem}) {
        if (auto system = factory(resolved)) return system;
    }
    if (auto system = ExtensionRegistry::instance().createSystem(resolved)) return system;
    throw std::invalid_argument("unsupported native system: " + configuration.identifier);
}

std::string equationsFingerprint(const SystemConfiguration& configuration) {
    std::ostringstream canonical;
    canonical << configuration.identifier << '\n' << configuration.preset << '\n'
              << configuration.equationsVersion << '\n';
    for (const auto& item : configuration.parameters) {
        canonical << item.first << '=' << std::setprecision(17) << item.second << ':';
        const auto unit = configuration.parameterUnits.find(item.first);
        if (unit != configuration.parameterUnits.end()) canonical << unit->second;
        canonical << '\n';
    }
    std::uint64_t hash = 1469598103934665603ull;
    for (const unsigned char item : canonical.str()) {
        hash ^= item;
        hash *= 1099511628211ull;
    }
    std::ostringstream result;
    result << std::hex << std::setw(16) << std::setfill('0') << hash;
    return result.str();
}

}  // namespace dynsyslab::core
