// The stage principal_eigenfunctions: any system with its equations as expressions, library coordinates when
// the catalogue has them, its evidence, its refusals, and the library's power series as a krom.
#include <dynsyslab/workflow/Postprocess.hpp>
#include <dynsyslab/workflow/Run.hpp>
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>

#include <chrono>
#include <cmath>
#include <complex>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace dynsyslab;
namespace json = core::json;
namespace {
using Complex = std::complex<double>;

void check(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }

std::filesystem::path stage(const std::filesystem::path& source, const std::string& name, const std::string& settings,
                            const std::filesystem::path& root) {
    auto job = json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"postprocess","label":"principal","methods":[{"name":")" + name
                           + "\",\"settings\":" + settings + "}]}");
    job.at("sources") = json::Value::Array{json::Value(source.generic_u8string())};
    return workflow::executePostprocess(job, root, {}).archives.front();
}

std::filesystem::path solve(const std::filesystem::path& root, const char* start, const char* controller = "") {
    return workflow::executeJob(json::parse(std::string(R"({"schema":"dynsyslab.compute-job/v1","kind":"solve",
        "system":{"name":"duffing","parameters":{"alpha":1,"beta":1,"delta":0.2}},
        "time":{"start":0,"stop":40,"output_step":0.02},
        "initial_conditions":{"mode":"explicit","count":1,"clusters":1,"values":[)") + start + R"(]},)" + controller + R"(
        "solver":{"method":"DOP853","rtol":1e-12,"atol":1e-14},"archive":{"enabled":true}})"), root).archives.front();
}
}  // namespace

int main() {
    std::filesystem::path root;
    try {
        root = std::filesystem::temp_directory_path()
             / ("dynsyslab-principal-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        std::filesystem::create_directories(root);
        const auto first = solve(root, "[1.3,0.0]"), other = solve(root, "[1.15,0.1]"), left = solve(root, "[-1.2,0.0]");
        const Complex lambda(-0.1, std::sqrt(2 - 0.01));
        const auto krom = stage(first, "principal_eigenfunctions",
            "{\"degree\":14,\"sample_stride\":2,\"additional_sources\":[\"" + other.generic_u8string() + "\"]}", root);
        const auto archive = core::readNpz(krom);
        const auto meta = json::parse(archive.metadataJson());
        const auto& fit = meta.at("principal_eigenfunctions");
        check(fit.at("coordinates").string() == "system-library" && fit.at("twist").boolean(false), "the library's coordinates and the twist");
        check(fit.at("held_out_relative_error").array().at(0).number() < 1e-4, "held-out error "
              + std::to_string(fit.at("held_out_relative_error").array().at(0).number()));
        const auto model = core::loadKoopmanModel(krom);
        check(std::abs(model.spectrum().continuousRates()[0] - lambda) < 1e-10, "the eigenvalue of the linearization");
        check(model.spectrum().residual(0) && model.spectrum().residual(0)->value < 1e-2, "the generator residual at the record");
        const double near[]{1.01, 0.02};
        const auto psi = model.evaluate(near);
        const auto series = core::loadKoopmanModel(stage(first, "eigenfunction_expansion",
            R"({"library":["principal_right","principal_right_conjugate"]})", root));
        check(std::abs(series.evaluate(near)[0] - psi[0]) < 1e-4 * std::abs(psi[0]), "the library's power series near the equilibrium");
        // KLQR on the principal eigenfunction: the feedforward keeps a reachable target, and the K-ROM's twist is used.
        const auto tracked = [&](const std::string& extra) {
            const auto run = workflow::executeJob(json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"solve",
                "system":{"name":"duffing","parameters":{"alpha":1,"beta":1,"delta":0.2}},
                "time":{"start":0,"stop":10,"output_step":0.01},
                "initial_conditions":{"mode":"explicit","count":1,"clusters":1,"values":[[1.0,0.14]]},
                "controller":{"kind":"klqr","settings":{"krom":")" + krom.generic_u8string() + R"(","Q":100,"R":1,"control_representation":"exact")" + extra + R"(},
                  "target":{"kind":"waveform","offset":[1,0],"amplitudes":[0.2],"angular_frequencies":[0.7],"phases_rad":[0]}},
                "solver":{"method":"RK45","rtol":1e-9,"atol":1e-11,"control_evaluation":"sampled","control_sample_time":0.002},"archive":{"enabled":true}})"), root).archives.front();
            const auto record = core::readNpz(run);
            const auto& x = record.at("values").doubles();
            const auto& r = record.at("control_target_values").doubles();
            double worst = 0;
            for (std::size_t k = 0; k < x.size(); k += 2) worst = std::max(worst, std::abs(x[k] - r[k]));
            return worst;
        };
        const double plain = tracked(""), ahead = tracked(",\"feedforward\":true"), both = tracked(",\"feedforward\":true,\"twist\":true"), untwisted = tracked(",\"twist\":true");
        check(plain > 5e-3 && ahead < 1e-3 && both < 1e-3 && untwisted < 0.1, "tracking errors " + std::to_string(plain) + " " + std::to_string(ahead)
              + " " + std::to_string(both) + " " + std::to_string(untwisted));
        // The same tracking runs, predicted.
        const auto foretold = [&](const std::string& extra, const std::string& onset = {}) {
            const auto out = stage(first, "tracking_prediction", "{\"controller\":{\"kind\":\"klqr\",\"settings\":{\"krom\":\"" + krom.generic_u8string()
                + R"(","Q":100,"R":1,"control_representation":"exact")" + extra + R"(},"target":{"kind":"waveform","offset":[1,0],"amplitudes":[0.2],"angular_frequencies":[0.7],"phases_rad":[0])" + onset + R"(}},
                "initial_state":[1.0,0.14],"time":{"start":0,"stop":10,"step":0.02},"settle":4,"tolerance":5)" + std::string(onset.empty() ? ",\"certificate_period\":8.975979010256552" : "") + "}", root);   // the period it finds by itself, given
            return json::parse(core::readNpz(out).metadataJson()).at("predictions").array().at(0);
        };
        const auto back = foretold(""), fed = foretold(",\"feedforward\":true");
        check(std::abs(back.at("first_order_error").number() / back.at("run_error").number() - 1) < 0.1 && back.at("growth_exponent").number() < -0.5
              && back.at("bound").number() >= 0.999 * back.at("run_error").number() && fed.at("run_error").number() < 0.2 * back.at("run_error").number()
              && fed.at("verdict").string() == "certified", "tracking prediction: " + json::dump(back) + json::dump(fed));
        // Statement 14: with the twist removed and the feedforward on this reachable target, the loop linearised along the target
        // gives the proof, with its Floquet multipliers; without feedforward the same loop is no longer inside its tube.
        {
            const auto proved = foretold(",\"feedforward\":true,\"twist\":true,\"loop_rate\":5");
            const auto& proof = proved.at("certificate");
            check(proof.at("applies").boolean(false) && proof.at("certified").boolean(false) && proof.at("nu_start").number() < proof.at("nu_start_allowed").number()
                  && proved.at("run_error").number() <= proof.at("error_bound").number() && proof.at("floquet_multipliers").array().size() == 2
                  && std::hypot(proof.at("floquet_multipliers").array().at(0).array().at(0).number(), proof.at("floquet_multipliers").array().at(0).array().at(1).number()) < 1
                  && proved.at("verdict").string() == "certified", "the twist-removed law's certificate: " + json::dump(proved));
            // The gain for the moving target decays faster than the one solved at each state, and has the same kind of proof.
            const auto moving = foretold(",\"feedforward\":true,\"twist\":true,\"loop_rate\":5,\"moving_target\":true");
            const auto& other = moving.at("certificate");
            check(other.at("applies").boolean(false) && other.at("certified").boolean(false) && moving.at("growth_exponent").number() < proved.at("growth_exponent").number()
                  && moving.at("run_error").number() < 5, "the gain for the moving target: " + json::dump(moving));
            std::string refusal;
            try { (void)foretold(",\"moving_target\":true,\"balanced_truncation\":{\"order\":1}"); } catch (const std::exception& error) { refusal = error.what(); }
            check(refusal.find("moving_target cannot be combined") != std::string::npos, "not with balanced_truncation: " + refusal);
            // A target that starts gently is not periodic, so it has no multipliers.
            const auto gentle = foretold(",\"feedforward\":true,\"twist\":true,\"loop_rate\":5", R"(,"ramp":{"duration":3,"from":"centre"})").at("certificate");
            check(gentle.at("applies").boolean(false) && gentle.at("floquet_multipliers").isNull(), "no period during a smooth onset: " + json::dump(gentle));
        }
        // The classical loop of the same controller at the equilibrium (a target of vanishing amplitude): the plant's open-loop poles are
        // the eigenvalue of the linearization, the loop is stable, and the feedback damps it further. With the continuous clock there is no hold delay (a sampled law adds half a sample).
        {
            const auto out = stage(first, "controller_loops", "{\"controller\":{\"kind\":\"klqr\",\"settings\":{\"krom\":\"" + krom.generic_u8string()
                + R"(","Q":100,"R":1,"control_representation":"exact","feedforward":true,"twist":true},"target":{"kind":"waveform","offset":[1,0],
                "amplitudes":[1e-9],"angular_frequencies":[0.7],"phases_rad":[0]}},"solver":{"method":"RK45","control_evaluation":"continuous_rhs"},
                "initial_state":[1.0,0.14],"times":[0]})", root);
            const auto loop = json::parse(core::readNpz(out).metadataJson()).at("loop_robustness").at("t0");
            double open = 0, closed = 0;
            for (const auto& p : loop.at("open_loop_poles").array()) {
                const Complex pole(p.array().at(0).number(), p.array().at(1).number());
                open = std::max(open, std::min(std::abs(pole - lambda), std::abs(pole - std::conj(lambda))));
            }
            for (const auto& p : loop.at("closed_loop_poles").array()) closed = std::min(closed, p.array().at(0).number());
            check(loop.at("open_loop_poles").array().size() == 2 && open < 1e-4, "the plant's poles at the equilibrium are the eigenvalue pair: " + json::dump(loop.at("open_loop_poles")));
            check(loop.at("closed_loop_stable").boolean(false) && closed < -0.1 && loop.at("input_delay").number() == 0,
                  "the principal-eigenfunction loop is stable and more damped: " + json::dump(loop.at("closed_loop_poles")));
        }
        // KPID: PID on the lifted error along the input. It tracks the same target, its loop is read along the target on a time
        // grid (with the integrator and filter states as poles), and the K-ROM itself is a source: no run is needed first.
        {
            const std::string target = R"("target":{"kind":"waveform","offset":[1,0],"amplitudes":[0.2],"angular_frequencies":[0.7],"phases_rad":[0]})";
            const std::string sampled = R"("solver":{"method":"RK45","rtol":1e-9,"atol":1e-11,"control_evaluation":"sampled","control_sample_time":0.002})";
            const auto block = [&](const std::string& kind, const std::string& terms) {
                return "\"controller\":{\"kind\":\"" + kind + "\",\"settings\":{\"krom\":\"" + krom.generic_u8string()
                    + "\",\"control_representation\":\"exact\"," + terms + "}," + target + "}";
            };
            const auto run = core::readNpz(workflow::executeJob(json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"solve",
                "system":{"name":"duffing","parameters":{"alpha":1,"beta":1,"delta":0.2}},"time":{"start":0,"stop":10,"output_step":0.01},
                "initial_conditions":{"mode":"explicit","count":1,"clusters":1,"values":[[1.0,0.14]]},)"
                + block("kpid", R"("Kp":10,"Ki":5,"Kd":0.05,"derivative_filter_time":0.01,"feedforward":true)") + "," + sampled + R"(,"archive":{"enabled":true}})"), root).archives.front());
            const auto& x = run.at("values").doubles();
            const auto& r = run.at("control_target_values").doubles();
            double late = 0;
            for (std::size_t k = x.size() / 2; k < x.size(); k += 2) late = std::max(late, std::abs(x[k] - r[k]));
            check(late < 2e-3, "KPID tracks the target, error " + std::to_string(late));
            const auto loops = [&](const std::string& controller) {
                return json::parse(core::readNpz(stage(krom, "controller_loops", "{" + controller + "," + sampled
                    + R"(,"initial_state":[1.0,0.14],"times":{"start":0,"stop":8,"count":5},"frequency_points":200})", root)).metadataJson()).at("loop_robustness");
            };
            const auto slowest = [](const json::Value& loop) {
                double value = -1e9;
                for (const auto& p : loop.at("closed_loop_poles").array()) value = std::max(value, p.array().at(0).number());
                return value;
            };
            const auto pid = loops(block("kpid", R"("Kp":10,"Ki":5,"Kd":0.05,"derivative_filter_time":0.01)"));
            // The integral of the position error needs the state read back from psi: a fitted readout.
            const auto readable = stage(first, "observable_reconstruction", "{\"krom\":\"" + krom.generic_u8string() + R"(","observable":"state","ridge":0,"intercept":true})", root);
            const auto integral = loops("\"controller\":{\"kind\":\"klqr\",\"settings\":{\"krom\":\"" + readable.generic_u8string() + R"(","control_representation":"exact",)" + R"("Q":100,"R":1,"integral_action":{"reconstruction":"state","components":[0],"penalty":50}},)" + target + "}");
            const auto state = loops(block("klqr", R"("Q":100,"R":1)"));
            for (int k = 0; k < 5; ++k) {
                const auto& a = pid.at("t" + std::to_string(k));
                const double t = a.at("time").number(), xd = 1 + 0.2 * std::sin(0.7 * t), wave = 1 + 0.2 * std::cos(0.7 * t);
                const double position = a.at("state").array().at(0).number();
                check(std::abs(t - 2 * k) < 1e-12 && std::min(std::abs(position - xd), std::abs(position - wave)) < 1e-9, "each loop records its time and target state");
                // sigma = B^+ D psi (dx, dv) = dv + k dx with k = Re<psi_v, psi_x> / |psi_v|^2, so for the Duffing equation every pole solves
                // s^2 + 0.2 s + 3 x^2 - 1 + C(s) (s + k) = 0, C the PID transfer function times the
                // half-sample delay e^{-s T / 2} of the hold. At high gain one tends to -k: where k < 0
                // the frozen loop is unstable however large the gains.
                const double at[]{position, a.at("state").array().at(1).number()}, h = 1e-5;
                const auto slope = [&](int axis) {
                    double up[]{at[0], at[1]}, down[]{at[0], at[1]};
                    up[axis] += h; down[axis] -= h;
                    return (model.evaluate(up).at(0) - model.evaluate(down).at(0)) / (2 * h);
                };
                const auto px = slope(0), pv = slope(1);
                const double k0 = (std::conj(pv) * px).real() / std::norm(pv);
                double worst = 0;
                for (const auto& p : a.at("closed_loop_poles").array()) {
                    const Complex s(p.array().at(0).number(), p.array().at(1).number());
                    const Complex own = s * s + 0.2 * s + 3 * at[0] * at[0] - 1.0, fed = (10.0 + 5.0 / s + 0.05 * s / (0.01 * s + 1.0)) * (s + k0) * std::exp(-0.001 * s);
                    worst = std::max(worst, std::abs(own + fed) / (std::abs(own) + std::abs(fed)));
                }
                check(worst < 1e-3 && a.at("closed_loop_stable").boolean(false) == (slowest(a) < 0) && a.at("closed_loop_poles").array().size() == 4,
                      "KPID poles at " + std::to_string(t) + ", k = " + std::to_string(k0) + ", equation off by " + std::to_string(worst) + ": " + json::dump(a.at("closed_loop_poles")));
                const auto& b = integral.at("t" + std::to_string(k));
                check(b.at("closed_loop_stable").boolean(false) && b.at("closed_loop_poles").array().size() == 3, "KLQR with integral action: " + json::dump(b.at("closed_loop_poles")));
                check(state.at("t" + std::to_string(k)).at("closed_loop_poles").array().size() == 2, "a sampled law lists its poles");
            }
            bool refused = false;
            try { (void)loops(block("kpid", R"("Kp":10,"Q":100)")); } catch (const std::exception&) { refused = true; }
            check(refused, "KPID reads no Q or R");
        }
        // Half of a conjugate pair brings the other half.
        {
            const auto both = core::loadKoopmanModel(krom).spectrum();
            const auto child = core::loadKoopmanModel(stage(krom, "krom_extract", R"({"selected_modes":[1]})", root)).spectrum();
            check(both.size() == 2 && child.size() == 2 && child.conjugate(0) == std::size_t(1)
                  && std::abs(child.values()[0] - both.values()[1]) < 1e-12, "one selected member, both extracted");
        }
        // A controller that names one of a pair runs on the pair, and a lone K-ROM from an older archive still reads the state.
        {
            const auto whole = tracked(",\"feedforward\":true"), half = tracked(",\"feedforward\":true,\"selected_modes\":[1]");
            check(std::abs(whole - half) < 1e-12 * std::abs(whole) + 1e-15, "selected_modes brings the conjugate: " + std::to_string(whole) + " " + std::to_string(half));
            const auto lone = root / "lone.npz";
            core::saveKoopmanModel(lone, core::loadKoopmanModel(krom).extract({1}));
            check(core::loadKoopmanModel(lone).liftedDimension() == 1, "the old layout, one of a pair");
            const auto read = [&](const std::filesystem::path& from, const std::string& more) {
                const auto out = core::loadKoopmanModel(stage(first, "observable_reconstruction", "{\"krom\":\"" + from.generic_u8string()
                    + "\",\"observable\":\"state\",\"ridge\":0,\"intercept\":true" + more + "}", root));
                return std::pair{out.reconstruct("state", near), out.reconstruction("state").relativeResidual};
            };
            for (const std::string more : {"", R"(,"quality":{"allow_quality_failure":true})"}) {
                const auto a = read(krom, more), b = read(lone, more);
                for (int j = 0; j < 2; ++j)
                    check(std::abs(a.first[j].real() - b.first[j].real()) < 1e-9, "one of a pair reads the same state as the pair: "
                          + std::to_string(a.first[j].real()) + " " + std::to_string(b.first[j].real()));
                check(std::abs(a.second - b.second) < 1e-8, "and reports the same error");
            }
            const auto fitted = core::loadKoopmanModel(stage(first, "sindy", R"({"eigenvalues":[[-0.1,1.4106735979665885]],"polynomial_degree":3})", root));
            check(fitted.liftedDimension() == 2 && fitted.spectrum().conjugate(0) == std::size_t(1), "SINDy stores the pair of one given eigenvalue");
        }
        // Lattice members as a K-ROM: the squares of both pairs, from one of them.
        {
            bool polynomial = true;
            std::filesystem::path squares;
            try { squares = stage(krom, "krom_extract", R"({"lattice_members":[[2,0]]})", root); }
            catch (const std::invalid_argument& error) { polynomial = std::string(error.what()).find("polynomial") == std::string::npos; if (polynomial) throw; }
            if (polynomial) {
                const auto parent = core::loadKoopmanModel(krom), child = core::loadKoopmanModel(squares);
                const double point[]{1.1, 0.05};
                check(child.spectrum().size() == 2, "the conjugate member comes along");
                check(std::abs(child.evaluate(point).at(0) - std::pow(parent.evaluate(point).at(0), 2)) < 1e-9
                      && std::abs(child.spectrum().continuousRates().at(0) - 2.0 * parent.spectrum().continuousRates().at(0)) < 1e-12, "psi^2 at twice the rate");
            } else std::cout << "products skipped: this K-ROM is not polynomial\n";
        }
        // The Floquet analysis at the equilibrium (a target of vanishing amplitude, any period): the loop is time-invariant, so the multipliers are
        // exp(pole T) of the sampled loop, and the leading exponent is the least damped closed-loop pole of the continuous loop to within the clock's O(T).
        {
            const std::string controllerBlock = "\"controller\":{\"kind\":\"klqr\",\"settings\":{\"krom\":\"" + krom.generic_u8string()
                + R"(","Q":100,"R":1,"control_representation":"exact","feedforward":true,"twist":true},"target":{"kind":"waveform","offset":[1,0],
                "amplitudes":[1e-9],"angular_frequencies":[0.7],"phases_rad":[0]}},"solver":{"method":"RK45","control_evaluation":"sampled","control_sample_time":0.002},
                "initial_state":[1.0,0.14])";
            auto continuous = controllerBlock;   // the loop's poles are listed without the hold delay
            continuous.replace(continuous.find("\"sampled\""), 9, "\"continuous_rhs\"");
            const auto loops = json::parse(core::readNpz(stage(first, "controller_loops", "{" + continuous + R"(,"times":[0]})", root)).metadataJson())
                .at("loop_robustness").at("t0");
            const auto floquet = json::parse(core::readNpz(stage(first, "controller_floquet", "{" + controllerBlock + R"(,"period":8.976})", root)).metadataJson())
                .at("controller_floquet");
            double slowest = -1e9;
            for (const auto& p : loops.at("closed_loop_poles").array()) slowest = std::max(slowest, p.array().at(0).number());
            check(floquet.at("stable").boolean(false) && floquet.at("multipliers").array().size() == 2
                  && std::abs(floquet.at("leading_exponent").number() - slowest) < 0.01,
                  "Floquet at the equilibrium: " + json::dump(floquet.at("exponents")) + " against the loop's poles " + json::dump(loops.at("closed_loop_poles")));
        }
        // Isochrons, isostables and B_psi as fields; the Laplace average finds the same function without the equations' series.
        const auto field = [&](const std::string& function, const std::string& operation) {
            return core::readNpz(stage(first, "domain_field", "{\"function\":" + function + ",\"operation\":\"" + operation
                + "\",\"domain\":{\"lower\":[0.9,-0.15],\"upper\":[1.15,0.15],\"points\":[6,7]}}", root)).at("field_values").complexDoubles();
        };
        const auto exact = field(R"({"library":"principal_right"})", "evaluate"), phase = field(R"({"library":"principal_right"})", "phase_amplitude");
        const auto action = field(R"({"library":"principal_right"})", "input_action");
        const auto average = field(R"({"laplace_average":{"observable":"position","duration":60,"step":0.02}})", "evaluate");
        check(phase.size() == 2 * exact.size() && action.size() == exact.size() && average.size() == exact.size(), "field sizes");
        Complex overlap = 0;
        double size = 0, error = 0, norm = 0;
        for (std::size_t k = 0; k < exact.size(); ++k) {
            check(std::abs(exact[k]) < 1e-9 || (std::abs(phase[2 * k].real() - std::arg(exact[k])) < 1e-12 && std::abs(phase[2 * k + 1].real() - std::log(std::abs(exact[k])) / lambda.real()) < 1e-9), "phase and isostable time");
            overlap += std::conj(average[k]) * exact[k];
            size += std::norm(average[k]);
        }
        for (std::size_t k = 0; k < exact.size(); ++k) { error += std::norm(overlap / size * average[k] - exact[k]); norm += std::norm(exact[k]); }
        check(std::sqrt(error / norm) < 0.05, "the Laplace average, error " + std::to_string(std::sqrt(error / norm)));
        // The geometry of the coordinates along a target: near-conformal near the equilibrium, a fold where a polynomial turns back.
        const auto geometry = [&](const std::string& k, const std::string& target) {
            const auto out = stage(first, "control_map_audit", "{\"krom\":\"" + k + "\",\"geometry\":true,\"target\":" + target
                + ",\"time\":{\"start\":0,\"stop\":9,\"step\":0.01},\"state_scale\":[0.7071,1],\"tube_radii\":[0.02,0.1],\"weights\":{\"Q\":50,\"R\":0.5,\"sample_time\":0.01}}", root);
            return json::parse(core::readNpz(out).metadataJson()).at("geometry").at("target");
        };
        const std::string small = R"({"kind":"waveform","offset":[1,0],"amplitudes":[0.03],"angular_frequencies":[0.7],"phases_rad":[0]})";
        const auto shape = geometry(krom.generic_u8string(), small);
        check(shape.at("distortion_maximum").number() > 1 - 1e-9 && shape.at("distortion_maximum").number() < 1.2 && shape.at("fold_fraction").number() == 0
              && shape.at("path_residual").number() < 1e-3 && shape.at("feedforward_error").number() < 2e-2, "geometry of the principal eigenfunction: "
              + json::dump(shape));
        check(std::abs(shape.at("loop_rate_median").number() - std::sqrt(2 * 50 / 0.5) * shape.at("input_map_median").number()) < 1e-6
              && std::abs(shape.at("loop_rate_times_sample_time").number() - 0.01 * shape.at("loop_rate_maximum").number()) < 1e-12, "the loop rate of a conjugate pair");
        const auto tube = shape.at("tubes").array().at(1);
        check(tube.at("fold_fraction").number() == 0 && tube.at("wrong_direction").number() == 0 && tube.at("injectivity").number() > 0.8
              && tube.at("distortion_p95").number() >= shape.at("distortion_median").number() - 0.05, "the tube of the principal eigenfunction: " + json::dump(tube));
        const auto folded = stage(first, "eigenfunction_expansion", R"({"domain":"state","variables":["x","v"],"eigenvalues":[[-0.1,1.41],[-0.1,-1.41]],
            "eigenfunctions":[{"real":"v","imag":"(x-1)-30*(x-1)^2"},{"real":"v","imag":"-(x-1)+30*(x-1)^2"}]})", root);
        const auto turned = geometry(folded.generic_u8string(), small);
        check(turned.at("tubes").array().at(1).at("fold_fraction").number() > 0.1 && turned.at("tubes").array().at(1).at("injectivity").number() < 0.8,
              "the tube of a folded map: " + json::dump(turned));
        check(turned.at("fold_fraction").number() > 0.1 && turned.at("path_residual").number() > 0.1, "a folded map: " + json::dump(turned));
        // One record of the other well finds that well's equilibrium by itself; mixed wells are refused.
        const auto leftMeta = json::parse(core::readNpz(stage(left, "principal_eigenfunctions", R"({"degree":8})", root)).metadataJson());
        check(std::abs(leftMeta.at("principal_eigenfunctions").at("equilibrium").array().at(0).number() + 1) < 1e-9, "the left well");
        check(leftMeta.at("principal_eigenfunctions").at("coordinates").string() == "system-library", "the left well's coordinates");
        const auto refused = [&](const std::filesystem::path& source, const std::string& settings, const std::string& words) {
            try { (void)stage(source, "principal_eigenfunctions", settings, root); }
            catch (const std::exception& error) { return std::string(error.what()).find(words) != std::string::npos; }
            return false;
        };
        check(refused(first, "{\"additional_sources\":[\"" + left.generic_u8string() + "\"]}", "basin"), "two basins are refused");
        check(refused(first, R"({"equilibrium":[0,0]})", "does not attract"), "a saddle is refused");
        // A system's library without a record: the job names the system instead of sources.
        {
            const auto job = json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"postprocess","label":"library",
                "system":{"name":"rpe","preset":"air_water_20c"},"methods":[{"name":"eigenfunction_expansion","settings":{"library":true}}]})");
            const auto loaded = workflow::executePostprocess(job, root, {}).archives.front();
            const auto bubble = core::loadKoopmanModel(loaded);
            const auto meta = json::parse(core::readNpz(loaded).metadataJson());
            check(bubble.spectrum().size() == 2 && bubble.spectrum().regions().size() == 6 && bubble.spectrum().lattices().size() == 1
                  && meta.at("series_order").number() == 30, "the RPE's spectrum from the system alone");
            bool refused = false;
            try {
                (void)workflow::executePostprocess(json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"postprocess",
                    "system":{"name":"rpe"},"methods":[{"name":"sindy","settings":{}}]})"), root, {});
            } catch (const std::invalid_argument&) { refused = true; }
            check(refused, "only the library runs without a record");
        }
        std::filesystem::remove_all(root);
        std::cout << "principal eigenfunction stage tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "principal eigenfunction stage tests failed: " << error.what() << "\n";
        std::error_code ignored;
        std::filesystem::remove_all(root, ignored);
        return 1;
    }
}
