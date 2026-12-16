#pragma once
// Linear-quadratic regulation (Kalman, Bol. Soc. Mat. Mexicana 5, 1960; Anderson & Moore, Optimal Control:
// Linear Quadratic Methods, 1990) in the state and in Koopman coordinates (Korda & Mezic, Automatica 93, 2018;
// Kaiser, Kutz & Brunton, Mach. Learn.: Sci. Technol. 2, 2021).

#include <dynsyslab/core/BalancedTruncation.hpp>
#include <dynsyslab/core/ControlDesign.hpp>
#include <dynsyslab/core/PIDCompensator.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>

#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::core {

class MovingRiccati;

[[nodiscard]] numerics::ContinuousLqrResult solveContinuousLQR(
    const std::vector<double>& generator, const std::vector<double>& input,
    const std::vector<double>& statePenalty, const std::vector<double>& inputPenalty,
    std::size_t stateDimension, std::size_t inputDimension,
    const std::vector<double>* nearby = nullptr);

// LQR with integral action (LQI). The state is augmented with q, q' = C_i x - y_ref, and
// the gain [K_x K_q] (input x (state + outputs)) minimizes the cost with penalty
// blkdiag(Q, Q_i). Control law: u = -K_x (x - x_ref) - K_q q. (A, B) must be stabilizable
// and (A, B, C_i) must have no transmission zero at s = 0.
[[nodiscard]] numerics::ContinuousLqrResult solveContinuousLQI(
    const std::vector<double>& generator, const std::vector<double>& input,
    const std::vector<double>& outputMatrix, const std::vector<double>& statePenalty,
    const std::vector<double>& integralPenalty, const std::vector<double>& inputPenalty,
    std::size_t stateDimension, std::size_t inputDimension, std::size_t outputDimension);

enum class KoopmanTargetSpace { dynamicalState, observableCoordinates, realLiftedValues };

// A linear output of the real split lifted state, y = offset + C z, compared with
// selected components of a dynamical-state target (e.g. a KROM "state" readout row and
// the target radius). Shared by the KLQR integral-action and PID adapters.
struct LiftedOutputChannel {
    std::vector<double> outputMatrix;          // outputs x split dimension
    std::vector<double> outputOffset;          // outputs
    std::vector<std::size_t> targetComponents; // outputs, indices into the state target
};

struct KoopmanIntegralAction {
    LiftedOutputChannel channel;
    std::vector<double> penalty;          // outputs x outputs (Q_i)
    std::vector<double> integratorLimit;  // per output |q| <= limit (empty = none)
};

struct KoopmanPIDCorrection {
    LiftedOutputChannel channel;
    std::vector<double> proportional, integral, derivative;  // inputs x outputs
    double derivativeFilterTime{0.0};
    std::vector<double> integratorLimit;
    double outputMinimum{-std::numeric_limits<double>::infinity()};
    double outputMaximum{std::numeric_limits<double>::infinity()};
    bool conditionalIntegration{true};
};

using StateTargetFunction = std::function<std::vector<double>(double)>;

// A checked gain from the bilinear_certificate step: u = u* + K (z - z*), z = split(psi).
// The sign is the certificate's (u = K z), opposite to LQR's u = -K x. No Riccati solve
// runs. The guarantee covers the bilinear model plus its stated residual sector only.
struct CertifiedKoopmanFeedback {
    std::vector<double> gain;         // inputs x split dimension
    std::vector<double> targetLifted; // z*, split dimension
    std::vector<double> targetInput;  // u*, inputs
    double sampleTime{};              // the discrete hold the certificate assumes
};

// The twist c(x) of a conjugate pair: how its phase and size wind with amplitude (PrincipalEigenfunctions.hpp).
// Feedback on z = psi / c(x) instead of psi. Along the unforced flow z' = (lambda - (grad c . f) / c) z exactly, so
// the gain is solved with that state-dependent rate and B_z = grad z . g, and the error is z - z(target).
// Nearby z then means nearby states, where nearby psi need not. `factor` outputs `real` and `imag` are Re c, Im c for
// the mode of positive frequency; `plant` gives f and g.
struct KoopmanTwist {
    std::shared_ptr<const Observable> factor;
    std::size_t real{}, imag{1};
    std::shared_ptr<const ODESystem> plant;
};

// A KPID law: PID on the lifted error read along the input, sigma = B(x)^+ (z_ref - z), one error per input. Along the
// K-ROM sigma' = -u + ..., so the proportional gain is the loop rate itself (per model time unit) and needs no Q or R.
// PID terms: Astrom & Hagglund, Advanced PID Control, 2006, ch. 3.
struct KoopmanPIDLaw {
    double proportional{}, integral{}, derivative{};
    double derivativeFilterTime{0.0};
    double integratorLimit{0.0};  // |integral of sigma| <= limit (0 = none)
};

// A controller's law frozen at (t, x) for classical loop analysis: u = u0 - (C q + D dx), q' = A q + B dx, with dx the
// departure from x. A static law has no states q; integral action and PID terms add theirs. Derivative terms without a
// filter use `derivativeFilterTime` of the call (the sample interval).
struct FrozenKoopmanFeedback {
    std::vector<double> A, B, C, D;  // states x states, states x n, inputs x states, inputs x n
    std::vector<double> input;       // u at (t, x) with the integrators and filters at rest
    std::size_t states{};
};

class KoopmanLQRController {
public:
    KoopmanLQRController(std::shared_ptr<const KoopmanModel> model,
                         std::vector<double> statePenalty,
                         std::vector<double> inputPenalty,
                         StateTargetFunction target,
                         std::string controlRepresentation = "exact",
                         KoopmanTargetSpace targetSpace = KoopmanTargetSpace::dynamicalState);

    [[nodiscard]] std::vector<double> value(double time, const double* modelState) const;
    [[nodiscard]] std::vector<double> valueFromCoordinates(double time, const double* coordinates) const;
    [[nodiscard]] std::vector<double> valueFromLifted(double time,
        const std::vector<std::complex<double>>& values) const;
    // Feedback with a caller-supplied complex input map (mode x input). Intended
    // for representation "external", whose map is computed per evaluation by the
    // caller (for example from coordinate sensitivities); the gain is re-solved
    // whenever the map changes.
    [[nodiscard]] std::vector<double> valueFromLiftedWithMap(double time,
        const std::vector<std::complex<double>>& values,
        const std::vector<std::complex<double>>& inputMap) const;
    [[nodiscard]] std::size_t gainSolveCount() const noexcept { return gainSolveCount_; }
    [[nodiscard]] const numerics::ContinuousLqrResult& lastSolution() const noexcept;
    [[nodiscard]] const std::string& controlRepresentation() const noexcept;
    // KLQR option `balanced_truncation`: every gain solve balances (A, B, I),
    // designs LQR on the reduced model and applies the lifted gain K_r P to the
    // full lifted state. lastSolution() then holds the lifted gain and the
    // full-KROM closed-loop poles. A solve whose lifted closed loop is not
    // asymptotically stable throws.
    void setBalancedReduction(BalancedReductionOptions options);
    [[nodiscard]] const std::optional<BalancedReductionOptions>& balancedReduction() const noexcept { return reduction_; }
    [[nodiscard]] std::size_t lastReducedOrder() const noexcept { return lastReducedOrder_; }
    [[nodiscard]] double lastReductionErrorBound() const noexcept { return lastReductionErrorBound_; }
    // Integral action (LQI) on a lifted output: q' = y(z) - y_target, gain designed on the
    // augmented KROM. Stateful: evaluate at monotonic sampled times, one controller per
    // trajectory. Requires a dynamical-state target and no balanced truncation.
    void setIntegralAction(KoopmanIntegralAction action);
    // PID correction on a lifted output, added to the KLQR input: u += PID(y_target - y(z)).
    void setPIDCorrection(KoopmanPIDCorrection correction);
    // KPID: replaces the Riccati gain by PID on the error along the input (Q and R are not read).
    void setPIDLaw(KoopmanPIDLaw law);
    // The law frozen at (time, x), the controller's own states starting at rest. Leaves this controller's states alone.
    [[nodiscard]] FrozenKoopmanFeedback frozenFeedback(double time, const std::vector<double>& x,
                                                       double derivativeFilterTime) const;
    // Adds the input that keeps the K-ROM on a moving state target, u_d = argmin |B(x_d) u - (grad psi . x_d' - Lambda
    // psi(x_d))| in its real lifted coordinates, to the feedback. Zero error there needs no tracking error when the
    // K-ROM is exact and the target is reachable. Inverse dynamics in the lifted coordinates, so no equations are used with
    // a fitted input map; a target in the K-ROM's own (measured) coordinates needs such a map.
    void setFeedforward(bool on);
    [[nodiscard]] bool feedforward() const noexcept { return feedforward_; }
    // Scales R at each gain solve so that the loop rate sqrt(tr R^-1 B' Q B) lies in [low, high] (low == high: constant),
    // whatever |B| is there. B = 0 throws when low > 0. The rate of high-gain LQR along the input: TrackingPrediction.hpp.
    void setLoopRate(double low, double high);
    // Solves the gain along the target instead of at each state: the Riccati equation with its time derivative, for the error
    // linearised about the moving target, so that the linearised loop has no speed limit (KoopmanMovingGain.cpp). The target must be
    // known ahead of time. Set it last: it reads the twist, the feedforward and the loop rate as they are. `period` > 0: the target repeats
    // with it from `periodicFrom` on, which only saves work.
    void setMovingTarget(double period = 0, double periodicFrom = 0);
    [[nodiscard]] bool movingTarget() const noexcept { return bool(moving_); }
    // State feedback of one conjugate pair (value()) with the exact input map.
    void setTwist(KoopmanTwist twist);
    // The pair the feedback acts on at x, as one complex number (psi, or psi / c with a twist; its scale and the member of the pair
    // are the model's), and its derivative along the first input: what the linearised certificate measures errors in.
    [[nodiscard]] std::pair<std::complex<double>, std::complex<double>> feedbackPair(const double* x) const;
    [[nodiscard]] bool stateful() const noexcept { return integral_.has_value() || pid_.has_value(); }
    // Replaces the scheduled LQR gain. Cannot be combined with integral action, PID or
    // balanced truncation, and a controller target must equal the certified z*.
    void setCertifiedFeedback(CertifiedKoopmanFeedback feedback);
    [[nodiscard]] const std::optional<CertifiedKoopmanFeedback>& certifiedFeedback() const noexcept { return certified_; }
    [[nodiscard]] const std::vector<double>& integralState() const noexcept { return integralState_; }

private:
    std::vector<double> feedback(double time, const std::vector<double>& lifted,
        const std::vector<double>& inputMap, const std::vector<double>* generator = nullptr) const;
    void solveGain(const std::vector<double>& inputMap, const std::vector<double>* generator) const;
    std::vector<double> inputPenaltyFor(const std::vector<double>& inputMap) const;
    std::optional<std::pair<double, double>> loopRate_;
    std::vector<double> feedforwardInput(double time) const;
    // What the target alone decides, kept while it stays the same: an implicit integrator evaluates the law many times at
    // one time, and a fixed target never changes.
    struct TargetMemo { std::vector<double> reference, lifted, feedforward, input, twistTarget, twisted; };
    mutable TargetMemo targetMemo_;
    // c, grad c . f and grad c . g (per input) at x.
    struct TwistAt { std::complex<double> value, drift; std::vector<std::complex<double>> input; };
    TwistAt twistAt(const double* x) const;
    std::optional<KoopmanTwist> twist_;
    std::shared_ptr<const MovingRiccati> moving_;   // shared by the copies, one for each trajectory
    void solveMovingGain(double time, const std::vector<double>& inputMap) const;
    void refuseMoving(const char* option) const;    // options that moving_ would not see any more
    bool feedforward_{};
    std::optional<BalancedReductionOptions> reduction_;
    std::optional<CertifiedKoopmanFeedback> certified_;
    mutable std::size_t lastReducedOrder_{};
    mutable double lastReductionErrorBound_{};
    std::shared_ptr<const KoopmanModel> model_;
    std::vector<double> statePenalty_;
    std::vector<double> inputPenalty_;
    StateTargetFunction target_;
    KoopmanTargetSpace targetSpace_{KoopmanTargetSpace::dynamicalState};
    std::string representation_;
    mutable numerics::ContinuousLqrResult last_;
    mutable std::vector<double> cachedInputMap_;
    mutable std::size_t gainSolveCount_{};
    std::optional<KoopmanIntegralAction> integral_;
    mutable std::vector<double> integralState_;
    mutable double integralTime_{};
    mutable bool integralStarted_{};
    mutable std::optional<PIDCompensator> pid_;
    std::optional<KoopmanPIDCorrection> pidTerms_;  // gains of pid_; no target components: the KPID law
    mutable std::vector<double> inputInverse_;      // B^+ of the last KPID evaluation
    bool pidLaw() const noexcept { return pid_ && pidTerms_->channel.targetComponents.empty(); }
    // The lifted state of x as the feedback reads it (divided by the twist when there is one), its input map and generator.
    struct Lifted { std::vector<double> z, B, generator; };
    Lifted lifted(const double* x) const;
};

class KoopmanMPCController {
public:
    KoopmanMPCController(std::shared_ptr<const KoopmanModel> model,
                         std::vector<double> statePenalty,
                         std::vector<double> inputPenalty,
                         StateTargetFunction target,
                         std::size_t horizon = 20,
                         double sampleTime = 1.0e-3,
                         std::string controlRepresentation = "exact",
                         std::vector<double> controlLimits = {},
                         KoopmanTargetSpace targetSpace = KoopmanTargetSpace::dynamicalState);

    [[nodiscard]] std::vector<double> value(double time, const double* modelState) const;
    [[nodiscard]] std::vector<double> valueFromCoordinates(double time, const double* coordinates) const;
    [[nodiscard]] std::vector<double> valueFromLifted(double time,
        const std::vector<std::complex<double>>& values) const;
    [[nodiscard]] const std::vector<double>& lastGain() const noexcept;

private:
    std::vector<double> feedback(double time, const std::vector<double>& lifted,
        const std::vector<double>& inputMap) const;
    std::shared_ptr<const KoopmanModel> model_;
    std::vector<double> statePenalty_,inputPenalty_;
    StateTargetFunction target_;
    KoopmanTargetSpace targetSpace_{KoopmanTargetSpace::dynamicalState};
    std::size_t horizon_{};
    double sampleTime_{};
    std::string representation_;
    std::vector<double> controlLimits_;
    mutable std::vector<double> lastGain_;
};

}  // namespace dynsyslab::core
