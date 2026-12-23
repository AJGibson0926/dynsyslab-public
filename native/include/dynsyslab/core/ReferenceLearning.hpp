#pragma once
// Iterative learning of the reference a controller is given. The controller stays as it is; between runs the reference is corrected
// until the measured output follows the wanted one (iterative learning control: Arimoto, Kawamura & Miyazaki 1984, J. Robot. Syst.
// 1:123-140; Bristow, Tharayil & Alleyne 2006, IEEE Control Syst. Mag. 26:96-114). The reference is an offset and sine tones:
//     r(t) = offset + sum_j ( S_j sin w_j t + C_j cos w_j t ).
// The response to each of these numbers is measured by one run with a small change of it, and the reference takes a damped
// least-squares step (Levenberg 1944, Quart. Appl. Math. 2:164-168; Marquardt 1963, J. SIAM 11:431-441), accepted only when the
// error of a run with it is smaller. No model of the system: only the reference that was asked and the error that came out.
#include <cstddef>
#include <functional>
#include <vector>

namespace dynsyslab::core {

struct ReferenceTones {
    double offset{};
    std::vector<double> frequencies, sines, cosines;   // w_j (rad per time unit), S_j, C_j
    [[nodiscard]] double value(double t) const;
};

struct ReferenceLearningOptions {
    std::size_t iterations{};
    std::size_t extraTones{};     // added after every second iteration, from the second- and third-order combinations of the first tones
    double probe{};               // the small change, as a share of the first reference's root-mean-square amplitude
    double damping{};             // Marquardt's number at the start; divided by 3 on success, times 8 on failure
    std::size_t attempts{};       // of a step before learning stops
    double toneSpacing{};         // two tones are at least this share of the first tones' lowest frequency apart
};

struct ReferenceLearningStep {
    ReferenceTones reference;
    double rmsError{};
};

// The errors (output minus wanted output, one value per entry of `times`) of runs with these references, in order; an empty vector
// for a run that failed. It gets all runs that do not depend on each other at once, so it may run them side by side.
using ReferenceTrials = std::function<std::vector<std::vector<double>>(const std::vector<ReferenceTones>&)>;

// The first entry is the start, then one per accepted step. Throws when the run with the start itself fails.
[[nodiscard]] std::vector<ReferenceLearningStep> learnReference(const ReferenceTones& start, const std::vector<double>& times,
                                                                const ReferenceTrials& trials, const ReferenceLearningOptions& options);

}  // namespace dynsyslab::core
