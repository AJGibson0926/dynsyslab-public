#pragma once
// The eigenfunctions of one K-ROM on one grid, evaluated once and kept: psi and its derivative with respect to the state,
// mode by mode. Every field a spectrum plot shows (psi, a product of eigenfunctions, a measure of a gradient) is algebra on
// these, so another display, another measure or another lattice member evaluates nothing again.
#include <dynsyslab/core/DomainGrid.hpp>
#include <dynsyslab/core/EigenfunctionMeasures.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>

#include <atomic>
#include <complex>
#include <filesystem>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace dsl {

class EigenfunctionFields {
public:
    using Field = std::vector<std::complex<double>>;
    // On a grid of the state, or of the K-ROM's own coordinates when they cannot be computed from the state (then without
    // measures).
    EigenfunctionFields(dynsyslab::core::KoopmanModel model, dynsyslab::core::DomainGrid grid);
    const dynsyslab::core::KoopmanModel& model() const { return model_; }
    const dynsyslab::core::DomainGrid& grid() const { return grid_; }
    const dynsyslab::core::EigenfunctionMeasures* measures() const { return measures_.get(); }
    // prod_j psi_j^{n_j} at every grid point; NaN where an eigenfunction is undefined.
    std::vector<Field> values(const std::vector<dynsyslab::core::EigenfunctionFactors>& members);
    // A measure of each member's gradient; NaN where it is undefined.
    std::vector<std::vector<double>> measure(const std::string& id, const std::vector<dynsyslab::core::EigenfunctionFactors>& members);
    // Evaluates what `members` need and is not there yet. Safe from several threads: a second caller waits for the first
    // one's work instead of repeating it. Gives up when `stop` is set.
    void prepare(const std::vector<dynsyslab::core::EigenfunctionFactors>& members, bool gradients, const std::atomic<bool>* stop = nullptr);
    std::size_t evaluations() const { return evaluations_; }   // modes evaluated so far, each with or without its gradient

private:
    dynsyslab::core::KoopmanModel model_;
    dynsyslab::core::DomainGrid grid_;
    std::unique_ptr<dynsyslab::core::EigenfunctionMeasures> measures_;
    std::mutex guard_;
    std::map<std::size_t, Field> psi_, gradient_;   // by mode; a gradient has one value per state at every point
    std::size_t evaluations_ = 0;
};

// The fields of the file as it is now on this grid: those made before, while they are among the last few used.
std::shared_ptr<EigenfunctionFields> eigenfunctionFields(const std::filesystem::path& source, const dynsyslab::core::KoopmanModel& model,
                                                         const dynsyslab::core::DomainGrid& grid);

// Evaluates these members' gradients in the background, replacing what was still waiting; stops with the program.
void prepareInBackground(std::shared_ptr<EigenfunctionFields> fields, std::vector<dynsyslab::core::EigenfunctionFactors> members);

}  // namespace dsl
