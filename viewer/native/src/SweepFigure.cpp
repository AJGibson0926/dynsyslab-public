// The owner of a Figure's sweep-only state (Model.hpp, SweepFigure.hpp). In the lowest library that uses Figure, so that
// every user of a Figure links it.
#include "dynsyslab_viewer/Model.hpp"
#include "dynsyslab_viewer/SweepFigure.hpp"

namespace dsl {

SweepFigureBox::SweepFigureBox() noexcept = default;
SweepFigureBox::~SweepFigureBox() = default;
SweepFigureBox::SweepFigureBox(const SweepFigureBox& other)
    : state_(other.state_ ? std::make_unique<SweepFigure>(*other.state_) : nullptr) {}
SweepFigureBox& SweepFigureBox::operator=(const SweepFigureBox& other) {
    if (this != &other) state_ = other.state_ ? std::make_unique<SweepFigure>(*other.state_) : nullptr;
    return *this;
}
SweepFigureBox::SweepFigureBox(SweepFigureBox&&) noexcept = default;
SweepFigureBox& SweepFigureBox::operator=(SweepFigureBox&&) noexcept = default;
const SweepFigure& SweepFigureBox::get() const {
    static const SweepFigure empty;
    return state_ ? *state_ : empty;
}
SweepFigure& SweepFigureBox::edit() {
    if (!state_) state_ = std::make_unique<SweepFigure>();
    return *state_;
}

}  // namespace dsl
