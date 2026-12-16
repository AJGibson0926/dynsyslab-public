#pragma once
// The Solver's Target tab: what a controller aims at (a fixed point, a sum of sines, a formula in t, an archived trajectory
// or a named target), every value a setting of its own, under a workspace of the target in state space, where the mouse moves,
// sizes and turns it and the points its runs start from, and its states against time and frequency. It reads and writes the
// `target` block of a solve job (workflow/ControlTargets.hpp). Its controls are children of the window it is created in,
// which passes their notifications to command().
#include "TargetPicture.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/PointBoard.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <windows.h>

#include <functional>
#include <future>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace dsl::compute {

class TargetEditor {
public:
    // What the rest of the form says: asked when it is needed.
    struct Context {
        std::function<dynsyslab::core::SystemConfiguration()> system;
        std::function<dsl::PointBoardContent()> board;                    // the states and every point a run starts from
        std::function<void(const dsl::PointSet&)> moveStarts;             // the mouse moved some of them
        std::function<void()> drawn;                                      // path() changed
        std::function<std::pair<double, double>()> span;                  // of the run, in model time
        std::function<std::vector<std::pair<std::string, std::string>>()> trajectories;   // (label, archive) that fit the system
    };
    bool create(HWND parent, const dsl::theme::Fonts& fonts, Context context);
    // Another system: its states, and the targets known by name for it. The values return to a point at the origin.
    void setSystem(std::vector<std::string> states, std::size_t dimension, std::vector<std::string> named);
    void forgetTrajectories() { trajectoriesListed_ = false; }            // the archive changed
    // What the law can follow: `targeted`: a target at all; a Koopman law also targets in the K-ROM's observables; `fixed`: a
    // fixed point only.
    void setLaw(bool targeted, bool koopman, bool fixed);
    const dsl::PointBoardCurve& path() const { return curve_; }            // the target in state space; empty when it has no path
    void load(const dsl::json::Value& target);
    dsl::json::Value target() const;                                       // throws, naming the value that is not a number
    void show(bool visible);
    void layout(int x, int y, int width, int height);
    bool command(int id, int notification);                                // whether the notification was the editor's
    void refresh();                                                        // the rest of the form changed
    void poll();
    bool busy() const { return task_.valid(); }
    const PlotCanvas& canvas() const { return plot_; }
    HWND board() const { return board_; }
    void move(const dsl::CurveMotion& motion);                             // the whole target, as the mouse does

private:
    struct Tone { HWND amplitude, rate, phase; };
    HWND parent_ = nullptr;
    const dsl::theme::Fonts* fonts_ = nullptr;
    Context context_;
    std::vector<std::string> states_, named_;
    std::size_t dimension_ = 1;
    bool targeted_ = false, koopman_ = false, fixed_ = false, shown_ = false, trajectoriesListed_ = false, filling_ = false;
    HWND settings_ = nullptr, facts_ = nullptr, add_ = nullptr, remove_ = nullptr;   // strips and buttons
    HWND kind_ = nullptr, space_ = nullptr, name_ = nullptr, source_ = nullptr, interpolation_ = nullptr, lifted_ = nullptr;
    HWND ramp_ = nullptr, duration_ = nullptr, rampStart_ = nullptr, rampShape_ = nullptr, rampFrom_ = nullptr;
    HWND placed_ = nullptr;                                                // moved by hand: matrix_ and offset_ apply
    std::vector<double> matrix_, offset_;
    HWND board_ = nullptr;                                                 // PointBoard: the target and the starts
    dsl::PointBoardCurve curve_;
    std::vector<HWND> values_, formulas_, from_;                           // one per state
    std::vector<Tone> tones_;                                              // the first toneCount_ are in use
    std::size_t toneCount_ = 1;
    std::vector<std::string> sources_;
    dsl::json::Value loaded_;                                              // what a job said beyond these settings is kept
    std::string shownKind_;
    PlotCanvas plot_;
    std::string pictureKey_;
    std::optional<TargetView> next_;
    std::future<TargetPicture> task_;
    int x_ = 0, y_ = 0, width_ = 0, height_ = 0;
    std::string kind() const;
    bool lifted() const;
    HWND field(const wchar_t* text);
    void setTones(std::size_t count);
    void listTrajectories();
    void fillFormulas();
    void arrange();
    void place();
    void draw();
    void showBoard();
    bool live() const { return shown_ || targeted_; }                      // someone shows its path
};

}  // namespace dsl::compute
