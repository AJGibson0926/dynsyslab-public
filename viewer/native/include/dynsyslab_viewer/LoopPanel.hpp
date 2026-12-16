#pragma once
// The stability of a control loop as one child window, for the Viewer's own use in other programs (the Solver's Stability
// tab): margins in words, and the Bode, Nyquist, pole and sensitivity plots of the loop that the job describes. The job is a
// controller_loops analysis (workflow); it runs in the background whenever another one is shown, into a temporary folder.
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/Model.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"

#include <array>
#include <atomic>
#include <filesystem>
#include <future>
#include <memory>
#include <optional>
#include <string>

namespace dynsyslab::core { struct NpzRecord; }

namespace dsl {

enum class LoopTab { overview, margins, bode, nyquist, poles, sensitivity };
// The plots of one tab from the analysis's archive: one loop, or one per time along a moving target. The Bode, Nyquist and
// sensitivity plots of many times are a surface over frequency and time, or (`surface` off) one curve for each time.
Payload loopTabPayload(const dynsyslab::core::NpzRecord& record, const json::Value& metadata, LoopTab tab, bool surface = true);
bool loopTabHasSurface(const json::Value& metadata, LoopTab tab);
// The margins in words: whether the loop is stable and the smallest margins (with their times along a moving target).
std::string loopMarginsText(const json::Value& metadata);

class LoopPanel {
public:
    ~LoopPanel();
    bool create(HWND parent, const theme::Fonts& fonts);
    HWND handle() const { return window_; }
    // Analyses the loop of this job, unless it is the one shown.
    void show(const json::Value& job);
    void setMessage(const std::wstring& title, const std::wstring& text);
    void select(LoopTab tab);
    void showSurface(bool surface);
    bool surface() const { return surface_; }
    bool busy() const { return task_.valid(); }
    bool analysed() const { return bool(result_.record); }
    const std::wstring& summary() const { return summary_; }
    const PlotCanvas& canvas() const { return canvas_; }

private:
    struct Result {
        std::string key, error;
        std::shared_ptr<dynsyslab::core::NpzRecord> record;
        json::Value metadata;
    };
    HWND window_ = nullptr;
    const theme::Fonts* fonts_ = nullptr;
    PlotCanvas canvas_;
    std::array<HWND, 6> tabs_{};
    HWND style_ = nullptr;              // surface or curves, for a moving target
    LoopTab tab_ = LoopTab::overview;
    bool surface_ = true;
    std::string key_;
    std::wstring summary_;
    Result result_;
    std::optional<json::Value> next_;   // the latest job asked for while one was running
    std::future<Result> task_;
    std::atomic_bool cancelled_{false};
    void start(const json::Value& job);
    void poll();
    void draw();
    void layout();
    RECT summaryArea() const;
    void paint(HDC dc);
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);
    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam);
};

}  // namespace dsl
