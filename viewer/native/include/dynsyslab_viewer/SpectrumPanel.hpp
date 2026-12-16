#pragma once
// The Viewer's spectrum workspace as one child window, for the Viewer's own use in other programs: the eigenvalues with the
// selected ones' eigenfunctions beside them, and the toolbar that changes both. Another program (the Solver's Koopman
// spectrum tab) creates it and says which archive to show; every plot, selection and setting is the Viewer's.
#include "dynsyslab_viewer/KromWorkspace.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/PlotDragToolbar.hpp"

#include <filesystem>
#include <functional>
#include <map>
#include <future>
#include <memory>
#include <string>

namespace dsl {

// What the selected eigenvalues can be turned into, for a program that has a use for it: the buttons "Extract K-ROM",
// "Use in control" and "Use in estimation" show when `extracted` is set. A K-ROM for estimation also has the readouts the
// system's estimator measures and decodes (core::estimatorReadouts) fitted to it (krom_readout kind "fit").
enum class SpectrumUse { keep, control, estimation };
struct SpectrumActions {
    std::filesystem::path archives;   // where the K-ROM is saved
    // Called on the window's thread with the new K-ROM and what it was asked for.
    std::function<void(const std::filesystem::path& krom, SpectrumUse use)> extracted;
};

class SpectrumPanel {
public:
    using Keep = std::function<std::filesystem::path(const std::filesystem::path& archives)>;
    bool create(HWND parent, const theme::Fonts& fonts);
    HWND handle() const { return window_; }
    // Shows the spectrum of the archive `source` returns. It is called on a background thread, once per `key`; an
    // exception's text is shown in place of the plot.
    // `keep`, when the source is a temporary one, saves the same archive for good in the folder it is given; a K-ROM is
    // extracted from that one.
    void show(const std::string& key, std::function<std::filesystem::path()> source, Keep keep = {});
    void setActions(SpectrumActions actions);
    // The eigenvalues alone, as a still plot without a toolbar: nothing to select, no eigenfunctions. Before the first show().
    void setStill() { still_ = true; }
    // Extracts the K-ROM of the selected eigenvalues; with nothing selected a use reuses the last one extracted here for it.
    void extract(SpectrumUse use);
    bool extracting() const { return extraction_.valid(); }
    const PlotCanvas& canvas() const { return canvas_; }
    PlotCanvas& canvas() { return canvas_; }
    bool busy() const { return task_.valid(); }

private:
    struct Result {
        std::string key, error;
        std::filesystem::path source;
        std::shared_ptr<Payload> payload;
    };
    HWND window_ = nullptr;
    bool still_ = false;
    PlotCanvas canvas_;
    PlotDragToolbar toolbar_;
    std::string key_;
    std::filesystem::path source_;   // the archive of `key_`, once it is there
    std::future<Result> task_;
    std::function<Result()> next_;   // the latest request made while one was running
    struct Extracted { std::string key, job; std::filesystem::path krom, kept; std::wstring error; SpectrumUse use; };
    SpectrumActions actions_;
    HWND extract_ = nullptr, control_ = nullptr, estimation_ = nullptr;
    Keep keep_;
    std::map<std::string, std::filesystem::path> kept_;   // by key: saved once
    std::future<Extracted> extraction_;
    Extracted last_{};               // the same selection is extracted once
    void updateActions();
    void finishExtraction();
    void start(std::function<Result()> work);
    void poll();
    void layout();
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);
    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam);
};

}  // namespace dsl
