#pragma once
// The Control page's "Input map" tab: B_psi for the controller's K-ROM from controlled runs. It lists the runs whose physics are
// the K-ROM's (workflow/InputMapDatasets.hpp) with the others and the reason each is left out, and fits the map with the
// post-processing method "input_map", as a job would.
#include "dynsyslab_compute/InlineSettings.hpp"
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <windows.h>

#include <filesystem>
#include <functional>
#include <future>
#include <string>
#include <utility>
#include <vector>

namespace dsl::compute {

class InputMapPane {
public:
    struct Actions {
        std::filesystem::path read, write;   // the archive that holds the runs; where the K-ROM with its map goes
        std::function<void(const std::filesystem::path& krom, const std::string& map)> fitted;
    };
    ~InputMapPane();
    bool create(HWND parent, const dsl::theme::Fonts& fonts);
    HWND handle() const { return window_; }
    void setActions(Actions actions) { actions_ = std::move(actions); }
    // The K-ROM whose runs are listed; empty: none is chosen. A K-ROM listed already is not read again.
    void show(const std::string& krom);
    void forget() { listed_.clear(); }   // the archive changed
    void extract();                      // from the ticked runs
    bool busy() const { return listing_.valid() || fitting_.valid(); }
    std::size_t usableRuns() const { return usable_.size(); }
    std::wstring status() const;
private:
    struct Result { std::filesystem::path krom; std::string map; double residual{}; std::string error; };
    struct Listing { dsl::json::Value runs; std::vector<InlineSetting> maps; };   // of one K-ROM; its stored maps written out
    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam);
    void layout();
    void poll();
    void list(const Listing& found);
    void showSettings(std::vector<InlineSetting> maps);
    void say(const std::wstring& text);
    HWND window_ = nullptr, settings_ = nullptr, form_ = nullptr, from_ = nullptr, within_ = nullptr, runs_ = nullptr, button_ = nullptr,
        heading_ = nullptr, status_ = nullptr, leftOut_ = nullptr, others_ = nullptr;
    Actions actions_;
    std::string krom_, listed_, reading_;
    std::pair<std::string, std::wstring> fitted_;   // the K-ROM made here last, and how well its map fits
    std::vector<dsl::json::Value> usable_;
    std::future<Listing> listing_;
    std::future<Result> fitting_;
};

}  // namespace dsl::compute
