#pragma once
// The strip between the torus and the Poincare section (docs/architecture/TORUS_SECTIONS.md): the options (other attractors, unstable orbits, stretching directions; all off at first), and one line for each orbit
// that is drawn, with its Floquet multipliers. The options live in a TorusDisplay both plots read.
#include "TorusSectionData.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <windows.h>

#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace dsl {

class TorusLegend {
public:
    // `changed(needsData)`: an option was switched; needsData when the solver has to be asked again for what it shows.
    bool create(HWND parent, std::shared_ptr<TorusDisplay> display, std::function<void(bool needsData)> changed,
                std::function<void(double parameter, double ordinate)> go);   // a bifurcation of the list was clicked
    [[nodiscard]] HWND handle() const { return window_; }
    void setData(std::shared_ptr<const TorusSectionData> data);
    // The lines this data needs now (an option that finds nothing to show takes no line), and the height that gives them.
    [[nodiscard]] int lines(const TorusSectionData* data) const;
    [[nodiscard]] int lines() const { return lines(data_.get()); }
    void setLines(int lines) { lines_ = lines; }   // a movie keeps those of its fullest frame
    [[nodiscard]] int preferredHeight() const;

private:
    struct Option { std::atomic<bool> TorusDisplay::*value; const wchar_t* label; bool data; };
    static const Option kOptions[6];
    void paint(HDC target);
    void draw(Gdiplus::Graphics& g, int width, int height);
    [[nodiscard]] float scale() const;
    static LRESULT CALLBACK procedure(HWND, UINT, WPARAM, LPARAM);
    HWND window_{};
    std::shared_ptr<TorusDisplay> display_;
    std::shared_ptr<const TorusSectionData> data_;
    std::function<void(bool)> changed_;
    std::function<void(double, double)> go_;
    std::vector<Gdiplus::RectF> boxes_;
    std::vector<std::pair<Gdiplus::RectF, std::size_t>> links_;   // the bifurcations listed, and where
    std::optional<std::size_t> hot_;                              // the one under the pointer
    int lines_ = 1;
};

}  // namespace dsl
