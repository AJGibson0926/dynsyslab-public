#pragma once

#include "dynsyslab_viewer/Theme.hpp"

#include <windows.h>

#include <string>
#include <vector>

namespace dsl::compute {


// The time span and the numerical method of one system, at the bottom of its System page.
class SolverExecutionPane {
public:
    struct Time { HWND start{}, stop{}, step{}; };   // hidden fields of the owner
    bool create(HWND parent, const dsl::theme::Fonts& fonts, Time time);
    void nameTime(bool dimensionless);   // t or tau
    void show(bool visible, bool enabled);
    int height(int width) const;   // of the settings at this width
    void layout(int x, int y, int width, int height);
    void resetForFamily(const std::string& family);
    void load(const std::string& solverJson);
    [[nodiscard]] std::string settings() const;
    void focus();

private:
    HWND parent_{};
    HWND strip_{};   // InlineSettings over the hidden controls below
    Time time_;
    HWND method_{};
    HWND internalStep_{};
    HWND relativeTolerance_{};
    HWND absoluteTolerance_{};
    HWND maximumStep_{};
    HWND maximumInternalSteps_{};
    HWND backend_{};
    std::string baseSettings_{"{}"};

};

}  // namespace dsl::compute
