// The Solver's inline values and mathematical labels: the Viewer's controls with the parameter book's number format.
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_compute/ScientificParameterFormatting.hpp"
#include "dynsyslab_viewer/InlineValue.hpp"

#include <iomanip>
#include <limits>
#include <sstream>

namespace dsl::compute {

HWND makeInlineValue(HWND parent, int id, const wchar_t* text, HFONT font) {
    return dsl::createInlineValue(parent, id, text, font);
}

HWND makeScientificInlineValue(HWND parent, int id, const wchar_t* text, HFONT font) {
    dsl::InlineValueFormat format;
    format.accept = [](std::wstring& value) {
        double numeric = 0.0;
        if (!parseScientificParameterInput(value, numeric)) return false;
        std::wostringstream canonical;
        canonical << std::setprecision(std::numeric_limits<double>::max_digits10) << std::defaultfloat << numeric;
        value = canonical.str();
        return true;
    };
    format.tex = [](const std::wstring& value) {
        double numeric = 0.0;
        return parseScientificParameterInput(value, numeric) ? scientificParameterTex(numeric, false) : std::wstring{};
    };
    return dsl::createInlineValue(parent, id, text, font, std::move(format));
}

HWND makeMathLabel(HWND parent, const wchar_t* latex, HFONT body) {
    return dsl::createMathLabel(parent, latex, body);
}

}  // namespace dsl::compute
