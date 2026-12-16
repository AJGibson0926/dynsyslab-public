// The TeX reading of formulas (TexMath.cpp) and their layout (MathTextDrawing.cpp). With an output path, draws a sheet of
// formulas for looking at: dynsyslab_math_text_tests sheet.png < formulas (one per line).
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "dynsyslab_viewer/Model.hpp"
#include "dynsyslab_viewer/MathText.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
void require(bool ok, const char* what) { if (!ok) throw std::runtime_error(what); }
using Role = dsl::MathTextRole;

void parsing() {
    {   // prose labels with formulas: \sqrt, \lvert, \left( and \tfrac are drawn, not spelled out
        const auto legend = dsl::parseMathText(L"exact: \\frac{1}{\\pi\\sqrt{x(1-x)}}");
        require(legend.size() == 2 && legend[1].role == dsl::MathTextRole::fraction
                && legend[1].denominator.size() == 2 && legend[1].denominator[1].role == dsl::MathTextRole::radical,
                "a square root inside a legend fraction");
        std::wstring flat;
        for (const auto& span : dsl::parseMathText(L"\\lvert\\left(x\\right)\\rvert\\bmod{}1")) flat += span.text;
        require(flat == L"|(x)| mod 1", "bars, sized parentheses and mod in a label");
    }
    const auto product = dsl::parseTexMath(L"a - b = -c");
    std::wstring text;
    int gaps = 0;
    for (const auto& span : product) { text += span.text; gaps += span.role == Role::space; }
    require(text == L"a\u2212b=\u2212c" && gaps == 4, "binary minus and relations are spaced, a sign is not");
    const auto dotted = dsl::parseTexMath(L"\\ddot{R}");
    require(dotted.size() == 1 && dotted[0].role == Role::accent && dotted[0].text == L"..", "second derivative");
    {   // Weierstrass p and an upright lim (the RPE library article)
        std::wstring flat;
        for (const auto& span : dsl::parseTexMath(L"\\wp(s)")) flat += span.text;
        require(flat.find(L"\u2118") != std::wstring::npos, "Weierstrass p");
        const auto limit = dsl::parseTexMath(L"\\lim_{t}");
        require(!limit.empty() && limit[0].text == L"lim" && limit[0].role != Role::italic, "lim is upright");
    }
    const auto bracket = dsl::parseTexMath(L"\\left[\\frac{a}{b}\\right]");
    require(bracket.size() == 1 && bracket[0].role == Role::fence && bracket[0].text == L"[]"
        && bracket[0].numerator.front().role == Role::fraction, "tall brackets hold a fraction");
    const auto upright = dsl::parseTexMath(L"p_{\\mathrm{eff}}");
    require(upright[0].role == Role::italic && upright[1].numerator[0].role == Role::normal, "variables slant, names do not");
    for (const wchar_t* formula : {L"p_{\\infty}", L"\\dot{x}", L"R", L"\\frac{dR}{dt}", L"\\mathrm{Re}\\,\\lambda", L"\\sin\\theta"})
        require(dsl::isFormula(formula), "a formula");
    for (const wchar_t* prose : {L"KROM eigenvalues", L"log10 min residual (\\mu)", L"sample index", L"\\psi_{0}:  \\lambda", L""})
        require(!dsl::isFormula(prose), "prose");
}

void axes() {
    const std::pair<const char*, const char*> cases[]{{"r = R/R0", "r"}, {"dr/dtau", "\\dot{r}"}, {"x_2 = dx_1/dt", "x_{2}"},
        {"da2/dtau", "\\dot{a}_{2}"}, {"a2/R0", "a_{2}/R_{0}"}, {"\\(\\theta_1\\)", "\\theta_{1}"},
        {"\\(\\frac{d\\theta_1}{dt}\\)", "\\dot{\\theta}_{1}"}, {"\\theta_{12}", "\\theta_{12}"},
        {"x [m]", "x\\;(\\mathrm{m})"}, {"state 3", "state 3"},
        {"\\dot{r}", "\\dot{r}"}, {"\\dot{a}_{2}", "\\dot{a}_{2}"}, {"\\dot{\\theta}_1", "\\dot{\\theta}_{1}"}};
    for (const auto& [label, symbol] : cases) require(dsl::axisSymbol(label) == symbol, label);
}

void layout(Gdiplus::Graphics& g) {
    const auto width = [&](const wchar_t* text) { return dsl::measureMathTextPixels(g, text, 40).Width; };
    const auto height = [&](const wchar_t* text) { return dsl::measureMathTextPixels(g, text, 40).Height; };
    require(width(L"q_{1}^{2}") < width(L"q_{1}") + 2, "a subscript and a superscript stand over each other");
    require(height(L"\\left(\\frac{a}{b}\\right)") > height(L"(x)"), "delimiters grow");
    require(height(L"\\ddot{R}") >= height(L"R"), "dots are above the symbol");
    const auto one = dsl::measureDisplayMath(g, L"x = y", 40), two = dsl::measureDisplayMath(g, L"x = y\nx = y", 40);
    require(two.Height > 2 * one.Height && std::abs(two.Width - one.Width) < 1, "display lines stack and align");
}

void sheet(Gdiplus::Graphics&, const wchar_t* path) {
    std::vector<std::wstring> blocks(1);
    for (std::string line; std::getline(std::cin, line);) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) blocks.emplace_back();
        else blocks.back() += (blocks.back().empty() ? L"" : L"\n") + dsl::wide(line);
    }
    Gdiplus::Bitmap image(1500, int((blocks.size() + 2) / 3) * 170);
    Gdiplus::Graphics g(&image);
    g.Clear(Gdiplus::Color::White);
    g.SetTextRenderingHint(Gdiplus::TextRenderingHintAntiAlias);
    for (std::size_t i = 0; i < blocks.size(); ++i)
        dsl::drawDisplayMath(g, blocks[i], {float(i % 3) * 500 + 10, float(i / 3) * 170 + 8, 480, 154}, 24, RGB(22, 47, 63));
    CLSID png;
    CLSIDFromString(L"{557CF406-1A04-11D3-9A73-0000F81EF32E}", &png);
    require(image.Save(path, &png) == Gdiplus::Ok, "save the sheet");
}
}  // namespace

int wmain(int argc, wchar_t** argv) {
    ULONG_PTR token = 0;
    Gdiplus::GdiplusStartupInput input;
    Gdiplus::GdiplusStartup(&token, &input, nullptr);
    int result = 0;
    try {
        Gdiplus::Bitmap surface(8, 8);
        Gdiplus::Graphics g(&surface);
        parsing();
        axes();
        layout(g);
        if (argc > 1) sheet(g, argv[1]);
        std::cout << "math text passed\n";
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; result = 1; }
    Gdiplus::GdiplusShutdown(token);
    return result;
}
