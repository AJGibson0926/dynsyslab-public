// An explanation panel (Figure::prose): paragraphs of text wrapped to the card, with $...$ formulas set
// inline. The text shrinks until all of it fits.
#include "PlotPanelChrome.hpp"

#include "dynsyslab_viewer/MathTextDrawing.hpp"

#include <algorithm>
#include <string>
#include <vector>

namespace dsl {
namespace {

struct Word {
    std::wstring text;
    bool math = false, spaced = true;   // spaced: a blank precedes it
    float width = 0, above = 0, below = 0;
};

std::vector<Word> words(const std::wstring& paragraph) {
    std::vector<Word> out;
    std::wstring current;
    bool math = false, spaced = false;
    const auto flush = [&] {
        if (!current.empty()) { out.push_back({current, math, spaced}); spaced = false; }
        current.clear();
    };
    for (const wchar_t c : paragraph) {
        if (c == L'$') { flush(); math = !math; }
        else if (c == L' ' && !math) { flush(); spaced = true; }
        else current += c;
    }
    flush();
    return out;
}

struct Layout {
    struct Placed { const Word* word; float x, baseline; };
    std::vector<Placed> placed;
    float height = 0;
};

Layout arrange(Gdiplus::Graphics& graphics, std::vector<std::vector<Word>>& paragraphs, Gdiplus::Font& font,
               float pixels, float width) {
    Gdiplus::StringFormat format(Gdiplus::StringFormat::GenericTypographic());
    format.SetFormatFlags(format.GetFormatFlags() | Gdiplus::StringFormatFlagsMeasureTrailingSpaces);
    const float space = pixels * 0.27f, ascent = pixels * 0.92f, descent = pixels * 0.3f, leading = pixels * 0.18f;
    Layout out;
    float y = 0;
    for (auto& paragraph : paragraphs) {
        float x = 0, above = ascent, below = descent;
        std::size_t first = out.placed.size();
        const auto endLine = [&] {
            for (std::size_t i = first; i < out.placed.size(); ++i) out.placed[i].baseline = y + above;
            y += above + below + leading;
            first = out.placed.size(); x = 0; above = ascent; below = descent;
        };
        for (auto& word : paragraph) {
            if (word.math) {
                const auto extent = measureInlineMath(graphics, word.text, pixels);
                word.width = extent.width; word.above = extent.above; word.below = extent.below;
            } else {
                Gdiplus::RectF box;
                graphics.MeasureString(word.text.c_str(), -1, &font, Gdiplus::PointF(0, 0), &format, &box);
                word.width = box.Width; word.above = ascent; word.below = descent;
            }
            const float gap = x > 0 && word.spaced ? space : 0;
            if (x > 0 && x + gap + word.width > width) endLine();
            else x += gap;
            out.placed.push_back({&word, x, 0});
            x += word.width;
            above = std::max(above, word.above); below = std::max(below, word.below);
        }
        if (first < out.placed.size()) endLine();
        y += pixels * 0.55f;
    }
    out.height = y;
    return out;
}

}  // namespace

void drawPlotProse(Gdiplus::Graphics& graphics, const Figure& figure, const Gdiplus::RectF& card,
                   const theme::Fonts& fonts) {
    std::vector<std::vector<Word>> paragraphs;
    for (const auto& paragraph : figure.prose) paragraphs.push_back(words(wide(paragraph)));
    LOGFONTW description{};
    GetObjectW(fonts.body, sizeof description, &description);
    Gdiplus::FontFamily family(description.lfFaceName[0] ? description.lfFaceName : L"Segoe UI");
    const float top = card.Y + std::max(44.0f, std::abs(float(description.lfHeight)) * 2.2f);
    const Gdiplus::RectF area(card.X + 22.0f, top, card.Width - 44.0f, card.GetBottom() - top - 14.0f);
    if (area.Width < 40 || area.Height < 20) return;
    float pixels = std::max(12.0f, std::abs(float(description.lfHeight)) * 1.08f);
    for (;; pixels *= 0.93f) {
        Gdiplus::Font font(&family, pixels, Gdiplus::FontStyleRegular, Gdiplus::UnitPixel);
        const auto layout = arrange(graphics, paragraphs, font, pixels, area.Width);
        if (layout.height > area.Height && pixels > 11.0f) continue;
        const auto state = graphics.Save();
        graphics.SetClip(area, Gdiplus::CombineModeIntersect);
        Gdiplus::SolidBrush brush(theme::color(theme::plotText));
        Gdiplus::StringFormat format(Gdiplus::StringFormat::GenericTypographic());
        const float em = float(family.GetEmHeight(Gdiplus::FontStyleRegular));
        const float ascender = pixels * family.GetCellAscent(Gdiplus::FontStyleRegular) / em;
        for (const auto& item : layout.placed) {
            const float x = area.X + item.x, baseline = area.Y + item.baseline;
            if (item.word->math) drawInlineMath(graphics, item.word->text, x, baseline, pixels, theme::plotText);
            else graphics.DrawString(item.word->text.c_str(), -1, &font, Gdiplus::PointF(x, baseline - ascender),
                                     &format, &brush);
        }
        graphics.Restore(state);
        return;
    }
}

}  // namespace dsl
