#include "PlotLegendPlan.hpp"

#include "PlotLegend.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "dynsyslab_viewer/MathText.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"

#include <algorithm>
#include <numeric>
#include <string>

namespace dsl {
namespace {
constexpr float kSample = 30.0f, kSampleGap = 6.0f, kEntryGap = 22.0f, kColumnGap = 18.0f, kBlockGap = 14.0f;

// An entry's lines: its label split at "\n", and when wrapping, after its first colon.
std::vector<std::string> entryLines(const std::string& label, bool wrap) {
    std::vector<std::string> lines;
    std::size_t start = 0;
    for (std::size_t at; (at = label.find('\n', start)) != std::string::npos; start = at + 1) lines.push_back(label.substr(start, at - start));
    lines.push_back(label.substr(start));
    if (wrap && lines.size() == 1) {
        const auto colon = lines[0].find(':');
        if (colon != std::string::npos && colon + 1 < lines[0].size()) {
            auto rest = lines[0].substr(colon + 1);
            rest.erase(0, rest.find_first_not_of(' '));
            if (!rest.empty()) lines = {lines[0].substr(0, colon + 1), rest};
        }
    }
    return lines;
}

struct Measured { float width = 0, height = 0, line = 0; std::vector<std::string> lines; };
Measured measure(Gdiplus::Graphics& graphics, const Figure& figure, std::size_t trace, bool wrap, const theme::Fonts& fonts) {
    Measured m;
    m.lines = entryLines(figure.traces[trace].label, wrap);
    if (wrap && m.lines.size() == 2 && entryLines(figure.traces[trace].label, false).size() == 1) {   // only long entries wrap
        const auto whole = measureMathText(graphics, wide(scientificMathLabel(figure.traces[trace].label)), fonts.caption);
        if (whole.Width <= 6.0f * whole.Height) m.lines = entryLines(figure.traces[trace].label, false);
    }
    float text = 0;
    for (const auto& line : m.lines) {
        const auto size = measureMathText(graphics, wide(scientificMathLabel(line)), fonts.caption);
        text = std::max(text, size.Width);
        m.line = std::max(m.line, size.Height);
    }
    m.width = kSample + kSampleGap + text + 4.0f;
    m.height = std::max(22.0f, m.line * static_cast<float>(m.lines.size()) + 4.0f);
    return m;
}

// The widths of `columns` aligned columns, row by row.
std::vector<float> columnWidths(const std::vector<float>& w, std::size_t columns) {
    std::vector<float> out(std::min(columns, w.size()), 0.0f);
    for (std::size_t k = 0; k < w.size(); ++k) out[k % columns] = std::max(out[k % columns], w[k]);
    return out;
}
bool columnsFit(const std::vector<float>& w, std::size_t columns, float width) {
    const auto c = columnWidths(w, columns);
    return std::accumulate(c.begin(), c.end(), kEntryGap * float(c.size() - 1)) <= width;
}

// Rows across `width`, in order (Figure::legendColumns entries each when given and they fit): as few as a greedy fill needs, the entries then split among them so the widest row is
// as narrow as it can be (a balanced partition), which keeps neighbours such as a conjugate pair together. Row starts.
std::vector<std::size_t> rowStarts(Gdiplus::Graphics& g, const Figure& f, const std::vector<std::size_t>& entries, bool wrap, float width,
                                   const theme::Fonts& fonts, std::vector<float>* heights = nullptr) {
    std::vector<float> w, h;
    for (const auto e : entries) { const auto m = measure(g, f, e, wrap, fonts); w.push_back(m.width); h.push_back(m.height); }
    std::size_t rows = 0;
    float row = 0;
    for (const auto x : w) {
        const float next = row == 0 ? x : row + kEntryGap + x;
        if (row == 0 || next > width) { ++rows; row = x; } else row = next;
    }
    const std::size_t n = w.size();
    if (!n) return {};
    if (const auto columns = std::size_t(std::max(0, f.legendColumns)); columns && columnsFit(w, columns, width)) {
        std::vector<std::size_t> starts;
        for (std::size_t k = 0; k < n; k += columns) starts.push_back(k);
        if (heights) {
            heights->clear();
            for (const auto k : starts) heights->push_back(*std::max_element(h.begin() + std::ptrdiff_t(k), h.begin() + std::ptrdiff_t(std::min(n, k + columns))));
        }
        return starts;
    }
    const auto span = [&](std::size_t a, std::size_t b) { float s = 0; for (std::size_t k = a; k < b; ++k) s += w[k] + (k > a ? kEntryGap : 0.0f); return s; };
    // best[r][k]: the narrowest widest row splitting the first k entries into r rows
    std::vector<std::vector<float>> best(rows + 1, std::vector<float>(n + 1, INFINITY));
    std::vector<std::vector<std::size_t>> cut(rows + 1, std::vector<std::size_t>(n + 1, 0));
    best[0][0] = 0;
    for (std::size_t r = 1; r <= rows; ++r)
        for (std::size_t k = 1; k <= n; ++k)
            for (std::size_t j = r - 1; j < k; ++j) {
                const float v = std::max(best[r - 1][j], span(j, k));
                if (v < best[r][k]) { best[r][k] = v; cut[r][k] = j; }
            }
    std::vector<std::size_t> starts(rows);
    for (std::size_t r = rows, k = n; r > 0; --r) { starts[r - 1] = cut[r][k]; k = cut[r][k]; }
    if (heights) {
        heights->clear();
        for (std::size_t r = 0; r < rows; ++r) {
            float tallest = 0;
            for (std::size_t k = starts[r]; k < (r + 1 < rows ? starts[r + 1] : n); ++k) tallest = std::max(tallest, h[k]);
            heights->push_back(tallest);
        }
    }
    return starts;
}
float rowsHeight(Gdiplus::Graphics& g, const Figure& f, const std::vector<std::size_t>& entries, bool wrap, float width, const theme::Fonts& fonts) {
    std::vector<float> heights;
    (void)rowStarts(g, f, entries, wrap, width, fonts, &heights);
    float total = 0;
    for (const auto x : heights) total += x;
    return total;
}
// Columns of at most `height`: their total width (0 when an entry is taller than the space).
float columnsWidth(Gdiplus::Graphics& g, const Figure& f, const std::vector<std::size_t>& entries, bool wrap, float height, const theme::Fonts& fonts) {
    float total = 0, column = 0, used = 0;
    for (const auto e : entries) {
        const auto m = measure(g, f, e, wrap, fonts);
        if (m.height > height) return 0;
        if (used > 0 && used + m.height > height) { total += column + kColumnGap; column = 0; used = 0; }
        column = std::max(column, m.width); used += m.height;
    }
    return total + column;
}

// The tallest column's height, as columnsWidth lays them out.
float columnsHeight(Gdiplus::Graphics& g, const Figure& f, const std::vector<std::size_t>& entries, bool wrap, float height, const theme::Fonts& fonts) {
    float tallest = 0, used = 0;
    for (const auto e : entries) {
        const auto m = measure(g, f, e, wrap, fonts);
        if (used > 0 && used + m.height > height) { tallest = std::max(tallest, used); used = 0; }
        used += m.height;
    }
    return std::max(tallest, used);
}

Gdiplus::RectF squareIn(const Gdiplus::RectF& r) {
    const float side = std::min(r.Width, r.Height);
    return {r.X + (r.Width - side) / 2.0f, r.Y + (r.Height - side) / 2.0f, side, side};
}

std::vector<std::size_t> spotEntries(const Figure& figure, const std::vector<std::size_t>& positions) {
    const auto all = legendTraces(figure);
    std::vector<std::size_t> out;
    for (const auto p : positions) if (p < all.size()) out.push_back(all[p]);
    return out;
}

}  // namespace

std::optional<LegendPlan> planLegends(const Figure& figure, const Gdiplus::RectF& card, const Gdiplus::RectF& frame,
                                      float colorbarReserve, const theme::Fonts& fonts) {
    if (!figureShowsLegend(figure)) return std::nullopt;
    Gdiplus::Bitmap probe(1, 1);
    Gdiplus::Graphics g(&probe);
    const auto entries = legendTraces(figure);
    const bool square = figure.square && figure.kind != "phase";
    const float bandWidth = card.Width - 28.0f;
    // The plot and the blocks for entries above (`top`), below, left and beside (`right`).
    struct Ask { std::vector<std::size_t> top, bottom, left, right; bool wrap = false; float share = 0.5f; };   // share of the card a legend may take
    const auto layout = [&](const Ask& a) -> std::optional<LegendPlan> {
        LegendPlan plan;
        auto plot = frame;
        const float top = a.top.empty() ? 0 : rowsHeight(g, figure, a.top, a.wrap, bandWidth, fonts) + 8.0f;
        const float bottom = a.bottom.empty() ? 0 : rowsHeight(g, figure, a.bottom, a.wrap, bandWidth, fonts) + 8.0f;
        if (top + bottom > 0.9f * a.share * card.Height) return std::nullopt;
        plot.Y += top; plot.Height -= top + bottom;
        const float side = plot.Height;
        const float right = a.right.empty() ? 0 : columnsWidth(g, figure, a.right, a.wrap, side, fonts);
        const float left = a.left.empty() ? 0 : columnsWidth(g, figure, a.left, a.wrap, side, fonts);
        if ((!a.right.empty() && right <= 0) || (!a.left.empty() && left <= 0)) return std::nullopt;
        const float rightRoom = right > 0 ? right + kBlockGap + colorbarReserve : 0, leftRoom = left > 0 ? left + kBlockGap : 0;
        if (rightRoom + leftRoom > a.share * card.Width) return std::nullopt;
        plot.X += leftRoom; plot.Width -= leftRoom + rightRoom;
        if (plot.Width < 40 || plot.Height < 40) return std::nullopt;
        if (square) {   // the square beside its legends; the whole group (axis labels, plot, legend) centred in the card
            const float sideLength = std::min(plot.Width, plot.Height), spare = plot.Width - sideLength;
            float x = plot.X + spare / 2.0f;
            if (a.left.empty()) {
                const float axes = frame.X - card.X, group = axes + sideLength + (rightRoom > 0 ? rightRoom : colorbarReserve);
                x = card.X + std::max(0.0f, (card.Width - group) / 2.0f) + axes;
            }
            plot = {x, plot.Y + (plot.Height - sideLength) / 2.0f, sideLength, sideLength};
        }
        if (!a.top.empty()) plan.blocks.push_back({LegendBlock::Kind::rows, {card.X + 14.0f, frame.Y, bandWidth, top - 8.0f}, a.top, a.wrap});
        if (!a.bottom.empty())
            plan.blocks.push_back({LegendBlock::Kind::rows, {card.X + 14.0f, card.GetBottom() - bottom, bandWidth, bottom - 4.0f}, a.bottom, a.wrap});
        if (!a.right.empty())
        {   // centred against the plot's height
            const float used = columnsHeight(g, figure, a.right, a.wrap, side, fonts);
            plan.blocks.push_back({LegendBlock::Kind::column, {plot.GetRight() + colorbarReserve + kBlockGap,
                plot.Y + std::max(0.0f, (plot.Height - used) / 2.0f), right, std::min(side, used + 1.0f)}, a.right, a.wrap});
        }
        if (!a.left.empty()) plan.blocks.push_back({LegendBlock::Kind::column, {card.X + 10.0f, plot.Y, left, side}, a.left, a.wrap});
        plan.plot = plot;
        return plan;
    };
    // Explicit blocks: Figure::legends, or a single placement.
    if (!figure.legends.empty() || figure.legendPlacement == "top" || figure.legendPlacement == "bottom"
        || figure.legendPlacement == "right" || figure.legendPlacement == "left") {
        Ask a;
        if (figure.legends.empty()) {
            auto& to = figure.legendPlacement == "top" ? a.top : figure.legendPlacement == "bottom" ? a.bottom
                     : figure.legendPlacement == "right" ? a.right : a.left;
            to = entries;
        } else
            for (const auto& spec : figure.legends) {
                auto chosen = spotEntries(figure, spec.entries);
                auto& to = spec.placement == "top" ? a.top : spec.placement == "bottom" ? a.bottom : spec.placement == "left" ? a.left : a.right;
                to.insert(to.end(), chosen.begin(), chosen.end());
                a.wrap = a.wrap || spec.wrap;
            }
        auto plan = layout(a);
        // A spectrum's legend stays below it, with or without the pseudospectrum: one layout, one size of square.
        const bool chosen = figure.settingsBefore.count("legend") != 0;   // in the plot's settings: shown there whatever it costs
        if (square && figure.kind == "spectrum" && !chosen && plan && plan->plot.Width < 0.6f * std::min(frame.Width, frame.Height))
            return std::nullopt;   // a small card belongs to the data
        if (plan) return plan;
        a.wrap = true;
        if (plan = layout(a); plan || !chosen) return plan;   // nullopt: it does not fit, and the legend goes inside
        a.share = 0.8f;
        return layout(a);
    }
    if (legendSpot(figure) != LegendSpot::automatic) return std::nullopt;
    // Automatic: every split of the entries, widest above, and the one that leaves the largest plot.
    std::vector<std::size_t> order(entries.size());
    std::iota(order.begin(), order.end(), 0);
    std::vector<float> widths;
    for (const auto e : entries) widths.push_back(measure(g, figure, e, false, fonts).width);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return widths[a] > widths[b]; });
    std::optional<LegendPlan> best;
    double bestScore = -1;
    for (std::size_t above = 0; above <= entries.size(); ++above)
        for (const bool wrap : {false, true}) {
            Ask a;
            a.wrap = wrap;
            std::vector<bool> up(entries.size(), false);
            for (std::size_t k = 0; k < above; ++k) up[order[k]] = true;
            for (std::size_t k = 0; k < entries.size(); ++k) (up[k] ? a.top : a.right).push_back(entries[k]);
            const auto plan = layout(a);
            if (!plan) continue;
            // The plot's area; one block is a little better than two of the same size.
            const double score = double(plan->plot.Width) * plan->plot.Height * (plan->blocks.size() > 1 ? 0.98 : 1.0) * (wrap ? 0.995 : 1.0);
            if (score > bestScore) { bestScore = score; best = plan; }
        }
    return best;
}

void drawLegendBlock(Gdiplus::Graphics& graphics, const Figure& figure, const LegendBlock& block, const theme::Fonts& fonts) {
    const auto draw = [&](std::size_t trace, const Measured& m, float x, float y) {
        drawLegendSample(graphics, figure.traces[trace], trace, x, y + std::min(m.height, m.line + 4.0f) * 0.5f, kSample);
        for (std::size_t l = 0; l < m.lines.size(); ++l)
            drawMathText(graphics, wide(scientificMathLabel(m.lines[l])),
                {x + kSample + kSampleGap, y + 2.0f + m.line * static_cast<float>(l), m.width - kSample - kSampleGap + 2.0f, m.line + 2.0f},
                fonts.caption, theme::plotText);
    };
    if (block.kind == LegendBlock::Kind::rows) {   // centred, balanced rows
        const auto starts = rowStarts(graphics, figure, block.entries, block.wrap, block.area.Width, fonts);
        std::vector<std::vector<std::pair<std::size_t, Measured>>> rows(starts.size());
        for (std::size_t k = 0, r = 0; k < block.entries.size(); ++k) {
            while (r + 1 < starts.size() && k >= starts[r + 1]) ++r;
            rows[r].emplace_back(block.entries[k], measure(graphics, figure, block.entries[k], block.wrap, fonts));
        }
        float y = block.area.Y;
        std::vector<float> w;
        for (const auto& r : rows) for (const auto& [e, m] : r) w.push_back(m.width);
        if (const auto columns = std::size_t(std::max(0, figure.legendColumns)); columns && !w.empty() && columnsFit(w, columns, block.area.Width)) {
            const auto c = columnWidths(w, columns);   // aligned columns, the whole centred
            const float left = block.area.X + (block.area.Width - std::accumulate(c.begin(), c.end(), kEntryGap * float(c.size() - 1))) / 2.0f;
            for (const auto& r : rows) {
                float x = left, height = 0;
                for (std::size_t k = 0; k < r.size(); ++k) { draw(r[k].first, r[k].second, x, y); x += c[k] + kEntryGap; height = std::max(height, r[k].second.height); }
                y += height;
            }
            return;
        }
        for (const auto& r : rows) {
            float width = 0, height = 0;
            for (const auto& [e, m] : r) { width += (width > 0 ? kEntryGap : 0) + m.width; height = std::max(height, m.height); }
            float x = block.area.X + std::max(0.0f, (block.area.Width - width) / 2.0f);
            for (const auto& [e, m] : r) { draw(e, m, x, y + (height - m.height) / 2.0f); x += m.width + kEntryGap; }
            y += height;
        }
        return;
    }
    float x = block.area.X, y = block.area.Y, column = 0;
    for (const auto e : block.entries) {
        const auto m = measure(graphics, figure, e, block.wrap, fonts);
        if (y > block.area.Y && y + m.height > block.area.GetBottom()) { x += column + kColumnGap; y = block.area.Y; column = 0; }
        draw(e, m, x, y);
        y += m.height; column = std::max(column, m.width);
    }
}

}  // namespace dsl
