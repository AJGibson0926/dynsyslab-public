// The job board of running sweeps and the sweep plot's text helpers (SweepBoard.hpp).
#include "SweepBoard.hpp"
#include "dynsyslab_viewer/SweepFigure.hpp"

#include "dynsyslab_viewer/SweepLabels.hpp"

#include <dynsyslab/core/JobStore.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>

namespace dsl::sweepboard {
namespace {

// Text clipped to `r` with an ellipsis, vertically centred; returns its width.
float clipped(Gdiplus::Graphics& g, const std::wstring& text, const Gdiplus::RectF& r, float px, const Gdiplus::Color& color,
              bool bold = false) {
    if (r.Width <= 2 || text.empty()) return 0;
    Gdiplus::Font font(L"Segoe UI", px, bold ? Gdiplus::FontStyleBold : Gdiplus::FontStyleRegular, Gdiplus::UnitPixel);
    Gdiplus::StringFormat format;
    format.SetLineAlignment(Gdiplus::StringAlignmentCenter);
    format.SetTrimming(Gdiplus::StringTrimmingEllipsisCharacter);
    format.SetFormatFlags(Gdiplus::StringFormatFlagsNoWrap);
    Gdiplus::SolidBrush brush(color);
    g.DrawString(text.c_str(), -1, &font, r, &format, &brush);
    Gdiplus::RectF box;
    g.MeasureString(text.c_str(), -1, &font, Gdiplus::PointF(0, 0), &box);
    return std::min(box.Width, r.Width);
}

std::wstring rangeText(const SweepFigure::SweepJob& job) {
    const double span = std::max(std::abs(job.x1 - job.x0), 1e-12);
    const int d = std::clamp(static_cast<int>(std::ceil(-std::log10(span / 10))), 0, 9);
    return sweepNumberText(job.x0, d) + L"–" + sweepNumberText(job.x1, d);
}

}  // namespace

std::wstring utf16(const std::string& text) {
    if (text.empty()) return {};
    const int n = MultiByteToWideChar(CP_UTF8, 0, text.data(), static_cast<int>(text.size()), nullptr, 0);
    std::wstring out(static_cast<std::size_t>(n), L'\0');
    MultiByteToWideChar(CP_UTF8, 0, text.data(), static_cast<int>(text.size()), out.data(), n);
    return out;
}

void plainText(Gdiplus::Graphics& g, const std::wstring& text, float x, float y, float px, const Gdiplus::Color& color,
               Gdiplus::StringAlignment horizontal, Gdiplus::StringAlignment vertical) {
    Gdiplus::Font font(L"Segoe UI", px, Gdiplus::FontStyleRegular, Gdiplus::UnitPixel);
    Gdiplus::StringFormat format;
    format.SetAlignment(horizontal); format.SetLineAlignment(vertical);
    format.SetFormatFlags(Gdiplus::StringFormatFlagsNoWrap);
    Gdiplus::SolidBrush brush(color);
    const float left = horizontal == Gdiplus::StringAlignmentNear ? x
                     : horizontal == Gdiplus::StringAlignmentFar ? x - 800 : x - 400;
    g.DrawString(text.c_str(), -1, &font, Gdiplus::RectF(left, y - 40, 800, 80), &format, &brush);
}

float measurePlain(Gdiplus::Graphics& g, const std::wstring& text, float px) {
    Gdiplus::Font font(L"Segoe UI", px, Gdiplus::FontStyleRegular, Gdiplus::UnitPixel);
    Gdiplus::RectF box;
    g.MeasureString(text.c_str(), -1, &font, Gdiplus::PointF(0, 0), &box);
    return box.Width;
}

namespace {

int displayPercent(double fraction) {
    const int percent = static_cast<int>(std::lround(100.0 * std::clamp(fraction, 0.0, 1.0)));
    return fraction < 1.0 ? std::min(percent, 99) : percent;
}

}  // namespace

std::wstring percentText(double fraction) {
    return std::to_wstring(displayPercent(fraction)) + L"%";
}

std::string durationText(double seconds) {
    if (!(seconds >= 0)) return "?";
    const auto total = static_cast<long long>(std::llround(seconds / 60.0));
    if (total < 1) return "< 1 min";
    if (total < 60) return std::to_string(total) + " min";
    if (total < 48 * 60) return std::to_string(total / 60) + " h " + std::to_string(total % 60) + " min";
    return std::to_string(total / 1440) + " d " + std::to_string(total / 60 % 24) + " h";
}

std::string counted(std::size_t n, const std::string& noun) { return std::to_string(n) + " " + noun + (n == 1 ? "" : "s"); }

// One sweep by name, several by count; active chunks and workers; failing chunks.
std::string runSummary(const std::vector<SweepFigure::SweepRun>& runs, std::size_t jobs) {
    std::size_t workers = 0;
    std::size_t active = 0;
    for (const auto& run : runs) {
        workers += run.workers;
        active += run.workers > 0;
    }
    const auto waiting = runs.size() - active;
    std::string head;
    if (runs.size() == 1 && active)
        head = "Running: " + runs.front().label + ", " + std::to_string(displayPercent(runs.front().fraction))
            + "%, ETA " + durationText(runs.front().eta);
    else {
        if (active) head = "Running: " + counted(active, "sweep");
        if (waiting) head += (head.empty() ? "Waiting: " : " · waiting: ") + counted(waiting, "sweep");
    }
    return head + ", " + counted(jobs, "chunk") + ", " + counted(workers, "worker");
}

std::string shortHost(const std::string& host) {
    auto name = host.substr(0, host.find_first_of("-._"));
    if (name.empty()) name = host;
    return name.size() > 10 ? name.substr(0, 10) : name;
}

std::string hostsSummary(const std::vector<SweepFigure::SweepJob>& jobs) {
    if (jobs.empty()) return {};
    struct Host { std::set<std::string> workers; std::size_t overdue{}; };
    std::map<std::string, Host> hosts;
    std::string local;
    try { local = dynsyslab::core::currentHost(); } catch (...) {}
    if (local.empty()) local = "this PC";
    for (const auto& job : jobs) {
        auto& host = hosts[job.host.empty() ? std::string() : job.host];
        if (job.failed) ++host.overdue;
        else host.workers.insert(job.worker);
    }
    std::string line = "Hosts:";
    bool first = true;
    for (const auto& [name, host] : hosts) {
        line += first ? " " : " \xc2\xb7 ";
        first = false;
        line += (name.empty() ? local : name) + " " + counted(host.workers.size(), "worker");
        if (!name.empty() && !host.workers.empty()) line += " (connected)";
        if (host.overdue) line += ", " + counted(host.overdue, "chunk") + " with worker issues";
    }
    return line;
}

Palette lightPalette() {
    return {Gdiplus::Color(255, 255, 255, 255), Gdiplus::Color(255, 250, 251, 252), Gdiplus::Color(255, 0xd6, 0xdb, 0xe0),
            Gdiplus::Color(255, 0x1a, 0x1a, 0x1a), Gdiplus::Color(255, 0x5c, 0x66, 0x70), Gdiplus::Color(255, 0x25, 0x7d, 0xe0),
            Gdiplus::Color(255, 0x23, 0x8b, 0x52), Gdiplus::Color(255, 0xc8, 0x32, 0x2b)};
}

namespace {
struct CardLine {
    std::wstring text;
    Gdiplus::Color color;
    bool bold = false;
};
// The passes of one refinement are scheduled as separate sweeps named "<name> · Pass N" and shown as one card whose pages
// are the passes. Display only: the sweeps stay independent jobs.
std::string groupKey(const std::string& label) {
    const auto at = label.rfind(" \xc2\xb7 Pass ");
    return at == std::string::npos ? std::string() : label.substr(0, at);
}
std::map<std::string, std::size_t>& cardPages() { static std::map<std::string, std::size_t> pages; return pages; }
struct Card {
    std::string group;
    std::size_t members = 1, page = 0;
    float markLeft = 0;   // where the "<" mark starts, from the card's left
    std::vector<CardLine> lines;
    float width = 0, left = 0;
    std::size_t index{};
    PriorityLevel level{};
    std::size_t pinned{};
    bool bad = false;
    std::size_t visibleRows(bool compact) const { return compact ? std::min<std::size_t>(4, lines.size()) : lines.size(); }
};

std::vector<Card> layoutCards(Gdiplus::Graphics& g, const std::vector<SweepFigure::SweepRun>& runs,
                             const std::vector<SweepFigure::SweepJob>& jobs, float scale, const Palette& p, bool compact) {
    std::vector<Card> cards;
    Gdiplus::Font plain(L"Segoe UI", 11 * scale, Gdiplus::FontStyleRegular, Gdiplus::UnitPixel);
    Gdiplus::Font bold(L"Segoe UI", 11 * scale, Gdiplus::FontStyleBold, Gdiplus::UnitPixel);
    // One card per refinement group (or per ungrouped run), in order of first appearance.
    std::vector<std::vector<std::size_t>> groups;
    std::map<std::string, std::size_t> where;
    for (std::size_t i = 0; i < runs.size(); ++i) {
        const auto key = groupKey(runs[i].label);
        const auto found = key.empty() ? where.end() : where.find(key);
        if (found == where.end()) {
            if (!key.empty()) where[key] = groups.size();
            groups.push_back({i});
        } else groups[found->second].push_back(i);
    }
    for (const auto& members : groups) {
        const auto key = groupKey(runs[members.front()].label);
        const auto page = members.size() > 1 ? cardPages()[key] % members.size() : 0;
        const auto& run = runs[members[page]];
        Card card;
        card.group = members.size() > 1 ? key : std::string();
        card.members = members.size();
        card.page = page;
        card.index = members[page];
        card.level = priorityLevel(run.priority);
        card.bad = !run.status.empty() && run.status != "queued" && run.status != "paused" && run.status.rfind("stopped", 0) != 0;
        card.lines.push_back({utf16(run.label), p.ink, true});
        card.lines.push_back({percentText(run.fraction) + L"  ETA " + utf16(durationText(run.eta)) + L"  ·  "
            + utf16(counted(run.chunks, "chunk") + ", " + counted(run.workers, "worker")), p.ink});
        if (!run.status.empty()) card.lines.push_back({utf16(run.status), card.bad ? p.failing : p.sub});
        card.pinned = card.lines.size();
        bool hasChunk = false;
        for (const auto& chunk : jobs) {
            if (chunk.sweepId != run.sweepId) continue;
            hasChunk = true;
            card.bad |= chunk.failed;
            auto line = rangeText(chunk) + L"  ·  ";
            const bool publishing = chunk.status.rfind("Publishing", 0) == 0;
            if (publishing) line += utf16(chunk.status);
            else {
                line += percentText(chunk.fraction) + L"  ETA " + utf16(durationText(chunk.eta));
                if (!chunk.status.empty()) line += L"  ·  " + utf16(chunk.status);
            }
            if (!chunk.host.empty()) line += L"  @ " + utf16(chunk.host);
            card.lines.push_back({std::move(line), chunk.failed ? p.failing : p.sub});
        }
        if (!hasChunk && (run.status.empty() || run.status == "queued"))
            card.lines.push_back({L"Waiting for a worker", p.sub});
        for (const auto& row : card.lines) {
            Gdiplus::RectF box;
            g.MeasureString(row.text.c_str(), -1, row.bold ? &bold : &plain, Gdiplus::PointF(0, 0), &box);
            card.width = std::max(card.width, std::ceil(box.Width) + 15 * scale);
        }
        if (card.members > 1) card.width += 46 * scale;   // room for "2/3  <  >" on the title line
        if (card.lines.size() > card.visibleRows(compact)) card.width += 8 * scale;
        cards.push_back(std::move(card));
    }
    return cards;
}

struct BoardLayout {
    BoardSize size{0, 0};
    std::array<float, 4> edges{};
};

BoardLayout arrange(std::vector<Card>& cards, float scale, bool compact, float viewport = 0) {
    BoardLayout result;
    result.size.height = 26*scale;
    for (const auto& card : cards)
        result.size.height = std::max(result.size.height, ((compact ? 26 : 23) + 13 * float(card.visibleRows(compact))) * scale);
    if (!compact) {
        for (auto& card : cards) {
            card.left = result.size.width;
            result.size.width += card.width + 4*scale;
        }
        return result;
    }
    // Reserve a drop target even for the tiers with no current jobs.
    std::array<float, 3> widths{};
    for (const auto& card : cards) widths[static_cast<int>(card.level)] += card.width + 4*scale;
    for (auto& width : widths) width = std::max(74*scale, width);
    const auto extra = std::max(0.f, viewport - widths[0]-widths[1]-widths[2])/3;
    for (int i = 0; i < 3; ++i) result.edges[i+1] = result.edges[i]+widths[i]+extra;
    auto next = result.edges;
    for (auto& card : cards) {
        const auto group = static_cast<int>(card.level);
        card.left = next[group];
        next[group] += card.width+4*scale;
    }
    result.size.width = result.edges.back();
    return result;
}

const std::array<Gdiplus::Color, 3> priorityColors{
    Gdiplus::Color(255,120,64,174), Gdiplus::Color(255,37,100,174), Gdiplus::Color(255,202,107,30)};
} // namespace

BoardSize boardSize(Gdiplus::Graphics& g, const std::vector<SweepFigure::SweepRun>& runs,
                    const std::vector<SweepFigure::SweepJob>& jobs, bool open, float scale, bool compact) {
    if (!open) return {0, 26 * scale};
    auto cards = layoutCards(g, runs, jobs, scale, lightPalette(), compact);
    return arrange(cards, scale, compact).size;
}

std::optional<BoardCardHit> boardCardAt(Gdiplus::Graphics& g, const std::vector<SweepFigure::SweepRun>& runs,
    const std::vector<SweepFigure::SweepJob>& jobs, const Gdiplus::PointF& point, float scale, bool compact, float viewport) {
    auto cards = layoutCards(g, runs, jobs, scale, lightPalette(), compact);
    arrange(cards, scale, compact, viewport);
    for (std::size_t i = 0; i < cards.size(); ++i) {
        const auto& card = cards[i];
        const Gdiplus::RectF bounds(card.left, (compact ? 19 : 15)*scale,
            card.width, (8 + 13*float(card.visibleRows(compact)))*scale);
        if (bounds.Contains(point)) {
            BoardCardHit hit{card.index, card.lines.size() - card.visibleRows(compact), point.Y < bounds.Y+17*scale,
                             card.group, card.members, 0};
            if (card.members > 1 && point.Y < bounds.Y + 15*scale && point.X > bounds.GetRight() - 24*scale)
                hit.pageDelta = point.X < bounds.GetRight() - 12*scale ? -1 : 1;
            return hit;
        }
    }
    return {};
}

void flipCardPage(const std::string& group, std::size_t members, int delta) {
    if (group.empty() || members < 2) return;
    auto& page = cardPages()[group];
    page = (page % members + members + std::size_t(delta + int(members))) % members;
}

PriorityLevel boardPriorityAt(Gdiplus::Graphics& g, const std::vector<SweepFigure::SweepRun>& runs,
    const std::vector<SweepFigure::SweepJob>& jobs, float x, float scale, float viewport) {
    auto cards = layoutCards(g, runs, jobs, scale, lightPalette(), true);
    const auto layout = arrange(cards, scale, true, viewport);
    if (x < layout.edges[1]) return PriorityLevel::high;
    if (x < layout.edges[2]) return PriorityLevel::normal;
    return PriorityLevel::low;
}

void drawEtaLegend(Gdiplus::Graphics& g, const Gdiplus::RectF& area, SweepFigure::SweepEta page,
                   SweepFigure::SweepEta system, float s, const Gdiplus::Color& ink) {
    const float text = 11 * s;
    const auto value = [](SweepFigure::SweepEta eta) -> std::wstring {
        if (!eta.active) return L"—";
        if (eta.estimated != eta.active) return L"Estimating";
        return L"~" + utf16(durationText(eta.seconds));
    };
    const auto times = L"Page ETA  " + value(page) + L"    System ETA  " + value(system);
    float x = area.X + 5*s;
    x += clipped(g, times, {x, area.Y, area.GetRight()-x, area.Height}, text, ink) + 18*s;
    const std::array<const wchar_t*, 3> labels{L"High", L"Normal", L"Low"};
    for (std::size_t i = 0; i < labels.size(); ++i) {
        const float width = measurePlain(g, labels[i], text) + 15*s;
        if (x + width > area.GetRight()) break;
        Gdiplus::SolidBrush swatch(priorityColors[i]);
        g.FillRectangle(&swatch, x, area.Y + (area.Height-5*s)/2, 7*s, 5*s);
        clipped(g, labels[i], {x+9*s, area.Y, width-9*s, area.Height}, text, ink);
        x += width;
    }
}

float drawBoard(Gdiplus::Graphics& g, const Gdiplus::RectF& area, const std::vector<SweepFigure::SweepRun>& runs,
                const std::vector<SweepFigure::SweepJob>& jobs, bool open, float s, const Palette& p, bool toggle, float offset, const CardScroll* scroll, std::optional<PriorityLevel> drop) {
    const bool compact = scroll != nullptr;
    if (runs.empty() || area.Width < 40 * s) return area.Y;
    const float text = 11 * s, line = 13 * s, pad = 4 * s;
    const auto hosts = utf16(hostsSummary(jobs));
    float right = area.GetRight();
    if (toggle) {   // the fold marker at the top right; the whole board is the click target
        const std::wstring mark = open ? L"[−]" : L"[+]";
        const float w = measurePlain(g, mark, text) + 2 * s;
        clipped(g, mark, {right - w, area.Y, w, line}, text, p.accent);
        right -= w + 6 * s;
    }
    // The head line: the summary, failing chunks in red, then the hosts.
    std::size_t failing = 0;
    for (const auto& job : jobs) failing += job.failed ? 1 : 0;
    float x = area.X;
    x += clipped(g, utf16(runSummary(runs, jobs.size())), {x, area.Y, right - x, line}, text, p.ink) + 8 * s;
    if (failing && x < right)
        x += clipped(g, utf16(counted(failing, "chunk") + (failing == 1 ? " needs attention" : " need attention")), {x, area.Y, right - x, line}, text, p.failing, true) + 8 * s;
    if (!open) {
        clipped(g, hosts, {area.X, area.Y + line, right - area.X, line}, text, p.sub);
        return area.Y + 2 * line;
    }
    if (x < right) clipped(g, hosts, {x, area.Y, right - x, line}, text, p.sub);
    auto cards = layoutCards(g, runs, jobs, s, p, compact);
    const auto layout = arrange(cards, s, compact, area.Width);
    const float top = area.Y + (compact ? 19 : 15) * s;
    const auto saved = g.Save();
    const float strip = compact ? area.Y+14*s : top;
    g.SetClip(Gdiplus::RectF(area.X, strip, area.Width, std::max(0.0f, area.GetBottom() - strip)),
              Gdiplus::CombineModeIntersect);
    if (compact) for (int i = 0; i < 3; ++i) {
        const float x0 = area.X-offset+layout.edges[i], x1 = area.X-offset+layout.edges[i+1];
        Gdiplus::SolidBrush bar(priorityColors[i]);
        g.FillRectangle(&bar, x0, strip, x1-x0, 3*s);
        if (drop && static_cast<int>(*drop) == i) {
            Gdiplus::Pen hint(priorityColors[i], 1.5f*s);
            g.DrawRectangle(&hint, x0, strip, x1-x0, std::max(1.f, area.GetBottom()-strip));
        }
    }
    for (std::size_t i = 0; i < cards.size(); ++i) {
        const auto& card = cards[i];
        const float cx = area.X - offset + card.left;
        const float height = 2 * pad + line * static_cast<float>(card.visibleRows(compact));
        if (cx + card.width > area.X && cx < area.GetRight()) {
            const float y0 = top;
            const Gdiplus::RectF cell(cx, y0, card.width, height);
            Gdiplus::SolidBrush face(p.cell);
            Gdiplus::Pen border(p.frame, 1.0f);
            Gdiplus::SolidBrush bar(card.bad ? p.failing : p.running);
            g.FillRectangle(&face, cell);
            g.DrawRectangle(&border, cell);
            g.FillRectangle(&bar, cx, y0, 3 * s, height);
            float y = y0 + pad;
            const auto visible = card.visibleRows(compact);
            const auto hidden = card.lines.size() - visible;
            std::size_t shift = 0;
            if (hidden) {
                const auto found = scroll->find(runs[card.index].sweepId);
                if (found != scroll->end()) shift = std::min(hidden, found->second);
            }
            for (std::size_t j = 0; j < visible; ++j) {
                const auto& row = card.lines[j + (j < card.pinned ? 0 : shift)];
                const float reserve = j == 0 && card.members > 1 ? 46 * s : 0;
                clipped(g, row.text, {cx + 3*s + pad, y, card.width - 3*s - 2*pad - (hidden ? 8*s : 0) - reserve, line},
                    text, row.color, row.bold);
                y += line;
            }
            if (card.members > 1) {   // "2/3  <  >": the pages are the passes of this refinement
                const float right = cell.GetRight() - 4*s;
                clipped(g, L">", {right - 10*s, y0 + pad, 10*s, line}, text, p.accent, true);
                clipped(g, L"<", {right - 22*s, y0 + pad, 10*s, line}, text, p.accent, true);
                clipped(g, std::to_wstring(card.page + 1) + L"/" + std::to_wstring(card.members),
                        {right - 46*s, y0 + pad, 22*s, line}, text, p.sub);
            }
            if (hidden) {
                const float trackX = cell.GetRight()-5*s;
                const float trackTop = y0+pad+line*card.pinned;
                const float trackHeight = line*(visible-card.pinned);
                const float thumbHeight = std::max(5*s, trackHeight*(visible-card.pinned)/(card.lines.size()-card.pinned));
                const float thumbY = trackTop+(trackHeight-thumbHeight)*float(shift)/hidden;
                Gdiplus::SolidBrush rail(p.frame), thumb(p.sub);
                g.FillRectangle(&rail, trackX, trackTop, 2*s, trackHeight);
                g.FillRectangle(&thumb, trackX, thumbY, 2*s, thumbHeight);
            }
        }
    }
    g.Restore(saved);
    return area.Y + layout.size.height;
}

}  // namespace dsl::sweepboard
