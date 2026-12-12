// The job board of running sweeps and the sweep plot's text helpers (SweepBoard.hpp).
#include "SweepBoard.hpp"

#include "dynsyslab_viewer/SweepLabels.hpp"

#include <dynsyslab/core/JobStore.hpp>

#include <algorithm>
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

std::wstring rangeText(const Figure::SweepJob& job) {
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
std::string runSummary(const std::vector<Figure::SweepRun>& runs, std::size_t jobs) {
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

std::string hostsSummary(const std::vector<Figure::SweepJob>& jobs) {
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
struct Card {
    std::vector<CardLine> lines;
    float width = 0;
    bool bad = false;
};

std::vector<Card> layoutCards(Gdiplus::Graphics& g, const std::vector<Figure::SweepRun>& runs,
                             const std::vector<Figure::SweepJob>& jobs, float scale, const Palette& p) {
    std::vector<Card> cards;
    Gdiplus::Font plain(L"Segoe UI", 11 * scale, Gdiplus::FontStyleRegular, Gdiplus::UnitPixel);
    Gdiplus::Font bold(L"Segoe UI", 11 * scale, Gdiplus::FontStyleBold, Gdiplus::UnitPixel);
    for (const auto& run : runs) {
        Card card;
        card.bad = !run.status.empty() && run.status != "queued" && run.status != "paused";
        card.lines.push_back({utf16(run.label), p.ink, true});
        card.lines.push_back({percentText(run.fraction) + L"  ETA " + utf16(durationText(run.eta)) + L"  ·  "
            + utf16(counted(run.chunks, "chunk") + ", " + counted(run.workers, "worker")), p.ink});
        if (!run.status.empty()) card.lines.push_back({utf16(run.status), card.bad ? p.failing : p.sub});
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
        cards.push_back(std::move(card));
    }
    return cards;
}

BoardSize sizeOf(const std::vector<Card>& cards, float scale) {
    BoardSize result{0, 26 * scale};
    float x = 0;
    for (const auto& card : cards) {
        result.width = x + card.width;
        x = result.width + 4 * scale;
        result.height = std::max(result.height, (23 + 13 * static_cast<float>(card.lines.size())) * scale);
    }
    return result;
}
} // namespace

BoardSize boardSize(Gdiplus::Graphics& g, const std::vector<Figure::SweepRun>& runs,
                    const std::vector<Figure::SweepJob>& jobs, bool open, float scale) {
    return open ? sizeOf(layoutCards(g, runs, jobs, scale, lightPalette()), scale) : BoardSize{0, 26 * scale};
}

std::optional<std::size_t> boardCardAt(Gdiplus::Graphics& g, const std::vector<Figure::SweepRun>& runs,
    const std::vector<Figure::SweepJob>& jobs, const Gdiplus::PointF& point, float scale) {
    const auto cards = layoutCards(g, runs, jobs, scale, lightPalette());
    float x = 0;
    for (std::size_t i = 0; i < cards.size(); ++i) {
        const auto& card = cards[i];
        const Gdiplus::RectF bounds(x, 15 * scale, card.width, (8 + 13 * float(card.lines.size())) * scale);
        if (bounds.Contains(point)) return i;
        x += card.width + 4 * scale;
    }
    return {};
}

float drawBoard(Gdiplus::Graphics& g, const Gdiplus::RectF& area, const std::vector<Figure::SweepRun>& runs,
                const std::vector<Figure::SweepJob>& jobs, bool open, float s, const Palette& p, bool toggle, float offset, float verticalOffset) {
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
    const auto cards = layoutCards(g, runs, jobs, s, p);
    const float top = area.Y + line + 2 * s;
    const auto saved = g.Save();
    g.SetClip(Gdiplus::RectF(area.X, top, area.Width, std::max(0.0f, area.GetBottom() - top)),
              Gdiplus::CombineModeIntersect);
    float cx = area.X - offset;
    for (const auto& card : cards) {
        const float height = 2 * pad + line * static_cast<float>(card.lines.size());
        if (cx + card.width > area.X && cx < area.GetRight()) {
            const float y0 = top - verticalOffset;
            const Gdiplus::RectF cell(cx, y0, card.width, height);
            Gdiplus::SolidBrush face(p.cell);
            Gdiplus::Pen border(p.frame, 1.0f);
            Gdiplus::SolidBrush bar(card.bad ? p.failing : p.running);
            g.FillRectangle(&face, cell);
            g.DrawRectangle(&border, cell);
            g.FillRectangle(&bar, cx, y0, 3 * s, height);
            float y = y0 + pad;
            for (const auto& row : card.lines) {
                clipped(g, row.text, {cx + 3 * s + pad, y, card.width - 3 * s - 2 * pad, line},
                        text, row.color, row.bold);
                y += line;
            }
        }
        cx += card.width + 4 * s;
    }
    g.Restore(saved);
    return area.Y + sizeOf(cards, s).height;
}

}  // namespace dsl::sweepboard
