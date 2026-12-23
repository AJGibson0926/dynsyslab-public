#pragma once
// The job board of running sweeps (docs/PARAMETER_SWEEPS.md, "Viewing"): drawn in the Workbench's
// toolbar band beside the plot controls (PlotDragToolbar) and, in exports, above the plot. Folded it is
// one summary line and a hosts line; open it is a grid of cells, one per running sweep, each with the
// sweep's line (name, overall %, ETA, chunks, workers) and its current chunk's line (range, %, ETA,
// host when remote, or its failure in red). Also the small text helpers the sweep plot shares.
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include <windows.h>
#include <objidl.h>
#include <gdiplus.h>

#include <map>
#include <string>
#include <vector>

namespace dsl::sweepboard {

std::wstring utf16(const std::string& text);
// Text in RectF(x - 400, y - 40, 800, 80) with the given alignments (Near alignment: pass x + 400).
void plainText(Gdiplus::Graphics& g, const std::wstring& text, float x, float y, float px, const Gdiplus::Color& color,
               Gdiplus::StringAlignment horizontal, Gdiplus::StringAlignment vertical);
float measurePlain(Gdiplus::Graphics& g, const std::wstring& text, float px);
std::wstring percentText(double fraction);
std::string durationText(double seconds);                 // "< 1 min", "12 min", "3 h 5 min", "2 d 4 h"
std::string counted(std::size_t n, const std::string& noun);
std::string runSummary(const std::vector<SweepFigure::SweepRun>& runs, std::size_t jobs);
std::string shortHost(const std::string& host);           // "compute-worker" -> "compute"
// "Hosts: archive-host 8 workers · compute-worker 4 workers (connected)"; empty without jobs.
std::string hostsSummary(const std::vector<SweepFigure::SweepJob>& jobs);

struct Palette {
    Gdiplus::Color background, cell, frame, ink, sub, accent, running, failing;
};
Palette lightPalette();
void drawEtaLegend(Gdiplus::Graphics&, const Gdiplus::RectF& area, SweepFigure::SweepEta page,
                   SweepFigure::SweepEta system, float scale, const Gdiplus::Color& textColor);

struct BoardSize { float width{}, height{}; };
using CardScroll = std::map<std::string, std::size_t>;
enum class PriorityLevel { high, normal, low };
inline PriorityLevel priorityLevel(int priority) {
    return priority > 0 ? PriorityLevel::high : priority < 0 ? PriorityLevel::low : PriorityLevel::normal;
}
inline int queuePriority(PriorityLevel level) {
    return (1 - static_cast<int>(level)) * 10;
}
// `index` is the run the card shows. A card stands for every pass of one refinement (labels "<name> · Pass N"): `members`
// passes, the shown one is `page`; `pageDelta` is -1/+1 when the click fell on the "<" / ">" marks (flip with flipCardPage).
struct BoardCardHit { std::size_t index{}, hiddenRows{}; bool onTitle{}; std::string group{}; std::size_t members{1}; int pageDelta{}; };
void flipCardPage(const std::string& group, std::size_t members, int delta);
BoardSize boardSize(Gdiplus::Graphics&, const std::vector<SweepFigure::SweepRun>&,
                    const std::vector<SweepFigure::SweepJob>&, bool open, float scale, bool compact = false);
std::optional<BoardCardHit> boardCardAt(Gdiplus::Graphics&, const std::vector<SweepFigure::SweepRun>&,
    const std::vector<SweepFigure::SweepJob>&, const Gdiplus::PointF& contentPoint, float scale, bool compact = false, float viewport = 0);
PriorityLevel boardPriorityAt(Gdiplus::Graphics&, const std::vector<SweepFigure::SweepRun>&,
    const std::vector<SweepFigure::SweepJob>&, float contentX, float scale, float width);

// Draws the board in `area` (nothing without runs). Returns the bottom of what it drew.
float drawBoard(Gdiplus::Graphics& g, const Gdiplus::RectF& area, const std::vector<SweepFigure::SweepRun>& runs,
                const std::vector<SweepFigure::SweepJob>& jobs, bool open, float scale, const Palette& palette,
                bool toggle, float offset = 0, const CardScroll* scroll = nullptr, std::optional<PriorityLevel> drop = {});

}  // namespace dsl::sweepboard
