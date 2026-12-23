// The Lyapunov strip under the bifurcation diagram: the largest exponent per drive period of every labelled orbit against the
// same parameter, on the shared x axis (Benettin, Galgani, Giorgilli & Strelcyn 1980, Meccanica 15, 9; for a periodic orbit
// the exponent is ln|z|/p from its Floquet multiplier z, Eckmann & Ruelle 1985, Rev. Mod. Phys. 57, 617). Zooming or panning
// either plot moves the other because both read `view_.x0..x1`. Orbits without a label are counted and can be computed on
// request (the host submits the sweep-label jobs and the strip fills in as results arrive).
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "Sweep3D.hpp"
#include "SweepBoard.hpp"
#include "SweepPlot.hpp"
#include "SweepText.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace dsl {
namespace {
const Gdiplus::Color kBand(70, 37, 125, 224), kMean(255, 20, 80, 160), kZero(255, 190, 60, 40), kFrameL(255, 0xc2, 0xc2, 0xc2),
    kGridL(255, 0xea, 0xea, 0xea), kSubL(255, 0x66, 0x66, 0x66);
}  // namespace

void SweepPlot::paint(Gdiplus::Graphics& g, std::uint32_t* pixels, int stride, const Gdiplus::RectF& area,
                      bool interactive, bool backgroundRaster) {
    if (!showLyapunov_ || bare_ || !figure_ || !figure_->sweep().sweepLyapunov || spatialSweepShown()) {
        lyapunovRect_ = lyapunovComputeRect_ = {};
        paintDiagram(g, pixels, stride, area, interactive, backgroundRaster);
        if (interactive) drawPointTooltip(g);
        return;
    }
    // Two thirds for the diagram, one third for the exponent; both share x.
    const float split = std::floor(area.Height * 2.0f / 3.0f);
    Gdiplus::RectF top(area.X, area.Y, area.Width, split), bottom(area.X, area.Y + split, area.Width, area.Height - split);
    paintDiagram(g, pixels, stride, top, interactive, backgroundRaster);
    drawLyapunov(g, bottom);
    if (interactive) drawPointTooltip(g);
}

std::vector<std::string> SweepPlot::lyapunovSweeps() const {
    std::vector<std::string> ids;
    // A finished sweep has no running jobs: name it by its status file (the labels job resolves a path to the sweep).
    if (figure_ && figure_->sweep().sweepVolumeSource && !figure_->sweep().sweepVolumeSource->statusPath.empty())
        ids.push_back(figure_->sweep().sweepVolumeSource->statusPath.u8string());
    for (const auto& run : runs_)
        if (!run.sweepId.empty() && std::find(ids.begin(), ids.end(), run.sweepId) == ids.end()) ids.push_back(run.sweepId);
    return ids;
}

std::filesystem::path SweepPlot::lyapunovRoot() const {
    return figure_ && figure_->sweep().sweepVolumeSource ? figure_->sweep().sweepVolumeSource->root : std::filesystem::path{};
}

void SweepPlot::drawLyapunov(Gdiplus::Graphics& g, const Gdiplus::RectF& area) {
    const float s = scale_;
    lyapunovRect_ = area;
    lyapunovComputeRect_ = {};
    Gdiplus::SolidBrush ground(Gdiplus::Color(255, 255, 255, 255));
    g.FillRectangle(&ground, area);
    const auto& data = *figure_->sweep().sweepLyapunov;
    const float head = lyapunovNoteHeight_ = (data.missing > 0 ? 22.0f : 4.0f) * s;   // the back-fill note sits above the strip
    const Gdiplus::RectF frame(plot_.X, area.Y + head, plot_.Width, std::max(20.0f, area.Height - head - 6 * s));
    if (!(view_.x1 > view_.x0) || data.x.empty()) {
        labels_.plain(g, L"No Lyapunov exponents are stored for this sweep yet.", frame.X + 8 * s, frame.Y + 8 * s, 12 * s,
                      kSubL, Gdiplus::StringAlignmentNear);
    }
    // Per pixel column: minimum, maximum and mean of the exponents whose parameter falls in it.
    const int columns = std::max(1, int(frame.Width));
    std::vector<float> lo(columns, std::numeric_limits<float>::infinity()), hi(columns, -std::numeric_limits<float>::infinity());
    std::vector<double> sum(columns, 0.0);
    std::vector<int> count(columns, 0);
    std::size_t first = 0, last = data.x.size();
    if (!logAxis_) {
        first = std::size_t(std::lower_bound(data.x.begin(), data.x.end(), view_.x0) - data.x.begin());
        last = std::size_t(std::upper_bound(data.x.begin(), data.x.end(), view_.x1) - data.x.begin());
    }
    double yLo = std::numeric_limits<double>::infinity(), yHi = -yLo;
    for (std::size_t i = first; i < last; ++i) {
        const double shown = shownX(data.x[i]);
        if (!std::isfinite(shown) || shown < view_.x0 || shown > view_.x1 || !std::isfinite(data.y[i])) continue;
        const int c = std::clamp(int((shown - view_.x0) / (view_.x1 - view_.x0) * columns), 0, columns - 1);
        lo[c] = std::min(lo[c], data.y[i]); hi[c] = std::max(hi[c], data.y[i]);
        sum[c] += data.y[i]; ++count[c];
        yLo = std::min<double>(yLo, data.y[i]); yHi = std::max<double>(yHi, data.y[i]);
    }
    if (!(yHi >= yLo)) { yLo = -1; yHi = 1; }
    yLo = std::min(yLo, 0.0); yHi = std::max(yHi, 0.0);   // keep the λ = 0 line in view
    const double pad = std::max(0.05 * (yHi - yLo), 1e-3);
    yLo -= pad; yHi += pad;
    const auto py = [&](double v) { return frame.Y + float((yHi - v) / (yHi - yLo)) * frame.Height; };
    Gdiplus::Pen grid(kGridL, 1.0f), border(kFrameL, 1.0f);
    const double step = niceStep(yHi - yLo, std::max(2, int(frame.Height / (34 * s))));
    for (double v = std::ceil(yLo / step) * step; v <= yHi && step > 0; v += step) {
        g.DrawLine(&grid, frame.X, py(v), frame.GetRight(), py(v));
        wchar_t text[32];
        swprintf(text, 32, L"%g", std::abs(v) < step * 1e-6 ? 0.0 : v);
        labels_.plain(g, text, frame.X - 6 * s, py(v), 11 * s, kSubL, Gdiplus::StringAlignmentFar);
    }
    const double xstep = niceStep(view_.x1 - view_.x0, std::max(3, int((frame.Width + 58 * s) / (110 * s))));
    for (double v = std::ceil(view_.x0 / xstep) * xstep; v <= view_.x1 && xstep > 0; v += xstep) {
        const float x = frame.X + float((v - view_.x0) / (view_.x1 - view_.x0)) * frame.Width;
        g.DrawLine(&grid, x, frame.Y, x, frame.GetBottom());
    }
    const auto saved = g.Save();
    g.SetClip(frame, Gdiplus::CombineModeIntersect);
    Gdiplus::Pen zero(kZero, 1.0f);
    zero.SetDashStyle(Gdiplus::DashStyleDash);
    g.DrawLine(&zero, frame.X, py(0), frame.GetRight(), py(0));
    Gdiplus::SolidBrush band(kBand);
    Gdiplus::Pen mean(kMean, std::max(1.0f, 1.2f * s));
    float previousX = 0, previousY = 0;
    bool havePrevious = false;
    for (int c = 0; c < columns; ++c) {
        if (!count[c]) { havePrevious = false; continue; }
        const float x = frame.X + c, y0 = py(hi[c]), y1 = py(lo[c]);
        g.FillRectangle(&band, x, y0, 1.0f, std::max(1.0f, y1 - y0));
        const float ym = py(sum[c] / count[c]);
        if (havePrevious) g.DrawLine(&mean, previousX, previousY, x, ym);
        previousX = x; previousY = ym; havePrevious = true;
    }
    drawPointMarkerIn(g, frame);
    g.Restore(saved);
    g.DrawRectangle(&border, frame.X, frame.Y, frame.Width - 1, frame.Height - 1);
    labels_.math(g, L"\\Lambda", {frame.X - 74 * s, frame.Y, 20 * s, frame.Height}, 14 * s, RGB(0x1a, 0x1a, 0x1a),
                 Gdiplus::StringAlignmentCenter, true);
    if (data.missing > 0) {
        const std::wstring note = std::to_wstring(data.missing) + L" of " + std::to_wstring(data.total)
            + L" orbits have no exponent yet — click to compute";
        const float width = labels_.width(g, note, 11 * s) + 14 * s;
        lyapunovComputeRect_ = Gdiplus::RectF(frame.X, area.Y + 2 * s, width, 18 * s);
        Gdiplus::SolidBrush face(Gdiplus::Color(235, 244, 244, 244));
        g.FillRectangle(&face, lyapunovComputeRect_);
        g.DrawRectangle(&border, lyapunovComputeRect_.X, lyapunovComputeRect_.Y, lyapunovComputeRect_.Width, lyapunovComputeRect_.Height);
        labels_.plain(g, note, lyapunovComputeRect_.X + 7 * s, lyapunovComputeRect_.Y + 9 * s, 11 * s, kSubL, Gdiplus::StringAlignmentNear);
    }
}
}  // namespace dsl
