#include "DiagramSelection.hpp"

#include <dynsyslab/core/Settings.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iterator>
#include <limits>
#include <thread>

namespace dsl {
namespace {

double setting(const char* path) { return dynsyslab::core::settings::number("attractor-graph", path); }

std::uint64_t signatureOf(const SweepLodData& data) { return data.revision ^ (data.count * 1099511628211ull); }

}  // namespace

float DiagramSelection::View::y(double ordinate) const {
    const double value = period > 0 ? sweepWrappedValue(ordinate, axes.y0, period) : ordinate;
    return plot.Y + float((axes.y1 - value) / (axes.y1 - axes.y0)) * plot.Height;
}

DiagramSelection::~DiagramSelection() {
    if (cancel_) *cancel_ = true;
}

void DiagramSelection::setData(std::shared_ptr<const SweepLodData> data, double period) {
    data_ = std::move(data);
    period_ = period;
}

void DiagramSelection::prepare() {
    if (!data_ || data_->indexing || !data_->count || task_.valid() || (graph_ && signature_ == signatureOf(*data_))) return;
    signature_ = signatureOf(*data_);
    cancel_ = std::make_shared<std::atomic<bool>>(false);
    task_ = std::async(std::launch::async, [data = data_, period = period_, stop = cancel_]() -> std::shared_ptr<const Graph> {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
        const auto orbits = data->orbits();
        std::vector<const SweepColumns*> columns;
        for (const auto& part : data->parts) {
            if (*stop) return {};
            columns.push_back(part.samples->load());
        }
        std::vector<double> parameters;
        parameters.reserve(orbits->size());
        for (const auto& orbit : *orbits) parameters.push_back(orbit.x);
        auto options = dynsyslab::core::AttractorGraphOptions::defaults();
        options.wrap = period;
        options.range = data->bounds.y1 - data->bounds.y0;
        const auto read = [&](std::size_t run, std::size_t count, std::vector<double>& out) {
            const auto& orbit = (*orbits)[run];
            const auto* column = columns[orbit.part];
            const auto& span = data->parts[orbit.part].samples->spans()[orbit.span];
            if (!column) return;
            for (std::size_t i = span.count - std::min<std::size_t>(count, span.count); i < span.count; ++i)
                out.push_back(column->gap(span.first + i) ? std::numeric_limits<double>::quiet_NaN() : column->value(span.first + i));
        };
        const auto threads = std::max(1u, std::thread::hardware_concurrency() / 3);
        return std::make_shared<const Graph>(attractorGraph(parameters, read, options, [stop] { return stop->load(); }, threads));
    });
}

bool DiagramSelection::poll() {
    if (!task_.valid() || task_.wait_for(std::chrono::seconds(0)) != std::future_status::ready) return false;
    std::shared_ptr<const Graph> graph;
    try { graph = task_.get(); } catch (const std::exception&) {}   // unreadable data: nothing can be selected
    if (!data_ || signature_ != signatureOf(*data_)) { graph_ = graph_ ? graph_ : nullptr; signature_ = 0; return false; }
    adopt(graph ? graph : std::make_shared<const Graph>());
    return true;
}

// The selection stays with the attractors it was made on when more runs arrive.
void DiagramSelection::adopt(std::shared_ptr<const Graph> graph) {
    const auto before = std::exchange(graph_, nullptr);
    const auto chosen = std::exchange(selected_, {});
    std::vector<char> now(graph->nodes.size());
    if (before && count_) {
        graph_ = before;
        selected_ = chosen;
        for (std::size_t i = 0; i < now.size(); ++i)
            now[i] = contains(graph->nodes[i].parameter, {graph->nodes[i].points.begin(), graph->nodes[i].points.end()});
    }
    graph_ = std::move(graph);
    cascades_ = diagramCascades(*graph_);
    selected_ = std::move(now);
    spacing_ = graph_->nodes.empty() ? 0 : setting("graph.gap") * (graph_->nodes.back().parameter - graph_->nodes.front().parameter);
    changed();
}

void DiagramSelection::changed() {
    count_ = std::size_t(std::count(selected_.begin(), selected_.end(), char(1)));
    ++revision_;
    picture_.reset();
}

std::pair<std::size_t, std::size_t> DiagramSelection::between(double first, double last) const {
    if (!graph_) return {0, 0};
    const auto& nodes = graph_->nodes;
    const auto low = std::lower_bound(nodes.begin(), nodes.end(), first, [](const auto& node, double x) { return node.parameter < x; });
    const auto high = std::upper_bound(low, nodes.end(), last, [](double x, const auto& node) { return x < node.parameter; });
    return {std::size_t(low - nodes.begin()), std::size_t(high - nodes.begin())};
}

std::optional<std::uint32_t> DiagramSelection::at(POINT point, const View& view) const {
    if (!graph_ || graph_->nodes.empty()) return std::nullopt;
    const float reach = float(setting("selection.reach")) * view.scale;
    const auto& nodes = graph_->nodes;
    // The shown axis rises with the parameter: a binary search in pixels.
    const auto from = std::lower_bound(nodes.begin(), nodes.end(), float(point.x) - reach, [&](const auto& node, float x) { return view.x(node.parameter) < x; });
    std::optional<std::uint32_t> best;
    float nearest = reach * reach;
    for (auto i = std::size_t(from - nodes.begin()); i < nodes.size(); ++i) {
        const float dx = view.x(nodes[i].parameter) - float(point.x);
        if (dx > reach) break;
        for (const float ordinate : nodes[i].points) {
            const float dy = view.y(ordinate) - float(point.y), d = dx * dx + dy * dy;
            if (d <= nearest) { nearest = d; best = std::uint32_t(i); }
        }
    }
    return best;
}

void DiagramSelection::change(std::uint32_t node, bool piece, Change how, const View& view) {
    if (!graph_ || node >= graph_->nodes.size()) return;
    std::vector<std::uint32_t> pieces;
    if (piece) {
        auto look = dynsyslab::core::PieceView::defaults();
        look.pixel = [&view](double parameter) { return double(view.x(parameter)); };
        look.pixelsPerOrdinate = view.plot.Height / (view.axes.y1 - view.axes.y0);
        for (auto* pixels : {&look.leastExtent, &look.strandGap, &look.strandWidth}) *pixels *= view.scale;
        pieces = visiblePieces(*graph_, look, period_);
    }
    const auto& group = piece ? pieces : graph_->component;
    for (std::size_t i = 0; i < selected_.size(); ++i) {
        if (group[i] == group[node]) selected_[i] = how != Change::remove;
        else if (how == Change::replace) selected_[i] = 0;
    }
    changed();
}

bool DiagramSelection::clear() {
    if (!count_) return false;
    std::fill(selected_.begin(), selected_.end(), char(0));
    changed();
    return true;
}

double DiagramSelection::wrapped(double difference) const {
    difference = std::abs(difference);
    if (!(period_ > 0)) return difference;
    difference = std::fmod(difference, period_);
    return std::min(difference, period_ - difference);
}

// Between an attractor's ordinates and a node's: the mean distance, the smaller of the two ways (one may be sampled more finely).
double DiagramSelection::distance(const std::vector<double>& ordinates, const Graph::Node& node) const {
    double there = 0, back = 0;
    for (const double a : ordinates) {
        double least = std::numeric_limits<double>::infinity();
        for (const float b : node.points) least = std::min(least, wrapped(a - b));
        there += least / double(ordinates.size());
    }
    for (const float b : node.points) {
        double least = std::numeric_limits<double>::infinity();
        for (const double a : ordinates) least = std::min(least, wrapped(a - b));
        back += least / double(node.points.size());
    }
    return there + back;
}

bool DiagramSelection::contains(double parameter, const std::vector<double>& ordinates) const {
    if (!graph_ || !count_ || ordinates.empty()) return false;
    const auto [first, last] = between(parameter - spacing_, parameter + spacing_);
    // The nodes of the nearest values, each side: the best match among them says which branch this is.
    const auto& nodes = graph_->nodes;
    const auto centre = std::size_t(std::lower_bound(nodes.begin() + std::ptrdiff_t(first), nodes.begin() + std::ptrdiff_t(last), parameter,
        [](const auto& node, double x) { return node.parameter < x; }) - nodes.begin());
    constexpr std::size_t many = 48;
    double best = std::numeric_limits<double>::infinity();
    bool chosen = false;
    for (std::size_t i = std::max(first, centre > many ? centre - many : 0); i < std::min(last, centre + many); ++i)
        if (const double d = distance(ordinates, nodes[i]); d < best) { best = d; chosen = selected_[i] != 0; }
    return chosen;
}

std::vector<double> DiagramSelection::picks(double parameter, double ordinate) const {
    if (!graph_ || !count_) return {};
    const auto [first, last] = between(parameter - spacing_, parameter + spacing_);
    double nearest = std::numeric_limits<double>::infinity();
    for (std::size_t i = first; i < last; ++i) if (selected_[i]) nearest = std::min(nearest, std::abs(graph_->nodes[i].parameter - parameter));
    std::vector<std::pair<double, double>> found;            // distance to the pick, ordinate
    for (std::size_t i = first; i < last; ++i) {
        // Not every start is run at every value: a branch may have its nearest run a little farther than another's.
        if (!selected_[i] || std::abs(graph_->nodes[i].parameter - parameter) > std::max(2 * nearest, 0.05 * spacing_)) continue;
        std::pair<double, double> best{std::numeric_limits<double>::infinity(), 0};
        for (const float y : graph_->nodes[i].points) best = std::min(best, {wrapped(y - ordinate), double(y)});
        const std::vector<double> points(graph_->nodes[i].points.begin(), graph_->nodes[i].points.end());
        const bool known = std::any_of(found.begin(), found.end(), [&](const auto& other) { return std::any_of(points.begin(), points.end(),
            [&](double y) { return wrapped(y - other.second) < 0.02 * (period_ > 0 ? period_ : 1); }); });
        if (!known) found.push_back(best);
    }
    std::sort(found.begin(), found.end());
    std::vector<double> out;
    for (const auto& [_, y] : found) out.push_back(y);
    return out;
}

std::vector<dynsyslab::core::DiagramCascade> DiagramSelection::cascades(double first, double last) const {
    std::vector<dynsyslab::core::DiagramCascade> found;
    if (count_) for (const auto& cascade : cascades_) {   // some of it is selected, or of the chaos just past it
        const double start = cascade.flips.front(), beyond = 2 * cascade.accumulation - start;
        const auto range = between(std::min(start, beyond), std::max(start, beyond));
        for (std::size_t i = range.first; i < range.second; ++i)
            if (selected_[i] && graph_->component[i] == graph_->component[cascade.node]) { found.push_back(cascade); break; }
    }
    if (found.empty()) std::copy_if(cascades_.begin(), cascades_.end(), std::back_inserter(found),
        [&](const auto& cascade) { return cascade.accumulation >= first && cascade.accumulation <= last; });
    std::uint32_t outermost = std::numeric_limits<std::uint32_t>::max();
    for (const auto& cascade : found) outermost = std::min(outermost, cascade.tier);
    found.erase(std::remove_if(found.begin(), found.end(), [&](const auto& cascade) { return cascade.tier != outermost; }), found.end());
    return found;
}

void DiagramSelection::draw(Gdiplus::Graphics& g, const View& view) {
    if (!count_ || !graph_) return;
    const int width = int(view.plot.Width), height = int(view.plot.Height);
    if (width < 1 || height < 1) return;
    const std::vector<double> key{view.axes.x0, view.axes.x1, view.axes.y0, view.axes.y1, double(width), double(height), double(view.logarithmic), double(view.scale)};
    if (!picture_ || pictureOf_ != key) {   // one dark, translucent ink wherever the selection passes: a darker and thicker line
        std::vector<std::uint32_t> pixels(std::size_t(width) * height);
        const int thick = std::max(1, int(std::lround(setting("selection.line_width") * view.scale)));
        const auto alpha = std::uint32_t(std::clamp(255 * setting("selection.darken"), 0.0, 255.0));
        const std::uint32_t ink = alpha << 24 | (alpha * 12 / 255) << 16 | (alpha * 28 / 255) << 8 | alpha * 66 / 255;   // premultiplied
        for (std::size_t i = 0; i < selected_.size(); ++i) {
            if (!selected_[i]) continue;
            const float at = view.x(graph_->nodes[i].parameter) - view.plot.X;
            if (!(at > -float(thick) && at < float(width + thick))) continue;
            for (const float ordinate : graph_->nodes[i].points) {
                const float down = view.y(ordinate) - view.plot.Y;
                if (!(down > -float(thick) && down < float(height + thick))) continue;
                const int left = int(std::floor(at)) - thick / 2, top = int(std::floor(down)) - thick / 2;
                for (int y = std::max(0, top); y < std::min(height, top + thick); ++y)
                    for (int x = std::max(0, left); x < std::min(width, left + thick); ++x) pixels[std::size_t(y) * width + x] = ink;
            }
        }
        picture_ = std::make_unique<Gdiplus::Bitmap>(width, height, PixelFormat32bppPARGB);
        Gdiplus::BitmapData bits;
        const Gdiplus::Rect all(0, 0, width, height);
        if (picture_->LockBits(&all, Gdiplus::ImageLockModeWrite, PixelFormat32bppPARGB, &bits) != Gdiplus::Ok) { picture_.reset(); return; }
        for (int y = 0; y < height; ++y)
            std::copy_n(pixels.data() + std::size_t(y) * width, width, reinterpret_cast<std::uint32_t*>(static_cast<BYTE*>(bits.Scan0) + std::ptrdiff_t(y) * bits.Stride));
        picture_->UnlockBits(&bits);
        pictureOf_ = key;
    }
    g.DrawImage(picture_.get(), Gdiplus::RectF(view.plot.X, view.plot.Y, float(width), float(height)), 0, 0, float(width), float(height), Gdiplus::UnitPixel);
}

}  // namespace dsl
