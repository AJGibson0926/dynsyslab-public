#include "SystemLibraryIcons.hpp"

#include "SystemLibraryLorenz.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <dynsyslab/core/DiscreteMaps.hpp>
#include <dynsyslab/core/IntervalMaps.hpp>

#include <gdiplus.h>
#include <objidl.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <string_view>

namespace dsl::compute {
namespace {

constexpr double pi = 3.14159265358979323846;
constexpr COLORREF paper = RGB(255, 0, 255), slate = RGB(123, 145, 164);
constexpr COLORREF blue = RGB(28, 99, 172), violet = RGB(105, 68, 161);
constexpr COLORREF green = RGB(0, 116, 101), rust = RGB(168, 75, 50), gold = RGB(148, 107, 18);

class Icon {
public:
    Icon(HDC dc, int size) : dc_(dc), size_(size), saved_(SaveDC(dc)) {
        SelectObject(dc_, GetStockObject(NULL_BRUSH));
    }
    ~Icon() { RestoreDC(dc_, saved_); if (pen_) DeleteObject(pen_); }
    void ink(COLORREF color, int width = 2) {
        const auto pen = CreatePen(PS_SOLID, std::max(1, scale(width)), color);
        SelectObject(dc_, pen);
        if (pen_) DeleteObject(pen_);
        pen_ = pen;
    }
    void line(std::initializer_list<POINT> vertices) { trace(vertices.begin(), vertices.end()); }
    template<typename Iterator> void trace(Iterator first, Iterator last) {
        std::vector<POINT> pixels;
        for (; first != last; ++first) pixels.push_back({scale(first->x), scale(first->y)});
        if (pixels.size() > 1) Polyline(dc_, pixels.data(), static_cast<int>(pixels.size()));
    }
    void ellipse(int x, int y, int a, int b) {
        Ellipse(dc_, scale(x-a), scale(y-b), scale(x+a+1), scale(y+b+1));
    }
    void dot(int x, int y, int radius = 2) { ellipse(x, y, radius, radius); }
    template<typename Function> void curve(Function function, double start, double end, int count = 80) {
        std::vector<POINT> vertices;
        vertices.reserve(static_cast<std::size_t>(count + 1));
        for (int step = 0; step <= count; ++step) {
            const auto point = function(start + (end-start) * step / count);
            vertices.push_back({std::lround(point.first), std::lround(point.second)});
        }
        trace(vertices.begin(), vertices.end());
    }
    void axes() {
        ink(slate, 1);
        line({{9, 7}, {9, 56}, {58, 56}});
    }
    void text(std::wstring value, int x, int y) {
        SetBkMode(dc_, TRANSPARENT);
        SetTextColor(dc_, blue);
        HFONT font = CreateFontW(-scale(15), 0, 0, 0, FW_BOLD, FALSE, FALSE, FALSE,
            DEFAULT_CHARSET, OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS, DEFAULT_QUALITY, DEFAULT_PITCH, L"Segoe UI");
        const auto saved = SelectObject(dc_, font);
        TextOutW(dc_, scale(x), scale(y), value.c_str(), static_cast<int>(value.size()));
        SelectObject(dc_, saved);
        DeleteObject(font);
    }
private:
    int scale(int logical) const { return MulDiv(logical, size_, 64); }
    HDC dc_;
    int size_, saved_;
    HPEN pen_{};
};

void pendulum(Icon& icon, std::string_view id) {
    icon.ink(green);
    icon.line({{11, 12}, {51, 12}});
    if (id == "spring_coupled_pendulums") {
        icon.line({{18, 13}, {15, 45}}); icon.dot(15, 46, 4);
        icon.line({{46, 13}, {51, 43}}); icon.dot(51, 44, 4);
        icon.line({{16, 35}, {21, 35}, {24, 30}, {28, 39}, {32, 30}, {36, 38},
            {40, 29}, {43, 34}, {49, 34}});
        return;
    }
    icon.line({{29, 13}, {42, 37}}); icon.dot(29, 13); icon.dot(43, 40, 4);
    if (id == "double_pendulum") {
        icon.ink(rust); icon.line({{44, 41}, {30, 55}}); icon.dot(29, 56, 4);
    } else {
        icon.ink(slate, 1); icon.line({{12, 35}, {17, 43}, {25, 48}, {34, 51}, {44, 50}, {51, 46}});
    }
}

void potential(Icon& icon, std::string_view id) {
    icon.axes();
    icon.ink(rust);
    if (id == "coupled_duffing_hamiltonian") {
        icon.ellipse(22, 31, 13, 17); icon.ellipse(43, 31, 13, 17);
        icon.line({{25, 29}, {29, 33}, {33, 27}, {37, 34}, {42, 29}});
    } else if (id == "triple_well_duffing") {
        icon.line({{11, 10}, {16, 39}, {21, 43}, {26, 32}, {32, 42}, {38, 32},
            {43, 43}, {49, 39}, {55, 10}});
    } else if (id == "duffing") {
        icon.line({{12, 10}, {17, 35}, {22, 44}, {27, 41}, {33, 33}, {39, 41},
            {44, 44}, {49, 35}, {55, 10}});
    } else if (id == "morse_oscillator") {
        icon.curve([](double x) { const double r = 1 - std::exp(-x); return std::pair{34 + 12*x, 45-25*r*r}; },
            -.75, 1.8);
    } else if (id == "isotonic_oscillator") {
        icon.curve([](double x) { return std::pair{12+14*x, 52-6*(x*x+1/(x*x))}; }, .42, 3.2);
    } else if (id == "poschl_teller" || id == "poeschl_teller" || id == "poschl_teller_oscillator") {
        icon.curve([](double x) { const double k=std::cosh(x); return std::pair{33+9*x, 20+26/(k*k)}; }, -2.4, 2.4);
    } else if (id == "cosh_oscillator") {
        icon.curve([](double x) { return std::pair{33+9*x, 51-8*(std::cosh(x)-1)}; }, -2.3, 2.3);
    } else {
        icon.ellipse(34, 29, 19, 11);
        icon.ink(gold); icon.dot(34, 29, 2); icon.line({{33, 18}, {39, 16}});
    }
}

void bubbles(Icon& icon, std::string_view id) {
    icon.ink(blue);
    if (id == "rpe") {
        icon.ellipse(30, 34, 18, 18);
        icon.ink(slate, 1); icon.ellipse(30, 34, 13, 13);
        icon.line({{31, 35}, {47, 26}, {41, 26}});
    } else if (id == "liu") {
        icon.curve([](double theta) {
            const double radius=18+5*std::cos(3*theta);
            return std::pair{32+radius*std::cos(theta),32+radius*std::sin(theta)};
        }, 0, 2*pi);
        icon.ink(violet); icon.dot(32,32);
    } else {
        icon.ellipse(32, 32, 19, 19);
        icon.ink(id == "marmottant" ? gold : green);
        if (id == "marmottant") {
            icon.ellipse(32, 32, 23, 23);
            icon.line({{49, 14}, {55, 9}, {60, 10}});
        } else {
            icon.line({{13,39}, {26,39}, {29,18}, {34,49}, {38,30}, {52,30}});
        }
    }
}

void oscillation(Icon& icon, std::string_view id) {
    icon.ink(id == "radial_twist" ? violet : green);
    if (id == "van_der_pol") {
        icon.line({{11, 39}, {11, 29}, {16, 20}, {22, 23}, {26, 38}, {31, 43},
            {44, 43}, {51, 35}, {53, 25}, {48, 18}, {42, 22}, {38, 37}, {32, 40}, {11, 39}});
    } else if (id == "radial_limit_cycle") {
        icon.ellipse(32, 32, 17, 17);
        icon.ink(slate, 1); icon.line({{7, 32}, {13, 32}, {10, 29}});
        icon.line({{31, 59}, {31, 53}, {28, 56}}); icon.line({{56, 30}, {51, 30}, {54, 33}});
    } else {
        icon.curve([](double theta) {
            const double r = 6+2.45*theta;
            return std::pair{32+r*std::cos(theta), 32+r*std::sin(theta)};
        }, 0, 6.5);
    }
}

void neuronal(Icon& icon, std::string_view id) {
    icon.axes(); icon.ink(green);
    if (id == "hindmarsh_rose")
        icon.line({{11, 48}, {18,48}, {22,45}, {24,16}, {27,43}, {30,19}, {32,42},
            {35,23}, {38,44}, {41,26}, {43,45}, {48,28}, {50,46}, {55,48}});
    else
        icon.line({{11,47}, {18,47}, {24,44}, {29,39}, {31,20}, {33,9},
            {36,21}, {40,40}, {45,49}, {50,51}, {55,47}});
}

// A planar or 3-D map of the library: its orbit as dots in the (x, y) plane, scaled to the orbit's box (no art file needed).
void planarMap(Icon& icon, std::string_view id) {
    const dynsyslab::core::DiscreteMap map{std::string(id), {}};
    std::array<double, 3> z{0.1, 0.1, 0.0}, next{};
    const auto& start = dynsyslab::core::discreteMapDescriptor(std::string(id)).defaultStart;
    for (std::size_t k = 0; k < start.size(); ++k) z[k] = start[k] + 0.05 * double(k + 1);
    std::vector<std::pair<double, double>> points;
    for (int n = 0; n < 900; ++n) {
        map.apply(z.data(), next.data()); map.reduce(next.data()); z = next;
        if (n > 50 && std::isfinite(z[0]) && std::isfinite(z[1])) points.push_back({z[0], z[1]});
    }
    if (points.empty()) { icon.axes(); return; }
    double x0 = points[0].first, x1 = x0, y0 = points[0].second, y1 = y0;
    for (const auto& p : points) { x0 = std::min(x0, p.first); x1 = std::max(x1, p.first); y0 = std::min(y0, p.second); y1 = std::max(y1, p.second); }
    icon.ink(violet, 1);
    for (const auto& p : points)
        icon.dot(static_cast<int>(std::lround(9 + 46 * (p.first - x0) / std::max(1e-9, x1 - x0))),
                 static_cast<int>(std::lround(55 - 46 * (p.second - y0) / std::max(1e-9, y1 - y0))), 0);
}

void coupled(Icon& icon, std::string_view id) {
    icon.ink(gold);
    if (id == "kuramoto") {
        icon.ellipse(31, 31, 20, 20);
        icon.ink(violet); icon.dot(31,11,3); icon.dot(50,26,3); icon.dot(44,47,3);
        icon.dot(16,44,3); icon.dot(13,23,3);
        icon.line({{30,31}, {49,26}});
    } else if (id == "toda_lattice" || id == "toda") {
        icon.axes(); icon.ink(gold);
        icon.curve([](double x) { const auto c=std::cosh(x); return std::pair{34+8*x, 48-34/(c*c)}; },
            -2.9, 2.7);
    } else {
        icon.curve([](double x) { return std::pair{11+6*x, 33+11*std::cos(1.45*x)}; }, 0, 7.3);
        for (int i=0;i<5;++i) icon.dot(13+i*9, 45-4*(i%2), 2);
    }
}

void lattice(Icon& icon, std::string_view id) {
    icon.ink(slate, 1);
    for (int pos : {15, 31, 47}) {
        icon.line({{15,pos}, {47,pos}}); icon.line({{pos,15}, {pos,47}});
    }
    if (id.find("3d") != std::string_view::npos)
        icon.line({{15,15}, {23,7}, {55,7}, {55,39}, {47,47}, {55,39}, {55,7}, {47,15}});
    for (int row=0;row<3;++row) for (int column=0;column<3;++column) {
        const int x=15+16*column, y=15+16*row;
        if (id.find("potts") != std::string_view::npos) {
            icon.ink(std::array<COLORREF,3>{blue,rust,green}[(row+2*column)%3]);
            icon.dot(x,y,4);
        } else {
            const int dy=(row+column)%2 ? 4 : -4;
            icon.ink(dy>0 ? rust : blue);
            icon.line({{x,y-dy},{x,y+dy},{x-3,y+dy/3}});
        }
    }
}

// A one-dimensional map: its graph from the core evaluator, the diagonal, and a few cobweb steps.
void intervalMap(Icon& icon, std::string_view id) {
    const dynsyslab::core::IntervalMap map{std::string(id), {}};
    const double lo = map.lower(), span = map.upper() - map.lower();
    const auto px = [&](double x) { return 9 + 47 * (x - lo) / span; };
    const auto py = [&](double y) { return 56 - 47 * (y - lo) / span; };
    icon.axes();
    icon.ink(slate, 1); icon.line({{9, 56}, {56, 9}});
    icon.ink(blue);
    std::vector<POINT> graph;
    double previous = NAN;
    for (int i = 0; i <= 120; ++i) {
        const double x = lo + span * (0.002 + 0.996 * i / 120.0), y = map.apply(x);
        if (std::isfinite(previous) && std::abs(y - previous) > 0.5 * span) { icon.trace(graph.begin(), graph.end()); graph.clear(); }
        graph.push_back({std::lround(px(x)), std::lround(py(y))});
        previous = y;
    }
    icon.trace(graph.begin(), graph.end());
    icon.ink(rust, 1);
    double x = lo + 0.21 * span;
    for (int n = 0; n < 6; ++n) {
        const double y = map.apply(x);
        icon.line({{static_cast<LONG>(std::lround(px(x))), static_cast<LONG>(std::lround(py(x)))},
                   {static_cast<LONG>(std::lround(px(x))), static_cast<LONG>(std::lround(py(y)))},
                   {static_cast<LONG>(std::lround(px(y))), static_cast<LONG>(std::lround(py(y)))}});
        x = y;
    }
}

void draw(Icon& icon, const SystemDefinition& system) {
    const std::string_view id=system.name;
    if (id=="lorenz") {
        icon.ink(violet, 1);
        icon.trace(kLorenzOrbit.begin(), kLorenzOrbit.end());
    } else if (id.find("pendulum")!=std::string_view::npos) pendulum(icon,id);
    else if (id=="rpe" || id=="liu" || id=="marmottant" || id=="reddy_szeri") bubbles(icon,id);
    else if (id.find("duffing")!=std::string_view::npos || id=="cosh_oscillator"
        || id=="harmonic_oscillator" || id=="isotonic_oscillator" || id=="morse_oscillator"
        || id.find("tell")!=std::string_view::npos) potential(icon,id);
    else if (id=="van_der_pol" || id=="radial_limit_cycle" || id=="radial_twist") oscillation(icon,id);
    else if (id=="hindmarsh_rose" || id=="hodgkin_huxley" || id=="fitzhugh_nagumo") neuronal(icon,id);
    else if (id=="fput" || id=="kuramoto" || id.find("toda")!=std::string_view::npos) coupled(icon,id);
    else if (system.family=="lattice") lattice(icon,id);
    else if (system.family=="map" && dynsyslab::core::isIntervalMap(std::string(id))) intervalMap(icon,id);
    else if (system.family=="map" && dynsyslab::core::isDiscreteMap(std::string(id))) planarMap(icon,id);
    else if (id=="chua") {
        icon.ink(blue); icon.line({{9, 34}, {18, 34}, {20,28}, {24,40}, {28,28}, {32,40},
            {36,34}, {42,34}, {42,20}, {52,20}, {52,47}, {41,47}});
        icon.ink(rust); icon.line({{41,30}, {55,30}}); icon.line({{41,36}, {55,36}});
    } else if (id=="rossler") {
        icon.ink(rust); icon.curve([](double t) {
            const double r=3+2*t;
            return std::pair{32+r*std::cos(t), 33+.83*r*std::sin(t)};
        }, 0, 10.8);
        icon.ink(slate, 1); icon.line({{11,38}, {9,24}, {20,11}, {36,9}});
    } else if (id.find("kepler")!=std::string_view::npos) {
        icon.ink(violet); icon.ellipse(31,31,24,15);
        icon.ink(gold); icon.dot(19,31,4); icon.ink(blue); icon.dot(48,22,2);
    } else if (id.find("euler")!=std::string_view::npos) {
        icon.ink(violet); icon.ellipse(33,39,19,10);
        icon.line({{13,39}, {48,18}, {52,38}}); icon.line({{31,43}, {35,11}, {39,18}});
        icon.ink(slate,1); icon.ellipse(33,28,12,19);
    } else if (id=="henon_heiles" || id.find("clover")!=std::string_view::npos) {
        icon.ink(id=="henon_heiles" ? rust : green);
        icon.curve([](double t){const double r=15+8*std::cos(3*t);return std::pair{32+r*std::cos(t),32+r*std::sin(t)};},0,2*pi);
        if(id=="henon_heiles"){icon.ink(slate,1);icon.line({{9,48},{33,9},{55,48},{9,48}});}
    } else if (id.find("bifurcation")!=std::string_view::npos || id=="quadratic_saddle_node") {
        icon.axes(); icon.ink(violet);
        icon.curve([](double x){return std::pair{33+7*x*x,32-11*x};},-1.8,1.8);
        if(id!="quadratic_saddle_node") icon.line({{12,32},{54,32}});
    } else if (id=="quadratic_triangular") {
        icon.axes(); icon.ink(green); icon.line({{16,43},{25,20},{48,32},{16,43}});
        icon.ink(violet); icon.dot(25,20,3); icon.dot(48,32,3); icon.dot(16,43,3);
    } else if (system.family=="pde") {
        icon.axes();
        for (int i=0;i<3;++i) {
            icon.ink(std::array<COLORREF,3>{rust,gold,blue}[i]);
            icon.curve([i](double t){return std::pair{11+14*t, 48-(31-i*8)*std::sin(t)};},0,pi);
        }
    } else if (system.family=="dde") {
        icon.ink(violet); icon.line({{7,39},{14,32},{21,21},{28,21},{35,35},{42,40},{55,29}});
        icon.ink(slate,1); icon.line({{20,49},{47,49},{43,44}}); icon.line({{47,49},{43,53}});
    } else {
        icon.axes();
        icon.text(dsl::wide(system.label).substr(0, 3), 15, 21);
    }
}

}  // namespace

bool drawSystemLibraryArt(HDC target, RECT bounds, const std::string& identifier) {
    const auto module = GetModuleHandleW(nullptr);
    auto key = dsl::wide(identifier);
    CharUpperBuffW(key.data(), static_cast<DWORD>(key.size()));
    const auto resource = FindResourceW(module, key.c_str(), RT_RCDATA);
    if (!resource) return false;
    const auto data = LoadResource(module, resource);
    const auto size = SizeofResource(module, resource);
    const auto* bytes = data ? LockResource(data) : nullptr;
    if (!bytes || !size) return false;

    IStream* stream = nullptr;
    if (FAILED(CreateStreamOnHGlobal(nullptr, TRUE, &stream))) return false;
    bool drawn = false;
    if (SUCCEEDED(stream->Write(bytes, size, nullptr))
        && SUCCEEDED(stream->Seek(LARGE_INTEGER{}, STREAM_SEEK_SET, nullptr))) {
        Gdiplus::Bitmap bitmap(stream);
        if (bitmap.GetLastStatus() == Gdiplus::Ok) {
            Gdiplus::Graphics graphics(target);
            graphics.SetInterpolationMode(Gdiplus::InterpolationModeHighQualityBicubic);
            const Gdiplus::Rect frame(static_cast<int>(bounds.left), static_cast<int>(bounds.top),
                static_cast<int>(bounds.right - bounds.left), static_cast<int>(bounds.bottom - bounds.top));
            Gdiplus::SolidBrush matte(Gdiplus::Color(7, 14, 28));
            graphics.FillRectangle(&matte, frame);
            drawn = graphics.DrawImage(&bitmap, frame) == Gdiplus::Ok;
        }
    }
    stream->Release();
    return drawn;
}

HIMAGELIST createSystemLibraryIcons(HWND window, int width, int height, const std::vector<SystemDefinition>& systems) {
    HIMAGELIST images = ImageList_Create(width, height, ILC_COLOR24 | ILC_MASK,
        static_cast<int>(systems.size()), 1);
    HDC screen=GetDC(window), memory=CreateCompatibleDC(screen);
    HBITMAP bitmap=CreateCompatibleBitmap(screen,width,height);
    const HBRUSH mask=CreateSolidBrush(paper);
    const RECT bounds{0,0,width,height};
    for (const auto& system : systems) {
        const auto old=SelectObject(memory,bitmap);
        FillRect(memory,&bounds,mask);
        if (!drawSystemLibraryArt(memory, bounds, system.name)) {
            const int size = height * 2 / 3;
            POINT previous{};
            SetViewportOrgEx(memory, (width - size) / 2, (height - size) / 2, &previous);
            { Icon icon(memory, size); draw(icon, system); }
            SetViewportOrgEx(memory, previous.x, previous.y, nullptr);
        }
        SelectObject(memory,old);
        ImageList_AddMasked(images,bitmap,paper);
    }
    DeleteObject(mask);
    DeleteObject(bitmap);
    DeleteDC(memory);
    ReleaseDC(window,screen);
    return images;
}

}  // namespace dsl::compute
