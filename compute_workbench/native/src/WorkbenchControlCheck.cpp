// The window check of the spectrum and control pages (dynsyslab --background-check): the K-ROM of a selection of whole
// conjugate pairs, the controller's tabs, the target as it is edited, and the loop's margins and plots.
#include "dynsyslab_compute/Workbench.hpp"

#include "EstimatorPage.hpp"
#include "InputMapPane.hpp"
#include "TargetEditor.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/PointBoard.hpp"

#include <dynsyslab/core/KoopmanArchive.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <map>
#include <vector>

namespace dsl::compute {
namespace {
bool locallyVisible(HWND window) { return window && (GetWindowLongPtrW(window, GWL_STYLE) & WS_VISIBLE) != 0; }

// The messages of `window` and the Solver's polling, until `busy` ends (a minute at most).
template <class Busy, class Poll>
void drain(HWND window, Busy&& busy, Poll&& poll) {
    const auto deadline = GetTickCount64() + 60000;
    for (int quiet = 0; quiet < 5 && GetTickCount64() < deadline; Sleep(10)) {
        MSG event{};
        while (PeekMessageW(&event, window, 0, 0, PM_REMOVE)) DispatchMessageW(&event);
        poll();
        quiet = busy() ? 0 : quiet + 1;
    }
}
// Whether every selected eigenvalue of the plot has its complex conjugate selected with it.
bool wholePairs(const dsl::Payload& payload) {
    std::map<std::size_t, std::complex<double>> selected;
    for (const auto& trace : payload.figures.at(0).traces)
        for (std::size_t k = 0; k < trace.selectionIds.size(); ++k)
            for (const auto mode : payload.selectedModes)
                if (trace.selectionIds[k] >= 0 && std::size_t(trace.selectionIds[k]) == mode) selected[mode] = {trace.x[k], trace.y[k]};
    return selected.size() >= 2 && selected.size() == payload.selectedModes.size() && std::all_of(selected.begin(), selected.end(), [&](const auto& one) {
        const auto wanted = std::conj(one.second);
        return std::any_of(selected.begin(), selected.end(), [&](const auto& other) { return std::abs(other.second - wanted) < 1e-9 * (1 + std::abs(wanted)); });
    });
}
}  // namespace

bool Workbench::checkTargetTab() {
    auto& editor = solver_.targetEditor();
    const auto settle = [&] { drain(editor.canvas().handle(), [&] { return editor.busy(); }, [&] { solver_.pollSystemInspection(); }); };
    SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kSolverTargetTabId, BN_CLICKED), 0);
    settle();
    if (!solver_.tabButtonActive(kSolverTargetTabId) || !editor.canvas().hasPayload()) return false;
    const auto original = editor.target();
    const auto& figures = editor.canvas().payloadIdentity()->figures;   // against time, and its spectrum; the plane is the board
    if (figures.size() != 2 || figures[0].kind != "time" || figures[1].kind != "spectrum_lines" || !locallyVisible(editor.board())) return false;
    if (editor.path().path.size() < 100 || editor.path().centre.size() != 2) return false;
    saveBackgroundSnapshot(L"solver-control-target.png");
    const auto show = [&](const char* target, const wchar_t* picture) {   // written, read back unchanged, and drawn
        const auto given = dsl::json::parse(target);
        editor.load(given);
        settle();
        saveBackgroundSnapshot(picture);
        return dsl::json::dump(editor.target()) == dsl::json::dump(given) && editor.canvas().hasPayload();
    };
    const bool kept = show(R"J({"kind":"constant","state":[1.2,0]})J", L"solver-control-target-point.png")
        && show(R"J({"kind":"waveform","offset":[1,0],"amplitudes":[0.1,0.05,0.02],"angular_frequencies":[1,2.5,4.1],"phases_rad":[0,1,0.5],"ramp":{"duration":8,"from":[1.5,0],"start":2,"shape":"cosine"}})J",
                L"solver-control-target-sines.png")
        && show(R"J({"kind":"expression","components":["1 + 0.1*sin(t)","0.1*cos(t)"],"parameters":{"pi":3.141592653589793}})J", L"solver-control-target-formula.png");
    if (!kept) return false;
    // What the mouse does to the target: its centre and amplitudes while they can say it, else a placement of the whole.
    editor.load(dsl::json::parse(R"({"kind":"waveform","offset":[1,0],"amplitudes":[0.1],"angular_frequencies":[2],"phases_rad":[0]})"));
    settle();
    const auto close = [](double a, double b) { return std::abs(a - b) < 1e-6; };
    dsl::CurveMotion motion{0, 1, editor.path().centre, {2, 0, 0, 2}, {0.25, 0}, 2};
    editor.move(motion);
    settle();
    auto moved = editor.target();
    if (!close(moved.at("offset").array().at(0).number(), 1.25) || !close(moved.at("amplitudes").array().at(0).number(), 0.2) || !moved.at("placement").isNull()) return false;
    motion = {0, 1, editor.path().centre, {0.8, -0.6, 0.6, 0.8}, {0, 0}, 1};
    const auto before = motion.apply(editor.path().path.at(40));
    editor.move(motion);
    settle();
    saveBackgroundSnapshot(L"solver-control-target-turned.png");
    const auto& after = editor.path().path.at(40);
    if (editor.target().at("placement").isNull() || std::abs(after[0] - before[0]) > 1e-4 || std::abs(after[1] - before[1]) > 1e-4) return false;
    // The mouse itself: a point of the target dragged on its board takes the whole target with it.
    const auto centre = editor.path().centre;
    const auto held = dsl::pointBoardPosition(editor.board(), 0, editor.path().path.at(0));
    if (!held) return false;
    SendMessageW(editor.board(), WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(held->x, held->y));
    SendMessageW(editor.board(), WM_MOUSEMOVE, MK_LBUTTON, MAKELPARAM(held->x + 40, held->y));
    SendMessageW(editor.board(), WM_LBUTTONUP, 0, MAKELPARAM(held->x + 40, held->y));
    settle();
    if (editor.path().centre.size() != centre.size() || !(editor.path().centre[0] > centre[0])) return false;
    editor.load(original);
    settle();
    return true;
}

bool Workbench::checkStabilityTab() {
    const auto& loop = solver_.loopPanel();
    auto& editor = solver_.targetEditor();
    const auto original = editor.target();
    editor.load(dsl::json::parse(R"({"kind":"constant","state":[1.1,0]})"));   // one loop: a fixed point
    const auto open = [&] {
        SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kSolverStabilityTabId, BN_CLICKED), 0);
        drain(loop.handle(), [&] { return loop.busy(); }, [&] { solver_.pollSystemInspection(); });
    };
    open();
    for (int tab = 0; tab < 6; ++tab) {
        SendMessageW(loop.handle(), WM_COMMAND, MAKEWPARAM(90 + tab, BN_CLICKED), 0);
        saveBackgroundSnapshot((L"solver-control-stability-point-" + std::to_wstring(tab) + L".png").c_str());
        if (!loop.analysed() || !loop.canvas().hasPayload()) return false;
    }
    editor.load(original);
    open();
    if (!solver_.tabButtonActive(kSolverStabilityTabId) || !locallyVisible(loop.handle())) return false;
    if (loop.summary().find(L"along the moving target") == std::wstring::npos) return false;   // the default target moves
    for (int tab = 0; tab < 6; ++tab) {
        SendMessageW(loop.handle(), WM_COMMAND, MAKEWPARAM(90 + tab, BN_CLICKED), 0);
        saveBackgroundSnapshot((L"solver-control-stability-" + std::to_wstring(tab) + L".png").c_str());
        if (!loop.analysed() || !loop.canvas().hasPayload()) return false;
    }
    SendMessageW(loop.handle(), WM_COMMAND, MAKEWPARAM(90, BN_CLICKED), 0);
    return true;
}

// The controlled runs of the archive with the K-ROM's parameters, and where there are any, the input map from the first of them.
bool Workbench::checkInputMapTab() {
    auto& pane = solver_.inputMapPane();
    const auto settle = [&] { drain(pane.handle(), [&] { return pane.busy() || solver_.readingKrom(); }, [&] { solver_.pollSystemInspection(); }); };
    SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kSolverInputMapTabId, BN_CLICKED), 0);
    settle();
    saveBackgroundSnapshot(L"solver-control-input-map.png");
    if (!solver_.tabButtonActive(kSolverInputMapTabId) || !locallyVisible(pane.handle()) || pane.status().empty()) return false;
    if (pane.usableRuns() == 0) return true;   // an archive without one says so
    const auto setting = [&](const char* name) {
        return dsl::json::parse(solver_.jobJson("Input map QA")).at("controller").at("settings").at(name).string();
    };
    const auto before = setting("krom");
    pane.extract();
    settle();
    saveBackgroundSnapshot(L"solver-control-input-map-fitted.png");
    return setting("krom") != before && setting("control_representation") == "constant" && solver_.tabButtonActive(kSolverInputMapTabId)
        && pane.usableRuns() > 0;
}

// The tabs of the editor and the Viewer's spectrum workspace in the middle one, with a system open that has both.
bool Workbench::checkKoopmanSpectrum() {
    const HWND system = GetDlgItem(window_, kSolverSystemPageId), spectrum = GetDlgItem(window_, kSolverSpectrumPageId),
        control = GetDlgItem(window_, kSolverControlPageId);
    RECT first{}, middle{}, last{};
    GetWindowRect(system, &first); GetWindowRect(spectrum, &middle); GetWindowRect(control, &last);
    if (!locallyVisible(system) || !locallyVisible(spectrum) || !locallyVisible(control)
        || first.right > middle.left || middle.right > last.left
        || windowText(control) != L"Control+" || !solver_.tabButtonActive(kSolverSystemPageId)) return false;
    if (!locallyVisible(GetDlgItem(window_, kSolverDimensionalId)) || !locallyVisible(GetDlgItem(window_, kSolverDimensionlessId))) return false;
    const auto press = [&](int id) { SendMessageW(window_, WM_COMMAND, MAKEWPARAM(id, BN_CLICKED), 0); };
    const auto choose = [&](const wchar_t* kind) {
        const HWND list = GetDlgItem(window_, kSolverControllerId);
        SendMessageW(list, CB_SETCURSEL, SendMessageW(list, CB_FINDSTRINGEXACT, static_cast<WPARAM>(-1),
            reinterpret_cast<LPARAM>(kind)), 0);
        SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kSolverControllerId, CBN_SELCHANGE), 0);
    };
    const auto milliseconds = [](auto&& action) {
        const auto from = std::chrono::steady_clock::now();
        action();
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - from).count();
    };
    controlPageMilliseconds_ = milliseconds([&] { press(kSolverControlPageId); });   // adds a controller
    kromListMilliseconds_ = milliseconds([&] { choose(L"klqr"); });                  // lists the archive's K-ROMs
    choose(L"none");
    press(kSolverSystemPageId);
    auto& panel = solver_.spectrumPanel();
    const auto settle = [&] {   // the panel's own messages: its background work and the rebuilds it asks for
        const auto deadline = GetTickCount64() + 60000;
        for (int quiet = 0; quiet < 5 && GetTickCount64() < deadline;) {
            MSG event{};
            while (PeekMessageW(&event, panel.handle(), 0, 0, PM_REMOVE)) DispatchMessageW(&event);
            quiet = panel.busy() ? 0 : quiet + 1;
            Sleep(10);
        }
        return !panel.busy() && panel.canvas().hasPayload();
    };
    press(kSolverSpectrumPageId);
    if (!settle() || !solver_.tabButtonActive(kSolverSpectrumPageId) || !locallyVisible(panel.handle())) return false;
    const auto choices = [&] { return panel.canvas().payloadIdentity()->spectralChoices; };
    if (panel.canvas().eigenpairView()->latticeOrder != 4) return false;
    const auto drawn = choices();
    panel.canvas().selectKromModes({drawn.size() - 1, 4});
    if (!settle() || !wholePairs(*panel.canvas().payloadIdentity())) return false;
    saveBackgroundSnapshot(L"solver-koopman-spectrum.png");
    const HWND settings = panel.canvas().openPlotSettings(0);   // stays hidden, as this window does
    if (!settings || IsWindowVisible(settings)) return false;
    for (int tab = 0; tab < 7; ++tab) {   // Text, Axes, Legend, Colours, Spectrum, Curves, Mouse
        SendMessageW(settings, WM_COMMAND, MAKEWPARAM(700 + tab, BN_CLICKED), 0);
        saveBackgroundSnapshot((L"plot-settings-" + std::to_wstring(tab) + L".png").c_str(), settings);
    }
    DestroyWindow(settings);
    panel.canvas().setLatticeOrder(6);
    if (!settle()) return false;
    const auto wider = choices();
    const auto kept = panel.canvas().payloadIdentity()->selectedModes;
    const auto still = [&](std::size_t id) {   // the same eigenvalue is selected under its new id
        return std::any_of(kept.begin(), kept.end(), [&](const auto now) {
            return wider.at(now).exponents == drawn.at(id).exponents && wider.at(now).mode == drawn.at(id).mode; });
    };
    if (wider.size() <= drawn.size() || !wholePairs(*panel.canvas().payloadIdentity()) || !still(4) || !still(drawn.size() - 1)) return false;
    saveBackgroundSnapshot(L"solver-koopman-spectrum-order-6.png");
    if (!checkEstimatorPage()) return false;   // "Use in estimation" on the same selection
    // "Use in control": the K-ROM of the selection, in a Koopman controller, on the control page.
    panel.extract(dsl::SpectrumUse::control);
    for (const auto deadline = GetTickCount64() + 60000; panel.extracting() && GetTickCount64() < deadline; Sleep(10)) {
        MSG event{};
        while (PeekMessageW(&event, panel.handle(), 0, 0, PM_REMOVE)) DispatchMessageW(&event);
    }
    if (solver_.controllerKind() != "klqr" || !solver_.tabButtonActive(kSolverControlPageId) || windowText(control) != L"Control") return false;
    const auto chosen = dsl::json::parse(solver_.jobJson("K-ROM control QA")).at("controller").at("settings").at("krom").string();
    if (chosen.empty() || !std::filesystem::exists(std::filesystem::u8path(chosen))) return false;
    // The K-ROM belongs to the system as edited, or a solve with this controller would be refused.
    const auto edited = dsl::json::parse(solver_.jobJson("K-ROM control QA")).at("system").at("parameters");
    const auto fitted = dynsyslab::core::loadKoopmanModel(std::filesystem::u8path(chosen)).systemConfiguration().parameters;
    for (const auto& [name, value] : edited.object()) if (fitted.count(name) == 0 || fitted.at(name) != value.number()) return false;
    if (fitted.count("") != 0) return false;
    const auto quiet = [&] {   // the K-ROM read for its properties and its plots
        auto& plots = solver_.kromPanel();
        for (const auto deadline = GetTickCount64() + 60000; (solver_.readingKrom() || plots.busy()) && GetTickCount64() < deadline; Sleep(10)) {
            MSG event{};
            while (PeekMessageW(&event, plots.handle(), 0, 0, PM_REMOVE)) DispatchMessageW(&event);
            solver_.pollSystemInspection();
        }
    };
    quiet();
    saveBackgroundSnapshot(L"solver-control-klqr.png");
    const auto& kromPlot = solver_.kromPanel().canvas();   // the eigenvalues beside the law, as a still plot
    if (!locallyVisible(solver_.kromPanel().handle()) || !kromPlot.hasPayload() || kromPlot.payloadIdentity()->figures.size() != 1
        || kromPlot.payloadIdentity()->figures.front().interaction != "none") return false;
    if (!checkTargetTab()) return false;
    press(kSolverSystemPageId);   // the initial states show what the controller aims at
    saveBackgroundSnapshot(L"solver-system-with-target.png");
    press(kSolverControlPageId);
    if (!checkStabilityTab() || !checkInputMapTab()) return false;
    for (const wchar_t* law : {L"pid", L"lqr", L"sdre", L"mpc"}) {   // from their starting values, without a K-ROM
        choose(law);
        press(kSolverStabilityTabId);
        const auto& loop = solver_.loopPanel();
        drain(loop.handle(), [&] { return loop.busy(); }, [&] { solver_.pollSystemInspection(); });
        saveBackgroundSnapshot((std::wstring(L"solver-control-stability-") + law + L".png").c_str());
        if (!loop.analysed() || !loop.canvas().hasPayload() || locallyVisible(solver_.kromPanel().handle())) return false;
    }
    press(kSolverSystemPageId);
    SendMessageW(GetDlgItem(window_, kSolverControllerId), CB_SETCURSEL, 0, 0);
    SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kSolverControllerId, CBN_SELCHANGE), 0);
    press(kSolverControlPageId);
    if (windowText(control) != L"Control" || !solver_.tabButtonActive(kSolverControlPageId) || locallyVisible(panel.handle())) return false;
    saveBackgroundSnapshot(L"solver-control.png");
    const HWND controller = GetDlgItem(window_, kSolverControllerId);
    SendMessageW(controller, CB_SETCURSEL, 0, 0);
    SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kSolverControllerId, CBN_SELCHANGE), 0);
    return windowText(control) == L"Control+" && solver_.tabButtonActive(kSolverSystemPageId);
}

}  // namespace dsl::compute
