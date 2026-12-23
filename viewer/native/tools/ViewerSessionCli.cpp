#include "../src/ComplexHeatmap.hpp"
#include "../src/AnimationPlayer.hpp"
#include "../src/PlotSvg.hpp"
#include "../src/DocumentPayload.hpp"
#include <algorithm>
#include <iterator>
#include "ViewerPlotSettingsCli.hpp"
#include "dynsyslab_viewer/ViewerSession.hpp"
#include "dynsyslab_viewer/TimeSeriesOverlay.hpp"
#include "dynsyslab_viewer/RuntimePaths.hpp"
#include <dynsyslab/core/OutputPath.hpp>
#include <fstream>
#include <cmath>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace {
struct Options {
    dsl::TimeSeriesOverlay overlay;
    std::map<std::wstring,std::wstring> values;
    // Repeatable archive-view options, in order: further runs, then one label/color per run.
    std::vector<std::string> compareIds, labels, colors;
    std::vector<std::wstring> compareSources;
    bool samples = false;
    std::wstring get(const wchar_t* key) const {
        const auto found = values.find(key);
        return found == values.end() ? L"" : found->second;
    }
    std::string text(const wchar_t* key) const { return dsl::narrow(get(key)); }
    std::optional<std::pair<double,double>> range(const wchar_t* key) const {
        const auto value = get(key); if (value.empty()) return {};
        const auto colon = value.find(L':');
        if (colon == std::wstring::npos) throw std::runtime_error("Expected a range low:high, got " + dsl::narrow(value));
        std::size_t a = 0, b = 0;
        const auto low = std::stod(value.substr(0, colon), &a), high = std::stod(value.substr(colon + 1), &b);
        if (a != colon || b != value.size() - colon - 1 || !(high > low))
            throw std::runtime_error("Expected a range low:high with high > low, got " + dsl::narrow(value));
        return std::make_pair(low, high);
    }
    int number(const wchar_t* key,int fallback) const {
        const auto value = get(key); if (value.empty()) return fallback;
        std::size_t end = 0; const int result = std::stoi(value,&end);
        if (end != value.size() || result < 0) throw std::runtime_error("Invalid nonnegative integer: " + dsl::narrow(value));
        return result;
    }
};
Options parse(int argc,wchar_t** argv) {
    const std::set<std::wstring> keys{L"--project",L"--archives",L"--cache",L"--catalog",L"--focus",
        L"--id",L"--source",L"--view",L"--coordinates",L"--search",L"--parent",L"--output",
        L"--mode",L"--options",L"--width",L"--height",L"--page",L"--figure",L"--workspace",L"--modes",L"--complex-display",L"--time-domain",L"--delta-t",L"--lattice-order",L"--pseudospectrum",L"--lattice-functions",L"--domain",L"--reference-spectrum",L"--kept-spectrum",L"--scale",L"--scroll-y",L"--benchmark-scroll",
        L"--panel",L"--start",L"--stop",L"--title",L"--x-range",L"--y-range",L"--every",L"--legend",L"--legends",L"--legend-columns",L"--per-page",L"--grid",L"--inset",L"--font-scale",L"--set",L"--settings",
        L"--window-length",L"--overlap",L"--window",L"--component"};
    Options result;
    const bool series=std::wstring(argv[1])==L"time-series";
    const std::set<std::wstring> seriesKeys{L"--source",L"--output",L"--width",L"--height",L"--page",
        L"--title",L"--time-key",L"--time-label",L"--start",L"--stop",L"--columns",L"--value-label",L"--font-scale",L"--x-label",
        L"--frequency-scale",L"--scale",L"--x-range",L"--y-range",L"--stem-baseline",
        L"--right-axis-label",L"--right-axis-scale",L"--right-axis-offset",L"--legend",L"--legend-columns",L"--inset"};
    for (int i = 2; i < argc; ++i) {
        const std::wstring key = argv[i];
        if (series && key==L"--line-width") {
            if (result.overlay.curves.empty() || ++i>=argc)
                throw std::runtime_error("Use --line-width after a --curve");
            const std::wstring text=argv[i]; std::size_t used=0;
            const double width=std::stod(text,&used);
            if (used!=text.size() || !std::isfinite(width) || width<=0 || width>32)
                throw std::runtime_error("Expected a positive line width in points up to 32");
            result.overlay.curves.back().lineWidthPoints=width;
            continue;
        }
        if (series && key==L"--line-style") {
            if (result.overlay.curves.empty() || ++i>=argc)
                throw std::runtime_error("Use --line-style after a --curve");
            const auto style=dsl::narrow(argv[i]);
            if (style!="solid" && style!="dash" && style!="time-dash" && style!="sparse-dash"
                && style!="dot" && style!="dash-dot" && style!="stem" && style!="markers" && style!="open-markers")
                throw std::runtime_error("Expected solid, dash, time-dash, sparse-dash, dot, dash-dot, stem, markers, or open-markers");
            result.overlay.curves.back().lineStyle=style;
            continue;
        }
        if (series && key==L"--curve-axis") {
            if (result.overlay.curves.empty() || ++i>=argc)
                throw std::runtime_error("Use --curve-axis left|right after a --curve");
            const auto side=dsl::narrow(argv[i]);
            if (side!="left" && side!="right") throw std::runtime_error("Expected --curve-axis left or right");
            result.overlay.curves.back().rightAxis=side=="right";
            continue;
        }
        if (series && key==L"--color") {
            if (result.overlay.curves.empty() || ++i>=argc)
                throw std::runtime_error("Use --color #RRGGBB after a --curve");
            // One colour, or a comma-separated colour per component (panel).
            const auto list=dsl::narrow(argv[i]);
            std::vector<std::string> colors;
            for (std::size_t from=0;from<=list.size();) {
                const auto to=list.find(',',from);
                colors.push_back(list.substr(from,to==std::string::npos?std::string::npos:to-from));
                if (to==std::string::npos) break; from=to+1;
            }
            for (const auto& color:colors)
                if (color.size()!=7 || color[0]!='#' || color.find_first_not_of("0123456789abcdefABCDEF",1)!=std::string::npos)
                    throw std::runtime_error("Expected hex curve colors such as #64189B or #D8242A,#004DB8");
            result.overlay.curves.back().color=colors.front();
            if (colors.size()>1) result.overlay.curves.back().componentColors=colors;
            continue;
        }
        if (series && (key==L"--curve" || key==L"--axis")) {
            if (++i>=argc) throw std::runtime_error("Missing value for "+dsl::narrow(key));
            const auto text=dsl::narrow(argv[i]);
            if (key==L"--axis") result.overlay.componentLabels.push_back(text);
            else {
                const auto split=text.find('=');
                const auto name=text.substr(0,split);
                if (name.empty()) throw std::runtime_error("Empty curve key");
                result.overlay.curves.push_back({name,split==std::string::npos?name:text.substr(split+1),{},
                    result.overlay.curves.size()%2==1?"dash":"solid"});
            }
            continue;
        }
        if (!series && (key==L"--compare-id" || key==L"--compare-source" || key==L"--label" || key==L"--color")) {
            if (++i>=argc) throw std::runtime_error("Missing value: "+dsl::narrow(key));
            if (key==L"--compare-source") { result.compareSources.push_back(argv[i]); continue; }
            const auto text=dsl::narrow(argv[i]);
            if (key==L"--color" && (text.size()!=7 || text[0]!='#'
                || text.find_first_not_of("0123456789abcdefABCDEF",1)!=std::string::npos))
                throw std::runtime_error("Expected a hex run color such as #004DB8");
            (key==L"--compare-id"?result.compareIds:key==L"--label"?result.labels:result.colors).push_back(text);
            continue;
        }
        if (series && key==L"--spectrum") { result.overlay.spectrum=true; continue; }
        if (series && key==L"--stack-axes") { result.overlay.stackAxes=true; continue; }
        if (series && key==L"--integer-x-ticks") { result.overlay.integerTicks=true; continue; }
        if (key == L"--json") continue;
        if (key == L"--samples") { result.samples = true; continue; }
        if (!key.empty() && key[0] != L'-') {   // a plain argument is the archive or document
            if (!result.values.emplace(L"--source",key).second) throw std::runtime_error("Unexpected argument: " + dsl::narrow(key));
            continue;
        }
        if (!(series?seriesKeys:keys).count(key)) throw std::runtime_error("Unknown option: " + dsl::narrow(key));
        if (++i >= argc) throw std::runtime_error("Missing value: " + dsl::narrow(key));
        if (!result.values.emplace(key,argv[i]).second) throw std::runtime_error("Duplicate option: " + dsl::narrow(key));
    }
    return result;
}
}

// --legend: where every figure on the page draws its legend (Figure::legendPlacement); --legend-columns n: entries per row of
// a top or bottom legend, columns of a side one.
void applyLegendPlacement(dsl::Payload& payload, const Options& args) {
    if (args.values.count(L"--legend")) {
        const auto placement = args.text(L"--legend");
        static const std::vector<std::string> allowed{"auto", "top", "bottom", "right", "left", "top-right", "top-left",
                                                      "bottom-right", "bottom-left", "none"};
        if (std::find(allowed.begin(), allowed.end(), placement) == allowed.end())
            throw std::invalid_argument("--legend must be auto, top, bottom, right, left, top-right, top-left, bottom-right, bottom-left or none");
        for (auto& figure : payload.figures) figure.legendPlacement = placement == "auto" ? "" : placement;
    }
    // --per-page n: figures on a page; --grid RxC: R rows of C columns (R x C figures a page).
    if (args.values.count(L"--per-page")) payload.perPage = static_cast<int>(args.number(L"--per-page", 0));
    if (args.values.count(L"--grid")) {
        const auto text = args.text(L"--grid");
        const auto x = text.find_first_of("xX");
        if (x == std::string::npos) throw std::invalid_argument("--grid is rows x columns, e.g. 1x2");
        const int rows = std::stoi(text.substr(0, x)), columns = std::stoi(text.substr(x + 1));
        if (rows < 1 || columns < 1) throw std::invalid_argument("--grid needs at least one row and one column");
        payload.perPage = rows * columns; payload.layoutColumns = columns;
    }
    // --legends "top:0,1;right:2,3;wrap": several legends, each a placement and its entries (positions among the labelled curves).
    if (args.values.count(L"--legends")) {
        std::vector<dsl::Figure::LegendSpec> specs;
        bool wrap = false;
        std::stringstream parts(args.text(L"--legends")); std::string part;
        while (std::getline(parts, part, ';')) {
            if (part == "wrap") { wrap = true; continue; }
            const auto colon = part.find(':');
            if (colon == std::string::npos) throw std::invalid_argument("--legends takes placement:entries;... e.g. top:0,1;right:2,3");
            dsl::Figure::LegendSpec spec{part.substr(0, colon), {}, false};
            if (spec.placement != "top" && spec.placement != "bottom" && spec.placement != "right" && spec.placement != "left")
                throw std::invalid_argument("--legends placements are top, bottom, right and left");
            std::stringstream items(part.substr(colon + 1)); std::string item;
            while (std::getline(items, item, ',')) spec.entries.push_back(std::stoull(item));
            specs.push_back(std::move(spec));
        }
        for (auto& spec : specs) spec.wrap = wrap;
        for (auto& figure : payload.figures) figure.legends = specs;
    }
    if (args.values.count(L"--legend-columns")) {
        const auto columns = static_cast<int>(args.number(L"--legend-columns", 0));
        for (auto& figure : payload.figures) figure.legendColumns = columns;
    }
}

// --font-scale x: the payload's text size in every output (PNG, SVG, HTML, animation).
void applyFontScale(dsl::Payload& payload, const Options& args) {
    if (!args.values.count(L"--font-scale")) return;
    const auto text=args.get(L"--font-scale"); std::size_t used=0;
    const double scale=std::stod(text,&used);
    if (used!=text.size() || !(scale>=0.5 && scale<=4.0)) throw std::invalid_argument("Font scale must be 0.5..4: "+dsl::narrow(text));
    payload.fontScale=scale;
}

void applySettings(dsl::Payload& payload, const Options& args) {
    if (args.values.count(L"--settings")) applyPlotSettingsFile(payload, args.get(L"--settings"));
    if (args.values.count(L"--set")) applyPlotSettingsText(payload, args.text(L"--set"));
}

// Writes a page as SVG or every page as HTML; false for another extension.
bool exportDocument(const dsl::Payload& payload, const std::filesystem::path& output, const dsl::PlotRenderOptions& options,
                    const std::string& title, dsl::json::Value& result) {
    const auto extension = output.extension().wstring();
    if (extension != L".svg" && extension != L".html") return false;
    const dsl::PlotExportOptions ranges{options.figure, options.xRange, options.yRange};
    const auto text = extension == L".svg" ? dsl::payloadSvg(payload, options.page, options.width, options.height, ranges)
                                           : dsl::payloadHtml(payload, title, ranges);
    const auto path = dynsyslab::core::prepareOutputFile(output, "--output");
    std::ofstream file(path, std::ios::binary);
    file << text;
    if (!file) throw std::runtime_error("Unable to write " + path.u8string());
    result = dsl::json::Value::Object{{"schema","dynsyslab.viewer.render/v1"},{"output",path.u8string()},
        {"format",extension == L".svg" ? "svg" : "html"},
        {"page_count",static_cast<double>(options.figure ? 1 : dsl::pageCount(payload))}};
    return true;
}

// --inset auto|off: off draws no detail inset, so every figure shows its full range unobstructed.
void applyInsetChoice(dsl::Payload& payload, const Options& args) {
    if (!args.values.count(L"--inset")) return;
    const auto choice = args.text(L"--inset");
    if (choice != "auto" && choice != "off") throw std::invalid_argument("--inset must be auto or off");
    if (choice == "off") for (auto& figure : payload.figures) { figure.automaticInset = false; figure.inset.reset(); }
}

void viewerSessionUsage() {
    std::cout
        << "  Archive views (see docs/architecture/VIEWER_CLI.md); --source may be left out before the path:\n"
        << "  panels (--id id | --source path)              routes and panel labels of one archive\n"
        << "  render (--id id | --source path) --output plot.png|plot.svg|plot.html [--view route|label] [--panel label]\n"
        << "         .svg: the page as vector graphics; .html: every page, interactive (zoom, pan, readout), offline\n"
        << "         [--start t --stop t] [--coordinates dimensional|dimensionless] [--scale auto|linear|log|symlog]\n"
        << "         [--compare-source path | --compare-id id ...] [--label text ...] [--color #RRGGBB ...]\n"
        << "         [--title text] [--x-range low:high] [--y-range low:high] [--width 1100 --height 760] [--page 0 | --figure 0]\n"
        << "         [--legend auto|top|bottom|right|left|top-right|top-left|bottom-right|bottom-left|none] [--legends top:0,1;right:2,3;wrap] [--legend-columns n] [--per-page n] [--grid RxC] auto: over the plot, top right unless that hides data; top: one row under the title\n"
        << "         [--inset auto|off] off: no detail inset; the plot keeps its full range  [--font-scale x]\n"
        << "  animate (--id id | --source path) --output player.html [--view route] [--every n] [--width 1100 --height 620]\n"
        << "         every page (animation frame) in one self-contained HTML player with play/pause/step/stop\n"
        << "  inspect: same selection as render, JSON instead of PNG [--samples]\n"
        << "      Views: time, phase, fourier, control_fourier, estimator, ... or a label from panels.\n"
        << "      spectrogram, control_spectrogram, time_frequency: [--window-length t --overlap 0.75 --window hann|gaussian|...]\n"
        << "         lengths in archive clock units; time_frequency pans the window, one page per position [--component n --page k]\n"
        << "      --start/--stop: archive clock units; windows every route (spectra too).\n"
        << "      Comparisons overlay runs in order (selected first); --label/--color: one per run.\n"
        << "  time-series --source data.npz --curve key|xkey,ykey[=label] [--color #RRGGBB[,#RRGGBB per panel]] [--line-width points] [--line-style solid|dash|time-dash|sparse-dash|dot|dash-dot|stem] ... --output plot.png|plot.svg|plot.html\n"
        << "      [--axis component-label ...] [--title text] [--time-key time] [--time-label Time] [--start t --stop t] [--columns n] [--value-label text] [--x-label text] [--font-scale x] [--width n --height n --page n] [--legend auto|top|bottom|right|left|top-right|top-left|bottom-right|bottom-left|none] [--legend-columns n] [--inset auto|off]\n"
        << "      [--curve-axis left|right] after a --curve: right-axis curves get their own fitted ordinate (label: --right-axis-label)\n"
        << "      [--stack-axes] the left curves in an upper band, the right curves in a band below, each with its own ticks\n"
        << "      [--spectrum [--frequency-scale k]] one-sided Hann amplitude spectra of the curves over [start, stop], frequency x k\n"
        << "      [--scale auto|linear|log|symlog] [--x-range low:high] [--y-range low:high]\n"
        << "      [--stem-baseline v] baseline of stem curves (default 0; a decade below the smallest value with --scale log)\n"
        << "      [--integer-x-ticks] ticks and grid at integer abscissas (an index axis)\n"
        << "  tree [--search text] [--parent id]\n"
        << "  phase-space (--id id | --source path) [--mode lookup|compute] [--options options.json]\n"
        << "  Workspace: --workspace main|observables (inspect/render)\n"
        << "  KROM: --modes 0,1|all|none --complex-display phase-contours|real-imaginary|magnitude-phase|domain-coloring\n"
        << "  Spectrum (--view spectrum, any archive with a spectrum): --time-domain continuous|discrete --delta-t dt\n"
        << "      --lattice-order 4 --pseudospectrum on|off --modes 0,1 --lattice-functions 2,0;1,1 (powers of the generators)\n"
        << "      --reference-spectrum other.npz (its regions, lattices and pairs beneath this source's pseudospectrum and eigenvalues)\n"
        << "      --domain x0:x1,y0:y1 (eigenfunction fields; default the K-ROM's training states) --complex-display ...\n"
        << "  Optional render profiling: --benchmark-scroll 60 (invisible redraws); scrolling workspaces: --scroll-y pixels\n"
        << "  Common: --project path --archives path --cache path --catalog path --focus path\n"
        << "  JSON output by default; tree/inspect/panels accept --output file.json.\n"
        << "  The full catalog is used by default; --focus explicitly applies a temporary Mask.\n"
        << "  All commands run without visible windows.\n";
}

int viewerSessionCommand(int argc,wchar_t** argv) {
    try {
        const auto args = parse(argc,argv);
        if (std::wstring(argv[1])==L"time-series") {
            auto request=args.overlay;
            const auto source=args.get(L"--source"),output=args.get(L"--output");
            if (source.empty() || output.empty()) throw std::runtime_error("time-series requires --source and --output");
            if (args.values.count(L"--time-key")) request.timeKey=args.text(L"--time-key");
            if (args.values.count(L"--time-label")) request.timeLabel=args.text(L"--time-label");
            request.title=args.text(L"--title");
            const auto limit=[&](const wchar_t* flag)->std::optional<double> {
                if (!args.values.count(flag)) return {};
                const auto text=args.get(flag); std::size_t used=0;
                const auto value=std::stod(text,&used);
                if (used!=text.size()) throw std::invalid_argument("Invalid time limit: "+dsl::narrow(text));
                return value;
            };
            request.start=limit(L"--start"); request.stop=limit(L"--stop");
            if (args.values.count(L"--value-label")) request.valueLabel=args.text(L"--value-label");
            if (args.values.count(L"--x-label")) request.xLabel=args.text(L"--x-label");
            if (args.values.count(L"--columns")) request.columns=static_cast<std::size_t>(args.number(L"--columns",0));
            if (args.values.count(L"--frequency-scale")) {
                if (!request.spectrum) throw std::runtime_error("--frequency-scale requires --spectrum");
                const auto text=args.get(L"--frequency-scale"); std::size_t used=0;
                request.frequencyScale=std::stod(text,&used);
                if (used!=text.size() || !(request.frequencyScale>0)) throw std::invalid_argument("Invalid frequency scale: "+dsl::narrow(text));
            }
            if (args.values.count(L"--stem-baseline")) {
                const auto text=args.get(L"--stem-baseline"); std::size_t used=0;
                request.stemBaseline=std::stod(text,&used);
                if (used!=text.size() || !std::isfinite(*request.stemBaseline)) throw std::invalid_argument("Invalid stem baseline: "+dsl::narrow(text));
            }
            if (args.values.count(L"--right-axis-label")) {
                dsl::Figure::RightAxis axis; axis.label=args.text(L"--right-axis-label");
                const auto parsed=[&](const wchar_t* key,double fallback) {
                    if (!args.values.count(key)) return fallback;
                    const auto text=args.get(key); std::size_t used=0; const double value=std::stod(text,&used);
                    if (used!=text.size() || !std::isfinite(value)) throw std::invalid_argument("Invalid right-axis value: "+dsl::narrow(text));
                    return value;
                };
                axis.scale=parsed(L"--right-axis-scale",1.0); axis.offset=parsed(L"--right-axis-offset",0.0);
                if (axis.scale==0.0) throw std::invalid_argument("--right-axis-scale must be nonzero");
                request.rightAxis=axis;
            } else if (args.values.count(L"--right-axis-scale") || args.values.count(L"--right-axis-offset"))
                throw std::runtime_error("--right-axis-scale and --right-axis-offset require --right-axis-label");
            request.logBaseline=args.values.count(L"--scale") && args.text(L"--scale")=="log";
            dsl::PlotRenderOptions options;
            options.width=args.number(L"--width",1100); options.height=args.number(L"--height",760);
            options.page=args.number(L"--page",0); options.toolbar=false;
            options.xRange=args.range(L"--x-range"); options.yRange=args.range(L"--y-range");
            if (request.spectrum) request.frequencyRange=options.xRange;
            const bool fittedRight=std::any_of(request.curves.begin(),request.curves.end(),[](const auto& c){return c.rightAxis;});
            if (fittedRight && (args.values.count(L"--right-axis-scale") || args.values.count(L"--right-axis-offset")))
                throw std::runtime_error("--curve-axis right fits the right axis; drop --right-axis-scale and --right-axis-offset");
            if (request.stackAxes && !fittedRight) throw std::runtime_error("--stack-axes needs a curve with --curve-axis right");
            auto payload=dsl::timeSeriesOverlay(source,request,4ULL*options.width);
            applyLegendPlacement(payload,args); applyInsetChoice(payload,args); applyFontScale(payload,args); applySettings(payload,args);
            if (args.values.count(L"--scale")) dsl::setValueScale(payload,args.text(L"--scale"));
            dsl::json::Value written;
            if (!exportDocument(payload,output,options,request.title,written))
                written=dsl::renderPlotPng(payload,dynsyslab::core::prepareOutputFile(output,"--output"),options);
            std::cout << dsl::json::dump(written) << '\n';
            return 0;
        }
        const auto paths = dsl::discoverRuntimePaths(L"Viewer",args.get(L"--project"),
            args.get(L"--archives"),args.get(L"--cache"));
        dsl::BackendConfig config;
        config.projectRoot = paths.projectRoot; config.archiveRoot = paths.archiveRoot;
        config.cache = paths.cacheRoot; config.catalog = args.get(L"--catalog");
        config.archiveFocus = args.get(L"--focus");
        dsl::ViewerSession session(config);
        const std::wstring command = argv[1];
        dsl::json::Value result;
        if (command == L"tree") {
            std::optional<std::string> parent;
            if (args.values.count(L"--parent")) parent = args.text(L"--parent");
            result = session.tree(args.text(L"--search"),parent);
        } else {
            std::optional<dsl::Payload> document;
            if (!args.get(L"--id").empty() && !args.get(L"--source").empty())
                throw std::runtime_error("Select with either --id or --source");
            if (!args.get(L"--id").empty()) session.select(args.text(L"--id"));
            else if (!args.get(L"--source").empty()) {
                // A JSON result document (DocumentPayload.hpp) renders without being in the data tree.
                try { session.selectSource(args.get(L"--source")); }
                catch (const std::exception&) {
                    if (!dsl::isDocumentPayloadFile(args.get(L"--source"))) throw;
                    document = dsl::buildDocumentPayload(std::filesystem::path(args.get(L"--source")), args.text(L"--view"));
                }
            }
            else throw std::runtime_error("Select a data-tree item with --id or --source");
            if (command == L"phase-space") {
                const auto options = args.get(L"--options").empty() ? dsl::json::Value{} : dsl::json::load(args.get(L"--options"));
                result = session.phaseSpace(args.get(L"--mode").empty() ? "lookup" : args.text(L"--mode"), options);
            } else if (command == L"panels") {
                dsl::json::Value::Array panels;
                for (const auto& panel : session.panels())
                    panels.emplace_back(dsl::json::Value::Object{{"route",panel.route},{"family",panel.family},
                        {"label",panel.label},{"detail",panel.detail}});
                result = dsl::json::Value::Object{{"schema","dynsyslab.viewer.panels/v1"},
                    {"selected_id",session.selected().id},{"panels",std::move(panels)}};
            } else {
                dsl::ViewRequest request;
                request.workspace = args.get(L"--workspace").empty() ? "main" : args.text(L"--workspace");
                const auto& workspace = request.workspace;
                request.view = args.text(L"--view"); request.panel = args.text(L"--panel");
                request.coordinates = args.text(L"--coordinates");
                request.compareIds = args.compareIds; request.labels = args.labels; request.colors = args.colors;
                for (const auto& source : args.compareSources) request.compareSources.emplace_back(source);
                const auto limit=[&](const wchar_t* flag)->std::optional<double> {
                    if (!args.values.count(flag)) return {};
                    const auto text=args.get(flag); std::size_t used=0;
                    const auto value=std::stod(text,&used);
                    if (used!=text.size()) throw std::invalid_argument("Invalid time limit: "+dsl::narrow(text));
                    return value;
                };
                request.window.start = limit(L"--start"); request.window.stop = limit(L"--stop");
                if (const auto length = limit(L"--window-length")) request.fourier.windowLength = *length;
                if (const auto overlap = limit(L"--overlap")) request.fourier.overlap = *overlap;
                if (args.values.count(L"--window")) request.fourier.window = args.text(L"--window");
                request.fourier.component = static_cast<std::size_t>(args.number(L"--component",0));
                auto& krom = request.krom;
                if (args.values.count(L"--complex-display")) krom.complexDisplay = args.text(L"--complex-display");
                if (args.values.count(L"--modes")) {
                    const auto text = args.text(L"--modes");
                    krom.allModes = text == "all";
                    if (!krom.allModes) {
                        krom.modes = std::vector<std::size_t>{};
                        if (text != "none") {
                            if (text.empty() || text.back() == ',') throw std::runtime_error("Invalid KROM mode list");
                            std::stringstream stream(text); std::string token;
                            while (std::getline(stream,token,',')) {
                                if (token.empty() || token.find_first_not_of("0123456789") != std::string::npos)
                                    throw std::runtime_error("Modes must be retained indices separated by commas");
                                krom.modes->push_back(std::stoull(token));
                            }
                        }
                    }
                }
                if (args.values.count(L"--time-domain")) krom.timeDomain = args.text(L"--time-domain");
                if (args.values.count(L"--delta-t")) krom.deltaT = std::stod(args.text(L"--delta-t"));
                if (args.values.count(L"--lattice-order")) krom.latticeOrder = static_cast<std::size_t>(args.number(L"--lattice-order",4));
                if (args.values.count(L"--pseudospectrum")) krom.pseudospectrum = args.text(L"--pseudospectrum") != "off";
                if (args.values.count(L"--lattice-functions")) {   // "2,0;1,1"
                    std::stringstream members(args.text(L"--lattice-functions")); std::string member;
                    while (std::getline(members, member, ';')) {
                        std::vector<std::size_t> powers; std::stringstream parts(member); std::string part;
                        while (std::getline(parts, part, ',')) {
                            if (part.empty() || part.find_first_not_of("0123456789") != std::string::npos)
                                throw std::runtime_error("--lattice-functions takes powers like 2,0;1,1");
                            powers.push_back(std::stoull(part));
                        }
                        krom.latticeFunctions.push_back(std::move(powers));
                    }
                }
                if (args.values.count(L"--reference-spectrum")) krom.referenceSpectrum = std::filesystem::path(args.get(L"--reference-spectrum"));
                if (args.values.count(L"--kept-spectrum")) krom.keptSpectrum = std::filesystem::path(args.get(L"--kept-spectrum"));
                if (args.values.count(L"--domain")) {   // "x0:x1,y0:y1"
                    std::string text = args.text(L"--domain"); for (auto& ch : text) if (ch == ':' || ch == ',') ch = ' ';
                    std::stringstream numbers(text); double v; while (numbers >> v) krom.domain.push_back(v);
                }
                const bool field = !document && args.text(L"--view") == "domain_field";
                if (!document && !field && session.selected().kind != "krom" && args.text(L"--view") != "spectrum" && (args.values.count(L"--modes") || args.values.count(L"--complex-display")))
                    throw std::runtime_error("KROM options require a KROM data-tree item");
                auto payload = document ? *document : session.workspace(request);
                // A complex field switched in place, as in the window: e.g. |beta| (figure 0) and arg beta (figure 1).
                if (field && args.values.count(L"--complex-display")) {
                    const auto display = args.text(L"--complex-display");
                    if (!dsl::validComplexDisplay(display)) throw std::invalid_argument(std::string("--complex-display must be ") + dsl::kComplexDisplays);
                    for (auto& figure : payload.figures) dsl::encodeComplexHeatmap(figure, display);
                }
                for (const auto* option : {L"--window-length",L"--overlap",L"--window",L"--component"})
                    if (args.values.count(option) && !payload.fourier)
                        throw std::runtime_error(dsl::narrow(option) + " applies to the windowed Fourier views (spectrogram, control_spectrogram, time_frequency)");
                applyLegendPlacement(payload,args); applyInsetChoice(payload,args); applyFontScale(payload,args); applySettings(payload,args);
                if (args.values.count(L"--title"))
                    for (auto& figure : payload.figures) if (!figure.title.empty() || payload.figures.size() == 1)
                        // One chosen figure (--figure) takes the title as it is.
                        figure.title = payload.figures.size() == 1 || args.values.count(L"--figure") ? args.text(L"--title")
                                                                     : args.text(L"--title") + " | " + figure.title;
                if (args.values.count(L"--scale")) dsl::setValueScale(payload,args.text(L"--scale"));
                if (command == L"animate") {
                    // Every page (frame) rendered by the Viewer canvas into one HTML player.
                    const auto output = args.get(L"--output");
                    if (output.empty()) throw std::runtime_error("animate requires --output player.html");
                    const auto path = dynsyslab::core::prepareOutputFile(output,"--output");
                    dsl::PlotRenderOptions options;
                    options.width = args.number(L"--width",1100); options.height = args.number(L"--height",620);
                    options.toolbar = false;
                    const int every = std::max(1,static_cast<int>(args.number(L"--every",1)));
                    const auto frameFile = path.parent_path() / (path.stem().wstring() + L".frame.png");
                    std::vector<dsl::AnimationPlayerFrame> frames;
                    int pages = 1;
                    for (int page = 0; page < pages; page += every) {
                        options.page = page;
                        const auto rendered = dsl::renderPlotPng(payload, frameFile, options);
                        pages = static_cast<int>(rendered.at("page_count").number(1));
                        std::ifstream png(frameFile, std::ios::binary);
                        std::string bytes((std::istreambuf_iterator<char>(png)), std::istreambuf_iterator<char>());
                        frames.push_back({std::move(bytes),
                            page < static_cast<int>(payload.pageLabels.size()) ? payload.pageLabels[page] : std::string()});
                    }
                    std::filesystem::remove(frameFile);
                    const auto animation = payload.animation.value_or(dsl::Payload::Animation{});
                    std::ofstream html(path, std::ios::binary);
                    html << dsl::animationPlayerHtml(payload.tileName.empty() ? "Animation" : payload.tileName, frames,
                                                     animation.frameSeconds * every, animation.loop, animation.autoplay);
                    if (!html) throw std::runtime_error("Unable to write the animation player");
                    result = dsl::json::Value::Object{{"schema","dynsyslab.viewer.animation-player/v1"},
                        {"output",path.u8string()},{"frames",static_cast<double>(frames.size())},
                        {"page_count",static_cast<double>(pages)},{"frame_seconds",animation.frameSeconds * every}};
                } else if (command == L"render") {
                    if (args.get(L"--output").empty()) throw std::runtime_error("render requires --output plot.png");
                    dsl::PlotRenderOptions options;
                    options.width = args.number(L"--width",1100); options.height = args.number(L"--height",760);
                    options.page = args.number(L"--page",0);
                    options.scrollY = args.number(L"--scroll-y",0);
                    options.benchmarkScrollSteps = args.number(L"--benchmark-scroll",0);
                    options.xRange = args.range(L"--x-range"); options.yRange = args.range(L"--y-range");
                    options.toolbar = false;   // an exported image is the figure, without the interactive chrome
                    if (args.values.count(L"--figure")) {
                        if (args.values.count(L"--page")) throw std::runtime_error("Use --page or --figure, not both");
                        options.figure = static_cast<std::size_t>(args.number(L"--figure",0));
                    }
                    const auto output = args.get(L"--output");
                    if (!exportDocument(payload, output, options, payload.tileName.empty() ? payload.view : payload.tileName, result))
                    result = dsl::renderPlotPng(payload, output.empty() ? std::filesystem::path(output)
                        : dynsyslab::core::prepareOutputFile(output,"--output"), options);
                } else if (command == L"plot-settings") result = plotSettingsList(payload);
                else result = dsl::inspectPlot(payload,args.samples);
                result.object()["workspace"] = workspace;
                result.object()["selected_id"] = document ? std::string("document") : session.selected().id;
                result.object()["focus_label"] = session.catalog().focusLabel;
            }
        }
        const auto encoded = dsl::json::dump(result);
        if (command != L"render" && command != L"animate" && !args.get(L"--output").empty()) {
            std::ofstream output(dynsyslab::core::prepareOutputFile(args.get(L"--output"),"--output"),std::ios::binary);
            output << encoded << '\n';
            if (!output) throw std::runtime_error("Unable to write JSON output");
        } else std::cout << encoded << '\n';
        return 0;
    } catch (const dynsyslab::core::OutputPathError& error) {
        std::cerr << dsl::json::dump(dsl::json::Value::Object{{"schema","dynsyslab.viewer.error/v1"},
            {"error",error.what()},{"option",error.option()},{"path",error.path().u8string()}}) << '\n';
        return 1;
    } catch (const std::exception& error) {
        std::cerr << dsl::json::dump(dsl::json::Value::Object{
            {"schema","dynsyslab.viewer.error/v1"},{"error",error.what()}}) << '\n';
        return 1;
    }
}
