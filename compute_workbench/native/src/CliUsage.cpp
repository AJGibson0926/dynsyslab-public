#include "CliUsage.hpp"

#include <iostream>
#include <sstream>
#include <vector>

namespace dynsyslab::cli {
namespace {
std::string manual() {
    std::ostringstream out;
    out << "DynSysLab native CLI (Python is not required)\n\n"
        << "dynsyslab_cli capabilities\n"
        << "dynsyslab_cli quickstart [--archive-root PATH] [--format markdown|json]\n"
        << "    welcome, overview, bundled examples, Fourier summary and figures; no GUI\n"
        << "dynsyslab_cli hub [--format markdown|json] [--peek]\n"
        << "    the DynSysLab Hub: greeting, first-login overview, what you can do\n"
        << "dynsyslab_cli mcp\n"
        << "    MCP server on stdio for Claude Code, Codex and other agents\n"
        << "dynsyslab_cli agent-setup [--remove] [--workspace PATH]\n"
        << "    connect Claude Code and Codex: MCP server, start-up hook, workspace files\n"
        << "dynsyslab_cli doctor [--archive-root PATH]\n"
        << "dynsyslab_cli docs\n"
        << "dynsyslab_cli systems\n"
        << "dynsyslab_cli mathematics <query.json>\n"
        << "dynsyslab_cli periodic-analysis <query.json>\n"
        << "dynsyslab_cli koopman-spectral <query.json>\n"
        << "dynsyslab_cli observable <query.json>\n"
        << "dynsyslab_cli observable-closure <query.json>\n"
        << "dynsyslab_cli lie-algebra <query.json>\n"
        << "dynsyslab_cli krom-audit <query.json>\n"
        << "dynsyslab_cli coordinate-inverse <coordinates.npz> <input.npz> <output.npz>\n"
        << "dynsyslab_cli materialize <recorded.npz> <output.npz>\n"
        << "    a recorded archive (e.g. a coordinate change) with its arrays recomputed and stored\n"
        << "dynsyslab_cli analytic <query.json>\n"
        << "    \"operation\" selects a query; bifurcations: flip_cascade, band_merges, forced_orbit, periodic_curves,\n"
        << "    q_curves, map_cascade, certify_flips, certify_flip_curves, horseshoe (docs/architecture/FORCED_PERIODIC_ORBITS.md,\n"
        << "    MAP_RENORMALIZATION.md); `sweep clock` takes a flip_cascade or band_merges result;\n"
        << "    crossover_curve, cascade_corrections: the ratios against the area shrink s, corrections, fits\n"
        << "      (docs/architecture/CASCADE_ANALYSIS.md)\n"
        << "    bifurcation_curve: fold, pitchfork and flip curves in two parameters with tips; parameter_atlas: adaptive\n"
        << "      attractor atlas over two parameters with the curves overlaid (docs/architecture/PARAMETER_ATLAS.md)\n"
        << "    poincare_cascade: flips, return-time drift and band merges of autonomous flows on a Poincare section\n"
        << "      (docs/architecture/POINCARE_CASCADES.md)\n"
        << "    ergodic_partition: time averages, convergence, ergodic components (docs/architecture/ERGODIC_PARTITION.md)\n"
        << "    interval_map_orbit, interval_map_diagram, invariant_density: 1-D maps and their ergodic theory\n"
        << "      (cobweb, orbit diagram, Lyapunov, entropy, Ulam density and spectrum, correlations, Kac; docs/architecture/ERGODIC_THEORY.md)\n"
        << "    transfer_operator: Perron-Frobenius spectra on a chosen space (BV, analytic, C^k, L2, H^s, anisotropic), essential\n"
        << "      radii, Ruelle-Pollicott resonances by Galerkin and cycle expansion (docs/architecture/TRANSFER_OPERATORS.md)\n"
        << "    bubble_twist: proof that the undamped bubble's period grows with its energy (docs/architecture/BUBBLE_TWIST.md)\n"
        << "dynsyslab_cli analytic list   (every operation, with one line each)\n"
        << "dynsyslab_cli special-function <query.json>\n"
        << "dynsyslab_cli phase-space <query.json> [--archive-root PATH]\n"
        << "dynsyslab_cli research <query.json> [--archive-root PATH]\n"
        << "dynsyslab_cli generate-ics <solve-job.json>\n"
        << "dynsyslab_cli input-map-datasets <krom.npz> [--archive-root PATH]\n"
        << "    controlled runs with the K-ROM's physics, for input_map (B_psi), and why the others do not count\n"
        << "dynsyslab_cli krom-validation-plan <krom.npz> [--archive-root PATH]\n"
        << "dynsyslab_cli krom-info <krom.npz>\n"
        << "dynsyslab_cli control-defaults <system> <law> [krom.npz]\n"
        << "    starting settings, target and clock of a controller, as the forms use them\n"
        << "dynsyslab_cli estimator-defaults <system> [krom.npz]\n"
        << "    starting settings of a KLQE estimator (measurement, covariances, clock), as the Solver uses them\n"
        << "dynsyslab_cli krom-training-plan <request.json>\n"
        << "    non-executing K-ROM training-domain expansion plan and its screened solve job\n"
        << "dynsyslab_cli validate|plan|run <job.json> [--param NAME=VALUE]... [--set PATH=VALUE]...\n"
        << "                  [--until STAGE] [--refresh STAGE]... [--fresh]\n"
        << "                  [--archive-root PATH] [--progress PATH]\n"
        << "    Relative --progress and --archive-root paths resolve against the current directory;\n"
        << "    missing parent folders are created. Path errors are dynsyslab.cli-error/v1 JSON.\n"
        << "    VALUE is JSON or plain text. Experiment PATHs start with a stage id\n"
        << "    (control.controller.settings.Q=1000); --until runs an experiment through STAGE;\n"
        << "    --refresh recomputes STAGE (and so everything downstream) instead of reusing it;\n"
        << "    --fresh recomputes every stage.\n"
        << "    A job_group job runs child job files; also: [--min-free-gb N] [--no-cleanup]\n"
        << "                  [--allow-version-mismatch] [--reference-map MAP.json]\n"
        << "dynsyslab_cli datapack inspect|validate|plan|run|verify|seal|export|trace|rehash <pack> ...\n"
        << "    version-pinned job packs; see docs/DATA_PACKS.md\n"
        << "dynsyslab_cli fourier <trajectory.npz> [--component N]\n"
        << "                      [--window rectangular|hann|hamming|blackman|gaussian]\n"
        << "                      [--keep-mean] [--two-sided]\n"
        << "                      [--window-length T [--overlap 0.75] [--at t]]  windowed (a spectrogram); --at: that window only\n"
        << "dynsyslab_cli archive audit [--archive-root PATH] [--days N|--all-ages]\n"
        << "                            [--section NAME] [--system NAME] [--campaign ID]\n"
        << "                            [--include-derived] [--report DIR]\n"
        << "dynsyslab_cli archive deduplicate [same scope options] [--apply]\n"
        << "dynsyslab_cli archive recompress [FILE...|scope options] [--compression C] [--apply]\n"
        << "dynsyslab_cli archive share-time-grids [scope options] [--apply]\n"
        << "dynsyslab_cli archive edit-metadata <source.npz> <output.npz> --metadata-json JSON\n"
        << "dynsyslab_cli archive campaigns [--output FILE]\n"
        << "dynsyslab_cli experiment report <manifest.experiment.json> [--output report.html|report.pdf]\n"
        << "    stage graph, method tables, results and Viewer plots (docs/architecture/VIEWER_REPORTS_AND_EXPORT.md)\n"
        << "dynsyslab_cli archive index [--archive-root PATH]\n"
        << "dynsyslab_cli storage list | remote | register <name> <folder> [--read-only] [--purpose P]\n"
        << "dynsyslab_cli storage copy <file> <folder> [--remove-source]\n"
        << "dynsyslab_cli storage relocate <campaign-id> <location> | append <plan.json> <file>...\n"
        << "    see docs/ARCHIVE_MANAGEMENT.md. --compression lzma|deflate|stored (any command) sets\n"
        << "    the codec of archives written; else DYNSYSLAB_COMPRESSION, else deflate.\n"
        << "dynsyslab_cli import legacy-csv <source.csv> [--archive-root PATH]\n"
        << "                     [--map-system ID] [--preset KEY] [--parameters-json JSON]\n"
        << "                     [--coordinates NAME] [--input-scale N] [--label NAME]\n"
        << "                     [--allow-unknown-records]\n"
        << "dynsyslab_cli queue submit <job.json> [--retry-limit N] [--after ID[:afterok|afterany|afternotok|aftercorr]]...\n"
        << "                   [--hold] [--reuse identical] [--max-concurrent N] [--archive-root PATH]\n"
        << "dynsyslab_cli queue list|tray|resources | status|cancel|pause|resume|release|remove <job-id>\n"
        << "dynsyslab_cli queue run-next [--max-threads N] [--max-memory-mib M]\n"
        << "dynsyslab_cli queue serve [--workers N] [--max-running N] [--pool-threads N] [--pool-memory-mib M]\n"
        << "                  [--max-threads N] [--max-memory-mib M] [--poll-seconds S] [--max-jobs N]\n"
        << "                  [--idle-exit S] [--grace-seconds S] [--command-template \"CMD {job_file}\"]\n"
        << "dynsyslab_cli queue watchdog [--grace-seconds S] | queue recover <age-seconds>\n"
        << "dynsyslab_cli queue coordinator [start|status|stop] | worker [start|status|stop] | token new FILE\n"
        << "                  | bundle create|verify|script | hosts | host drain|revoke|allow HOST\n"
        << "                  remote workers; each takes --help (docs/architecture/REMOTE_WORKERS.md)\n"
        << "dynsyslab_cli sweep submit <spec.json> [--detach] [--workers N] [--max-threads N] [--no-labels] [--label-every 8] [--label-priority -10] | run <spec.json> (label jobs are queued with the sweep)\n"
        << "dynsyslab_cli sweep starter <request.json> --archive-root ROOT (the first diagram of a system: theory, scout, coarse to fine)\n"
        << "dynsyslab_cli sweep refine <request.json> --archive-root ROOT (queue a selected range)\n"
        << "dynsyslab_cli sweep serve|status <sweep-id|status.json> | list   (docs/PARAMETER_SWEEPS.md)\n"
        << "dynsyslab_cli sweep plan <spec.json>   (orbits reused from the point store vs to compute)\n"
        << "dynsyslab_cli sweep points [--system NAME] [--settings KEY [--output samples.csv]]\n"
        << "dynsyslab_cli sweep index <sweep folder|status.json>... --archive-root ROOT\n"
        << "dynsyslab_cli sweep consolidate <sweep> [--label NAME] [--undo] --archive-root ROOT\n"
        << "dynsyslab_cli sweep index-archives <run.npz>... --like <sweep> [--last 1024] [--label NAME] --archive-root ROOT\n"
        << "dynsyslab_cli sweep labels <sweep>... [--runs LABEL] [--threads N] [--submit [--every 8] [--priority -10]] --archive-root ROOT\n"
        << "dynsyslab_cli sweep clock <flips-merges.json> [--sweep ID] [--key NAME] [--scale S] --archive-root ROOT\n"
        << "dynsyslab_cli campaign list|profiles | status|validate|repair <campaign-id>\n"
        << "dynsyslab_cli campaign restructure <campaign-id> --points-per-chunk N [--reason TEXT] | review <campaign-id>\n"
        << "dynsyslab_cli benchmark [--iterations N] [--warmup N] [--case NAME]... [--output FILE]\n"
        << "dynsyslab_cli benchmark cases | gate <reference.json> <candidate.json> [--required-speedup X]\n"
        << "                  [--require CASE=X]... [--any-runtime]\n"
        << "dynsyslab_cli template solve|postprocess|estimate [--output FILE]\n"
        << "    run, run-next and serve also take --max-threads N and --max-memory-mib M;\n"
        << "    see docs/architecture/JOB_QUEUE.md\n\n"
        << "Without --archive-root, results go to DYNSYSLAB_ARCHIVE_DIR when set, else the installed\n"
        << "archive folder (runtime.json, set by install.ps1), or <checkout>/archives when run from a\n"
        << "source build; doctor reports which.\n";
    auto text = out.str();
    for (std::size_t at = 0; (at = text.find("dynsyslab_cli", at)) != std::string::npos; ) text.replace(at, 13, "dynsyslab-cli");   // as it is typed
    return text;
}

bool names(const std::string& line, const std::string& word) {
    std::istringstream in(line);
    for (std::string item; in >> item;) {
        std::istringstream parts(item);
        for (std::string part; std::getline(parts, part, '|');) if (part == word) return true;
    }
    return false;
}
}  // namespace

bool usage(const std::string& command, const std::string& operation) {
    const auto text = manual();
    if (command.empty()) { std::cout << text; return true; }
    // An entry is a line "dynsyslab-cli COMMAND ..." and the indented lines below it.
    std::vector<std::string> entries, narrower;
    std::istringstream in(text);
    bool open = false;
    for (std::string line; std::getline(in, line);) {
        const bool heading = line.rfind("dynsyslab-cli ", 0) == 0;
        if (heading) {
            open = names(line.substr(14, line.find(' ', 14) - 14), command);
            if (open) entries.emplace_back();
        } else if (line.empty() || line[0] != ' ') open = false;
        if (open) entries.back() += line + "\n";
    }
    if (entries.empty()) return false;
    if (!operation.empty()) for (const auto& entry : entries) if (names(entry, operation)) narrower.push_back(entry);
    for (const auto& entry : narrower.empty() ? entries : narrower) std::cout << entry;
    std::cout << "\nAll commands: dynsyslab-cli --help\n";
    return true;
}

}  // namespace dynsyslab::cli
