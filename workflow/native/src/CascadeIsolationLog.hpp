#pragma once
// Per-tile output and resume for the isolation part of the cascade certificate (CascadeCertificateQuery.cpp).
//
// The file is JSON lines: a header {"schema":"dynsyslab.cascade-isolation-progress/v1","settings":{...}} and then one line
// {"tile":k,"pieces":[...]} per tile, written and flushed as the tile is decided. On a restart with the same settings the tiles
// already in the file are skipped and their pieces reused; a file written for other settings is refused, never mixed in. A last
// line cut off by a crash is dropped.
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>

namespace dynsyslab::workflow::cascade_log {

class TileLog {
public:
    TileLog() = default;
    TileLog(const std::string& path, const json::Value& settings) : path_(std::filesystem::u8path(path)) {
        const std::string header = json::dump(json::Value::Object{{"schema", "dynsyslab.cascade-isolation-progress/v1"}, {"settings", settings}});
        std::string text;
        if (std::ifstream in(path_, std::ios::binary); in) { std::ostringstream all; all << in.rdbuf(); text = all.str(); }
        std::istringstream lines(text);
        std::string line, kept = header + "\n";
        bool first = true;
        while (std::getline(lines, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) continue;
            if (first) {
                first = false;
                if (line != header)
                    throw std::invalid_argument("cascade_certificate: the progress file " + path + " was written for other settings; "
                                                "remove it or name another one");
                continue;
            }
            try {
                const auto row = json::parse(line);
                done_[std::size_t(row.at("tile").number())] = row.at("pieces");
                kept += line + "\n";
            } catch (const std::exception&) {}   // a line cut off by a crash: that tile is done again
        }
        std::ofstream out(path_, std::ios::binary | std::ios::trunc);
        if (!out) throw std::runtime_error("cascade_certificate: cannot write the progress file " + path);
        out << kept;
    }
    [[nodiscard]] bool active() const { return !path_.empty(); }
    [[nodiscard]] bool done(std::size_t tile) const { return done_.count(tile) > 0; }
    [[nodiscard]] const json::Value& pieces(std::size_t tile) const { return done_.at(tile); }
    void write(std::size_t tile, const json::Value& pieces) {
        done_[tile] = pieces;
        if (!active()) return;
        std::ofstream out(path_, std::ios::binary | std::ios::app);
        out << json::dump(json::Value::Object{{"tile", double(tile)}, {"pieces", pieces}}) << "\n";
        out.flush();
    }

private:
    std::filesystem::path path_;
    std::map<std::size_t, json::Value> done_;
};

}  // namespace dynsyslab::workflow::cascade_log
