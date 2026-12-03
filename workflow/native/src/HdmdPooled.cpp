// The records of an H-DMD fit. Pooled (ensemble) H-DMD is one Hankel DMD over many trajectories of one
// system: each trajectory contributes its own window pairs (X, Y), and the pooled matrices are their columns
// side by side, so no window and no shifted pair ever crosses from one trajectory into the next (Arbabi &
// Mezic, SIAM J. Appl. Dyn. Syst. 16:2096, 2017; ensemble DMD over independent runs: Tu et al., J. Comput.
// Dyn. 1:391, 2014, Sec. 3). Every trajectory uses the same settings and channels; a single record is a list
// of one.
//
// The krom's samples are the windows of all trajectories in order: training_sample_indices are rows of the
// input records concatenated in origin order, training_time each sample's own time.
#include "HdmdObjects.hpp"
#include "OperatorFitSupport.hpp"
#include "TimeSeriesSource.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
using J = json::Value;

std::vector<HdmdMember> hdmdMembers(const SourceData& source, const J& settings, const std::filesystem::path& root,
                                    const std::string& label) {
    const auto records = fitRecords(source, settings, root, label);
    if (records.size() > 1 && !settings.at("additional_time_series").array().empty())
        throw std::invalid_argument("pooled hdmd cannot join additional_time_series: they are series on the first record's clock");
    std::vector<HdmdMember> members;
    for (const auto& record : records) {
        HdmdMember m;
        m.view = joinedTimeSeries(record, settings);
        if (!record.record.stateSource) m.view.record.stateSource.reset();
        m.windowed = hankelTimeWindow(m.view, settings, m.first);
        m.hankel = prepareHankel(m.windowed, settings, true, true);
        if (!settings.at("time_window").isNull()) m.hankel.provenance.object()["time_window"] = settings.at("time_window");
        m.offset = members.empty() ? 0 : members.back().offset + members.back().view.samples();
        members.push_back(std::move(m));
    }
    const auto& lead = members.front();
    const double dt = uniformDeltaTime(lead.windowed);
    for (const auto& m : members) {
        if (m.hankel.matrix.rows != lead.hankel.matrix.rows || m.hankel.names != lead.hankel.names
            || m.hankel.alignEnd != lead.hankel.alignEnd)
            throw std::invalid_argument("pooled hdmd: every trajectory must give the same Hankel layout and channels");
        if (std::abs(uniformDeltaTime(m.windowed) - dt) > 1e-9 * dt)
            throw std::invalid_argument("pooled hdmd: every trajectory must share one sample interval");
    }
    return members;
}

c::HankelMatrix hdmdPairs(std::vector<HdmdMember>& members) {
    c::HankelMatrix pairs;
    const auto& lead = members.front().hankel.matrix;
    pairs.window = lead.window;
    pairs.channels = lead.channels;
    pairs.rows = lead.rows;
    for (const auto& m : members) {
        pairs.columns += m.hankel.matrix.columns;
        for (const auto start : m.hankel.matrix.starts) pairs.starts.push_back(m.offset + m.first + start);
        for (const auto end : m.hankel.matrix.ends) pairs.ends.push_back(m.offset + m.first + end);
    }
    pairs.sourceSamples = members.back().offset + members.back().view.samples();
    if (members.size() == 1) {
        pairs.x = std::move(members.front().hankel.matrix.x);
        pairs.y = std::move(members.front().hankel.matrix.y);
        return pairs;
    }
    pairs.x.resize(pairs.rows * pairs.columns);
    pairs.y.resize(pairs.rows * pairs.columns);
    for (std::size_t row = 0, at = 0; row < pairs.rows; ++row)
        for (const auto& m : members) {
            const auto& h = m.hankel.matrix;
            const auto begin = std::ptrdiff_t(row * h.columns), end = begin + std::ptrdiff_t(h.columns);
            std::copy(h.x.begin() + begin, h.x.begin() + end, pairs.x.begin() + std::ptrdiff_t(at));
            std::copy(h.y.begin() + begin, h.y.begin() + end, pairs.y.begin() + std::ptrdiff_t(at));
            at += h.columns;
        }
    for (auto& m : members) {
        std::vector<double>().swap(m.hankel.matrix.x);
        std::vector<double>().swap(m.hankel.matrix.y);
    }
    return pairs;
}

}  // namespace dynsyslab::workflow::postprocess_detail
