#include "KromEvidence.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace {

dynsyslab::core::NpyArray selectedColumns(
    const dynsyslab::core::NpyArray& source,
    const std::vector<std::size_t>& indices) {
    if (indices.empty()) return source;
    if (source.shape.size()!=2)
        throw std::invalid_argument("selected KROM evidence must be a matrix");
    const auto values=source.complexDoubles();
    std::vector<std::complex<double>> selected;
    selected.reserve(source.shape[0]*indices.size());
    for (std::size_t row=0;row<source.shape[0];++row)
        for (const auto column:indices) {
            if (column>=source.shape[1])
                throw std::out_of_range("selected KROM mode exceeds archived values");
            selected.push_back(values[row*source.shape[1]+column]);
        }
    return dynsyslab::core::NpyArray::fromComplex(
        {source.shape[0],indices.size()},selected);
}

dynsyslab::core::NpyArray selectedVector(
    const dynsyslab::core::NpyArray& source,
    const std::vector<std::size_t>& indices) {
    if (indices.empty()) return source;
    if (source.shape.size()!=1)
        throw std::invalid_argument("selected KROM spectrum must be a vector");
    const auto values=source.complexDoubles();
    std::vector<std::complex<double>> selected;
    for (const auto index:indices) {
        if (index>=values.size())
            throw std::out_of_range("selected KROM mode exceeds archived spectrum");
        selected.push_back(values[index]);
    }
    return dynsyslab::core::NpyArray::fromComplex({selected.size()},selected);
}

}  // namespace

std::vector<std::size_t> inheritedSourceModes(
    const dynsyslab::core::NpzRecord& parent,
    const dynsyslab::core::KoopmanModel& model,
    const std::vector<std::size_t>& selectedModes) {
    // A pair keeps its stable mode id through every step that publishes a krom.
    const auto ids=model.spectrum().modeIds();
    if (!parent.contains("source_mode_indices")) return ids;
    // An archive of before the ids says in the array which modes its 0..n-1 were.
    std::vector<std::size_t> parentModes;
    for (const auto value:parent.at("source_mode_indices").doubles())
        parentModes.push_back(static_cast<std::size_t>(std::llround(value)));
    bool plain=true;  // the ids are the positions in the parent: it has none of its own
    for (std::size_t j=0;j<ids.size();++j) plain=plain&&ids[j]==(selectedModes.empty()?j:selectedModes.at(j));
    if (!plain) return ids;
    std::vector<std::size_t> result;
    for (const auto id:ids) {
        if (id>=parentModes.size()) throw std::out_of_range("selected KROM mode exceeds source identity map");
        result.push_back(parentModes[id]);
    }
    return result;
}

}  // namespace dynsyslab::workflow::postprocess_detail
