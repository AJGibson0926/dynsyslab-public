// domain_field functions (DomainFieldFunctions.cpp): the function to sample, from a catalogue observable, an expression,
// the eigenfunction library, a K-ROM, a continued principal series, a Laplace average or a stored field, and the
// coordinate map h. Split from DomainFieldPostprocess.cpp; the references are in that file's header comment.
#pragma once
#include <dynsyslab/core/DomainGrid.hpp>
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/Observable.hpp>
#include <dynsyslab/core/System.hpp>

#include <complex>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;

// A real or complex function of `variables`, from a catalog, an expression, the library or a K-ROM.
// `pointFunction` is set instead when a K-ROM is a function of coordinates the state cannot give.
struct Function {
    std::optional<c::Observable> observable;
    c::PointFunction pointFunction;
    std::size_t outputs{}, dimension{};
    std::vector<std::complex<double>> rates;  // of eigenfunctions, when known
    std::function<c::GridField(const c::DomainGrid&)> field;  // computed on a whole grid
    std::optional<c::FunctionDomain> domain;                   // its own domain, when not the state
    std::optional<c::DomainGrid> storedGrid;                   // a stored field: only its own grid
    c::PointFunction composed;                                  // a K-ROM of a measurement, as a function of the state
};

[[nodiscard]] Function function(const core::json::Value& spec, const c::ODESystem& system, const std::vector<std::string>& variables);
// The coordinate map h: a function of the state, or the history coordinates of an unforced state through a frozen history
// transform (core::historyMap).
[[nodiscard]] c::Observable coordinateMap(const core::json::Value& spec, const std::shared_ptr<const c::ODESystem>& system);
// The eigenfunction inside a measurement, by Laplace averages from the grid's points.
[[nodiscard]] Function laplaceFunction(const core::json::Value& spec, const c::ODESystem& system, const std::vector<double>& last);

}  // namespace dynsyslab::workflow::postprocess_detail
