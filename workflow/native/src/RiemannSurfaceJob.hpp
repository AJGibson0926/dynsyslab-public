#pragma once
// Job kind "riemann_surface" (core/RiemannSurface.hpp): the surface of the inverse of a holomorphic map, with a
// function pulled back onto it, published as one grid-field archive. It needs no source.
//
//   {"schema":"dynsyslab.compute-job/v1","kind":"riemann_surface","label":"square root",
//    "map":"z^2","function":"z",                          f(z) and g(z, w), i the imaginary unit
//    "chart":{"type":"polar"|"cartesian","lower":[a,b],"upper":[a,b],"points":[na,nb]},
//    "height":"re_z"|"im_z",                              third coordinate over the w-plane
//    "loops":[{"centre":[0,0],"radius":1}],               monodromy of each loop, with its lifts
//    "segments":[[[0,0],[1,0]]]}                          lifts of each segment (a dessin for a Belyi map)
//
// The archive's metadata "riemann" records the critical points, their values and each loop's permutation of the
// preimages (-1: the lift leaves the chart); arrays riemann_lift_<k> (points x 2, in z) hold the lifted paths.
#include <dynsyslab/workflow/Run.hpp>

#include <filesystem>

namespace dynsyslab::workflow::detail {

[[nodiscard]] json::Value planRiemannSurface(const json::Value& job);
[[nodiscard]] RunResult executeRiemannSurface(const json::Value& job, const std::filesystem::path& archiveRoot);

}  // namespace dynsyslab::workflow::detail
