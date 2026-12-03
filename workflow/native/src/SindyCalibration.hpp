#pragma once
// The scale of fitted eigenfunctions, and the numerical rates of their training rows, for the two
// Koopman-with-SINDy publishers (SindyEigenfunctions.cpp on states, CoordinateSindy.cpp on coordinate records).
#include "SindyTraining.hpp"

#include <dynsyslab/core/EigenfunctionFit.hpp>
#include <dynsyslab/core/Observable.hpp>

#include <complex>
#include <vector>

namespace dynsyslab::workflow::postprocess_detail {

// Calibration against reference values psi (rows x modes): c_j = p_j^H psi_j / p_j^H p_j, and the
// agreement ||c_j p_j - psi_j|| / ||psi_j|| after it. Without references, or for a mode whose
// polynomial disagrees with its references beyond `tolerance` (the references then describe another
// function, so their factor is arbitrary): unit RMS over the normalization rows q and a real positive
// value at the first of them (a convention; eigenfunctions are defined up to a factor). `apply` false
// keeps every factor at 1 (an anchored fit is already on its references).
struct Calibration { std::vector<std::complex<double>> scale; std::vector<double> mismatch; std::vector<bool> referenced; };
Calibration calibrate(dynsyslab::core::EigenfunctionFitResult& result, const std::vector<std::complex<double>>& p,
                      const std::vector<std::complex<double>>* psi, std::size_t rows,
                      const std::vector<std::complex<double>>& q, std::size_t normalizationRows, double tolerance, bool apply);

// p_j at the given coordinates (rows x modes); and at dynamical states, through the fit's coordinates.
std::vector<std::complex<double>> fittedValues(const dynsyslab::core::EigenfunctionFitResult& result,
                                               const std::vector<double>& q, std::size_t rows);
std::vector<std::complex<double>> polynomialValues(const dynsyslab::core::EigenfunctionFitResult& result,
                                                   const dynsyslab::core::Observable& coordinates,
                                                   const std::vector<double>& states, std::size_t rows);

// A numerical derivative ("derivative": NumericalDifferentiation.hpp) of each trajectory's rows.
std::vector<double> trajectoryRates(const std::vector<double>& values, const std::vector<double>& time, std::size_t dimension,
                                    const std::vector<std::size_t>& segments, const json::Value& settings);

}  // namespace dynsyslab::workflow::postprocess_detail
