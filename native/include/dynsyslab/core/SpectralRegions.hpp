#pragma once
// Sets of the complex plane that belong to a spectrum without being finitely many eigenvalues:
//   SpectralRegion   every point of it is an eigenvalue ("point"), or it is continuous spectrum ("continuous"), in a stated
//                    function space; e.g. for an attracting focus with rates sigma +- i omega, every Re lambda < -sigma is an
//                    eigenvalue in L^2 of a neighbourhood (docs/architecture/EIGENFUNCTION_OBJECTS.md).
//   SpectralLattice  the eigenvalues sum_j n_j lambda_j (n_j >= 0) of the products prod_j psi_j^{n_j} of generator pairs: the
//                    smooth eigenfunctions of an attracting equilibrium (Kvalheim & Revzen 2021, Physica D 425:132959).
// A region is a union of rectangles in the continuous rate lambda, each side possibly infinite and open or closed; in
// discrete time with step dt the region is its image under z = exp(lambda dt) (a half-plane becomes a disc, a line a circle).
#include <dynsyslab/core/Json.hpp>

#include <complex>
#include <cstddef>
#include <string>
#include <vector>

namespace dynsyslab::core {

namespace region_part {
inline constexpr const char* point = "point";            // every point is an eigenvalue
inline constexpr const char* continuous = "continuous";  // continuous spectrum: no point of it is an eigenvalue of this space
}  // namespace region_part

// {realLow < or <= Re lambda < or <= realHigh, imagLow < or <= Im lambda < or <= imagHigh}; infinities allowed.
struct RegionPiece {
    double realLow{}, realHigh{}, imagLow{}, imagHigh{};
    bool realLowOpen{true}, realHighOpen{true}, imagLowOpen{true}, imagHighOpen{true};
    [[nodiscard]] bool contains(std::complex<double> lambda) const;
};

struct SpectralRegion {
    std::string name, part{region_part::point};
    std::string functionSpace;   // the space the statement holds in, e.g. "L2 of a compact forward-invariant neighbourhood"
    std::string multiplicity;    // of each point, when known, e.g. "infinite"
    std::string description;     // the region in words, e.g. "Re lambda < viscosity/2"
    std::string label, spaceLabel;   // the same in TeX for plots, e.g. "\\mathrm{Re}\\,\\lambda < \\nu/2" and "L^2"; may be empty
    std::string assumptions;     // conditions and derivation
    std::string completeness;    // "proved" (nothing else in this space and region), "open", or empty (not stated)
    std::string completenessStatement;   // the theorem, its hypotheses and domain
    std::vector<std::string> references;
    std::vector<RegionPiece> pieces;
    [[nodiscard]] bool contains(std::complex<double> lambda) const;
};

struct SpectralLattice {
    std::string name, functionSpace, assumptions;
    std::string spaceLabel;   // TeX, e.g. "C^{\\infty}"
    std::string completeness, completenessStatement;   // as SpectralRegion: "proved" means every eigenfunction of the space is a product
    std::vector<std::string> references;
    std::vector<std::size_t> generators;  // mode ids (Spectrum::modeId) of the generator pairs
    // The eigenvalues sum_j n_j lambda_j with 2 <= sum n_j <= order (the generators themselves are pairs of the spectrum).
    [[nodiscard]] std::vector<std::vector<std::size_t>> exponents(std::size_t order) const;
};

[[nodiscard]] json::Value spectralRegionJson(const SpectralRegion&);
[[nodiscard]] SpectralRegion spectralRegionFromJson(const json::Value&);
[[nodiscard]] json::Value spectralLatticeJson(const SpectralLattice&);
[[nodiscard]] SpectralLattice spectralLatticeFromJson(const json::Value&);

}  // namespace dynsyslab::core
