#pragma once
// Geometry and bookkeeping of a certificate cover: the cells, sub-cells, boundary edges and transverse pieces on which the
// forward-chart and family certificates enclose a level map (core/ForwardChart.hpp, core/FamilyCertificate.hpp), and the
// combination of the per-piece enclosures into one verdict. Nothing here encloses anything: the pieces' numbers come from
// the validated Taylor-model queries (Lohner 1987; Makino & Berz 2003), and this file decides which pieces are needed and
// whether their certified bounds add up to the claim. docs/architecture/CERTIFICATE_COVER.md describes the rules.
//
// The arguments combined here are the argument principle and the maximum principle on a cover of the domain (Ahlfors,
// Complex Analysis, 1979) and the chain-rule Jacobian bound of the Henon-like chart (de Carvalho, Lyubich & Martens 2005,
// J. Stat. Phys. 121:611, section 3; Chapter Q, docs/reports/koopman-renormalization-2026-12/PLANAR_QUANTITATIVE.md).
#include <array>
#include <complex>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace dynsyslab::core {

// --- The one-dimensional cover: squares of side `side` centred at s = side (j + i k), k >= 0 (the frame is real, so the
// lower half plane is the conjugate). Each piece is enclosed on the circumdisc of its square, inflated by `inflation`.
struct CoverRow { int k{}, jLow{}, jHigh{}; };
struct LineLayout {
    double side{0.25}, inflation{1.02};
    std::vector<CoverRow> rows;
};
struct CoverSegment { std::complex<double> a, b; };
struct CoverPiece {
    std::string name;            // c_j_k (cell) or s_j_k_a_b_q (sub-cell a, b of a q x q split)
    int j{}, k{}, a{-1}, b{-1}, q{0};
    std::complex<double> center;
    double radius{}, halfSide{}; // halfSide in piece units: the square is |Re z|, |Im z| <= halfSide
    std::vector<CoverSegment> edges;   // segments of the cover's boundary (cells only), counterclockwise, in s
    [[nodiscard]] bool isCell() const { return q == 0; }
};
// The cells of the layout, with the boundary edges of the union of their squares (upper half; row 0 starts at Im s = 0).
[[nodiscard]] std::vector<CoverPiece> layoutCells(const LineLayout& layout);
// The q x q sub-cells of a cell (row 0 keeps only its upper half, Im s >= 0).
[[nodiscard]] std::vector<CoverPiece> subdivideCell(const LineLayout& layout, const CoverPiece& cell, int q);
// Rows from a floating-point scan of X on the grid (design only; every claim is re-checked on the enclosures): a cell is
// kept when |x^2 - c| < limit for x = X(s) / v, and the rows are nested, [jLow(k), jHigh(k)] inside row k - 1's
// (as the layout of the level-5 certificate, research/pendulum-atlas/drivers/cert5/cells.py).
[[nodiscard]] LineLayout rowsFromScan(double side, double inflation, const std::map<std::pair<int, int>, std::complex<double>>& scan,
                                      double limit, double v, double c = 0.7);

// --- Records of the analysed pieces and the 1-D verdict.
struct BandRecord {
    double p0{0}, rp{1};
    double defect{0};            // sup |defect| over the boundary sub-squares (infinity: F^2 missing where needed)
    int inside{0}, outside{0}, boundary{0};
};
struct EdgeRecord { double outsideMargin{0}, argChange{0}, argError{0}; };
struct PieceRecord {
    CoverPiece piece;
    bool precise{false};
    std::string error;           // enclosure or analysis failure
    std::vector<BandRecord> bands;
    std::vector<EdgeRecord> edges;
};
struct LineVerdict {
    int cells{0}, subCells{0}, refinedCells{0};
    std::vector<std::string> failures;
    std::vector<std::pair<std::array<double, 2>, double>> defect;   // per band (p0, rp): the sup over the cover
    std::vector<std::string> worst;                                  // the piece that sets each band's sup
    double edgeMargin{1e300}, winding{0}, windingError{0};
    int inside{0}, outside{0}, boundary{0};
    bool holds{false};           // no failure, margin > 0, winding 1, every defect finite (and within the budget, if any)
};
// Combine the records: a cell whose q x q sub-cells are all present takes the largest sub-cell defect (they cover it); its
// own classification and edges still count. A crude piece (not precise) must not meet the boundary of D_out. The winding is
// twice the upper half's arg change over 2 pi (conjugation). budget <= 0: no defect threshold.
[[nodiscard]] LineVerdict combineLine(const std::vector<PieceRecord>& records, double budget = 0);

// --- The transverse cover (the slab Phi^{-1}(D x D)): Y-squares of side dy (upper half), the xi-rectangle Gamma cut into
// squares of side dx, and the straight q-pieces over the images F(p).
struct TransverseLayout {
    double dy{0.5}, dx{0.8}, ds{1.0}, h1{0.6}, h2{0.6};
    int nyLow{-3}, nyHigh{3}, myLow{0}, myHigh{1};          // Y-squares iy in [nyLow, nyHigh], jy in [myLow, myHigh]
    int xrLow{-3}, xrHigh{3}, xiLow{-2}, xiHigh{3};         // xi-squares ix in [xrLow, xrHigh), jx in [xiLow, xiHigh)
    std::vector<std::pair<int, int>> split;                  // Y-squares replaced by four halves
    std::vector<double> sRe, sIm;                            // centres of the straight s-squares (side ds)
};
struct YSquare { std::string key; std::complex<double> center; double side{}; std::complex<double> parent; };
struct XiSquare { int ix{}, jx{}; std::complex<double> center; std::vector<CoverSegment> edges; };
[[nodiscard]] std::vector<YSquare> layoutYSquares(const TransverseLayout& t);
[[nodiscard]] std::vector<XiSquare> layoutXiSquares(const TransverseLayout& t);   // with the counterclockwise edges of Gamma
struct SlabRecord {
    std::string y;               // Y-square key
    int ix{}, jx{};
    std::string error;
    int relevant{0};
    double hYInf{0}, slopeInf{0};            // p-pieces
    double hXSup{0}, slopeSup{0};            // q-pieces
    std::array<double, 4> yq{}, sq{};        // image boxes [re lo, re hi, im lo, im hi]
    double detP{0};
    std::vector<EdgeRecord> edges;
};
struct TransverseVerdict {
    int pPieces{0}, qPieces{0};
    std::vector<std::string> failures;
    double infP{1e300}, supQ{0}, detP{0}, eF{1e300}, edgeMargin{1e300};
    std::map<std::string, std::pair<double, double>> winding;   // per Y-square: winding and its error
    std::array<double, 4> sqBox{}, cover{};
    bool holds{false};           // no failure, every winding 1, images inside the straight cover, eF <= threshold (if > 0)
};
[[nodiscard]] TransverseVerdict combineTransverse(const TransverseLayout& t, const std::vector<SlabRecord>& p,
                                                  const std::vector<SlabRecord>& q, double eFThreshold = 0);

}  // namespace dynsyslab::core
