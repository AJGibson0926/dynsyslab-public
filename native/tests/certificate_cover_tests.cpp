// Tests of core/CertificateCover.hpp and core/CertificateDesign.hpp: the layout geometry (cells, boundary edges, sub-cells,
// rows from a scan), the 1-D and transverse verdicts on synthetic records (refinement, crude pieces, winding, Jacobian),
// least squares, and the floating-point oracle against a finite difference.
#include <dynsyslab/core/CertificateCover.hpp>
#include <dynsyslab/core/CertificateDesign.hpp>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>

namespace {
using namespace dynsyslab;
using C = std::complex<double>;
void require(bool ok, const char* m) { if (!ok) throw std::runtime_error(m); }
constexpr double kPi = 3.14159265358979323846;

void layout() {
    core::LineLayout L;
    L.rows = {{0, -2, 2}, {1, -1, 1}};
    const auto cells = core::layoutCells(L);
    require(cells.size() == 8, "cell count");
    // boundary of the union in the upper half plane: row 0 has right/left edges from Im s = 0 and tops where row 1 is
    // missing; row 1 has its outer sides and tops
    int edges = 0;
    for (const auto& c : cells) edges += int(c.edges.size());
    require(edges == 2 + 2 + 2 + 3, "boundary edges");
    // the edges form a closed path with the real axis: their total turning gives winding 1 of a point inside
    double arg = 0;
    const C inside(0, 0.1);
    for (const auto& c : cells) for (const auto& e : c.edges) arg += std::arg((e.b - inside) / (e.a - inside));
    arg += std::arg((C(0.625, 0) - inside) / (C(-0.625, 0) - inside));   // the real segment closes the path
    require(std::abs(arg - 2 * kPi) < 1e-12, "edges counterclockwise");
    const auto subs = core::subdivideCell(L, cells[0], 2);
    require(subs.size() == 2 && subs[0].center.imag() > 0, "row 0 keeps only the upper sub-cells");
    require(std::abs(subs[0].halfSide * std::sqrt(2.0) * L.inflation - 1) < 1e-12, "sub-cell square inside its disc");
    std::map<std::pair<int, int>, C> scan;
    for (int j = -5; j <= 5; ++j) for (int k = 0; k <= 3; ++k) scan[{j, k}] = C(0.3 * j, 0.3 * k);
    const auto R = core::rowsFromScan(0.25, 1.02, scan, 1.0, 1.0);
    require(!R.rows.empty() && R.rows[0].k == 0, "rows from scan");
    for (std::size_t i = 1; i < R.rows.size(); ++i)
        require(R.rows[i].jLow >= R.rows[i - 1].jLow && R.rows[i].jHigh <= R.rows[i - 1].jHigh, "nested rows");
}

core::PieceRecord record(const core::CoverPiece& p, bool precise, double defect, int boundary) {
    core::PieceRecord r{p, precise, {}, {{0, 1, defect, 3, 1, boundary}}, {}};
    for (const auto& e : p.edges) {
        const C inside(0, 0);   // the upper half of a path symmetric under conjugation turns by pi about a real point
        r.edges.push_back({0.4, std::arg((e.b - inside) / (e.a - inside)), 1e-4});
    }
    return r;
}

void lineVerdict() {
    core::LineLayout L;
    L.rows = {{0, -1, 1}};
    const auto cells = core::layoutCells(L);
    std::vector<core::PieceRecord> rec;
    for (const auto& c : cells) rec.push_back(record(c, true, 1e-5, 1));
    // the edges of a single row make up the upper half: arg change pi, winding 1 after conjugation
    auto v = core::combineLine(rec, 2e-5);
    require(v.holds && std::abs(v.winding - 1) < 1e-9 && v.defect.size() == 1, "line verdict");
    rec[1].bands[0].defect = 5e-5;   // too large for the budget...
    require(!core::combineLine(rec, 2e-5).holds, "budget");
    for (const auto& s : core::subdivideCell(L, cells[1], 2)) rec.push_back(record(s, true, 1.5e-5, 1));   // ...until refined
    v = core::combineLine(rec, 2e-5);
    require(v.holds && v.refinedCells == 1 && v.subCells == 2 && v.defect[0].second < 2e-5, "refined cell takes its sub-cells");
    rec[0].precise = false;   // a crude piece that meets the boundary of D_out is a failure
    require(!core::combineLine(rec, 2e-5).holds, "crude boundary piece");
    rec[0].precise = true;
    rec[2].edges[0].outsideMargin = -0.1;
    require(!core::combineLine(rec, 2e-5).holds, "edge margin");
}

void transverseVerdict() {
    core::TransverseLayout t;
    t.nyLow = 0; t.nyHigh = 0; t.myLow = 0; t.myHigh = 0; t.xrLow = 0; t.xrHigh = 1; t.xiLow = 0; t.xiHigh = 1;
    t.sRe = {0}; t.sIm = {0};
    const auto ys = core::layoutYSquares(t);
    const auto xs = core::layoutXiSquares(t);
    require(ys.size() == 1 && xs.size() == 1 && xs[0].edges.size() == 4, "one Y-square, one xi-square with 4 edges");
    core::SlabRecord p;
    p.y = ys[0].key; p.ix = 0; p.jx = 0; p.relevant = 4; p.hYInf = 0.5; p.slopeInf = 0.2; p.detP = 1e-60;
    p.yq = {-0.1, 0.1, -0.1, 0.1}; p.sq = {-0.2, 0.2, -0.3, 0.3};
    for (int i = 0; i < 4; ++i) p.edges.push_back({0.5, kPi / 2, 0.01});
    core::SlabRecord q;
    q.y = "0_0_0_0"; q.hXSup = 2; q.slopeSup = 1.5;
    auto v = core::combineTransverse(t, {p}, {q}, 1e-12);
    require(v.holds && std::abs(v.eF - 1e-60 * 3 / 0.1) < 1e-70, "Jacobian bound");
    p.sq = {-0.7, 0.2, -0.3, 0.3};
    require(!core::combineTransverse(t, {p}, {q}, 1e-12).holds, "image outside the straight cover");
}

void design() {
    // least squares recovers an exact fit; the polynomial fit in p
    std::vector<double> A{1, 0, 1, 1, 1, 2, 1, 3}, b{1, 3, 5, 7};
    const auto x = core::leastSquares(A, 4, 2, b);
    require(std::abs(x[0] - 1) < 1e-12 && std::abs(x[1] - 2) < 1e-12, "least squares");
    const auto rows = core::fitInParameter({-1, 0, 1, 2}, {{3}, {1}, {3}, {9}}, 2);
    require(std::abs(rows[0][0] - 1) < 1e-12 && std::abs(rows[1][0]) < 1e-12 && std::abs(rows[2][0] - 2) < 1e-12, "fit in p");
    // the oracle's dX/ds against a difference quotient, on P^1 of the level-5 frame (tilted)
    core::ChartOracle o;
    o.beta = 0.75; o.a = 2.25; o.kappa = 2.25; o.omega = 1; o.periods = 1; o.steps = 400; o.gamma = 1.08284027060011373;
    o.frame.critical = {-0.1045255796658004, 2.848929315903471}; o.frame.origin = {-0.16968536708678056, 2.915822971410446};
    o.frame.u = {-0.776249850236994, 0.6304253881364904}; o.frame.e = {0.9426796807200664, -0.33369899543977327};
    o.frame.lambda = -0.002371870391769254; o.frame.piC = -0.12323599613409622;
    o.frame = core::tiltedFrame(o.frame, -0.05);
    const double h = 1e-3;
    const auto v = o.evaluate({C(1.0), C(1.0 - h), C(1.0 + h)}, o.gamma, 0, true);
    require(std::abs((v.x[2] - v.x[1]) / (2 * h) - v.dx[0]) < 1e-4 * std::abs(v.dx[0]), "oracle derivative");
    require(std::abs((v.f2[2] - v.f2[1]) / (2 * h) - v.df2[0]) < 1e-4 * std::abs(v.df2[0]) + 1e-6, "oracle F2 derivative");
    std::printf("oracle P^1: X(1) = %.10g, dX/ds = %.6g\n", v.x[0].real(), v.dx[0].real());
    std::vector<core::LevelCandidate> levels{{3, 4e-17, 0.0119}, {4, 2e-33, 8.9e-4}, {5, 3e-66, 9.8e-5}};
    require(core::chooseLevel(levels, 32.6516, 0.0038, 5.44e-12).level == 5, "level choice");
}
}  // namespace

int main() {
    try {
        layout();
        lineVerdict();
        transverseVerdict();
        design();
        std::cout << "certificate cover tests passed\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
