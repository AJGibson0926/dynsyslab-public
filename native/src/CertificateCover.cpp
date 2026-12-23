// Geometry and bookkeeping of certificate covers (core/CertificateCover.hpp; docs/architecture/CERTIFICATE_COVER.md).
// Port of the level-5 drivers research/pendulum-atlas/drivers/cert5/{cells,subcells,analyse2,summary2,trans}.py and
// research/pendulum-atlas/runs/famcert/{summary,trans_summary_f}.py. The arguments combined are the argument principle
// and the maximum principle (Ahlfors 1979) and the chain-rule Jacobian bound of the Henon-like chart (de Carvalho,
// Lyubich & Martens 2005, section 3; Chapter Q, Theorem Q4).
#include <dynsyslab/core/CertificateCover.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <set>
#include <tuple>

namespace dynsyslab::core {
namespace {
constexpr double kPi = 3.14159265358979323846;
std::string format(const char* f, int a, int b) { char s[64]; std::snprintf(s, sizeof s, f, a, b); return s; }
}  // namespace

std::vector<CoverPiece> layoutCells(const LineLayout& layout) {
    std::set<std::pair<int, int>> have;
    for (const auto& r : layout.rows) for (int j = r.jLow; j <= r.jHigh; ++j) have.insert({j, r.k});
    const double D = layout.side, h = D / 2, R = D / std::sqrt(2.0) * layout.inflation;
    std::vector<CoverPiece> out;
    for (const auto& r : layout.rows)
        for (int j = r.jLow; j <= r.jHigh; ++j) {
            CoverPiece c;
            c.name = format("c_%d_%d", j, r.k); c.j = j; c.k = r.k;
            c.center = {j * D, r.k * D}; c.radius = R; c.halfSide = h / R;
            const double x = c.center.real(), y = c.center.imag(), yb = r.k ? y - h : 0.0;
            using C = std::complex<double>;
            if (!have.count({j + 1, r.k})) c.edges.push_back({C(x + h, yb), C(x + h, y + h)});             // right, upward
            if (!have.count({j, r.k + 1})) c.edges.push_back({C(x + h, y + h), C(x - h, y + h)});          // top, leftward
            if (!have.count({j - 1, r.k})) c.edges.push_back({C(x - h, y + h), C(x - h, yb)});             // left, downward
            if (r.k && !have.count({j, r.k - 1})) c.edges.push_back({C(x - h, y - h), C(x + h, y - h)});   // bottom, rightward
            out.push_back(c);
        }
    return out;
}

std::vector<CoverPiece> subdivideCell(const LineLayout& layout, const CoverPiece& cell, int q) {
    const double D = layout.side, d = D / q, R = d / std::sqrt(2.0) * layout.inflation;
    std::vector<CoverPiece> out;
    for (int a = 0; a < q; ++a)
        for (int b = 0; b < q; ++b) {
            const double x = cell.j * D - D / 2 + (a + 0.5) * d, y = cell.k * D - D / 2 + (b + 0.5) * d;
            if (cell.k == 0 && y < 0) continue;   // the lower half of row 0 is the conjugate of its upper half
            CoverPiece s;
            char name[96];
            std::snprintf(name, sizeof name, "s_%d_%d_%d_%d_%d", cell.j, cell.k, a, b, q);
            s.name = name; s.j = cell.j; s.k = cell.k; s.a = a; s.b = b; s.q = q;
            s.center = {x, y}; s.radius = R; s.halfSide = (d / 2) / R;
            out.push_back(s);
        }
    return out;
}

LineLayout rowsFromScan(double side, double inflation, const std::map<std::pair<int, int>, std::complex<double>>& scan, double limit,
                        double v, double c) {
    std::map<int, std::pair<int, int>> rows;
    for (const auto& [jk, X] : scan) {
        const std::complex<double> x = X / v;
        if (!(std::abs(x * x - c) < limit)) continue;
        auto it = rows.find(jk.second);
        if (it == rows.end()) rows[jk.second] = {jk.first, jk.first};
        else { it->second.first = std::min(it->second.first, jk.first); it->second.second = std::max(it->second.second, jk.first); }
    }
    LineLayout L;
    L.side = side; L.inflation = inflation;
    if (rows.empty() || rows.begin()->first != 0) return L;
    std::pair<int, int> prev = rows.begin()->second;
    for (int k = 0; rows.count(k); ++k) {   // nested rows: a row never sticks out beyond the one below it
        auto r = rows[k];
        if (k) { r.first = std::max(r.first, prev.first); r.second = std::min(r.second, prev.second); }
        if (r.first > r.second) break;
        L.rows.push_back({k, r.first, r.second});
        prev = r;
    }
    return L;
}

LineVerdict combineLine(const std::vector<PieceRecord>& records, double budget) {
    LineVerdict v;
    std::map<std::pair<int, int>, const PieceRecord*> cells;
    std::map<std::pair<int, int>, std::vector<const PieceRecord*>> subs;
    for (const auto& r : records) {
        if (r.piece.isCell()) cells[{r.piece.j, r.piece.k}] = &r;
        else subs[{r.piece.j, r.piece.k}].push_back(&r);
    }
    std::map<std::array<double, 2>, std::pair<double, std::string>> bands;
    const auto take = [&](const PieceRecord& r) {
        if (!r.error.empty()) { v.failures.push_back(r.piece.name + ": " + r.error.substr(0, 100)); return; }
        if (!r.precise) for (const auto& b : r.bands) if (b.boundary > 0) { v.failures.push_back(r.piece.name + ": crude piece meets the boundary of D_out"); return; }
        for (const auto& b : r.bands) {
            if (!std::isfinite(b.defect)) { v.failures.push_back(r.piece.name + ": defect unbounded (F2 missing where needed)"); continue; }
            auto& slot = bands[{b.p0, b.rp}];
            if (b.defect >= slot.first) slot = {b.defect, r.piece.name};
        }
    };
    double arg = 0, argErr = 0;
    for (const auto& [jk, r] : cells) {
        ++v.cells;
        if (!r->error.empty()) { v.failures.push_back(r->piece.name + ": " + r->error.substr(0, 100)); continue; }
        if (!r->bands.empty()) { v.inside += r->bands[0].inside; v.outside += r->bands[0].outside; v.boundary += r->bands[0].boundary; }
        for (const auto& e : r->edges) {
            v.edgeMargin = std::min(v.edgeMargin, e.outsideMargin); arg += e.argChange; argErr += e.argError;
            if (!(e.outsideMargin > 0)) v.failures.push_back(r->piece.name + ": edge image meets closure(D_out)");
        }
        if (r->edges.size() != r->piece.edges.size()) v.failures.push_back(r->piece.name + ": edge results missing");
        const auto s = subs.find(jk);
        if (s == subs.end()) { take(*r); continue; }
        // the sub-cells replace the cell's defect when they cover it
        std::set<std::pair<int, int>> present;
        int q = s->second.front()->piece.q;
        for (const auto* x : s->second) if (x->piece.q == q) present.insert({x->piece.a, x->piece.b});
        bool complete = true;
        for (int a = 0; a < q; ++a)
            for (int b = 0; b < q; ++b)
                if (!(jk.second == 0 && (b + 0.5) / q < 0.5) && !present.count({a, b})) complete = false;
        if (!complete) { v.failures.push_back(r->piece.name + ": refinement incomplete"); continue; }
        ++v.refinedCells;
        for (const auto* x : s->second) if (x->piece.q == q) { ++v.subCells; take(*x); }
    }
    for (const auto& [jk, s] : subs) if (!cells.count(jk)) v.failures.push_back(s.front()->piece.name + ": sub-cell without its cell");
    for (const auto& [key, val] : bands) { v.defect.push_back({key, val.first * (1 + 1e-12)}); v.worst.push_back(val.second); }
    v.winding = 2 * arg / (2 * kPi);
    v.windingError = 2 * argErr / (2 * kPi);
    bool within = true;
    if (budget > 0) for (const auto& d : v.defect) within = within && d.second <= budget;
    v.holds = v.failures.empty() && v.cells > 0 && v.edgeMargin > 0 && std::abs(v.winding - 1) + v.windingError < 1 && within;
    if (!(v.edgeMargin > 0)) v.failures.push_back("a boundary edge meets the closure of D_out");
    if (!(std::abs(v.winding - 1) + v.windingError < 1)) v.failures.push_back("winding number not proved to be 1");
    if (!within) v.failures.push_back("defect above the budget");
    return v;
}

std::vector<YSquare> layoutYSquares(const TransverseLayout& t) {
    std::set<std::pair<int, int>> split(t.split.begin(), t.split.end());
    std::vector<YSquare> out;
    for (int iy = t.nyLow; iy <= t.nyHigh; ++iy)
        for (int jy = t.myLow; jy <= t.myHigh; ++jy) {
            const std::complex<double> c(iy * t.dy, (jy + 0.5) * t.dy);
            if (!split.count({iy, jy})) { out.push_back({format("%d_%d", iy, jy), c, t.dy, c}); continue; }
            for (int a = 0; a < 2; ++a)
                for (int b = 0; b < 2; ++b) {
                    char key[64];
                    std::snprintf(key, sizeof key, "%d_%d_%d%d", iy, jy, a, b);
                    out.push_back({key, c + t.dy / 4 * std::complex<double>(2 * a - 1, 2 * b - 1), t.dy / 2, c});
                }
        }
    return out;
}

std::vector<XiSquare> layoutXiSquares(const TransverseLayout& t) {
    std::vector<XiSquare> out;
    using C = std::complex<double>;
    for (int ix = t.xrLow; ix < t.xrHigh; ++ix)
        for (int jx = t.xiLow; jx < t.xiHigh; ++jx) {
            XiSquare x{ix, jx, C((ix + 0.5) * t.dx, (jx + 0.5) * t.dx), {}};
            const double x0 = ix * t.dx, x1 = (ix + 1) * t.dx, y0 = jx * t.dx, y1 = (jx + 1) * t.dx;
            if (jx == t.xiLow) x.edges.push_back({C(x0, y0), C(x1, y0)});        // bottom, rightward
            if (ix == t.xrHigh - 1) x.edges.push_back({C(x1, y0), C(x1, y1)});   // right, upward
            if (jx == t.xiHigh - 1) x.edges.push_back({C(x1, y1), C(x0, y1)});   // top, leftward
            if (ix == t.xrLow) x.edges.push_back({C(x0, y1), C(x0, y0)});        // left, downward
            out.push_back(x);
        }
    return out;
}

TransverseVerdict combineTransverse(const TransverseLayout& t, const std::vector<SlabRecord>& p, const std::vector<SlabRecord>& q,
                                    double eFThreshold) {
    TransverseVerdict v;
    std::map<std::tuple<std::string, int, int>, const SlabRecord*> P;
    for (const auto& r : p) P[{r.y, r.ix, r.jx}] = &r;
    v.pPieces = int(P.size());
    v.qPieces = int(q.size());
    std::array<double, 4> yq{1e300, -1e300, 1e300, -1e300}, sq{1e300, -1e300, 1e300, -1e300};
    const auto xs = layoutXiSquares(t);
    for (const auto& y : layoutYSquares(t)) {
        double tot = 0, err = 0;
        for (const auto& x : xs) {
            const auto it = P.find({y.key, x.ix, x.jx});
            const std::string where = "p_" + y.key + "_" + std::to_string(x.ix) + "_" + std::to_string(x.jx);
            if (it == P.end()) { v.failures.push_back(where + ": missing"); continue; }
            const SlabRecord& r = *it->second;
            if (!r.error.empty()) { v.failures.push_back(where + ": " + r.error.substr(0, 80)); continue; }
            v.detP = r.detP;
            if (r.relevant > 0) {
                const double s = r.hYInf * r.slopeInf;
                if (!(s > 0)) v.failures.push_back(where + ": no lower bound of the slope");
                v.infP = std::min(v.infP, s);
                // conjugate symmetry: the images are reflected into Im Y >= 0 (s is reflected with Y)
                const double yim = std::max(std::abs(r.yq[2]), std::abs(r.yq[3]));
                const double ylo = (r.yq[2] < 0 && 0 < r.yq[3]) ? 0.0 : std::min(std::abs(r.yq[2]), std::abs(r.yq[3]));
                yq = {std::min(yq[0], r.yq[0]), std::max(yq[1], r.yq[1]), std::min(yq[2], ylo), std::max(yq[3], yim)};
                const double sim = std::max(std::abs(r.sq[2]), std::abs(r.sq[3]));
                sq = {std::min(sq[0], r.sq[0]), std::max(sq[1], r.sq[1]), std::min(sq[2], -sim), std::max(sq[3], sim)};
            }
            if (r.edges.size() != x.edges.size()) v.failures.push_back(where + ": edge results missing");
            for (const auto& e : r.edges) {
                tot += e.argChange; err += e.argError; v.edgeMargin = std::min(v.edgeMargin, e.outsideMargin);
                if (!(e.outsideMargin > 0)) v.failures.push_back(where + ": edge image meets closure(D)");
            }
        }
        const double w = tot / (2 * kPi), we = err / (2 * kPi);
        v.winding[y.key] = {w, we};
        if (!(std::abs(w - 1) + we < 1)) v.failures.push_back("winding of Y-square " + y.key + " not proved to be 1");
    }
    v.sqBox = sq;
    if (!t.sRe.empty() && !t.sIm.empty()) {
        v.cover = {*std::min_element(t.sRe.begin(), t.sRe.end()) - t.ds / 2, *std::max_element(t.sRe.begin(), t.sRe.end()) + t.ds / 2,
                   *std::min_element(t.sIm.begin(), t.sIm.end()) - t.ds / 2, *std::max_element(t.sIm.begin(), t.sIm.end()) + t.ds / 2};
        const bool inside = v.cover[0] <= sq[0] && sq[1] <= v.cover[1] && v.cover[2] <= sq[2] && sq[3] <= v.cover[3];
        if (!inside) v.failures.push_back("the images F(p) leave the straight cover");
    } else if (!q.empty()) v.failures.push_back("no straight cover given");
    for (const auto& r : q) {
        if (!r.error.empty()) { v.failures.push_back("q_" + r.y + ": " + r.error.substr(0, 80)); continue; }
        const double s = r.hXSup * r.slopeSup;
        v.supQ = std::max(v.supQ, std::isfinite(s) ? s : 1e300);
    }
    if (q.empty()) v.failures.push_back("no q-pieces");
    v.eF = v.infP > 0 && v.infP < 1e300 ? v.detP * v.supQ / v.infP * (1 + 1e-12) : 1e300;
    v.holds = v.failures.empty() && (eFThreshold <= 0 || v.eF <= eFThreshold);
    if (eFThreshold > 0 && !(v.eF <= eFThreshold)) v.failures.push_back("Jacobian bound e(F) above the threshold");
    return v;
}

}  // namespace dynsyslab::core
