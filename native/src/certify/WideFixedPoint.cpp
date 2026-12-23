// The certified Feigenbaum fixed point on 256-bit midpoints: see WideFixedPoint.hpp.
#include "WideFixedPoint.hpp"

#include "FixedPointCertificate.hpp"

#include <iomanip>
#include <istream>
#include <ostream>
#include <sstream>
#include <stdexcept>

namespace dynsyslab::core::certify {

WideFixedPoint certifyFixedPointWide(std::size_t terms) {
    using namespace fixed_point_detail;
    const Setup sDD = defaultSetup(terms);
    // Double-double: the refined centre (about 1e-30 from the fixed point) and the derivative there, whose inverse in doubles
    // serves as the Newton matrix of the wide iteration.
    const FixedPoint fp = certifyFixedPoint(sDD);
    std::vector<WideMid> phi(terms);
    std::vector<DD> phiDD(terms);
    for (std::size_t k = 0; k < terms; ++k) {
        phiDD[k] = at(fp.phi, k).m;
        phi[k] = WideMid(phiDD[k].hi) + WideMid(phiDD[k].lo);
    }
    const Operator B = encloseDerivative(sDD, pointBall(phiDD));
    Matrix J(terms, std::vector<double>(terms));
    for (std::size_t i = 0; i < terms; ++i) for (std::size_t j = 0; j < terms; ++j) J[i][j] = (i == j) - B.mid[i][j];
    const Matrix inverse = inverseOf(J);

    const SetupT<WideMid> s = defaultSetupOf<WideMid>(terms);
    // Each step multiplies the error by the accuracy of the derivative in doubles (about 1e-14): 8 steps pass 1e-100.
    const FixedPointT<WideMid> fw = certifyFixedPointOf<WideMid>(s, phi, 8, false, inverse);
    WideFixedPoint out;
    out.terms = terms;
    out.c = s.k.c;
    out.rho = s.A.D.rho;
    for (std::size_t k = 0; k < terms; ++k) out.phi.push_back(at(fw.phi, k).m);
    out.radius = fw.radius;
    out.Y = fw.Y;
    out.Z = fw.Z;
    return out;
}

void writeWideFixedPoint(std::ostream& out, const WideFixedPoint& g) {
    out << "terms " << g.terms << " c " << std::setprecision(17) << g.c << " rho " << g.rho << " radius " << g.radius << " Y " << g.Y << " Z " << g.Z << "\n";
    for (std::size_t k = 0; k < g.phi.size(); ++k) out << k << " " << g.phi[k].str(80, std::ios_base::scientific) << "\n";
}

WideFixedPoint readWideFixedPoint(std::istream& in) {
    WideFixedPoint g;
    std::string t1, t2, t3, t4, t5, t6;
    if (!(in >> t1 >> g.terms >> t2 >> g.c >> t3 >> g.rho >> t4 >> g.radius >> t5 >> g.Y >> t6 >> g.Z) || t1 != "terms")
        throw std::runtime_error("wide fixed point: bad header");
    for (std::size_t k = 0; k < g.terms; ++k) {
        std::size_t idx; std::string v;
        if (!(in >> idx >> v) || idx != k) throw std::runtime_error("wide fixed point: bad coefficient line");
        g.phi.emplace_back(v);
    }
    return g;
}

}  // namespace dynsyslab::core::certify
