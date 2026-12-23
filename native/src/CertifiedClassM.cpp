// The class-M landing computation (core/ClassMLanding.hpp) for the map f = R F of an event of the certified universal jets, with the two optional
// fields that HR-O2-O3-2026-12-21.md section 1.4 asks for: the enclosure of f(1.1) over the event box and the range of psi' on [0, 1].
// Wang & Young, Ann. of Math. 167 (2008) 349, Definition 1.1; Misiurewicz 1981, Publ. Math. IHES 53:17.
#include "certify/ClassM.hpp"

#include <cmath>
#include <cstdint>
#include <sstream>

namespace dynsyslab::core::certify {

ClassMResult classMForMap(const Algebra& A, const Ball& phi, double c, const ClassMOptions& o) {
    const UnimodalMap map(A.D, phi, c);
    ClassMResult r = classMLanding(map, o);
    {   // a plain double-precision sample of the quantity a1 bounds (a consistency check, never part of a claim)
        double best = 1e300;
        std::uint64_t state = 88172645463325252ULL;
        for (int i = 0; i < 2000; ++i) {
            state ^= state << 13; state ^= state >> 7; state ^= state << 17;
            double x = o.domain * (double(state >> 11) / 9007199254740992.0), d = 1;
            if (x < o.delta1) continue;
            for (int n = 1; n <= 150; ++n) {
                const MapJets j = map.jets(Interval(x));
                d *= std::abs(j.d1.mid());
                x = std::abs(j.value.mid());
                if (x < o.delta1) { best = std::min(best, d * std::exp(-o.lambdaStar * n)); break; }
            }
        }
        r.sampledLanding = best;
    }
    const Interval at11 = map.jets(Interval(1.1)).value;   // the double nearest 1.1
    r.fAt11 = decimal(at11);
    r.fAt11Lo = at11.lower();
    r.fAt11Hi = at11.upper();
    r.trappingInterval11 = r.fAt11Lo > -1.1;
    const Interval pp = map.psiPrimeRange();
    r.psiPrimeLo = pp.lower();
    r.psiPrimeHi = pp.upper();
    std::ostringstream s;
    s.precision(10);
    s << "class M (" << o.event << ", delta1 " << o.delta1 << ", lambda* " << o.lambdaStar << "): a1 >= " << r.a1 << " (" << r.cells << " cells, "
      << r.sweeps << " sweeps" << (r.weightsConverged ? "" : ", NOT converged") << (r.imageInDomain ? "" : ", f(I) not in I") << ", sampled V " << r.sampledLanding << "), c1 >= " << r.c1 << ", B <= " << r.B
      << ", exponent " << r.exponent << "; (S) " << (r.sHolds ? "holds" : "not shown") << ", log margin " << r.sMarginLog;
    if (!r.boundPeriodHolds) s << " [bound period: " << r.boundPeriodNote << "]";
    r.log.push_back(s.str());
    return r;
}

}  // namespace dynsyslab::core::certify
