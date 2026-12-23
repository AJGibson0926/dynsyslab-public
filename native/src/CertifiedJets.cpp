// Entry point of the certified universal jets (core/CertifiedJets.hpp). Stage 1: the fixed point, alpha, delta and the
// scaling fields. Stages 2-3 (manifold and events) are in CertifiedManifold.cpp.
// Stage 3 also records Hypothesis M (the Misiurewicz data of the merge and full-chaos maps, MisiurewiczCheck).
#include <dynsyslab/core/CertifiedJets.hpp>

#include "certify/Certificates.hpp"

#include <sstream>

namespace dynsyslab::core {
namespace certify {
void certifyManifoldAndEvents(const Setup& s, const Ball& g, const Operator& B, const std::vector<Eigenpair>& pairs, int order, int termsU,
                              int stage, const ClassMOptions& classM, CertifiedJets& out);
}

CertifiedJets certifiedJets(int modes, int order, int termsW, int termsU, int stage, const ClassMOptions& classM) {
    using namespace certify;
    CertifiedJets out;
    const Setup s = defaultSetup(std::size_t(termsW));
    const FixedPoint g = certifyFixedPoint(s);
    out.fixedPointRadius = g.radius;
    out.fixedPointZ = g.Z;
    {   // alpha = 1 / g(1) with g(1) = psi(1) = 1 + phi(1 - c)
        const Interval g1 = Interval(1) + s.A.D.eval(g.phi, Interval(1 - s.k.c));
        const Interval a = Interval(1) / g1;
        out.alpha = {a.lower(), a.upper(), decimal(a)};
        std::ostringstream line;
        line.precision(17);
        line << "fixed point: Y " << g.Y << ", Z " << g.Z << ", radius " << g.radius << "; alpha = " << decimal(a);
        out.log.push_back(line.str());
    }
    const Operator B = encloseDerivative(s, g.phi);
    static const double guesses[] = {4.66920160910299, -0.123652712552687, -0.0573070210667};
    std::vector<Eigenpair> pairs;
    for (int j = 0; j <= modes; ++j) {
        pairs.push_back(certifyEigenpair(s, B, guesses[j]));
        const Interval mu = pairs.back().mu;
        (j == 0 ? out.delta : (out.eigenvalues.emplace_back(), out.eigenvalues.back())) = {mu.lower(), mu.upper(), decimal(mu)};
        if (j > 0) out.eigenvectorRadius.push_back(pairs.back().radius);
        std::ostringstream line;
        line.precision(17);
        line << (j == 0 ? "delta" : "lambda_" + std::to_string(j)) << " = " << decimal(mu) << ", eigenvector radius " << pairs.back().radius;
        out.log.push_back(line.str());
    }
    if (stage >= 2) certifyManifoldAndEvents(s, g.phi, B, pairs, order, termsU, stage, classM, out);
    return out;
}

}  // namespace dynsyslab::core
