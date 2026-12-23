// Orchestration and output of the quotient-eigenvalue certificate: see core/QuotientSpectrum.hpp.
#include <dynsyslab/core/QuotientSpectrum.hpp>

#include "RadiiPolynomial.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>

#include <chrono>
#include <cstdio>
#include <sstream>

namespace dynsyslab::core {
namespace {
using namespace quotient;
using Dec = bmp::number<bmp::cpp_bin_float<80, bmp::digit_base_10>>;

Dec toDec(const Fx& x) { return ldexp(Dec(x.convert_to<bmp::cpp_int>()), -int(kShift)); }
std::string dec(const Dec& x, int digits = 70) { return x.str(digits, std::ios::scientific); }

// kappa_n for small n, where the first-order guess lambda^n / 2 + P_nn is not close enough to label the eigenvalue
// (the eigenvalues of E near lambda^n / 2 are found by the double-precision spectrum of the Galerkin matrix).
const char* builtInSeed(int n) {
    switch (n) {
        case 1: return "-1.0902279856141100511379705e-01";
        case 3: return "-2.7979861271050360943535296e-02";
        case 5: return "-4.7920051748688158310685026e-03";
        case 7: return "-7.9148894888158302998726334e-04";
        case 9: return "-1.2792835830997936925890190e-04";
        default: return "";
    }
}
}  // namespace

QuotientEigenvalue certifyQuotientEigenvalue(int n, const QuotientOptions& o) {
    const auto t0 = std::chrono::steady_clock::now();
    const int N = o.N > 0 ? o.N : (n <= 37 ? 40 + 5 * n : 280);
    const WideG g = o.wideFixedPoint ? certifiedGWide(o.wideTerms, o.fixedPointFile) : certifiedG(o.fixedPointTerms);
    KoenigsParameters kp;
    kp.trapezoidPoints = o.trapezoidPoints; kp.terms = o.koenigsTerms;
    const KoenigsData K = buildKoenigs(g, kp, o.r);
    const GalerkinMatrix G = buildGalerkin(K, N, o.r);
    const std::string seed = o.seedKappa.empty() ? builtInSeed(n) : o.seedKappa;
    const ApproximatePair pair = approximatePair(G, n, seed);
    const RadiiResult R = radiiPolynomial(G, pair, n);
    QuotientEigenvalue out;
    out.n = n; out.N = N; out.q = G.q; out.tauK = G.tauK; out.fixedPointErr = g.err;
    out.certified = R.certified;
    if (R.certified) {
        const std::size_t ni = std::size_t(n);
        const Dec kd = toDec(R.kappa), ln = toDec(G.lamPow[ni]);
        const double lnr = G.lamPowRad[ni], lnd = std::abs(double(ln));
        const Dec dn = 1 - kd / (ln / 2);
        const double kdd = std::abs(double(kd));
        out.kappaRad = R.radius;
        out.dRad = (R.radius / lnd + kdd * lnr / (lnd * lnd)) / 0.5 * 1.01;
        const Dec pnn = toDec(G.Pm[ni][ni]);
        const double pnr = G.radiusAt(n, n);
        const Dec d1 = -pnn / ln;
        out.d1Rad = (pnr / lnd + std::abs(double(pnn)) * lnr / (lnd * lnd)) * 1.01;
        const Dec fac = dn / d1;
        const double d1d = std::abs(double(d1)), dnd = std::abs(double(dn));
        out.factorRad = (out.dRad / d1d + dnd * out.d1Rad / (d1d * d1d)) * 1.01;
        out.kappaMid = dec(kd); out.dMid = dec(dn); out.d1Mid = dec(d1); out.factorMid = dec(fac);
        out.W = R.W; out.Y = R.Y; out.Z0 = R.Z0; out.normA = R.normA;
    }
    out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return out;
}

std::string quotientEigenvalueJson(const QuotientEigenvalue& c) {
    std::ostringstream s;
    s.precision(17);
    s << "{\n \"schema\": \"dynsyslab.quotient-eigenvalue-certificate/v1\",\n \"certified\": " << (c.certified ? "true" : "false")
      << ",\n \"n\": " << c.n << ",\n \"N\": " << c.N << ",\n \"r\": \"6/5\",\n \"kappa_mid\": \"" << c.kappaMid
      << "\",\n \"kappa_rad\": " << c.kappaRad << ",\n \"d_mid\": \"" << c.dMid << "\",\n \"d_rad\": " << c.dRad
      << ",\n \"d1_mid\": \"" << c.d1Mid << "\",\n \"d1_rad\": " << c.d1Rad << ",\n \"factor_mid\": \"" << c.factorMid
      << "\",\n \"factor_rad\": " << c.factorRad << ",\n \"W\": " << c.W << ",\n \"Y\": " << c.Y << ",\n \"Z0\": " << c.Z0
      << ",\n \"normA\": " << c.normA << ",\n \"q\": " << c.q << ",\n \"tauK\": " << c.tauK
      << ",\n \"fixed_point_err\": " << c.fixedPointErr << ",\n \"seconds\": " << c.seconds << "\n}\n";
    return s.str();
}

}  // namespace dynsyslab::core
