// Gate of core/QuotientSpectrum.hpp: the enclosures of research/theory-compendium/conj/kappa-hp/qc (qc_nNN.json, from qc.py)
// are reproduced, and each native radius is no wider than the Python one (up to 1% of float noise in the inputs).
// Optional arguments: odd n values (or n:seed, a decimal seed of kappa_n; or wide:n, with the fixed point certified on 256-bit
// midpoints, optionally wide:n:file to cache it) to certify and print as JSON, instead of the checks.
#include <dynsyslab/core/QuotientSpectrum.hpp>

#include <boost/multiprecision/cpp_bin_float.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace dynsyslab::core;
using Dec = boost::multiprecision::cpp_bin_float_50;
void require(bool ok, const char* m) { if (!ok) throw std::runtime_error(m); }

struct Reference { int n; const char* kappa; double kappaRad; const char* factor; double factorRad; };
// kappa_mid, kappa_rad, factor_mid and factor_rad of qc_nNN.json.
const Reference kRefs[] = {
    {1, "-0.1090227985614110068433066789500046594", 2.8510127236794367e-17, "1.01975689712570296476515958885219631185", 3.2682600964815034e-16},
    {3, "-0.0279798612710503596653397508024279303", 3.782615801841878e-20, "7.61443680717899475043389477437343816181", 7.517437867928853e-17},
    {5, "-0.0047920051748688153986987487707183862", 2.1971106512422015e-18, "2.31744416362678288685964469366239818783", 1.7410814337087374e-14},
    {21, "-2.14500704385430770508186823388288774071867863241158122092167435057568922E-9", 4.68580128117198e-26,
     "2.02372986453246740902946496428282695574331101362363855667042545244130254", 1.0687724812653393e-13}};

void discGate() {
    const auto d = certifyKoenigsDisc(1.5);
    std::printf("disc: x0 %.15f lambda %.15f radius %.4f minRe %.4f maxK %.6f\n", d.x0, d.lambda, d.discRadius, d.minRealPart, d.maxK);
    require(d.certified, "Koenigs disc certificate failed");
    require(d.maxK < 0.866468 * (1 + 1e-6), "sup |K| bound above the 0.866468 of qc.py");
    require(d.discRadius < 0.5006 * (1 + 1e-4), "injectivity disc larger than 0.5006");
}

void check(const Reference& ref) {
    const auto c = certifyQuotientEigenvalue(ref.n);
    std::printf("n=%d N=%d kappa %.18s rad %.3e (python %.3e) factor rad %.3e (python %.3e), %.0fs\n", ref.n, c.N, c.kappaMid.c_str(),
                c.kappaRad, ref.kappaRad, c.factorRad, ref.factorRad, c.seconds);
    require(c.certified, "not certified");
    require(c.kappaRad <= ref.kappaRad * 1.01, "kappa radius wider than the Python one");
    require(c.factorRad <= ref.factorRad * 1.01, "factor radius wider than the Python one");
    const Dec diff = abs(Dec(c.kappaMid) - Dec(ref.kappa));
    require(diff <= Dec(c.kappaRad) + Dec(ref.kappaRad), "kappa enclosures are disjoint");
    const Dec fd = abs(Dec(c.factorMid) - Dec(ref.factor));
    require(fd <= Dec(c.factorRad) + Dec(ref.factorRad), "factor enclosures are disjoint");
}

// The same eigenvalue with the fixed point on 256-bit midpoints (certify/WideFixedPoint.hpp): the enclosure overlaps the Python one
// and is no wider; the fixed-point error is below 1e-40 where double-double gives 2e-27.
void checkWide(const Reference& ref) {
    QuotientOptions o;
    o.wideFixedPoint = true;
    const auto c = certifyQuotientEigenvalue(ref.n, o);
    std::printf("wide n=%d kappa rad %.3e (python %.3e) factor rad %.3e (python %.3e), g err %.3e, %.0fs\n", ref.n, c.kappaRad, ref.kappaRad,
                c.factorRad, ref.factorRad, c.fixedPointErr, c.seconds);
    require(c.certified, "wide: not certified");
    require(c.fixedPointErr < 1e-40, "wide: fixed point error above 1e-40");
    require(c.kappaRad <= ref.kappaRad * 1.01, "wide: kappa radius wider than the Python one");
    require(c.factorRad <= ref.factorRad * 1.01, "wide: factor radius wider than the Python one");
    require(abs(Dec(c.kappaMid) - Dec(ref.kappa)) <= Dec(c.kappaRad) + Dec(ref.kappaRad), "wide: kappa enclosures are disjoint");
    require(abs(Dec(c.factorMid) - Dec(ref.factor)) <= Dec(c.factorRad) + Dec(ref.factorRad), "wide: factor enclosures are disjoint");
}
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc > 1) {
            for (int i = 1; i < argc; ++i) {   // "n" or "n:seed"
                const std::string a = argv[i];
                QuotientOptions o;
                if (a.rfind("wide:", 0) == 0) {   // wide:n or wide:n:file
                    o.wideFixedPoint = true;
                    const auto rest = a.substr(5);
                    const auto colon = rest.find(':');
                    if (colon != std::string::npos) o.fixedPointFile = rest.substr(colon + 1);
                    std::cout << quotientEigenvalueJson(certifyQuotientEigenvalue(std::atoi(rest.c_str()), o)) << std::flush;
                    continue;
                }
                if (const auto colon = a.find(':'); colon != std::string::npos) o.seedKappa = a.substr(colon + 1);
                std::cout << quotientEigenvalueJson(certifyQuotientEigenvalue(std::atoi(a.c_str()), o)) << std::flush;
            }
            return 0;
        }
        discGate();
        for (const auto& r : kRefs) check(r);
        checkWide(kRefs[3]);
        std::puts("quotient spectrum tests passed");
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAILED: " << e.what() << "\n";
        return 1;
    }
}
