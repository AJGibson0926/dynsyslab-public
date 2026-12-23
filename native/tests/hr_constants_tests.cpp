// Gate of core/HrConstants.hpp: the numbers of research/pendulum-atlas/HR_CONSTANTS.md (sections 1 to 3 and 5), from the
// certified cone rows of hr_constants/cone_rates.out (gate dynsyslab_certified_cone_tests 24 0 0.0001 ... 0.0038).
#include <dynsyslab/core/HrConstants.hpp>
#include <dynsyslab/core/MapCascade.hpp>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>

namespace {
using namespace dynsyslab;
void require(bool ok, const char* m) { if (!ok) throw std::runtime_error(m); }
bool near(double a, double b, double rel) { return std::abs(a - b) <= rel * std::abs(b); }

const std::vector<core::ConeRow> kRows{
    {0, 4.6692016091029194, 4.3989588207180009e-06, 3.8651799787323358e-13, 0.3995352805235215, 0.60046471947609181, 0.69166938430414471, 0.37325377624130429, 24.87763338501178, 2.3598421402382139},
    {0.0001, 4.6690912608619861, 4.2376488471135586e-05, 0.0027219577568246651, 0.39980489289024396, 0.59747314935293117, 1.1034824093278508, 0.42376488399892775, 27.219577564362748, 2.6961236672061268},
    {0.0005, 4.667804587747546, 0.00031570426407599126, 0.01842138132918883, 0.4015745412595893, 0.58000407741122173, 2.794042710744129, 0.63140852800672764, 36.842762657585709, 4.0785214721167407},
    {0.001, 4.6641929164346925, 0.00090405243049702759, 0.049469662918922346, 0.40542878573255392, 0.54510155134852356, 5.0086926682236621, 0.90405243042262884, 49.469662918516669, 5.8935052090132878},
    {0.0015, 4.6581876917017784, 0.0017880638584951423, 0.094198314104103925, 0.4112506316895449, 0.49455105420635098, 7.3426116007569338, 1.1920425722792838, 62.798876069125527, 7.974070971562913},
    {0.002, 4.6495950772077386, 0.0030129068314087059, 0.15374726995517934, 0.41920427681501438, 0.42704845322980606, 9.8032659475870449, 1.5064534156657665, 76.873634977376724, 10.431921172220179},
    {0.0025, 4.6382050372828854, 0.0047302622652150772, 0.2293501133207832, 0.42946643280377722, 0.34118345387543941, 12.398628728009923, 1.892104906054396, 91.740045328138748, 13.089168999181515},
    {0.003, 4.6237899664881903, 0.0069028740103629915, 0.32234183872687294, 0.44222733792415303, 0.23543082334897389, 15.137214204906169, 2.3009580034273127, 107.44727957547525, 15.937347122892513},
    {0.0035, 4.6061032070610866, 0.0095705570540564628, 0.43491040813977105, 0.45769185460057726, 0.10739773725965161, 18.028114869091404, 2.734444872563826, 124.26011661123225, 18.983900816158013},
    {0.0038, 4.5938104487007827, 0.01142657269990292, 0.51247197640270792, 0.46835940372789509, 0.019168619869396882, 19.839779053190213, 3.0069928157417389, 134.86104642164287, 20.91234987707659}};

void c0() {
    const auto t = core::hrC0(kRows, core::HrBox{}, {1e-4, 2e-4, 5e-4, 1e-3, 1.5e-3, 1.7e-3});
    std::printf("L2 %.6g, C+D %.6g, g_- %.6f, N(x*) %.3g, q0 %.6f, sum sigma %.3g, sum x1 %.3g\n", t.L2, t.LCD, t.growth,
                t.eigenvectorShift, t.q0, t.sumSigma, t.sumX1);
    require(near(t.L2, 22.8468, 1e-4) && near(t.growth, 4.5792, 1e-4) && near(t.q0, 0.39954, 1e-4), "L2, g_-, q0");
    require(t.eigenvectorShift < 9.2e-14 && t.sumX1 < 4.0e-4, "x*, sum x1");
    // HR_CONSTANTS.md section 2: ln C0 at m = 1e-4 ... 1.7e-3
    const double lnC0[6] = {0.12375, 0.08918, 0.04683, 0.03682, 0.03193, 0.03098};
    for (std::size_t i = 0; i < 6; ++i) {
        const auto& r = t.rows[i];
        std::printf("m %.1e: sum s %.5g, sum L2 s %.5g, ln C0 <= %.6f, C0 <= %.6f, y_max %.4f\n", r.m, r.sumS, r.stableL2, r.lnC0, r.C0, r.yMax);
        require(near(r.lnC0, lnC0[i], 2e-4), "ln C0 against HR_CONSTANTS.md");
        require(r.yMax <= 0.5, "Lemma 3 condition y_max <= 1/2");
    }
}

// C0 on the box of Theorem Q4' (Chapter Q, section Q.11) at r1 = 0.0038, b0 = 1.27e-9: the same lemma with that theorem's cone
// weight; the first step of the stable orbit is bounded in box coordinates.
void c0Q4Prime() {
    const auto box = core::hrBoxQ4Prime(0.0038, 1.27e-9);
    const auto t = core::hrC0(kRows, box, {1e-4, 2e-4, 5e-4, 1e-3, 1.5e-3, 1.7e-3});
    std::printf("Q4': g_- %.6f, sum sigma %.3g, sum x1 %.3g\n", t.growth, t.sumSigma, t.sumX1);
    require(t.growth > 4.56 && t.sumX1 < 1e-2, "Q4' growth and sum x1");
    for (const auto& r : t.rows) {
        std::printf("Q4' m %.1e: sum s %.5g, sum L2 s %.5g, ln C0 <= %.6f, C0 <= %.6f, y_max %.4f\n", r.m, r.sumS, r.stableL2, r.lnC0, r.C0, r.yMax);
        require(std::isfinite(r.lnC0) && r.lnC0 > 0 && r.yMax <= 0.5, "Q4' C0 finite and Lemma 3 condition");
    }
    core::HrBox tooBig = box; tooBig.b0 = 1e-4;   // beyond the box: the first stable step leaves it
    bool threw = false;
    try { (void)core::hrC0(kRows, tooBig, {1e-4}); } catch (const std::exception&) { threw = true; }
    require(threw, "Q4' C0 refuses a box whose first stable step leaves B");
}

void trap() {
    const auto t = core::hrTrap(0.0038, 5.44e-12);
    std::printf("I = [%.4f, %.4f] trapping %d, margins %.3g %.3g, sup|g'| %.7f, d_K %.7f, M_K %.7f, ln M_K %.7f\n", t.a, t.b,
                int(t.trapping), t.marginTop, t.marginBottom, t.supDg, t.dK, t.MK, t.lnMK);
    // HR_CONSTANTS.md has a = -0.4266 from an exact-rational Horner on 1 + z phi(z - c); the direct series in w wraps less, so
    // inf g is 5e-5 higher and the floor to 1e-4 gives -0.4265 (a smaller, equally valid trapping interval)
    require(t.trapping && (t.a == -0.4266 || t.a == -0.4265) && t.b == 1.0077, "trapping interval");
    require(near(t.marginTop, 1.0e-4, 0.05) && t.marginBottom > 0 && t.infG >= -0.4189192, "margins");
    require(t.supDg <= 2.512228 && t.supDg >= 2.5122 && t.dK >= 0.47536 && t.dK <= 0.47537, "sup |g'| and d_K");
    require(t.MK <= 3.52822 && t.MK >= 3.5282 && t.lnMK <= 1.260793, "M_K");
}

void eigenvector() {
    const auto e = core::hrUnstableEigenvector();
    std::printf("[N] eigenvalue %.12f, N0 %.5f\n", e.eigenvalue, e.plainNorm);
    require(std::abs(e.eigenvalue - 4.669201609102990) < 1e-8, "delta by power iteration");
    require(std::abs(e.plainNorm - 3.0393) < 2e-3, "N0 of the unstable eigenvector");
}
}  // namespace

// deltaLow must be a lower bound of delta: checked against Briggs's digits in double-double (about 32 digits).
void deltaLowBound() {
    const double low = core::HrBox{}.deltaLow;
    const auto gap = core::feigenbaumDelta() - numerics::DoubleDouble(low);
    std::printf("delta - deltaLow = %.3e\n", gap.hi);
    require(gap.hi > 1e-16 && gap.hi < 2e-15, "deltaLow is below delta, by about one ulp");
}

int main() {
    try {
        deltaLowBound();
        c0();
        c0Q4Prime();
        trap();
        eigenvector();
        std::cout << "hr constants tests passed\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
