// Truncated multivariate interval jets (numerics/IntervalJet.hpp).
#include <dynsyslab/numerics/IntervalJet.hpp>

#include <memory>
#include <stdexcept>

namespace dynsyslab::numerics {
namespace {

JetSpace build(int variables, int degree) {
    JetSpace s;
    s.variables = variables;
    s.degree = degree;
    // Graded order: degree 0, then each degree d in lexicographic order of exponents (variable 0 highest first).
    for (int d = 0; d <= degree; ++d) {
        std::array<int, kJetMaxVariables> e{};
        auto emit = [&](auto&& self, int var, int left) -> void {
            if (var == variables - 1) { e[std::size_t(var)] = left; s.exponents.push_back(e); s.degrees.push_back(d); return; }
            for (int k = left; k >= 0; --k) { e[std::size_t(var)] = k; self(self, var + 1, left - k); }
            e[std::size_t(var)] = 0;
        };
        if (variables == 0) { if (d == 0) { s.exponents.push_back(e); s.degrees.push_back(0); } }
        else emit(emit, 0, d);
    }
    s.size = int(s.exponents.size());
    if (s.size > kJetCapacity) throw std::invalid_argument("jet space too large");
    s.parent.assign(std::size_t(s.size), {-1, -1});
    for (int i = 1; i < s.size; ++i) {
        for (int v = 0; v < variables; ++v) {
            auto e = s.exponents[std::size_t(i)];
            if (e[std::size_t(v)] == 0) continue;
            --e[std::size_t(v)];
            s.parent[std::size_t(i)] = {s.index(e), v};
            break;
        }
    }
    for (int i = 0; i < s.size; ++i)
        for (int j = 0; j < s.size; ++j) {
            if (s.degrees[std::size_t(i)] + s.degrees[std::size_t(j)] > degree) continue;
            std::array<int, kJetMaxVariables> e{};
            for (int v = 0; v < kJetMaxVariables; ++v) e[std::size_t(v)] = s.exponents[std::size_t(i)][std::size_t(v)] + s.exponents[std::size_t(j)][std::size_t(v)];
            s.products.push_back({i, j, s.index(e)});
        }
    return s;
}

}  // namespace

int JetSpace::index(const std::array<int, kJetMaxVariables>& e) const {
    for (int i = 0; i < size; ++i) if (exponents[std::size_t(i)] == e) return i;
    return -1;
}

const JetSpace& JetSpace::get(int variables, int degree) {
    if (variables < 1 || variables > kJetMaxVariables || degree < 0 || degree > kJetMaxDegree)
        throw std::invalid_argument("jet space: 1..4 variables, degree 0..3");
    struct Table {
        std::array<std::array<std::unique_ptr<JetSpace>, kJetMaxDegree + 1>, kJetMaxVariables + 1> spaces;
        Table() {
            for (int v = 1; v <= kJetMaxVariables; ++v)
                for (int d = 0; d <= kJetMaxDegree; ++d) spaces[std::size_t(v)][std::size_t(d)] = std::make_unique<JetSpace>(build(v, d));
        }
    };
    static const Table table;   // built once, thread-safe (C++11 static initialization)
    return *table.spaces[std::size_t(variables)][std::size_t(degree)];
}

Jet Jet::constant(const JetSpace& s, Interval value) { Jet j(s); j.c[0] = value; return j; }
Jet Jet::variable(const JetSpace& s, Interval value, int v) {
    Jet j(s);
    j.c[0] = value;
    j.c[std::size_t(s.variable(v))] = Interval(1);
    return j;
}

Jet operator+(const Jet& a, const Jet& b) { Jet r(*a.space); for (int i = 0; i < a.size(); ++i) r[i] = a[i] + b[i]; return r; }
Jet operator-(const Jet& a, const Jet& b) { Jet r(*a.space); for (int i = 0; i < a.size(); ++i) r[i] = a[i] - b[i]; return r; }
Jet operator-(const Jet& a) { Jet r(*a.space); for (int i = 0; i < a.size(); ++i) r[i] = -a[i]; return r; }
Jet& operator+=(Jet& a, const Jet& b) { for (int i = 0; i < a.size(); ++i) a[i] += b[i]; return a; }
Jet operator*(Interval s, const Jet& a) { Jet r(*a.space); for (int i = 0; i < a.size(); ++i) r[i] = s * a[i]; return r; }
Jet operator*(const Jet& a, const Jet& b) {
    Jet r(*a.space);
    for (const auto& p : a.space->products) r[p[2]] += a[p[0]] * b[p[1]];
    return r;
}

void sinCos(const Jet& x, Jet& sine, Jet& cosine) {
    const JetSpace& s = *x.space;
    Jet w = x;
    w[0] = Interval(0);
    // cos w = 1 - w^2/2 (+ w^4/24 ...), sin w = w - w^3/6: exact to degree 3.
    Jet cw = Jet::constant(s, Interval(1)), sw = w, power = w;
    Interval factorial(1);
    for (int k = 2; k <= s.degree; ++k) {
        power = power * w;
        factorial = factorial * Interval(double(k));
        const Interval term = Interval(1) / factorial;
        if (k % 2 == 0) cw += (k % 4 == 0 ? term : -term) * power;
        else sw += (k % 4 == 1 ? term : -term) * power;
    }
    const Interval s0 = numerics::sin(x[0]), c0 = numerics::cos(x[0]);
    sine = s0 * cw + c0 * sw;
    cosine = c0 * cw - s0 * sw;
}

Jet hull(const Jet& a, const Jet& b) { Jet r(*a.space); for (int i = 0; i < a.size(); ++i) r[i] = numerics::hull(a[i], b[i]); return r; }
Jet inflate(const Jet& a, double relative, double absolute) {
    Jet r(*a.space);
    for (int i = 0; i < a.size(); ++i) r[i] = numerics::inflate(a[i], relative, absolute);
    return r;
}
bool interiorSubset(const Jet& a, const Jet& b) {
    for (int i = 0; i < a.size(); ++i) if (!numerics::interiorSubset(a[i], b[i])) return false;
    return true;
}

std::vector<Jet> compose(const std::vector<Jet>& outer, const std::vector<Jet>& inner) {
    if (outer.empty()) return {};
    const JetSpace& s = *outer.front().space;
    if (int(inner.size()) != s.variables) throw std::invalid_argument("jet composition: one inner jet per variable");
    std::vector<Jet> powers(std::size_t(s.size), Jet(s));
    powers[0] = Jet::constant(s, Interval(1));
    for (int i = 1; i < s.size; ++i) {
        const auto [from, v] = s.parent[std::size_t(i)];
        Jet w = inner[std::size_t(v)];
        w[0] = Interval(0);
        powers[std::size_t(i)] = powers[std::size_t(from)] * w;
    }
    std::vector<Jet> out;
    for (const Jet& f : outer) {
        Jet r(s);
        for (int i = 0; i < s.size; ++i) {
            if (f[i].lo == 0 && f[i].hi == 0) continue;
            r += f[i] * powers[std::size_t(i)];
        }
        out.push_back(r);
    }
    return out;
}

std::vector<Jet> substituteLinear(const std::vector<Jet>& outer, const Mat2& q) {
    const JetSpace& s = *outer.front().space;
    std::vector<Jet> inner;
    for (int v = 0; v < s.variables; ++v) inner.push_back(Jet::variable(s, Interval(0), v));
    Jet a(s), b(s);
    a[s.variable(0)] = Interval(q[0]); a[s.variable(1)] = Interval(q[1]);
    b[s.variable(0)] = Interval(q[2]); b[s.variable(1)] = Interval(q[3]);
    inner[0] = a;
    inner[1] = b;
    return compose(outer, inner);
}

}  // namespace dynsyslab::numerics
