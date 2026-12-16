#include "ProductExpansionKernel.hpp"
#include "ProductBasis.hpp"

#include <algorithm>
#include <map>
#include <numeric>

#if defined(_M_X64) || defined(__SSE2__)
#include <emmintrin.h>
#define DYNSYSLAB_KERNEL_SSE2 1
#endif

namespace dynsyslab::core::detail {
namespace {

bool productKind(const std::string& kind) {
    return kind == "monomial" || kind == "chebyshev" || kind == "laguerre" || kind == "hermite" || kind == "fourier_hermite";
}

// s += a c, t += b c
void accumulate(const double* c, std::size_t n, double a, double b, double* s, double* t) {
    std::size_t i = 0;
#ifdef DYNSYSLAB_KERNEL_SSE2
    const __m128d wa = _mm_set1_pd(a), wb = _mm_set1_pd(b);
    for (; i + 2 <= n; i += 2) {
        const __m128d v = _mm_loadu_pd(c + i);
        _mm_storeu_pd(s + i, _mm_add_pd(_mm_loadu_pd(s + i), _mm_mul_pd(wa, v)));
        _mm_storeu_pd(t + i, _mm_add_pd(_mm_loadu_pd(t + i), _mm_mul_pd(wb, v)));
    }
#endif
    for (; i < n; ++i) { s[i] += a * c[i]; t[i] += b * c[i]; }
}

// s += a c
void accumulate(const double* c, std::size_t n, double a, double* s) {
    std::size_t i = 0;
#ifdef DYNSYSLAB_KERNEL_SSE2
    const __m128d wa = _mm_set1_pd(a);
    for (; i + 2 <= n; i += 2) _mm_storeu_pd(s + i, _mm_add_pd(_mm_loadu_pd(s + i), _mm_mul_pd(wa, _mm_loadu_pd(c + i))));
#endif
    for (; i < n; ++i) s[i] += a * c[i];
}

double dot(const double* a, const double* b, std::size_t n) {
    std::size_t i = 0;
    double sum = 0;
#ifdef DYNSYSLAB_KERNEL_SSE2
    __m128d low = _mm_setzero_pd(), high = _mm_setzero_pd();
    for (; i + 4 <= n; i += 4) {
        low = _mm_add_pd(low, _mm_mul_pd(_mm_loadu_pd(a + i), _mm_loadu_pd(b + i)));
        high = _mm_add_pd(high, _mm_mul_pd(_mm_loadu_pd(a + i + 2), _mm_loadu_pd(b + i + 2)));
    }
    double parts[2];
    _mm_storeu_pd(parts, _mm_add_pd(low, high));
    sum = parts[0] + parts[1];
#endif
    for (; i < n; ++i) sum += a[i] * b[i];
    return sum;
}

}  // namespace

std::shared_ptr<const ProductExpansionKernel> ProductExpansionKernel::build(
    const ExpansionDictionary& dictionary, const std::vector<std::complex<double>>& c) {
    const auto& terms = dictionary.terms();
    const auto& first = terms.front();
    if (!productKind(first.kind) || std::any_of(terms.begin(), terms.end(), [&](const DictionaryTerm& t) {
            return t.kind != first.kind || t.center != first.center || t.scale != first.scale; })) return nullptr;
    auto kernel = std::make_shared<ProductExpansionKernel>();
    auto& k = *kernel;
    const std::size_t d = k.dimension_ = dictionary.dimension(), count = terms.size();
    k.kind_ = first.kind;
    k.outputs_ = c.size() / count;
    k.center_ = first.center.empty() ? std::vector<double>(d, 0.0) : first.center;
    k.scale_ = first.scale.empty() ? std::vector<double>(d, 1.0) : first.scale;
    std::vector<std::size_t> largest(d), axes(d);
    for (const auto& t : terms) for (std::size_t a = 0; a < d; ++a) largest[a] = std::max(largest[a], t.orders[a]);
    std::iota(axes.begin(), axes.end(), std::size_t{0});
    std::stable_sort(axes.begin(), axes.end(), [&](auto a, auto b) { return largest[a] > largest[b]; });
    k.main_ = axes[0];
    k.second_ = d > 1 ? axes[1] : d;
    if (d > 2) k.rest_.assign(axes.begin() + 2, axes.end());
    for (const auto a : k.rest_) k.restCount_.push_back(largest[a] + 1);
    k.rows_ = largest[k.main_] + 1;
    k.width_.assign(d > 1 ? largest[k.second_] + 1 : 1, 0);
    std::map<std::vector<std::size_t>, std::size_t> groups;
    std::map<std::pair<std::size_t, std::size_t>, bool> pairs;
    const auto secondOrder = [&](const DictionaryTerm& t) { return k.second_ < d ? t.orders[k.second_] : std::size_t{0}; };
    const auto restOrders = [&](const DictionaryTerm& t) {
        std::vector<std::size_t> out;
        for (const auto a : k.rest_) out.push_back(t.orders[a]);
        return out;
    };
    for (const auto& t : terms) {
        auto& width = k.width_[secondOrder(t)];
        width = std::max(width, t.orders[k.main_] + 1);
        pairs[{secondOrder(t), t.orders[k.main_]}] = true;
        if (const auto [at, added] = groups.try_emplace(restOrders(t), groups.size()); added) k.groups_.push_back({at->first});
    }
    for (const auto w : k.width_) { k.offset_.push_back(k.stride_); k.stride_ += w; }
    // The dense work per column against the terms it stands for: a scattered table gains nothing.
    if (k.stride_ * k.groups_.size() > 8 * count + 64 || k.stride_ > 4 * pairs.size() + 16) return nullptr;
    std::vector<std::vector<double>> full(k.groups_.size() * k.outputs_ * 2, std::vector<double>(k.stride_));
    for (std::size_t f = 0; f < count; ++f) {
        const auto g = groups.at(restOrders(terms[f]));
        const auto at = k.offset_[secondOrder(terms[f])] + terms[f].orders[k.main_];
        for (std::size_t r = 0; r < k.outputs_; ++r) {
            full[(g * k.outputs_ + r) * 2][at] += c[r * count + f].real();
            full[(g * k.outputs_ + r) * 2 + 1][at] += c[r * count + f].imag();
        }
    }
    std::map<std::vector<double>, std::size_t> distinct;
    for (auto& column : full) {
        const auto lead = std::find_if(column.begin(), column.end(), [](double v) { return v != 0; });
        if (lead == column.end()) { k.parts_.push_back({0, 0.0}); continue; }
        const double sign = *lead < 0 ? -1.0 : 1.0;
        for (double& v : column) v = v == 0 ? 0.0 : sign * v;
        const auto [at, added] = distinct.try_emplace(column, k.columns_);
        if (added) { ++k.columns_; k.coefficients_.insert(k.coefficients_.end(), column.begin(), column.end()); }
        k.parts_.push_back({at->second, sign});
    }
    return kernel;
}

void ProductExpansionKernel::evaluate(const double* q, std::complex<double>* values, std::complex<double>* gradients) const {
    const std::size_t d = dimension_, rows = rows_, seconds = width_.size();
    const bool slopes = gradients != nullptr;
    std::size_t restSize = 0;
    for (const auto n : restCount_) restSize += n;
    thread_local std::vector<double> scratch;
    scratch.resize(4 * rows + 2 * seconds + 2 * restSize + 3 * columns_);
    double* p = scratch.data();
    const auto take = [&](std::size_t n) { double* out = p; p += n; return out; };
    double *phi = take(rows), *phiSlope = take(rows), *s = take(rows), *t = take(rows);
    double *chi = take(seconds), *chiSlope = take(seconds), *rest = take(restSize), *restSlope = take(restSize);
    double *value = take(columns_), *alongMain = take(columns_), *alongSecond = take(columns_);
    const auto normalized = [&](std::size_t a) { return (q[a] - center_[a]) / scale_[a]; };
    productFactors(kind_, main_, normalized(main_), rows, phi, slopes ? phiSlope : nullptr);
    if (second_ < d) productFactors(kind_, second_, normalized(second_), seconds, chi, slopes ? chiSlope : nullptr);
    else { chi[0] = 1; chiSlope[0] = 0; }
    for (std::size_t a = 0, at = 0; a < rest_.size(); at += restCount_[a++])
        productFactors(kind_, rest_[a], normalized(rest_[a]), restCount_[a], rest + at, slopes ? restSlope + at : nullptr);
    for (std::size_t column = 0; column < columns_; ++column) {
        const double* c = coefficients_.data() + column * stride_;
        std::fill(s, s + rows, 0.0);
        if (slopes) {
            std::fill(t, t + rows, 0.0);
            for (std::size_t j = 0; j < seconds; ++j) accumulate(c + offset_[j], width_[j], chi[j], chiSlope[j], s, t);
            alongMain[column] = dot(phiSlope, s, rows);
            alongSecond[column] = dot(phi, t, rows);
        } else for (std::size_t j = 0; j < seconds; ++j) accumulate(c + offset_[j], width_[j], chi[j], s);
        value[column] = dot(phi, s, rows);
    }
    std::fill(values, values + outputs_, std::complex<double>{});
    if (slopes) std::fill(gradients, gradients + outputs_ * d, std::complex<double>{});
    for (std::size_t g = 0; g < groups_.size(); ++g) {
        const auto& orders = groups_[g].orders;
        double weight = 1;
        for (std::size_t a = 0, at = 0; a < rest_.size(); at += restCount_[a++]) weight *= rest[at + orders[a]];
        for (std::size_t r = 0; r < outputs_; ++r) {
            const auto &re = parts_[(g * outputs_ + r) * 2], &im = parts_[(g * outputs_ + r) * 2 + 1];
            const auto of = [&](const double* of_) {
                return std::complex<double>(re.sign != 0 ? re.sign * of_[re.column] : 0.0, im.sign != 0 ? im.sign * of_[im.column] : 0.0); };
            const auto v = of(value);
            values[r] += weight * v;
            if (!slopes) continue;
            auto* out = gradients + r * d;
            out[main_] += weight / scale_[main_] * of(alongMain);
            if (second_ < d) out[second_] += weight / scale_[second_] * of(alongSecond);
            for (std::size_t b = 0; b < rest_.size(); ++b) {
                double slope = 1;
                for (std::size_t a = 0, at = 0; a < rest_.size(); at += restCount_[a++]) slope *= (a == b ? restSlope : rest)[at + orders[a]];
                if (slope != 0) out[rest_[b]] += slope / scale_[rest_[b]] * v;
            }
        }
    }
}

}  // namespace dynsyslab::core::detail
