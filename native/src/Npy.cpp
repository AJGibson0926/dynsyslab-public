#include <dynsyslab/core/Archive.hpp>

#include <algorithm>
#include <cstring>
#include <numeric>
#include <optional>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

template <typename T>
std::vector<double> numeric(const NpyArray& array) {
    if (array.data.size() != array.elementCount() * sizeof(T))
        throw std::runtime_error("NPY array byte count does not match its shape and dtype");
    std::vector<double> result(array.elementCount());
    const auto* values = reinterpret_cast<const T*>(array.data.data());
    std::transform(values, values + result.size(), result.begin(),
                   [](T value) { return static_cast<double>(value); });
    return result;
}

// The Unicode code points of UTF-8 text (RFC 3629); nullopt when it is not UTF-8.
std::optional<std::vector<std::uint32_t>> codePoints(const std::string& text) {
    std::vector<std::uint32_t> out;
    out.reserve(text.size());
    for (std::size_t i = 0; i < text.size();) {
        const auto lead = static_cast<unsigned char>(text[i]);
        const std::size_t length = lead < 0x80 ? 1 : lead >> 5 == 6 ? 2 : lead >> 4 == 14 ? 3 : lead >> 3 == 30 ? 4 : 0;
        if (!length || i + length > text.size()) return std::nullopt;
        std::uint32_t code = length == 1 ? lead : lead & (0x7fu >> length);
        for (std::size_t k = 1; k < length; ++k) {
            const auto next = static_cast<unsigned char>(text[i + k]);
            if (next >> 6 != 2) return std::nullopt;
            code = code << 6 | (next & 0x3f);
        }
        constexpr std::uint32_t smallest[]{0, 0, 0x80, 0x800, 0x10000};
        if (code < smallest[length] || code > 0x10ffff || (code >= 0xd800 && code <= 0xdfff)) return std::nullopt;
        out.push_back(code);
        i += length;
    }
    return out;
}

// The characters as UTF-8.
std::string decodedText(const NpyArray& array) {
    if (array.type != ArrayType::unicode) throw std::runtime_error("NPY array is not Unicode data");
    const std::size_t characters = array.descriptor.size() > 2
        ? static_cast<std::size_t>(std::stoull(array.descriptor.substr(2))) : 0;
    if (array.data.size() < characters * 4) throw std::runtime_error("truncated NPY Unicode value");
    std::string result;
    for (std::size_t index = 0; index < characters; ++index) {
        std::uint32_t code = 0;
        std::memcpy(&code, array.data.data() + index * 4, 4);
        if (!code) break;
        if (code <= 0x7f) result.push_back(static_cast<char>(code));
        else if (code <= 0x7ff) {
            result.push_back(static_cast<char>(0xc0 | (code >> 6)));
            result.push_back(static_cast<char>(0x80 | (code & 0x3f)));
        } else if (code <= 0xffff) {
            result.push_back(static_cast<char>(0xe0 | (code >> 12)));
            result.push_back(static_cast<char>(0x80 | ((code >> 6) & 0x3f)));
            result.push_back(static_cast<char>(0x80 | (code & 0x3f)));
        } else {
            result.push_back(static_cast<char>(0xf0 | (code >> 18)));
            result.push_back(static_cast<char>(0x80 | ((code >> 12) & 0x3f)));
            result.push_back(static_cast<char>(0x80 | ((code >> 6) & 0x3f)));
            result.push_back(static_cast<char>(0x80 | (code & 0x3f)));
        }
    }
    return result;
}

}  // namespace

std::size_t NpyArray::elementCount() const {
    return shape.empty() ? 1 : std::accumulate(shape.begin(), shape.end(), std::size_t{1},
        [](std::size_t left, std::size_t right) { return left * right; });
}

std::vector<double> NpyArray::doubles() const {
    switch (type) {
    case ArrayType::float64: return numeric<double>(*this);
    case ArrayType::float32: return numeric<float>(*this);
    case ArrayType::int64: return numeric<std::int64_t>(*this);
    case ArrayType::int32: return numeric<std::int32_t>(*this);
    case ArrayType::uint64: return numeric<std::uint64_t>(*this);
    case ArrayType::uint32: return numeric<std::uint32_t>(*this);
    case ArrayType::uint8: return numeric<std::uint8_t>(*this);
    case ArrayType::boolean: return numeric<std::uint8_t>(*this);
    default: throw std::runtime_error("NPY array is not real numeric data");
    }
}

std::vector<std::complex<double>> NpyArray::complexDoubles() const {
    if (type != ArrayType::complex128 || data.size() != elementCount() * sizeof(std::complex<double>))
        throw std::runtime_error("NPY array is not complex128 data");
    std::vector<std::complex<double>> result(elementCount());
    std::memcpy(result.data(), data.data(), data.size());
    return result;
}

std::string NpyArray::string() const {
    const auto text = decodedText(*this);
    // Archives written before 0.12 hold one UTF-8 byte per character (twice over in some metadata).
    // Such text has no character above U+00FF and its characters, as bytes, are UTF-8.
    for (auto result = text;;) {
        std::string bytes;
        const auto points = codePoints(result);
        if (!points) return result;
        bool narrow = true, ascii = true;
        for (const auto code : *points) {
            narrow = narrow && code <= 0xff; ascii = ascii && code <= 0x7f;
            bytes.push_back(static_cast<char>(code));
        }
        if (ascii || !narrow || !codePoints(bytes)) return result;
        result = std::move(bytes);
    }
}

NpyArray NpyArray::fromString(const std::string& value) {
    auto points = codePoints(value);
    if (!points) {  // not UTF-8: one character per byte
        points.emplace();
        for (const char item : value) points->push_back(static_cast<unsigned char>(item));
    }
    NpyArray result{ArrayType::unicode, "<U" + std::to_string(points->size()), {}, {}};
    result.data.resize(points->size() * 4, 0);
    if (!points->empty()) std::memcpy(result.data.data(), points->data(), result.data.size());
    return result;
}

NpyArray NpyArray::fromDoubles(std::vector<std::size_t> shape,
                               const std::vector<double>& values) {
    return fromDoubles(std::move(shape), values.data(), values.size());
}

NpyArray NpyArray::fromDoubles(std::vector<std::size_t> shape,
                               const double* values, std::size_t count) {
    NpyArray result{ArrayType::float64, "<f8", std::move(shape), {}};
    if (result.elementCount() != count || (count && !values))
        throw std::invalid_argument("array shape mismatch");
    result.data.resize(count * sizeof(double));
    if (count) std::memcpy(result.data.data(), values, result.data.size());
    return result;
}

NpyArray NpyArray::fromInt64s(std::vector<std::size_t> shape,
                              const std::vector<std::int64_t>& values) {
    NpyArray result;
    result.type = ArrayType::int64;
    result.descriptor = "<i8";
    result.shape = std::move(shape);
    if (result.elementCount() != values.size()) throw std::invalid_argument("array shape mismatch");
    result.data.resize(values.size() * sizeof(std::int64_t));
    std::memcpy(result.data.data(), values.data(), result.data.size());
    return result;
}

NpyArray NpyArray::fromComplex(std::vector<std::size_t> shape,
                               const std::vector<std::complex<double>>& values) {
    NpyArray result{ArrayType::complex128, "<c16", std::move(shape), {}};
    if (result.elementCount() != values.size()) throw std::invalid_argument("array shape mismatch");
    result.data.resize(values.size() * sizeof(std::complex<double>));
    std::memcpy(result.data.data(), values.data(), result.data.size());
    return result;
}

bool NpzRecord::contains(const std::string& name) const { return arrays.count(name) != 0; }

const NpyArray& NpzRecord::at(const std::string& name) const {
    const auto found = arrays.find(name);
    if (found == arrays.end()) throw std::out_of_range("NPZ array is missing: " + name);
    return found->second;
}

std::string NpzRecord::metadataJson() const {
    return contains("metadata_json") ? at("metadata_json").string() : std::string{};
}

}  // namespace dynsyslab::core
