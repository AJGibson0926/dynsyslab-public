#pragma once
// The display copy of one published sweep chunk: its orbits' parameters, known from metadata alone, and its
// section values as fixed-point columns, read only when a view needs them.
//
// Every value is stored as a 48-bit fraction of the chunk's value range: a 32-bit plane that resolves a pixel down to
// 1e-9 of the range, and a 16-bit plane that only deeper zooms read. For an angle the range is its period, so that
// wrapping is the natural overflow of the arithmetic. 6 bytes per sample replace the 132 of the kd-tree used before.
//
// Columns of persistent chunks live in memory-mapped segment files of a disposable cache (SweepSampleStore.cpp): the
// first use converts the archive, later sessions map it, and the system pages it in and out. Scientific values are
// always read from the archive itself, never from here.
#include <atomic>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace dsl {
struct SweepView { double x0{}, x1{1}, y0{}, y1{1}; };
struct SweepPoint { double x{}, y{}; std::uint32_t orbit{}, sample{}; };

// Consecutive samples of one orbit at one parameter value.
struct SweepSpan { double x{}; std::uint32_t first{}, count{}, orbit{}, sample{}; };

struct SweepColumns {
    std::shared_ptr<const void> owner;
    const std::uint32_t* high{};
    const std::uint16_t* low{};
    std::uint64_t count{};
    double y0{}, range{1};     // value = y0 + range * (high * 2^16 + low) / 2^48
    bool missing{};            // some values are not finite; they carry the top code and are never drawn
    bool gap(std::uint64_t i) const { return missing && high[i] == 0xffffffffu; }
    double value(std::uint64_t i) const {
        return y0 + range * (double((std::uint64_t(high[i]) << 16) | low[i]) * 0x1p-48);
    }
};

class SweepSamples {
public:
    using Load = std::function<std::vector<double>()>;   // every value, in span order
    struct Source {
        std::string identity;               // equal identities share one object, and one cache entry when persistent
        std::vector<SweepSpan> spans;
        double period{};                    // > 0: values are angles in [-period/2, period/2)
        Load load;
        bool persistent{};
    };
    // Angles are converted when first drawn. Other values are converted here, because their range is not known before.
    static std::shared_ptr<const SweepSamples> open(Source source);
    // Small in-memory data: points grouped into spans; points that are not finite are dropped.
    static std::shared_ptr<const SweepSamples> fromPoints(const std::vector<SweepPoint>& points, double period = 0);

    const std::vector<SweepSpan>& spans() const { return source_.spans; }
    std::uint64_t count() const { return count_; }
    std::uint64_t signature() const { return signature_; }
    double period() const { return source_.period; }
    const SweepView& bounds() const { return bounds_; }
    // Null until loaded, and for a chunk that could not be read.
    const SweepColumns* resident() const { return ready_.load(std::memory_order_acquire); }
    bool failed() const { return failed_.load(std::memory_order_acquire); }
    const std::string& error() const { return error_; }   // valid once failed()
    // Maps the cached columns or converts the archive. Safe from any thread; null on failure.
    const SweepColumns* load() const;
private:
    SweepSamples() = default;
    Source source_;
    std::uint64_t count_{}, signature_{};
    SweepView bounds_;
    mutable std::mutex mutex_;
    mutable SweepColumns columns_;
    mutable std::atomic<const SweepColumns*> ready_{};
    mutable std::atomic<bool> failed_{};
    mutable std::string error_;
};

// The segment files (SweepSampleStore.cpp).
std::shared_ptr<const SweepColumns> findStoredColumns(const std::string& identity, std::uint64_t count);
// Space for the planes of a new entry; `commit` makes it visible. Null when the cache cannot take it.
struct SweepStoreSlot {
    std::shared_ptr<const void> owner;
    std::uint32_t* high{};
    std::uint16_t* low{};
    std::function<void(double y0, double range, bool missing)> commit;
};
std::unique_ptr<SweepStoreSlot> reserveStoredColumns(const std::string& identity, std::uint64_t count);
// Removes indexes written by earlier versions that nothing has used for two days.
void expireObsoleteSweepCaches() noexcept;
}  // namespace dsl
