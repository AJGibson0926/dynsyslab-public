#pragma once

#include <windows.h>

#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace dsl {

// A single native status row shared by Workbench operations. Mutate on the UI thread.
class StatusStrip {
public:
    bool create(HWND parent, HFONT font);
    [[nodiscard]] HWND handle() const { return window_; }
    void progress(std::string_view operation, std::wstring message, std::optional<double> fraction = {});
    void finish(std::string_view operation, std::wstring message = {});
    void event(std::wstring message);
    void context(std::wstring message);
    void background(std::wstring message, std::optional<double> fraction = {});
    void tick();

private:
    struct Entry {
        std::wstring message;
        std::optional<double> fraction;
    };
    struct Operation {
        std::string key;
        Entry value;
    };
    HWND window_{};
    HFONT font_{};
    std::vector<Operation> operations_;
    Entry displayed_, background_;
    std::wstring context_, event_, displayedEvent_;
    ULONGLONG eventUntil_{};
    void update();
    void paint(HDC dc) const;
    static LRESULT CALLBACK procedure(HWND, UINT, WPARAM, LPARAM);
};

}  // namespace dsl
