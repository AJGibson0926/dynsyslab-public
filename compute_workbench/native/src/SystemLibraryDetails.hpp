#pragma once

#include "SystemLibraryArticle.hpp"
#include "dynsyslab_compute/Registry.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <richedit.h>

namespace dsl::compute {

constexpr int kSystemLibraryDetailsId = 5341;
constexpr int kSystemLibraryDescriptionId = 5342;

class SystemLibraryDetails {
public:
    bool create(HWND parent, const dsl::theme::Fonts& fonts);
    void select(const SystemDefinition& system);
    void layout(int width, int height);
    HWND window() const { return window_; }

private:
    HWND window_{}, title_{}, body_{}, hint_{};
    SystemLibraryArticle article_;
    long writtenWidth_{};      // of the text when the equations were drawn
    void write();
    void follow(const ENLINK& link) const;
    RECT bar_{}, drawn_{};     // the track of the scroll bar, and its thumb as last drawn
    RECT cross_{};             // closes the description, at its top right
    bool closing_{};           // while the cross is held
    int grip_ = -1;            // where the thumb is held, from its top
    RECT thumb(SCROLLINFO& info) const;
    void paint(HDC dc) const;
    void scrollTo(int thumbTop);
    static LRESULT CALLBACK followText(HWND, UINT, WPARAM, LPARAM, UINT_PTR, DWORD_PTR);
    static LRESULT CALLBACK subclass(HWND, UINT, WPARAM, LPARAM, UINT_PTR, DWORD_PTR);
};

}  // namespace dsl::compute
