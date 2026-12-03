#pragma once
// The Assistant's conversation: a scrolling, owner-drawn view of the user's requests, the agent's answers (light Markdown:
// headings, bullets, code blocks, tables in a fixed-width font), its tool calls, the figures it writes (shown inline; a click opens
// the file) and the cost of each request.
#include <windows.h>
#include <objidl.h>
#include <gdiplus.h>

#include <filesystem>
#include <memory>
#include <string>
#include <vector>

namespace dsl::compute {

struct AssistantEntry {
    enum class Kind { user, assistant, tool, image, notice, error, cost };
    Kind kind{Kind::assistant};
    std::wstring text;
    std::filesystem::path image;
};

class AssistantTranscript {
public:
    static bool registerClass(HINSTANCE instance);
    HWND create(HWND parent, int id);
    HWND handle() const { return window_; }
    void add(AssistantEntry entry);          // scrolls to the end when the view was already there
    void clear();

private:
    struct Block { std::wstring text; int style{}; float indent{}; };   // style: 0 body, 1 bold, 2 heading, 3 code
    struct Laid { std::vector<Block> blocks; std::vector<float> heights; float height{}; std::shared_ptr<Gdiplus::Bitmap> bitmap;
                  float imageWidth{}, imageHeight{}; };
    HWND window_ = nullptr;
    std::vector<AssistantEntry> entries_;
    std::vector<Laid> laid_;
    int laidWidth_ = -1, scroll_ = 0, content_ = 0;
    std::vector<std::pair<RECT, std::filesystem::path>> imageHits_;
    void layout(Gdiplus::Graphics& graphics, int width);
    void layoutEntry(Gdiplus::Graphics& graphics, std::size_t index, int width);
    void paint(HDC dc);
    void updateScroll();
    void scrollTo(int y);
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);
    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam);
};

}  // namespace dsl::compute
