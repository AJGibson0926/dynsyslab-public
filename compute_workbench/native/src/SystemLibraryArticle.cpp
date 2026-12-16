#include "SystemLibraryArticle.hpp"
#include "SystemLibraryStore.hpp"

#include <algorithm>

namespace dsl::compute {
namespace {

// UTF-16, the units of RTF and of the Windows text interfaces.
std::wstring utf16(std::string_view text) {
    std::wstring out;
    for (std::size_t i = 0; i < text.size();) {
        const auto lead = static_cast<unsigned char>(text[i++]);
        const int more = lead < 0x80 ? 0 : lead < 0xE0 ? 1 : lead < 0xF0 ? 2 : 3;
        unsigned code = more == 0 ? lead : lead & (0x3Fu >> more);
        for (int k = 0; k < more && i < text.size(); ++k) code = code << 6 | (static_cast<unsigned char>(text[i++]) & 0x3Fu);
        if (code < 0x10000) out += static_cast<wchar_t>(code);
        else {
            code -= 0x10000;
            out += static_cast<wchar_t>(0xD800 + (code >> 10));
            out += static_cast<wchar_t>(0xDC00 + (code & 0x3FF));
        }
    }
    return out;
}

struct Reference { std::string_view text, address; };

class Writer {
public:
    Writer(std::string_view references, SystemLibraryArticle& out) : references_(references), out_(out) {}

    void heading(std::string_view text) {
        open("\\sb170\\sa50\\keepn\\b\\cf2 ");
        inlineText(text);
        out_.rtf += "\\b0\\cf1\\par ";
    }
    void paragraph(std::string_view text) { open("\\sa110\\sl264\\slmult1 "); inlineText(text); out_.rtf += "\\par "; }
    void item(std::string_view text) {
        open("\\fi-240\\li300\\tx300\\sa60\\sl264\\slmult1 \\u8226?\\tab ");
        inlineText(text);
        out_.rtf += "\\par ";
    }
    void display(std::string_view tex) {
        open("\\li240\\sb70\\sa120 ");
        formula(tex, true);
        out_.rtf += "\\par ";
    }
    void bibliography() {
        if (out_.citations.empty()) return;
        heading("References");
        for (std::size_t i = 0; i < out_.citations.size(); ++i) {
            const auto entry = find(out_.citations[i]);
            open("\\fi-500\\li500\\tx500\\sa70\\fs20 ");
            out_.rtf += "[" + std::to_string(i + 1) + "]\\tab ";
            inlineText(entry.text);
            if (!entry.address.empty()) { out_.rtf += ' '; appendRtfText(out_.rtf, entry.address); }
            out_.rtf += "\\fs22\\par ";
        }
    }

private:
    std::string_view references_;
    SystemLibraryArticle& out_;

    void open(const char* format) { out_.rtf += "\\pard"; out_.rtf += format; }

    void formula(std::string_view tex, bool display) {
        out_.formulas.push_back({utf16(tex), display});
        out_.rtf += "\\u" + std::to_string(static_cast<short>(kFormulaPlaceholder)) + "?";
    }
    Reference find(std::string_view key) const {
        for (std::size_t at = 0; at < references_.size();) {
            const auto end = std::min(references_.find('\n', at), references_.size());
            const auto line = references_.substr(at, end - at);
            at = end + 1;
            const auto first = line.find('|'), last = line.rfind('|');
            if (first == std::string_view::npos || line.substr(0, first) != key) continue;
            return {line.substr(first + 1, last - first - 1), line.substr(last + 1)};
        }
        return {};
    }
    void cite(std::string_view key) {
        auto known = std::find(out_.citations.begin(), out_.citations.end(), key);
        if (known == out_.citations.end()) {
            if (find(key).text.empty()) out_.problems.push_back("no reference \"" + std::string(key) + "\"");
            known = out_.citations.insert(known, std::string(key));
        }
        out_.rtf += "[" + std::to_string(known - out_.citations.begin() + 1) + "]";
    }
    void inlineText(std::string_view text) {
        bool italic = false;
        for (std::size_t at = 0; at < text.size();) {
            const auto next = std::min(text.find_first_of("$*[", at), text.size());
            appendRtfText(out_.rtf, text.substr(at, next - at));
            if ((at = next) == text.size()) break;
            if (text[at] == '$') {
                const auto end = text.find('$', at + 1);
                if (end == std::string_view::npos) { out_.problems.push_back("a formula without an end: " + std::string(text)); break; }
                formula(text.substr(at + 1, end - at - 1), false);
                at = end + 1;
            } else if (text[at] == '*') {
                italic = !italic;
                out_.rtf += italic ? "\\i " : "\\i0 ";
                ++at;
            } else if (const auto end = text.find(']', at); text.substr(at, 2) == "[@" && end != std::string_view::npos) {
                cite(text.substr(at + 2, end - at - 2));
                at = end + 1;
            } else { out_.rtf += '['; ++at; }
        }
        if (italic) { out_.problems.push_back("italics without an end: " + std::string(text)); out_.rtf += "\\i0 "; }
    }
};

}  // namespace

void appendRtfText(std::string& rtf, std::string_view utf8) {
    for (const wchar_t unit : utf16(utf8)) {
        if (unit == L'\n') rtf += "\\line ";
        else if (unit == L'\r') continue;
        else if (unit == L'{' || unit == L'}' || unit == L'\\') {
            rtf += '\\';
            rtf += static_cast<char>(unit);
        } else if (unit >= 32 && unit < 127) rtf += static_cast<char>(unit);
        else rtf += "\\u" + std::to_string(static_cast<short>(unit)) + "?";
    }
}

SystemLibraryArticle systemLibraryArticle(std::string_view text, std::string_view references) {
    SystemLibraryArticle out;
    Writer writer(references, out);
    std::string block;
    bool item = false, display = false;
    const auto flush = [&] {
        if (!block.empty()) item ? writer.item(block) : writer.paragraph(block);
        block.clear();
        item = false;
    };
    for (std::size_t at = 0; at < text.size();) {
        const auto end = std::min(text.find('\n', at), text.size());
        const auto line = text.substr(at, end - at);
        at = end + 1;
        if (line == "$$") {
            if (display) { writer.display(block); block.clear(); }
            else flush();
            display = !display;
        } else if (display) {
            if (!block.empty()) block += '\n';
            block += line;
        } else if (line.empty()) flush();
        else if (line.substr(0, 2) == "# ") { flush(); writer.heading(line.substr(2)); }
        else if (line.substr(0, 2) == "- ") { flush(); item = true; block = line.substr(2); }
        else {   // a line after a list is a paragraph again
            if (item) flush();
            if (!block.empty()) block += ' ';
            block += line;
        }
    }
    if (display) out.problems.push_back("displayed equations without an end");
    else flush();
    writer.bibliography();
    return out;
}

std::string systemLibraryArticleText(std::string_view identifier) {
    if (identifier == "ising_2d" || identifier == "ising-2d") identifier = "ising";
    if (identifier == "ising-3d") identifier = "ising_3d";
    if (identifier == "potts_2d" || identifier == "potts-2d") identifier = "potts";
    if (identifier.empty() || identifier.find_first_of("/\\.:") != std::string_view::npos) return {};
    return systemLibraryFile(std::string(identifier) + ".md");
}

std::string systemLibraryReferences() { return systemLibraryFile("references.txt"); }

}  // namespace dsl::compute
