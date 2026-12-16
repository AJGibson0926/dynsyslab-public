// The descriptions of the systems: every one can be read, its formulas can be drawn and its references exist.
#include "SystemLibraryArticle.hpp"
#include "SystemLibraryStore.hpp"
#include "dynsyslab_viewer/MathText.hpp"

#include <cwctype>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>

using namespace dsl::compute;

namespace {
void require(bool condition, const std::string& message) { if (!condition) throw std::runtime_error(message); }

std::string narrow(const std::wstring& text) {
    std::string out;
    for (const wchar_t c : text) out += c < 128 ? static_cast<char>(c) : '?';
    return out;
}

// Braces and \left ... \right are closed, and every command is one the drawing knows.
std::string formulaProblem(const std::wstring& tex) {
    static const std::set<std::wstring> structure{L"frac", L"sqrt", L"dot", L"ddot", L"quad", L"mathrm", L"mathbb", L"text", L"operatorname",
        L"sin", L"cos", L"tan", L"sinh", L"cosh", L"tanh", L"exp", L"ln", L"lim", L"min", L"max", L"left", L"right"};
    int braces = 0, fences = 0;
    for (std::size_t i = 0; i < tex.size(); ++i) {
        if (tex[i] == L'{') ++braces;
        if (tex[i] == L'}' && --braces < 0) return "a closing brace too many";
        if (tex[i] != L'\\') continue;
        auto end = ++i;
        while (end < tex.size() && std::iswalpha(tex[end])) ++end;
        const auto name = tex.substr(i, end - i);
        if (name.empty()) continue;   // \, and \{
        fences += name == L"left" ? 1 : name == L"right" ? -1 : 0;
        const auto parts = dsl::parseMathText(L"\\" + name);
        if (!structure.count(name) && (parts.empty() || parts.front().text == name)) return "unknown command " + narrow(name);
        i = end - 1;
    }
    return braces ? "an open brace" : fences ? "an open \\left" : "";
}

void format() {
    const auto article = systemLibraryArticle("# One\nA $x$ and\n*more* [@b], [@a], [@b].\n- item\nafter\n$$\ny = 1\nz = 2\n$$\n",
        "a|First|https://a\nb|Second, *J*|\n");
    require(article.problems.empty(), "a well formed description");
    require(article.formulas.size() == 2 && !article.formulas[0].display && article.formulas[1].display
        && article.formulas[1].tex == L"y = 1\nz = 2", "formulas in their order");
    require(article.citations == std::vector<std::string>{"b", "a"}, "citations are numbered as they appear");
    require(article.rtf.find(" and \\i more\\i0  [1], [2], [1].") != std::string::npos, "lines join into a paragraph");
    require(article.rtf.find("Second, \\i J\\i0 ") < article.rtf.find("First https://a"), "references follow their numbers");
    require(systemLibraryArticle("$x", "").problems.size() == 1 && systemLibraryArticle("[@q]", "").problems.size() == 1
        && systemLibraryArticle("$$\nx", "").problems.size() == 1, "mistakes are found");
}
// The library is data: an edited file is read again, with nothing rebuilt.
void hotReload() {
    namespace fs = std::filesystem;
    const auto folder = fs::temp_directory_path() / "dynsyslab-system-library-test";
    fs::remove_all(folder);
    fs::create_directories(folder);
    const auto write = [&](const char* name, const std::string& text) { std::ofstream(folder / name, std::ios::binary) << text; };
    write("library.json", R"({"schema": "dynsyslab.system-library/v1", "sections": [], "systems": []})");
    write("toy.md", "# First\nversion one\n");
    setSystemLibraryDirectory(folder);
    require(systemLibraryArticleText("toy").find("version one") != std::string::npos, "a description is read from its file");
    write("toy.md", "# First\nversion two, longer\n");
    require(systemLibraryArticleText("toy").find("version two") != std::string::npos, "an edited description is read again");
    require(systemLibraryNames() == std::vector<std::string>{"toy"}, "the described systems are the files");
    require(systemLibraryArticleText("../toy").empty(), "names stay inside the library");
    setSystemLibraryDirectory({});
    fs::remove_all(folder);
}
}  // namespace

int main() {
    try {
        format();
        std::size_t described = 0;
        std::set<std::string> cited;
        hotReload();
        setSystemLibraryDirectory(DYNSYSLAB_SYSTEM_LIBRARY_SOURCE);
        for (const auto& name : systemLibraryNames()) {
            const auto text = systemLibraryArticleText(name);
            ++described;
            const auto article = systemLibraryArticle(text, systemLibraryReferences());
            const std::string system(name);
            for (const auto& problem : article.problems) throw std::runtime_error(system + ": " + problem);
            require(!article.citations.empty(), system + ": references");
            require(!article.formulas.empty() && article.formulas.front().display, system + ": starts with its equations");
            require(text.find("\n# Derivation") != std::string_view::npos, system + ": a derivation");
            for (const auto& formula : article.formulas) {
                const auto problem = formulaProblem(formula.tex);
                require(problem.empty(), system + ": " + problem + " in " + narrow(formula.tex));
            }
            cited.insert(article.citations.begin(), article.citations.end());
        }
        require(described >= 38, "every built-in system is described");
        std::size_t listed = 0;
        for (const char c : systemLibraryReferences()) listed += c == '\n';
        require(listed == cited.size(), "every reference is cited");
        require(!systemLibraryArticleText("ising-2d").empty() && systemLibraryArticleText("unknown").empty(), "other spellings");
        std::cout << described << " descriptions, " << listed << " references: ok\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
