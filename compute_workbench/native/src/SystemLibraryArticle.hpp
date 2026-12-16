#pragma once

// The descriptions of the systems in the library. Each is a text file, resources/system-library/<system>.md, read at
// run time (SystemLibraryStore.hpp):
//   # Heading          a section                 $...$           a formula in the line, in TeX
//   - item             a list entry              $$ lines $$     displayed equations, one per line
//   *words*            italic                    [@key]          a citation from references.txt
// Lines that follow each other form one paragraph. The list of references is added at the end.

#include <string>
#include <string_view>
#include <vector>

namespace dsl::compute {

// The description of a system as it is on disk now, empty when it has none.
std::string systemLibraryArticleText(std::string_view identifier);
// One reference per line: key|text|address.
std::string systemLibraryReferences();

struct SystemLibraryFormula { std::wstring tex; bool display = false; };

// A formula is written as this private character in the text, in the order of `formulas`.
constexpr wchar_t kFormulaPlaceholder = L'\uE000';

struct SystemLibraryArticle {
    std::string rtf;
    std::vector<SystemLibraryFormula> formulas;
    std::vector<std::string> citations;          // in the order of their numbers
    std::vector<std::string> problems;           // unknown citations and unfinished formulas
};
SystemLibraryArticle systemLibraryArticle(std::string_view text, std::string_view references);

void appendRtfText(std::string& rtf, std::string_view utf8);

}  // namespace dsl::compute
