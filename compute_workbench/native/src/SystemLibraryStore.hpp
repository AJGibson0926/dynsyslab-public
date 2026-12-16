#pragma once

// The system library is data, not code: a folder holding <system>.md (a description), references.txt (the citations)
// and library.json (the sections and each system's class, schema dynsyslab.system-library/v1). The app reads a file
// when it shows it and reads it again whenever its time or size on disk changes, so an edited description appears the
// next time it is opened, with nothing rebuilt.
//
// The folder is found in this order:
//   1. resources/system-library.json beside the program: {"schema": "dynsyslab.system-library-source/v1",
//      "directory": "<folder>"}, which points an installed program at a live copy (the author's checkout);
//   2. resources/system-library beside the program (an install);
//   3. resources/system-library in the source checkout that contains the program (a build tree).

#include <filesystem>
#include <string>
#include <vector>

namespace dsl::compute {

std::filesystem::path systemLibraryDirectory();
// Use this folder instead of searching (tests and tools); an empty path restores the search.
void setSystemLibraryDirectory(std::filesystem::path directory);
// The contents of a file of the library, empty when it is missing.
std::string systemLibraryFile(const std::string& name);
// The systems with a description (the names of the .md files), sorted.
std::vector<std::string> systemLibraryNames();

}  // namespace dsl::compute
