// Compiler launcher for stream builds: runs `sccache cl.exe ...` and repairs the /showIncludes notes.
//
// Why: on a cache hit sccache replays the compiler's stdout as it was when the object was first built,
// possibly in ANOTHER worktree. Ninja records those "Note: including file:" paths as the object's header
// dependencies, so after a hit it watches the other worktree's headers: an edit here rebuilds nothing
// (a stale object), an edit there rebuilds this tree for no reason. SCCACHE_BASEDIRS only normalises the
// hash, not the replayed text. This launcher rewrites each noted path that lies in a sibling worktree (or
// the main checkout) to the same relative path in THIS worktree, when that file exists.
// See docs/BUILD_SPEED.md.
//
// Usage: dsl-cc-launcher SOURCE_ROOT COMMAND...   (CMake appends the compiler and its arguments)
#define WIN32_LEAN_AND_MEAN
#include <windows.h>

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <string>
#include <vector>

namespace {

std::string lower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

std::string slashes(std::string s) {
    std::replace(s.begin(), s.end(), '/', '\\');
    return s;
}

bool exists(const std::string& path) { return GetFileAttributesA(path.c_str()) != INVALID_FILE_ATTRIBUTES; }

// The main checkout: the part of the source root before "\.claude\worktrees\", else the root itself.
std::string mainRoot(const std::string& root) {
    const std::string key = "\\.claude\\worktrees\\";
    const auto at = lower(root).find(key);
    return at == std::string::npos ? root : root.substr(0, at);
}

// Rewrites one include path; returns it unchanged unless it lies in another worktree or the main checkout
// and the same relative file exists under `root`.
std::string remap(const std::string& path, const std::string& root, const std::string& main) {
    const std::string p = slashes(path), lp = lower(p), lroot = lower(root);
    if (lp.compare(0, lroot.size(), lroot) == 0) return path;  // already ours
    const std::string wtKey = lower(main) + "\\.claude\\worktrees\\";
    std::string rel;
    if (lp.compare(0, wtKey.size(), wtKey) == 0) {
        const auto slash = p.find('\\', wtKey.size());
        if (slash == std::string::npos) return path;
        rel = p.substr(slash + 1);
    } else if (lp.compare(0, main.size() + 1, lower(main) + "\\") == 0) {
        rel = p.substr(main.size() + 1);
    } else {
        return path;  // system, vcpkg or other: untouched
    }
    const std::string ours = root + "\\" + rel;
    return exists(ours) ? ours : path;
}

std::string rewriteLine(const std::string& line, const std::string& root, const std::string& main) {
    static const std::string note = "Note: including file:";
    if (line.compare(0, note.size(), note) != 0) return line;
    std::size_t i = note.size();
    while (i < line.size() && line[i] == ' ') ++i;
    std::size_t end = line.size();
    while (end > i && (line[end - 1] == '\r' || line[end - 1] == '\n')) --end;
    return line.substr(0, i) + remap(line.substr(i, end - i), root, main) + line.substr(end);
}

std::string quote(const std::string& a) {
    if (!a.empty() && a.find_first_of(" \t\"") == std::string::npos) return a;
    std::string out = "\"";
    std::size_t backslashes = 0;
    for (char c : a) {
        if (c == '\\') { ++backslashes; continue; }
        if (c == '"') { out.append(backslashes * 2 + 1, '\\'); out += '"'; }
        else { out.append(backslashes, '\\'); out += c; }
        backslashes = 0;
    }
    out.append(backslashes * 2, '\\');
    return out + "\"";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) { std::fprintf(stderr, "usage: dsl-cc-launcher SOURCE_ROOT COMMAND...\n"); return 2; }
    const std::string root = slashes(argv[1]);
    const std::string main = mainRoot(root);
    std::string cmd;
    for (int i = 2; i < argc; ++i) cmd += (i > 2 ? " " : "") + quote(argv[i]);

    SECURITY_ATTRIBUTES sa{sizeof sa, nullptr, TRUE};
    HANDLE rd = nullptr, wr = nullptr;
    if (!CreatePipe(&rd, &wr, &sa, 1 << 20)) return 3;
    SetHandleInformation(rd, HANDLE_FLAG_INHERIT, 0);
    STARTUPINFOA si{};
    si.cb = sizeof si;
    si.dwFlags = STARTF_USESTDHANDLES;
    si.hStdInput = GetStdHandle(STD_INPUT_HANDLE);
    si.hStdOutput = wr;
    si.hStdError = GetStdHandle(STD_ERROR_HANDLE);
    PROCESS_INFORMATION pi{};
    std::vector<char> buf(cmd.begin(), cmd.end());
    buf.push_back('\0');
    if (!CreateProcessA(nullptr, buf.data(), nullptr, nullptr, TRUE, 0, nullptr, nullptr, &si, &pi)) {
        std::fprintf(stderr, "dsl-cc-launcher: cannot start %s\n", cmd.c_str());
        return 4;
    }
    CloseHandle(wr);
    HANDLE out = GetStdHandle(STD_OUTPUT_HANDLE);
    auto flush = [&](const std::string& s) {
        DWORD done = 0;
        for (std::size_t at = 0; at < s.size(); at += done)
            if (!WriteFile(out, s.data() + at, static_cast<DWORD>(s.size() - at), &done, nullptr)) break;
    };
    std::string pending, chunk(1 << 16, '\0');
    DWORD got = 0;
    while (ReadFile(rd, chunk.data(), static_cast<DWORD>(chunk.size()), &got, nullptr) && got > 0) {
        pending.append(chunk.data(), got);
        std::string ready;
        for (std::size_t nl; (nl = pending.find('\n')) != std::string::npos; pending.erase(0, nl + 1))
            ready += rewriteLine(pending.substr(0, nl + 1), root, main);
        flush(ready);
    }
    flush(rewriteLine(pending, root, main));
    WaitForSingleObject(pi.hProcess, INFINITE);
    DWORD code = 1;
    GetExitCodeProcess(pi.hProcess, &code);
    CloseHandle(pi.hProcess);
    CloseHandle(pi.hThread);
    return static_cast<int>(code);
}
