// Remote-worker protocol pieces (docs/architecture/REMOTE_WORKERS.md): HTTP/1.1 framing, the token
// file and its check, bundle digest verification, and refusal of a mismatched build or protocol.
#include "RemoteHttp.hpp"
#include "RemoteSupport.hpp"

#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/workflow/Remote.hpp>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

namespace fs = std::filesystem;
namespace json = dynsyslab::workflow::json;
namespace remote = dynsyslab::workflow::remote;
using namespace dynsyslab::workflow;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

template <class Function>
int statusOf(Function&& function) {
    try { function(); } catch (const remote::HttpError& error) { return error.status(); }
    return 0;
}

void writeFile(const fs::path& path, const std::string& text) {
    fs::create_directories(path.parent_path());
    std::ofstream(path, std::ios::binary) << text;
}

void framing() {
    const std::string message = "POST /v1/lease HTTP/1.1\r\nHost: a:1\r\nContent-Length: 4\r\nX-Thing:  v \r\n\r\nbody";
    const auto end = remote::headEnd(message);
    require(end == message.size() - 4, "head end");
    const auto head = remote::parseHead(message.substr(0, end));
    require(head.startLine == "POST /v1/lease HTTP/1.1" && head.headers.at("x-thing") == "v", "header names lower case, values trimmed");
    require(remote::contentLength(head, 100) == 4, "content length");
    require(remote::headEnd("GET / HTTP/1.1\r\nHost: a\r\n") == std::string::npos, "incomplete head");
    require(statusOf([&] { (void)remote::contentLength(head, 3); }) == 413, "oversize body refused");
    require(statusOf([] { (void)remote::contentLength(remote::parseHead("POST / HTTP/1.1\r\nTransfer-Encoding: chunked\r\n\r\n"), 9); }) == 501,
            "chunked refused");
    require(statusOf([] { (void)remote::contentLength(remote::parseHead("POST / HTTP/1.1\r\nContent-Length: -1\r\n\r\n"), 9); }) == 400,
            "negative length refused");
    require(statusOf([] { (void)remote::parseHead("POST / HTTP/1.1\r\nContent-Length: 1\r\ncontent-length: 2\r\n\r\n"); }) == 400,
            "repeated length refused");
    require(statusOf([] { (void)remote::parseHead("POST / HTTP/1.1\r\nbad line\r\n\r\n"); }) == 400, "malformed header refused");
    remote::HttpRequest request;
    request.target = "/v1/hello";
    request.headers["x-a"] = "1";
    request.body = "{}";
    const auto text = remote::requestHead(request, "h:2");
    require(text.find("Content-Length: 2\r\n") != std::string::npos && text.find("Connection: close") != std::string::npos,
            "request head framing");
    const auto endpoint = remote::parseEndpoint("archive-host:9000", 8765);
    require(endpoint.host == "archive-host" && endpoint.port == 9000, "host:port");
    require(remote::parseEndpoint("100.64.10.20", 8765).port == 8765, "default port");
    require(remote::parseEndpoint("http://[::1]:7/", 1).host == "::1", "IPv6 literal");

    // A live round trip, with a body over the server's limit refused.
    remote::HttpServerOptions options;
    options.maxBodyBytes = 1024;
    remote::HttpServer server({"127.0.0.1", 0}, [](const remote::HttpRequest& in) {
        return remote::HttpResponse{200, {{"x-echo", in.header("X-A")}}, in.method + " " + in.target + " " + in.body, {}};
    }, options);
    const auto response = remote::httpRequest({"127.0.0.1", server.port()}, request);
    require(response.status == 200 && response.body == "POST /v1/hello {}" && response.header("x-echo") == "1", "round trip");
    request.body.assign(2048, 'x');
    for (int i = 0; i < 40; ++i)   // every time: a reset on closing used to destroy the reply in one case of three
        require(remote::httpRequest({"127.0.0.1", server.port()}, request).status == 413, "server refuses an oversize body");
    server.stop();
    bool unreachable = false;
    try { (void)remote::httpRequest({"127.0.0.1", server.port()}, request, {2.0, 2.0, 1 << 20}); }
    catch (const remote::HttpConnectionError&) { unreachable = true; }
    require(unreachable, "a stopped server is a connection error");
    std::cout << "framing\n";
}

void tokens(const fs::path& folder) {
    const auto file = folder / "token.txt";
    const auto created = newRemoteToken(file);
    require(created.at("created").boolean(), "created");
    const auto token = readRemoteToken(file);
    require(token.size() == 64 && token.find_first_not_of("0123456789abcdef") == std::string::npos, "64 hex characters");
    require(json::dump(created).find(token) == std::string::npos, "the result never shows the token");
    bool refused = false;
    try { (void)newRemoteToken(file); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "an existing token file is not replaced");
    require(readRemoteToken(newRemoteToken(file, true).at("path").string()) != token, "--force writes a new token");
    writeFile(folder / "short.txt", "abc\n");
    refused = false;
    try { (void)readRemoteToken(folder / "short.txt"); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "a short token is refused");
    require(remoteTokenMatches(token, token) && !remoteTokenMatches(token, token.substr(1))
            && !remoteTokenMatches(token, token + "x") && !remoteTokenMatches("", ""), "token comparison");
    std::cout << "tokens\n";
}

void bundles(const fs::path& folder) {
    const auto bin = folder / "bin";
    writeFile(bin / "dynsyslab-cli.exe", "cli");
    writeFile(bin / "dynsyslab_core.dll", "core");
    writeFile(bin / "plugins" / "a.dll", "plugin");
    writeFile(bin / "something_tests.exe", "excluded");
    writeFile(bin / "symbols.pdb", "excluded");
    const auto files = remote::bundleFiles(bin);
    require(files.size() == 3, "tests and symbols are left out of a bundle");
    const auto zip = createRemoteBundle(bin, folder / "bundle.zip");
    const auto sha = zip.at("sha256").string();
    require(sha == dynsyslab::core::sha256File(folder / "bundle.zip"), "bundle digest");
    require(verifyRemoteBundle(folder / "bundle.zip", sha).at("ok").boolean(), "bundle verifies");
    const auto wrong = verifyRemoteBundle(folder / "bundle.zip", std::string(64, '0'));
    require(!wrong.at("ok").boolean() && wrong.at("problems").array().size() == 1, "a wrong digest is reported");
    // An unpacked folder against its manifest.
    const auto unpacked = folder / "unpacked";
    json::Value::Array listed;
    for (const auto& relative : files) {
        writeFile(unpacked / relative, remote::readBytes(bin / relative));
        listed.emplace_back(json::Value::Object{{"path", relative.generic_u8string()},
            {"sha256", dynsyslab::core::sha256File(bin / relative)}});
    }
    remote::writeJsonAtomic(unpacked / "bundle-manifest.json", json::Value::Object{{"files", json::Value(listed)}});
    require(verifyRemoteBundle(unpacked).at("ok").boolean(), "unpacked folder verifies");
    require(localRemoteBuild(unpacked).digest == localRemoteBuild(bin).digest, "same binaries, same build digest");
    writeFile(unpacked / "dynsyslab_core.dll", "tampered");
    require(!verifyRemoteBundle(unpacked).at("ok").boolean(), "a changed file is found");
    require(localRemoteBuild(unpacked).digest != localRemoteBuild(bin).digest, "changed binaries change the digest");
    std::cout << "bundles\n";
}

void refusals(const fs::path& folder) {
    auto build = localRemoteBuild(folder / "bin");
    require(remoteBuildMismatch(build, build).empty(), "same build accepted");
    auto other = build;
    other.version = "0.0.1";
    require(remoteBuildMismatch(build, other).find("version") == 0, "version refused");
    other = build;
    other.digest = std::string(64, 'f');
    require(remoteBuildMismatch(build, other).find("binaries differ") == 0, "binaries refused");

    const auto root = folder / "root";
    fs::create_directories(root);
    (void)newRemoteToken(folder / "coordinator-token.txt");
    RemoteCoordinatorOptions options;
    options.archiveRoot = root;
    options.listen = "127.0.0.1:0";
    options.tokenFile = folder / "coordinator-token.txt";
    options.binDir = folder / "bin";
    options.stewardSeconds = 0;
    RemoteCoordinator coordinator(options);
    const remote::HttpEndpoint endpoint{"127.0.0.1", coordinator.port()};
    const auto hello = [&](const std::string& token, const RemoteBuild& offered, double protocol) {
        remote::HttpRequest request;
        request.target = "/v1/hello";
        request.headers["x-dynsyslab-token"] = token;
        request.body = json::dump(json::Value::Object{{"protocol", protocol}, {"host", "pc"}, {"build", offered.toJson()}});
        return remote::httpRequest(endpoint, request);
    };
    const auto token = readRemoteToken(options.tokenFile);
    require(hello(token, build, kRemoteProtocolVersion).status == 200, "matching hello accepted");
    const auto badToken = hello(std::string(64, 'a'), build, kRemoteProtocolVersion);
    require(badToken.status == 401 && badToken.body.find(token) == std::string::npos, "wrong token refused");
    other = build;
    other.commit = "0123456789abcdef";
    const auto mismatch = hello(token, other, kRemoteProtocolVersion);
    require(mismatch.status == 409 && mismatch.body.find("bootstrap") != std::string::npos, "build mismatch refused with the remedy");
    require(hello(token, build, kRemoteProtocolVersion + 1).status == 409, "protocol mismatch refused");
    (void)setRemoteHostPolicy(root, "pc", "revoked");
    require(hello(token, build, kRemoteProtocolVersion).status == 403, "revoked host refused");
    (void)setRemoteHostPolicy(root, "pc", "active");
    coordinator.stop();
    require(remoteCoordinatorStatus(root).at("state").string() == "stopped", "status file says stopped");
    std::cout << "refusals\n";
}

}  // namespace

int main() {
    try {
        const auto folder = fs::temp_directory_path() / "dynsyslab-remote-protocol-tests";
        std::error_code ignored;
        fs::remove_all(folder, ignored);
        fs::create_directories(folder);
        framing();
        tokens(folder);
        bundles(folder);
        refusals(folder);
        fs::remove_all(folder, ignored);
        std::cout << "remote protocol tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "FAILED: " << error.what() << '\n';
        return 1;
    }
}
