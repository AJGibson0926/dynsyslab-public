#pragma once
// Minimal HTTP/1.1 over TCP sockets for remote workers (docs/architecture/REMOTE_WORKERS.md):
// Content-Length bodies only, one request per connection (Connection: close), no TLS; the link is
// the user's private tailnet. Isolated behind these few functions so it can be replaced by a full
// HTTP library. Framing follows RFC 9112 (HTTP/1.1 message syntax).

#include <atomic>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>

namespace dynsyslab::workflow::remote {

struct HttpRequest {
    std::string method{"POST"};
    std::string target{"/"};
    std::map<std::string, std::string> headers;  // names in lower case
    std::string body;
    std::string peer;                            // server side: the client's address
    [[nodiscard]] std::string header(const std::string& name) const;
};

struct HttpResponse {
    int status{200};
    std::map<std::string, std::string> headers;  // names in lower case
    std::string body;
    std::filesystem::path bodyFile;              // server side: stream this file instead of body
    [[nodiscard]] std::string header(const std::string& name) const;
};

// A protocol violation; status is the HTTP status the server answers with.
class HttpError : public std::runtime_error {
public:
    HttpError(int status, const std::string& message) : std::runtime_error(message), status_(status) {}
    [[nodiscard]] int status() const { return status_; }
private:
    int status_;
};

// The peer could not be reached or the connection broke: the caller may retry later.
class HttpConnectionError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

// Framing, exposed for tests.
struct HttpHead {
    std::string startLine;
    std::map<std::string, std::string> headers;  // lower-case names
};
[[nodiscard]] std::string reasonPhrase(int status);
// Offset just past the blank line ending the head, or npos while incomplete.
[[nodiscard]] std::size_t headEnd(const std::string& buffer);
[[nodiscard]] HttpHead parseHead(const std::string& head);
// Content-Length of a head; 0 when absent. Throws HttpError 411/413/501 for chunked, oversize or bad.
[[nodiscard]] std::uint64_t contentLength(const HttpHead& head, std::uint64_t maximum);
[[nodiscard]] std::string requestHead(const HttpRequest& request, const std::string& host);
[[nodiscard]] std::string responseHead(const HttpResponse& response, std::uint64_t length);

struct HttpEndpoint {
    std::string host;
    std::uint16_t port{};
};
// "host:port", "host" (defaultPort) or "[v6]:port".
[[nodiscard]] HttpEndpoint parseEndpoint(const std::string& text, std::uint16_t defaultPort);

using HttpHandler = std::function<HttpResponse(const HttpRequest&)>;

struct HttpServerOptions {
    std::uint64_t maxBodyBytes{1ull << 30};
    std::size_t maxConnections{32};
    double ioTimeoutSeconds{120.0};
};

// Listens on one address only (never a wildcard unless asked for one) and answers each connection on
// its own thread. Handler exceptions become 500 responses without detail.
class HttpServer {
public:
    HttpServer(const HttpEndpoint& listen, HttpHandler handler, HttpServerOptions options = {});
    ~HttpServer();
    HttpServer(const HttpServer&) = delete;
    HttpServer& operator=(const HttpServer&) = delete;
    [[nodiscard]] std::uint16_t port() const;  // the bound port (useful with port 0)
    void stop();                                // stops accepting and waits for open connections

    struct State;
private:
    std::shared_ptr<State> state_;
};

struct HttpClientOptions {
    double connectTimeoutSeconds{10.0};
    double ioTimeoutSeconds{300.0};
    std::uint64_t maxBodyBytes{1ull << 31};
};

// One request on a fresh connection. Throws HttpConnectionError when the peer is unreachable or the
// connection breaks, HttpError on a malformed response. Any status is returned.
[[nodiscard]] HttpResponse httpRequest(const HttpEndpoint& endpoint, const HttpRequest& request,
                                       const HttpClientOptions& options = {});

}  // namespace dynsyslab::workflow::remote
