// Minimal HTTP/1.1 (RFC 9112 framing) over Winsock or POSIX sockets. See RemoteHttp.hpp.
#include "RemoteHttp.hpp"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <condition_variable>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <mutex>
#include <thread>
#include <vector>

#ifdef _WIN32
#include <winsock2.h>
#include <ws2tcpip.h>
using SocketHandle = SOCKET;
constexpr SocketHandle kNoSocket = INVALID_SOCKET;
#else
#include <arpa/inet.h>
#include <fcntl.h>
#include <netdb.h>
#include <netinet/in.h>
#include <sys/select.h>
#include <sys/socket.h>
#include <unistd.h>
using SocketHandle = int;
constexpr SocketHandle kNoSocket = -1;
#endif

namespace dynsyslab::workflow::remote {
namespace {

std::string lower(std::string text) {
    for (auto& item : text) item = static_cast<char>(std::tolower(static_cast<unsigned char>(item)));
    return text;
}

std::string trim(const std::string& text) {
    const auto first = text.find_first_not_of(" \t");
    if (first == std::string::npos) return {};
    return text.substr(first, text.find_last_not_of(" \t") - first + 1);
}

void startSockets() {
#ifdef _WIN32
    static const bool started = [] { WSADATA data; return WSAStartup(MAKEWORD(2, 2), &data) == 0; }();
    if (!started) throw HttpConnectionError("Winsock could not be started");
#endif
}

void closeSocket(SocketHandle handle) {
    if (handle == kNoSocket) return;
#ifdef _WIN32
    closesocket(handle);
#else
    ::close(handle);
#endif
}

struct Socket {
    SocketHandle handle{kNoSocket};
    explicit Socket(SocketHandle value = kNoSocket) : handle(value) {}
    ~Socket() { closeSocket(handle); }
    Socket(const Socket&) = delete;
    Socket& operator=(const Socket&) = delete;
};

void setTimeouts(SocketHandle handle, double seconds) {
#ifdef _WIN32
    const DWORD value = static_cast<DWORD>(seconds * 1000.0);
    setsockopt(handle, SOL_SOCKET, SO_RCVTIMEO, reinterpret_cast<const char*>(&value), sizeof(value));
    setsockopt(handle, SOL_SOCKET, SO_SNDTIMEO, reinterpret_cast<const char*>(&value), sizeof(value));
#else
    timeval value{static_cast<long>(seconds), static_cast<long>((seconds - static_cast<long>(seconds)) * 1e6)};
    setsockopt(handle, SOL_SOCKET, SO_RCVTIMEO, &value, sizeof(value));
    setsockopt(handle, SOL_SOCKET, SO_SNDTIMEO, &value, sizeof(value));
#endif
}

void sendAll(SocketHandle handle, const char* data, std::size_t size) {
    while (size) {
        const int chunk = static_cast<int>(std::min<std::size_t>(size, 1 << 20));
        const auto sent = ::send(handle, data, chunk, 0);
        if (sent <= 0) throw HttpConnectionError("connection lost while sending");
        data += sent;
        size -= static_cast<std::size_t>(sent);
    }
}

// Reads a head and its Content-Length body. `buffer` may already hold bytes.
std::pair<HttpHead, std::string> readMessage(SocketHandle handle, std::uint64_t maxBody) {
    std::string buffer;
    char block[65536];
    std::size_t end = std::string::npos;
    while ((end = headEnd(buffer)) == std::string::npos) {
        if (buffer.size() > 65536) throw HttpError(431, "request head too large");
        const auto got = ::recv(handle, block, sizeof(block), 0);
        if (got <= 0) throw HttpConnectionError("connection closed before the message head");
        buffer.append(block, static_cast<std::size_t>(got));
    }
    auto head = parseHead(buffer.substr(0, end));
    const auto length = contentLength(head, maxBody);
    std::string body = buffer.substr(end);
    if (body.size() > length) body.resize(static_cast<std::size_t>(length));
    body.reserve(static_cast<std::size_t>(length));
    while (body.size() < length) {
        const auto want = static_cast<int>(std::min<std::uint64_t>(sizeof(block), length - body.size()));
        const auto got = ::recv(handle, block, want, 0);
        if (got <= 0) throw HttpConnectionError("connection closed inside the message body");
        body.append(block, static_cast<std::size_t>(got));
    }
    return {std::move(head), std::move(body)};
}

// Ends a connection whose request was not read to its end. Closing it with bytes unread resets it, and the reset can destroy the
// reply before the other side has read it; so stop sending, then read what still comes, within bounds (RFC 9112, 9.6).
void closeAfterReply(SocketHandle handle) {
#ifdef _WIN32
    ::shutdown(handle, SD_SEND);
#else
    ::shutdown(handle, SHUT_WR);
#endif
    setTimeouts(handle, 1.0);
    const auto until = std::chrono::steady_clock::now() + std::chrono::seconds(5);
    std::vector<char> block(65536);
    while (std::chrono::steady_clock::now() < until && ::recv(handle, block.data(), static_cast<int>(block.size()), 0) > 0) {}
}

addrinfo* resolve(const HttpEndpoint& endpoint, bool passive) {
    addrinfo hints{};
    hints.ai_family = AF_UNSPEC;
    hints.ai_socktype = SOCK_STREAM;
    hints.ai_flags = passive ? AI_PASSIVE : 0;
    addrinfo* result = nullptr;
    const auto port = std::to_string(endpoint.port);
    if (getaddrinfo(endpoint.host.empty() ? nullptr : endpoint.host.c_str(), port.c_str(), &hints, &result) != 0
        || !result)
        throw HttpConnectionError("cannot resolve " + endpoint.host);
    return result;
}

void writeResponse(SocketHandle handle, HttpResponse response) {
    std::uint64_t length = response.body.size();
    std::ifstream file;
    if (!response.bodyFile.empty()) {
        file.open(response.bodyFile, std::ios::binary);
        if (!file) { response = HttpResponse{404, {}, "{\"error\":\"not found\"}", {}}; length = response.body.size(); }
        else length = static_cast<std::uint64_t>(std::filesystem::file_size(response.bodyFile));
    }
    const auto head = responseHead(response, length);
    sendAll(handle, head.data(), head.size());
    if (!file.is_open()) { sendAll(handle, response.body.data(), response.body.size()); return; }
    std::vector<char> block(1 << 20);
    while (file) {
        file.read(block.data(), static_cast<std::streamsize>(block.size()));
        if (file.gcount() > 0) sendAll(handle, block.data(), static_cast<std::size_t>(file.gcount()));
    }
}

std::string peerName(const sockaddr_storage& address) {
    char text[INET6_ADDRSTRLEN] = {};
    if (address.ss_family == AF_INET)
        inet_ntop(AF_INET, &reinterpret_cast<const sockaddr_in&>(address).sin_addr, text, sizeof(text));
    else if (address.ss_family == AF_INET6)
        inet_ntop(AF_INET6, &reinterpret_cast<const sockaddr_in6&>(address).sin6_addr, text, sizeof(text));
    return text;
}

}  // namespace

std::string HttpRequest::header(const std::string& name) const {
    const auto found = headers.find(lower(name));
    return found == headers.end() ? std::string{} : found->second;
}

std::string HttpResponse::header(const std::string& name) const {
    const auto found = headers.find(lower(name));
    return found == headers.end() ? std::string{} : found->second;
}

std::string reasonPhrase(int status) {
    switch (status) {
    case 200: return "OK"; case 400: return "Bad Request"; case 401: return "Unauthorized";
    case 403: return "Forbidden"; case 404: return "Not Found"; case 409: return "Conflict";
    case 411: return "Length Required"; case 413: return "Content Too Large"; case 422: return "Unprocessable Content";
    case 431: return "Request Header Fields Too Large"; case 501: return "Not Implemented";
    case 503: return "Service Unavailable"; default: return status < 500 ? "Client Error" : "Server Error";
    }
}

std::size_t headEnd(const std::string& buffer) {
    const auto at = buffer.find("\r\n\r\n");
    return at == std::string::npos ? std::string::npos : at + 4;
}

HttpHead parseHead(const std::string& head) {
    HttpHead result;
    std::size_t at = head.find("\r\n");
    if (at == std::string::npos || at == 0) throw HttpError(400, "malformed start line");
    result.startLine = head.substr(0, at);
    at += 2;
    while (at < head.size()) {
        const auto end = head.find("\r\n", at);
        const auto line = head.substr(at, end == std::string::npos ? std::string::npos : end - at);
        at = end == std::string::npos ? head.size() : end + 2;
        if (line.empty()) break;
        const auto colon = line.find(':');
        if (colon == std::string::npos || colon == 0 || line.find_first_of(" \t") < colon)
            throw HttpError(400, "malformed header line");
        const auto name = lower(line.substr(0, colon));
        if (result.headers.count(name) && name == "content-length")
            throw HttpError(400, "repeated Content-Length");
        result.headers[name] = trim(line.substr(colon + 1));
    }
    return result;
}

std::uint64_t contentLength(const HttpHead& head, std::uint64_t maximum) {
    if (head.headers.count("transfer-encoding")) throw HttpError(501, "only Content-Length bodies are supported");
    const auto found = head.headers.find("content-length");
    if (found == head.headers.end()) return 0;
    const auto& text = found->second;
    if (text.empty() || text.size() > 19 || !std::all_of(text.begin(), text.end(), [](char c) { return c >= '0' && c <= '9'; }))
        throw HttpError(400, "invalid Content-Length");
    const auto value = std::stoull(text);
    if (value > maximum) throw HttpError(413, "body too large");
    return value;
}

std::string requestHead(const HttpRequest& request, const std::string& host) {
    std::string text = request.method + " " + request.target + " HTTP/1.1\r\nHost: " + host + "\r\n";
    for (const auto& [name, value] : request.headers)
        if (name != "host" && name != "content-length" && name != "connection") text += name + ": " + value + "\r\n";
    return text + "Content-Length: " + std::to_string(request.body.size()) + "\r\nConnection: close\r\n\r\n";
}

std::string responseHead(const HttpResponse& response, std::uint64_t length) {
    std::string text = "HTTP/1.1 " + std::to_string(response.status) + " " + reasonPhrase(response.status) + "\r\n";
    auto headers = response.headers;
    if (!headers.count("content-type")) headers["content-type"] = "application/json";
    for (const auto& [name, value] : headers)
        if (name != "content-length" && name != "connection") text += name + ": " + value + "\r\n";
    return text + "Content-Length: " + std::to_string(length) + "\r\nConnection: close\r\n\r\n";
}

HttpEndpoint parseEndpoint(const std::string& text, std::uint16_t defaultPort) {
    HttpEndpoint result;
    std::string rest = text;
    if (const auto scheme = rest.find("://"); scheme != std::string::npos) rest = rest.substr(scheme + 3);
    if (!rest.empty() && rest.back() == '/') rest.pop_back();
    std::string port;
    if (!rest.empty() && rest.front() == '[') {
        const auto close = rest.find(']');
        if (close == std::string::npos) throw std::invalid_argument("malformed address " + text);
        result.host = rest.substr(1, close - 1);
        if (close + 1 < rest.size() && rest[close + 1] == ':') port = rest.substr(close + 2);
    } else if (const auto colon = rest.rfind(':'); colon != std::string::npos && rest.find(':') == colon) {
        result.host = rest.substr(0, colon);
        port = rest.substr(colon + 1);
    } else result.host = rest;
    if (result.host.empty()) throw std::invalid_argument("address " + text + " names no host");
    const long value = port.empty() ? defaultPort : std::stol(port);
    if (value < 0 || value > 65535) throw std::invalid_argument("port out of range in " + text);
    result.port = static_cast<std::uint16_t>(value);
    return result;
}

struct HttpServer::State {
    HttpHandler handler;
    HttpServerOptions options;
    SocketHandle listener{kNoSocket};
    std::uint16_t port{};
    std::atomic<bool> stopping{false};
    std::mutex lock;
    std::condition_variable idle;
    std::size_t open{};
    std::thread acceptor;
};

namespace {

void serveConnection(const std::shared_ptr<HttpServer::State>& state, SocketHandle handle, std::string peer) {
    Socket socket(handle);
    setTimeouts(handle, state->options.ioTimeoutSeconds);
    HttpResponse response;
    bool unread = true;
    try {
        auto [head, body] = readMessage(handle, state->options.maxBodyBytes);
        unread = false;
        HttpRequest request;
        const auto first = head.startLine.find(' '), second = head.startLine.rfind(' ');
        if (first == std::string::npos || second == first || head.startLine.compare(second + 1, 5, "HTTP/") != 0)
            throw HttpError(400, "malformed request line");
        request.method = head.startLine.substr(0, first);
        request.target = head.startLine.substr(first + 1, second - first - 1);
        request.headers = std::move(head.headers);
        request.body = std::move(body);
        request.peer = std::move(peer);
        response = state->handler(request);
    } catch (const HttpError& error) {
        response = {error.status(), {}, std::string("{\"error\":\"") + error.what() + "\"}", {}};
    } catch (const HttpConnectionError&) {
        return;
    } catch (const std::exception&) {
        response = {500, {}, "{\"error\":\"internal error\"}", {}};
    }
    try {
        writeResponse(handle, std::move(response));
        if (unread) closeAfterReply(handle);
    } catch (const std::exception&) {}
}

}  // namespace

HttpServer::HttpServer(const HttpEndpoint& listen, HttpHandler handler, HttpServerOptions options)
    : state_(std::make_shared<State>()) {
    startSockets();
    state_->handler = std::move(handler);
    state_->options = options;
    addrinfo* addresses = resolve(listen, true);
    std::string failure = "cannot listen on " + listen.host + ":" + std::to_string(listen.port);
    for (auto* item = addresses; item; item = item->ai_next) {
        const auto handle = ::socket(item->ai_family, item->ai_socktype, item->ai_protocol);
        if (handle == kNoSocket) continue;
#ifdef _WIN32
        BOOL exclusive = TRUE;  // no other process may bind the same port
        setsockopt(handle, SOL_SOCKET, SO_EXCLUSIVEADDRUSE, reinterpret_cast<const char*>(&exclusive), sizeof(exclusive));
#else
        int reuse = 1;
        setsockopt(handle, SOL_SOCKET, SO_REUSEADDR, &reuse, sizeof(reuse));
#endif
        if (::bind(handle, item->ai_addr, static_cast<int>(item->ai_addrlen)) == 0 && ::listen(handle, 16) == 0) {
            state_->listener = handle;
            break;
        }
        closeSocket(handle);
    }
    freeaddrinfo(addresses);
    if (state_->listener == kNoSocket) throw HttpConnectionError(failure + " (address not on this machine, or port in use)");
    sockaddr_storage bound{};
    socklen_t size = sizeof(bound);
    getsockname(state_->listener, reinterpret_cast<sockaddr*>(&bound), &size);
    state_->port = ntohs(bound.ss_family == AF_INET6 ? reinterpret_cast<sockaddr_in6&>(bound).sin6_port
                                                     : reinterpret_cast<sockaddr_in&>(bound).sin_port);
    auto state = state_;
    state_->acceptor = std::thread([state] {
        while (!state->stopping) {
            fd_set readable;
            FD_ZERO(&readable);
            FD_SET(state->listener, &readable);
            timeval wait{0, 250000};
            if (::select(static_cast<int>(state->listener + 1), &readable, nullptr, nullptr, &wait) <= 0) continue;
            sockaddr_storage peer{};
            socklen_t length = sizeof(peer);
            const auto client = ::accept(state->listener, reinterpret_cast<sockaddr*>(&peer), &length);
            if (client == kNoSocket) continue;
            {
                std::lock_guard<std::mutex> guard(state->lock);
                if (state->open >= state->options.maxConnections) {
                    try { writeResponse(client, {503, {}, "{\"error\":\"busy\"}", {}}); } catch (...) {}
                    closeSocket(client);
                    continue;
                }
                ++state->open;
            }
            std::thread([state, client, name = peerName(peer)] {
                serveConnection(state, client, name);
                std::lock_guard<std::mutex> guard(state->lock);
                --state->open;
                state->idle.notify_all();
            }).detach();
        }
    });
}

HttpServer::~HttpServer() { stop(); }

std::uint16_t HttpServer::port() const { return state_->port; }

void HttpServer::stop() {
    if (!state_ || state_->stopping.exchange(true)) return;
    if (state_->acceptor.joinable()) state_->acceptor.join();
    closeSocket(state_->listener);
    state_->listener = kNoSocket;
    std::unique_lock<std::mutex> guard(state_->lock);
    state_->idle.wait_for(guard, std::chrono::seconds(30), [&] { return state_->open == 0; });
}

HttpResponse httpRequest(const HttpEndpoint& endpoint, const HttpRequest& request, const HttpClientOptions& options) {
    startSockets();
    addrinfo* addresses = resolve(endpoint, false);
    Socket socket;
    for (auto* item = addresses; item && socket.handle == kNoSocket; item = item->ai_next) {
        const auto handle = ::socket(item->ai_family, item->ai_socktype, item->ai_protocol);
        if (handle == kNoSocket) continue;
        // Non-blocking connect bounded by connectTimeoutSeconds.
#ifdef _WIN32
        u_long mode = 1;
        ioctlsocket(handle, FIONBIO, &mode);
#else
        const int flags = fcntl(handle, F_GETFL, 0);
        fcntl(handle, F_SETFL, flags | O_NONBLOCK);
#endif
        (void)::connect(handle, item->ai_addr, static_cast<int>(item->ai_addrlen));
        fd_set writable, failed;
        FD_ZERO(&writable); FD_SET(handle, &writable);
        FD_ZERO(&failed); FD_SET(handle, &failed);
        timeval wait{static_cast<long>(options.connectTimeoutSeconds), 0};
        int error = 0;
        socklen_t size = sizeof(error);
        const bool ready = ::select(static_cast<int>(handle + 1), nullptr, &writable, &failed, &wait) > 0
            && FD_ISSET(handle, &writable)
            && getsockopt(handle, SOL_SOCKET, SO_ERROR, reinterpret_cast<char*>(&error), &size) == 0 && error == 0;
        if (!ready) { closeSocket(handle); continue; }
#ifdef _WIN32
        mode = 0;
        ioctlsocket(handle, FIONBIO, &mode);
#else
        fcntl(handle, F_SETFL, flags);
#endif
        socket.handle = handle;
    }
    freeaddrinfo(addresses);
    if (socket.handle == kNoSocket)
        throw HttpConnectionError("cannot connect to " + endpoint.host + ":" + std::to_string(endpoint.port));
    setTimeouts(socket.handle, options.ioTimeoutSeconds);
    const auto head = requestHead(request, endpoint.host + ":" + std::to_string(endpoint.port));
    sendAll(socket.handle, head.data(), head.size());
    sendAll(socket.handle, request.body.data(), request.body.size());
    auto [responseHeadText, body] = readMessage(socket.handle, options.maxBodyBytes);
    HttpResponse response;
    const auto& line = responseHeadText.startLine;
    if (line.compare(0, 5, "HTTP/") != 0 || line.size() < 12) throw HttpError(502, "malformed status line");
    response.status = std::atoi(line.substr(9, 3).c_str());
    response.headers = std::move(responseHeadText.headers);
    response.body = std::move(body);
    return response;
}

}  // namespace dynsyslab::workflow::remote
