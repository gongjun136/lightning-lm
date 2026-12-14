#include "utils/relocalization_channel.h"

#include <algorithm>
#include <cerrno>
#include <climits>
#include <poll.h>
#include <spawn.h>
#include <sys/socket.h>
#include <sys/wait.h>
#include <unistd.h>

namespace lightning::loc {
namespace {
bool Ready(int fd, short event, RelocalizationChannel::Deadline deadline) {
    pollfd item{fd, event, 0};
    for (;;) {
        const auto remaining = deadline - RelocalizationChannel::Clock::now();
        if (remaining <= decltype(remaining)::zero()) return false;
        const auto ms = std::chrono::ceil<std::chrono::milliseconds>(remaining).count();
        const int n = poll(&item, 1, std::min<long long>(ms, INT_MAX));
        if (n >= 0 || errno != EINTR) return n > 0 && (item.revents & event);
    }
}
}  // namespace

bool RelocalizationChannel::Start(std::vector<std::string> args) {
    if (fd_ >= 0 || args.empty()) return false;
    std::vector<char*> argv;
    for (auto& arg : args) argv.push_back(arg.data());
    argv.push_back(nullptr);
    int pair[2];
    if (socketpair(AF_UNIX, SOCK_STREAM | SOCK_CLOEXEC, 0, pair)) return false;
    posix_spawn_file_actions_t actions;
    int status = posix_spawn_file_actions_init(&actions);
    if (!status) {
        status = posix_spawn_file_actions_adddup2(&actions, pair[1], STDIN_FILENO);
        if (!status) status = posix_spawn_file_actions_addclosefrom_np(&actions, 3);
        if (!status) status = posix_spawn(&pid_, argv[0], &actions, nullptr, argv.data(), environ);
        posix_spawn_file_actions_destroy(&actions);
    }
    close(pair[1]);
    if (status) {
        close(pair[0]);
        pid_ = -1;
        errno = status;
        return false;
    }
    fd_ = pair[0];
    return true;
}

RelocalizationChannel::~RelocalizationChannel() {
    if (fd_ >= 0) close(fd_);
    if (pid_ <= 0) return;
    // 等待正常退出；只回收本对象创建且尚未被 waitpid 回收的子进程。
    const auto until = Clock::now() + std::chrono::milliseconds(100);
    while (Clock::now() < until) {
        const int child = waitpid(pid_, nullptr, WNOHANG);
        if (child == pid_ || (child < 0 && errno != EINTR)) return;
        usleep(2000);
    }
    if (waitpid(pid_, nullptr, WNOHANG) == 0) {
        kill(pid_, SIGKILL);
        while (waitpid(pid_, nullptr, 0) < 0 && errno == EINTR) {}
    }
}

bool RelocalizationChannel::HasInput() const {
    pollfd item{fd_, POLLIN, 0};
    return poll(&item, 1, 0) > 0;  // 包括子进程提前断开。
}

bool RelocalizationChannel::Send(const void* source, size_t bytes, Deadline deadline) {
    auto p = static_cast<const char*>(source);
    while (bytes) {
        if (!Ready(fd_, POLLOUT, deadline)) return false;
        const auto n = send(fd_, p, bytes, MSG_DONTWAIT | MSG_NOSIGNAL);
        if (n < 0 && (errno == EINTR || errno == EAGAIN)) continue;
        if (n <= 0) return false;
        p += n;
        bytes -= n;
    }
    return true;
}

bool RelocalizationChannel::Receive(void* destination, size_t bytes, Deadline deadline) {
    auto p = static_cast<char*>(destination);
    while (bytes) {
        if (!Ready(fd_, POLLIN, deadline)) return false;
        const auto n = recv(fd_, p, bytes, MSG_DONTWAIT);
        if (n < 0 && (errno == EINTR || errno == EAGAIN)) continue;
        if (n <= 0) return false;
        p += n;
        bytes -= n;
    }
    return true;
}

}  // namespace lightning::loc
