#pragma once

#include <chrono>
#include <cstddef>
#include <string>
#include <vector>
#include <sys/types.h>

namespace lightning::loc {

// 同一可执行文件的私有通道。每次只允许一个在途请求，所有读写共用绝对截止时间。
class RelocalizationChannel {
   public:
    using Clock = std::chrono::steady_clock;
    using Deadline = Clock::time_point;
    explicit RelocalizationChannel(int fd = -1) : fd_(fd) {}
    ~RelocalizationChannel();
    RelocalizationChannel(const RelocalizationChannel&) = delete;
    RelocalizationChannel& operator=(const RelocalizationChannel&) = delete;
    bool Start(std::vector<std::string> args);
    bool Send(const void* source, size_t bytes, Deadline deadline);
    bool Receive(void* destination, size_t bytes, Deadline deadline);
    bool HasInput() const;
    pid_t Pid() const { return pid_; }

   private:
    int fd_ = -1;
    pid_t pid_ = -1;
};

}  // namespace lightning::loc
