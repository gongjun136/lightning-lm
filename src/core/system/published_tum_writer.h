#pragma once

#include <array>
#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <future>
#include <iomanip>
#include <mutex>
#include <ostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>

#include <glog/logging.h>

#include "core/system/sany_localization_output.h"
#include "utils/thread_scheduling.h"

namespace lightning::sany_output {

// 由 LocSystem 在开始发布前创建，停止发布后排空。文件流须在写线程退出后才能关闭。
class PublishedTumWriter {
   public:
    static constexpr std::size_t kCapacity = 8192;  // 200 Hz 下可缓冲约 41 秒。

    struct Stats {
        std::uint64_t count = 0;
        std::uint64_t write_errors = 0;
        std::uint64_t queue_overflow = 0;
    };

    PublishedTumWriter(std::ostream& stream, std::string path) : stream_(stream), path_(std::move(path)) {
        std::promise<void> ready;
        auto started = ready.get_future();
        worker_ = std::thread([this, ready = std::move(ready)]() mutable {
            try {
                // 双核模式的后台角色固定在 CPU 11；其余模式沿用各自校验过的后台掩码。
                threading::ApplyOnlineThreadRole(threading::OnlineThreadRole::kBackground, "loc_tum_writer");
                std::string error;
                if (!threading::ConfigureCurrentThread("loc_tum_writer", 10, {}, &error)) {
                    throw std::runtime_error(error);
                }
            } catch (...) {
                ready.set_exception(std::current_exception());
                return;
            }
            ready.set_value();
            Run();
        });
        try {
            started.get();
        } catch (...) {
            worker_.join();
            throw;
        }
    }

    ~PublishedTumWriter() { Stop(); }

    // 高频路径只复制固定大小的时间戳和位姿，连异常日志也留给后台线程。
    bool Enqueue(const geometry_msgs::msg::PoseStamped& pose) {
        std::unique_lock<std::mutex> lock(mutex_);
        if (stopping_) return false;
        if (size_ == kCapacity) {
            ++stats_.queue_overflow;
            return false;
        }
        auto& slot = queue_[(head_ + size_) % kCapacity];
        slot.stamp = pose.header.stamp;
        slot.pose = pose.pose;
        const bool wake = size_++ == 0;
        lock.unlock();
        if (wake) wakeup_.notify_one();
        return true;
    }

    // 仅由生命周期管理线程调用。确认最后一次刷盘完成后再读取写入统计。
    Stats Stop() {
        if (worker_.joinable()) {
            {
                std::lock_guard<std::mutex> lock(mutex_);
                stopping_ = true;
            }
            wakeup_.notify_one();
            worker_.join();
        }
        return stats_;
    }

   private:
    void Run() {
        using Clock = std::chrono::steady_clock;
        constexpr auto interval = std::chrono::seconds(1);
        auto deadline = Clock::now() + interval;
        double last_timestamp = 0.0;
        std::uint64_t reported_overflow = 0;
        geometry_msgs::msg::PoseStamped pose;
        for (;;) {
            std::unique_lock<std::mutex> lock(mutex_);
            wakeup_.wait_until(lock, deadline, [this] { return size_ || stopping_; });
            const bool have_pose = size_ != 0;
            const bool drained = stopping_ && !have_pose;
            const auto overflow = stats_.queue_overflow;
            if (have_pose) {
                pose.header.stamp = queue_[head_].stamp;
                pose.pose = queue_[head_].pose;
                head_ = (head_ + 1) % kCapacity;
                --size_;
            }
            lock.unlock();

            if (have_pose) {
                if (WriteTumPoseLine(stream_, pose, last_timestamp, true)) {
                    ++stats_.count;
                } else {
                    ++stats_.write_errors;
                    LOG_EVERY_N(ERROR, 100) << "event=LOC_TUM_WRITE_FAILED 后轴发布轨迹 TUM 位姿追加失败 stamp="
                                            << pose.header.stamp.sec << '.' << std::setw(9) << std::setfill('0')
                                            << pose.header.stamp.nanosec;
                }
            }
            if (drained || Clock::now() >= deadline) {
                if (overflow != reported_overflow) {
                    LOG(ERROR) << "event=LOC_TUM_QUEUE_OVERFLOW 后轴发布轨迹 TUM 队列已满 queue_overflow="
                               << overflow << " path=" << path_;
                    reported_overflow = overflow;
                }
                if (!stream_.flush()) {
                    ++stats_.write_errors;
                    LOG(ERROR) << "event=LOC_TUM_FLUSH_FAILED 后轴发布轨迹 TUM 刷新失败 path=" << path_;
                }
                if (drained) return;
                deadline = Clock::now() + interval;
            }
        }
    }

    std::ostream& stream_;
    const std::string path_;
    std::thread worker_;
    std::mutex mutex_;
    std::condition_variable wakeup_;
    bool stopping_ = false;
    struct Sample {
        builtin_interfaces::msg::Time stamp;
        geometry_msgs::msg::Pose pose;
    };
    std::array<Sample, kCapacity> queue_;
    std::size_t head_ = 0;
    std::size_t size_ = 0;
    Stats stats_;
};

}  // namespace lightning::sany_output
