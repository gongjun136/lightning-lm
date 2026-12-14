#include "core/system/published_tum_writer.h"

#include <sys/resource.h>

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>

namespace {

using namespace std::chrono_literals;
using lightning::sany_output::PublishedTumWriter;

void Require(bool condition, const char* message) {
    if (!condition) {
        std::cerr << "FAILED: " << message << '\n';
        std::exit(1);
    }
}

// 第一次写入时模拟磁盘阻塞，确保队列操作不等待写盘。
struct SlowDisk : std::stringbuf {
    std::promise<int> started;
    std::promise<void> resume;
    bool waiting = true;
    bool timed_out = false;

    int_type overflow(int_type ch) override {
        if (waiting) {
            waiting = false;
            started.set_value(getpriority(PRIO_PROCESS, 0));
            timed_out = resume.get_future().wait_for(5s) != std::future_status::ready;
        }
        return std::stringbuf::overflow(ch);
    }
};

void TestSlowDiskAndDrain() {
    SlowDisk disk;
    std::ostream out(&disk);
    auto writer = std::make_unique<PublishedTumWriter>(out, "slow.tum");
    std::ostringstream expected;
    double last = 0;
    geometry_msgs::msg::PoseStamped pose;
    pose.header.stamp.sec = 1797200000;
    pose.header.stamp.nanosec = 7;
    pose.pose.orientation.w = 1;
    auto queue = [&] {
        Require(writer->Enqueue(pose), "pose accepted");
        Require(lightning::sany_output::WriteTumPoseLine(expected, pose, last, true), "reference line");
    };
    queue();
    auto started = disk.started.get_future();
    Require(started.wait_for(5s) == std::future_status::ready && started.get() >= 10, "low priority writer");
    for (std::size_t i = 0; i < PublishedTumWriter::kCapacity; ++i) {
        // 重复时间戳和非有限值也必须原样保留。
        pose.pose.position.x = i == 0 ? std::numeric_limits<double>::quiet_NaN() : static_cast<double>(i);
        queue();
    }
    Require(!writer->Enqueue(pose), "bounded queue");
    disk.resume.set_value();
    const auto stats = writer->Stop();
    Require(!disk.timed_out, "producer stalled on disk");
    Require(stats.count == PublishedTumWriter::kCapacity + 1 && stats.queue_overflow == 1 && !stats.write_errors,
            "drain and overflow counters");
    Require(disk.str() == expected.str(), "byte-for-byte FIFO and timestamp precision");
    Require(!writer->Enqueue(pose), "no data after shutdown");
}

struct FlushProbe : std::stringbuf {
    std::promise<void> flushed;
    int calls = 0;
    int sync() override {
        if (++calls == 1) flushed.set_value();
        return 0;
    }
};

void TestPeriodicFlushAndStop() {
    FlushProbe disk;
    std::ostream out(&disk);
    const geometry_msgs::msg::PoseStamped pose;
    {
        auto writer = std::make_unique<PublishedTumWriter>(out, "idle.tum");
        Require(writer->Enqueue(pose), "initial pose");
        Require(disk.flushed.get_future().wait_for(5s) == std::future_status::ready, "flush during idle");
        Require(writer->Enqueue(pose), "last pose");
    }
    const auto rows = disk.str();
    Require(disk.calls >= 2 && std::count(rows.begin(), rows.end(), '\n') == 2, "destructor drains and flushes");
}

void TestWriteFailure() {
    std::ostringstream out;
    out.setstate(std::ios::badbit);
    auto writer = std::make_unique<PublishedTumWriter>(out, "bad.tum");
    Require(writer->Enqueue(geometry_msgs::msg::PoseStamped{}), "queue despite stalled stream");
    const auto stats = writer->Stop();
    Require(stats.count == 0 && stats.write_errors >= 2, "report failed append and flush");
}

}  // namespace

int main() {
    TestSlowDiskAndDrain();
    TestPeriodicFlushAndStop();
    TestWriteFailure();
    return 0;
}
