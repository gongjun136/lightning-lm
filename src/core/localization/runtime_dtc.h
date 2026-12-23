#pragma once

#include <chrono>
#include <cstdint>
#include <mutex>
#include <vector>

namespace lightning::loc::dtc {

inline constexpr std::uint32_t kSelfCheck = 0x20490385;
inline constexpr std::uint32_t kMapAcquisition = 0x104A797E;
inline constexpr std::uint32_t kMapCoverage = 0x30811814;
inline constexpr std::uint32_t kMatchTimeout = 0x20480321;

// 只反映本次启动的源端证据。整车自主模式、跨 boot_id 判断和消抖由诊断引擎负责。
class RuntimeDtc {
 public:
    using Clock = std::chrono::steady_clock;
    using Time = Clock::time_point;
    struct Report {
        bool self_check, map_failed, coverage_missing, match_timeout;
        bool map_ready, tracking_ok, pose_fresh;
        unsigned Mask() const {
            return self_check | (map_failed << 1) | (coverage_missing << 2) | (match_timeout << 3);
        }
        void AppendTo(std::vector<std::uint32_t>& codes) const {
            if (self_check) codes.push_back(kSelfCheck);
            if (map_failed) codes.push_back(kMapAcquisition);
            if (coverage_missing) codes.push_back(kMapCoverage);
            if (match_timeout) codes.push_back(kMatchTimeout);
        }
    };

    RuntimeDtc(Time start, std::chrono::milliseconds match_limit, Clock::duration pose_limit)
        : start_(start), match_limit_(match_limit), pose_limit_(pose_limit) {}

    void MarkMapFailed() {
        std::lock_guard<std::mutex> lock(mutex_);
        map_failed_ = true;
    }
    bool MapFailed() const {
        std::lock_guard<std::mutex> lock(mutex_);
        return map_failed_;
    }
    // 只有成功完成地图及必要索引初始化才能置位。没有在线换图，修复后由现场重启重验。
    void MarkMapReady() {
        std::lock_guard<std::mutex> lock(mutex_);
        map_loaded_ = true;
    }
    void ObserveCoverage(bool complete) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (!complete) coverage_missing_ = true;
    }
    void BeginMatch(Time now) {
        std::lock_guard<std::mutex> lock(mutex_);
        matching_ = true;
        match_start_ = now;
    }
    void EndMatch(Time now) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (!matching_ || now < match_start_) return;
        last_match_late_ = now - match_start_ > match_limit_;
        matching_ = false;
    }
    // 仅从已通过发布门控且 publish 返回的 pose_vel 更新，心跳/状态定时器不续期。
    void ObservePose(bool valid, Time now) {
        std::lock_guard<std::mutex> lock(mutex_);
        pose_valid_ = valid;
        if (valid) {
            pose_time_ = now;
            if (MapReadyLocked()) ever_ready_ = true;
        }
    }
    Report Evaluate(bool tracking_ok, Time now) {
        std::lock_guard<std::mutex> lock(mutex_);
        const bool fresh = pose_valid_ && now - pose_time_ <= pose_limit_;
        const bool map_ready = MapReadyLocked();
        const bool ready = map_ready && tracking_ok && fresh;
        // 匹配失效后，必须等一帧新的有效输出，不能靠旧位姿恢复。
        if (!tracking_ok && now >= pose_time_) pose_valid_ = false;
        const bool self_check = !ready && (ever_ready_ || now - start_ >= std::chrono::minutes(2));
        const bool late = last_match_late_ || (matching_ && now - match_start_ > match_limit_);
        return {self_check, map_failed_, coverage_missing_, late, map_ready, tracking_ok, fresh};
    }

 private:
    bool MapReadyLocked() const { return map_loaded_ && !map_failed_ && !coverage_missing_; }
    mutable std::mutex mutex_;
    const Time start_;
    const Clock::duration match_limit_, pose_limit_;
    Time pose_time_{}, match_start_{};
    bool map_loaded_ = false, map_failed_ = false, coverage_missing_ = false;
    bool matching_ = false, last_match_late_ = false;
    bool pose_valid_ = false, ever_ready_ = false;
};

}  // namespace lightning::loc::dtc
