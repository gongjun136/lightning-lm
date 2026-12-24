#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include "common/eigen_types.h"

namespace lightning::loc {

// 匹配线程与隔离检索进程共享本帧的值快照。只允许否决，不提供初值、投票或位置输出。
struct RecoveryEvidence {
    double stamp = 0, age = 0, path = 0, x = 0, y = 0;
    std::array<double, 4> rotation{};  // w,x,y,z
    std::uint64_t generation = 0;
    bool valid = false;

    struct Check {
        double xy, degrees, max_xy, max_degrees;
        bool conflict() const { return xy > max_xy || degrees > max_degrees; }
    };

    Check Compare(double now, std::uint64_t epoch, const SE3& candidate) const {
        if (!valid || now != stamp || epoch != generation) return {};
        const SO3 predicted(Eigen::Quaterniond(rotation[0], rotation[1], rotation[2], rotation[3]));
        // 宽松的工程容差，允许累计里程和时长带来的漂移；不因长时间失锁放行任意道路和方向。
        return {std::hypot(candidate.translation().x() - x, candidate.translation().y() - y),
                (predicted.inverse() * candidate.so3()).log().norm() * 180.0 / M_PI,
                std::min(50., 3. + .02 * path + .005 * age),
                std::min(45., 10. + .01 * path + .01 * age)};
    }
};

// 前端线程在入队前逐次检查 LO。地图匹配队列可丢帧，不能用它的处理间隔判断积分是否中断。
struct RecoverySample {
    double stamp = 0., distance = 0.;
    std::uint64_t segment = 0, generation = 0;
    bool valid = false;
};

class RecoveryStream {
   public:
    RecoverySample Push(double now, const SE3& lo, std::uint64_t epoch, bool healthy) {
        if (!healthy || !std::isfinite(now) || !lo.matrix().allFinite()) {
            last_.valid = false;
            return {};
        }
        const double dt = now - last_.stamp;
        const double step = (lo.translation() - last_lo_.translation()).norm();
        const double turn = (last_lo_.so3().inverse() * lo.so3()).log().norm();
        if (!last_.valid || last_.generation != epoch || dt <= 0. || dt > 1. ||
            step > .5 + 25. * dt || turn > .1 + 2. * dt) {
            ++last_.segment;
            last_.distance = 0.;
        } else {
            last_.distance += step;
        }
        last_.stamp = now;
        last_.generation = epoch;
        last_.valid = true;
        last_lo_ = lo;
        return last_;
    }

   private:
    RecoverySample last_;
    SE3 last_lo_;
};

// 匹配线程只读取本帧携带的值。锚点是已验证的地图观测，不是里程计自己的预测。
class RecoveryOdometry {
   public:
    void Reset() { latest_ = {}; anchored_ = false; }

    RecoveryEvidence Observe(double now, const SE3& lo, std::uint64_t epoch, bool healthy,
                             const RecoverySample& sample) {
        if (!healthy || !sample.valid || sample.generation != epoch || !std::isfinite(now) ||
            std::abs(now - sample.stamp) >= .005 || !lo.matrix().allFinite()) {
            Reset();
            return {};
        }
        if (!latest_.valid || sample.segment != latest_.segment || sample.generation != latest_.generation ||
            sample.stamp <= latest_.stamp || sample.distance < latest_.distance || now <= last_) {
            anchored_ = false;
        }
        last_lo_ = lo;
        last_ = now;
        latest_ = sample;
        if (!anchored_) return {};
        const SE3 prediction = map_from_lo_ * lo;
        const auto q = prediction.unit_quaternion();
        return {now, now - start_, sample.distance - start_distance_, prediction.translation().x(),
                prediction.translation().y(), {q.w(), q.x(), q.y(), q.z()}, epoch, true};
    }

    void Anchor(double now, const SE3& map_pose, std::uint64_t epoch) {
        if (!latest_.valid || epoch != latest_.generation || now != last_ || !map_pose.matrix().allFinite()) return;
        map_from_lo_ = map_pose * last_lo_.inverse();
        start_ = now;
        start_distance_ = latest_.distance;
        anchored_ = true;
    }

   private:
    RecoverySample latest_;
    SE3 last_lo_, map_from_lo_;
    bool anchored_ = false;
    double start_ = 0, last_ = 0, start_distance_ = 0;
};
}  // namespace lightning::loc
