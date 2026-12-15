#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <deque>
#include <mutex>
#include <type_traits>

namespace lightning::loc {

// Fixed-size parent -> worker snapshot. All points in the same localization map.
// A zero-initialized snapshot means no constraint. No acceptance is implied.
struct ReachabilityEvidence {
    double stamp = 0, anchor_stamp = 0, x = 0, y = 0, distance = 0;
    std::array<double, 3> lidar_to_rear{};  // rear origin expressed in primary LiDAR axes
};
static_assert(std::is_trivially_copyable_v<ReachabilityEvidence>);

class MotionReachability {
    struct Sample { double stamp, speed; };
    struct Anchor { double stamp = 0, x = 0, y = 0, since = 0; };
    std::mutex mutex_;
    std::deque<Sample> wheel_;
    Anchor anchor_;
    static constexpr double kAge = 6.0, kMaxGap = .10, kMaxSpeed = 12.;

   public:
    void Reset() {
        std::lock_guard<std::mutex> lock(mutex_);
        wheel_.clear();
        anchor_ = {};
    }

    void ObserveWheel(double t, double speed, double torque) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (!std::isfinite(t) || t <= 0 || !std::isfinite(speed) || std::abs(speed) > kMaxSpeed ||
            !std::isfinite(torque) || std::abs(torque) > 5000.) {
            wheel_.clear();
            anchor_ = {};
            return;
        }
        if (!wheel_.empty()) {
            const double dt = t - wheel_.back().stamp;
            // Motor RPM is commonly held across several CAN messages.
            if (dt <= 0 || dt > kMaxGap || std::abs(speed - wheel_.back().speed) > .60 + 5.*dt) {
                wheel_.clear();
                anchor_ = {};
            }
        }
        wheel_.push_back({t, speed});
        while (wheel_.size() > 512 || t - wheel_.front().stamp > kAge + 1.) wheel_.pop_front();
    }

    // Only feed accepted ordinary tracking updates. Never feed LO fallback or global hypotheses.
    void ObserveTracking(double t, double x, double y, bool trusted) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (!trusted || !std::isfinite(t) || t <= 0 || !std::isfinite(x) || !std::isfinite(y)) {
            anchor_ = {};
            return;
        }
        const double dt = t - anchor_.stamp;
        if (dt <= 0) { anchor_ = {}; wheel_.clear(); return; }
        if (anchor_.stamp <= 0 || dt > .25 || wheel_.empty() ||
            std::abs(t-wheel_.back().stamp) > .25 ||
            std::hypot(x-anchor_.x,y-anchor_.y) > .30 + dt*(std::abs(wheel_.back().speed)+.8)) {
            anchor_ = {t,x,y,t};
            return;
        }
        anchor_ = {t,x,y,anchor_.since};
    }

    ReachabilityEvidence Snapshot(double t, bool runtime) {
        std::lock_guard<std::mutex> lock(mutex_);
        const auto a = anchor_;
        if (!runtime || a.stamp <= 0 || a.stamp-a.since < .50 || wheel_.size()<2) return {};
        if (!std::isfinite(t) || t <= a.stamp || t-a.stamp > kAge) { anchor_ = {}; return {}; }
        if (wheel_.front().stamp > a.stamp || wheel_.back().stamp < t) return {};
        double metres = 0.;
        int direction = 0;
        for (std::size_t i=1; i<wheel_.size(); ++i) {
            const auto& p = wheel_[i-1];
            const auto& q = wheel_[i];
            if (q.stamp <= a.stamp) continue;
            if (p.stamp >= t) break;
            // Use the upper envelope on each bracket. Never bridge missing samples.
            for (double v : {p.speed, q.speed}) {
                if (std::abs(v) <= .05) continue;
                const int sign = v > 0 ? 1 : -1;
                if (direction && sign != direction) return {};
                direction = sign;
            }
            metres += (std::min(q.stamp,t) - std::max(p.stamp,a.stamp)) *
                      std::max(std::abs(p.speed),std::abs(q.speed));
        }
        // Constant zero can also be a stuck source. It is not evidence of a stop.
        if (!direction || metres < .10) return {};
        return {t,a.stamp,a.x,a.y,metres,{}};
    }

    // Only impossible planar travel can veto. No extrapolated heading or speed.
    static bool Veto(const ReachabilityEvidence& e, double t, double x, double y) {
        const double age = e.stamp-e.anchor_stamp;
        if (e.stamp != t || !std::isfinite(t) || !std::isfinite(age) || e.anchor_stamp <= 0 ||
            age <= 0 || age > kAge || !std::isfinite(e.distance) || e.distance < .10 ||
            e.distance > age*kMaxSpeed || !std::isfinite(e.x) || !std::isfinite(e.y) ||
            !std::isfinite(x) || !std::isfinite(y)) return false;
        // Position error + uncertain ground speed + a proportional slip allowance.
        return std::hypot(x-e.x,y-e.y) > 1.5 + .40*age + 1.35*e.distance;
    }
};

}  // namespace lightning::loc
