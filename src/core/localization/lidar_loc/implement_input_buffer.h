#pragma once

#include <algorithm>
#include <cmath>
#include <deque>
#include <mutex>

namespace lightning::loc {

// 按同帧扫描末时刻选择已到达的样本。只向过去取值，绝不借用下一帧的姿态。
struct ImplementInputs {
    const char* status = "off";
    double angles_age = -1, steering_age = -1;
    double daa1_deg = 0, ade_deg = 0, steering_mv = 0;
    bool ready = false;
};

class ImplementInputBuffer {
   public:
    void ObserveAngles(double stamp, double daa1_deg, double ade_deg) {
        Insert(angles_, {stamp, daa1_deg, ade_deg});
    }
    void ObserveSteering(double stamp, double mv) { Insert(steering_, {stamp, mv, 0}); }
    void Reset() {
        std::lock_guard<std::mutex> lock(mutex_);
        angles_.clear();
        steering_.clear();
        last_scan_ = 0;
        source_reset_ = false;
    }

    ImplementInputs At(double stamp) {
        ImplementInputs v;
        std::lock_guard<std::mutex> lock(mutex_);
        if (source_reset_ || !std::isfinite(stamp) || stamp <= 0 || stamp < last_scan_) {
            source_reset_ = false;
            angles_.clear();
            steering_.clear();
            last_scan_ = 0;
            v.status = "clock_reset";
            return v;
        }
        last_scan_ = stamp;
        auto a = Latest(angles_, stamp);
        auto s = Latest(steering_, stamp);
        if (a) v.angles_age = stamp - a->stamp;
        if (s) v.steering_age = stamp - s->stamp;
        // 纪元秒在 double 中只有约 0.24 微秒精度，按消息源的整微秒比较边界。
        if (!a || !s) v.status = !a ? "missing_angles" : "missing_steering";
        else if (std::round(std::max(v.angles_age, v.steering_age) * 1e6) > 80000) v.status = "expired";
        else if (std::round(std::abs(a->stamp - s->stamp) * 1e6) > 40000) v.status = "skew";
        else {
            // 包括非有限值在内，最后一条样本覆盖旧样本。由运动学解算统一校验。
            v.daa1_deg = a->x;
            v.ade_deg = a->y;
            v.steering_mv = s->x;
            v.ready = true;
            v.status = "aligned";
        }
        return v;
    }

   private:
    struct Sample { double stamp, x, y; };
    using History = std::deque<Sample>;
    static const Sample* Latest(const History& q, double stamp) {
        for (auto i = q.rbegin(); i != q.rend(); ++i)
            if (i->stamp <= stamp) return &*i;
        return nullptr;
    }
    void Insert(History& q, const Sample& value) {
        if (!std::isfinite(value.stamp) || value.stamp <= 0) return;
        std::lock_guard<std::mutex> lock(mutex_);
        // 轻微乱序按时间插入。超过 250 ms 的回拨使下次扫描断开机构历史。
        if (!q.empty() && q.back().stamp - value.stamp > 0.25) {
            source_reset_ = true;
            angles_.clear();
            steering_.clear();
        }
        auto pos = std::lower_bound(q.begin(), q.end(), value.stamp,
                                    [](const Sample& a, double b) { return a.stamp < b; });
        if (pos != q.end() && pos->stamp == value.stamp) *pos = value;
        else q.insert(pos, value);
        if (q.size() > 128) q.pop_front();
    }
    std::mutex mutex_;
    History angles_, steering_;
    double last_scan_ = 0;
    bool source_reset_ = false;
};

}  // namespace lightning::loc
