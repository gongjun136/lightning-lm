#pragma once

#include <cmath>
#include "common/eigen_types.h"

namespace lightning::loc {

// 仅在匹配线程使用。回退位姿及平滑输出含有预测量，不能作为独立的地图运动观测。
class RawMotionGuard {
   public:
    // 限制的是两种运动估计之差，与车辆在一帧内能行驶的距离无关。
    static constexpr double kMaxDisagreementM = 0.25;
    static constexpr double kMaxFrameGapSec = 0.5;

    void Reset() { anchored_ = false; }
    void BeginFrame(double stamp) {
        // 看连续输入间隔，不能因连续拒绝让锚点自动失效、错解重新通过。
        const double dt = stamp - last_frame_;
        if (!(dt > 0. && dt <= kMaxFrameGapSec)) Reset();
        last_frame_ = stamp;
    }

    bool Consistent(const SE3& raw, const SE3& lo, double& error_m) const {
        error_m = 0.;
        if (!raw.matrix().allFinite() || !lo.matrix().allFinite()) return false;
        if (!anchored_) return true;
        const Vec3d expected = map_from_lo_ * lo.translation();
        error_m = (raw.translation() - expected).head<2>().norm();
        return std::isfinite(error_m) && error_m <= kMaxDisagreementM;
    }

    // 仅在所有配准及地图检查通过后调用。上次原始地图位姿和同期 LO 必须成对更新。
    void Accept(const SE3& raw, const SE3& lo) {
        map_from_lo_ = raw * lo.inverse();
        anchored_ = true;
    }

   private:
    SE3 map_from_lo_;
    double last_frame_ = 0.;
    bool anchored_ = false;
};

}  // namespace lightning::loc
