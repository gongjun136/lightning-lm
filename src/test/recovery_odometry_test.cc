#include "core/localization/lidar_loc/recovery_odometry.h"
#include <iostream>

using namespace lightning;
using namespace lightning::loc;

static SE3 pose(double x, double yaw = 0.) {
    return SE3(SO3::exp(Vec3d(0., 0., yaw)), Vec3d(x, 0., 0.));
}
#define CHECK(x) do { if (!(x)) { std::cerr << #x << " failed at " << __LINE__ << std::endl; return 1; } } while (false)

int main() {
    RecoveryOdometry track;
    RecoveryStream stream;
    const auto observe = [&](double stamp, const SE3& lo, std::uint64_t epoch, bool healthy) {
        return track.Observe(stamp, lo, epoch, healthy, stream.Push(stamp, lo, epoch, healthy));
    };
    CHECK(!observe(1., pose(0.), 1, true).valid);
    track.Anchor(1., pose(10.), 1);
    RecoveryEvidence obs;
    for (int k = 1; k <= 3700; ++k) obs = observe(1. + k * .1, pose(.4 * k), 1, true);
    CHECK(obs.valid && std::abs(obs.path - 1480.) < 1.e-6);
    CHECK(!obs.Compare(371., 1, pose(1492., .05)).conflict());
    CHECK(obs.Compare(371., 1, pose(1252.)).conflict());
    CHECK(obs.Compare(371., 1, pose(1490., -3.13)).conflict());
    CHECK(!obs.Compare(372., 1, pose(1252.)).conflict());
    CHECK(!obs.Compare(371., 2, pose(1252.)).conflict());
    CHECK(!observe(371.1, pose(1481.), 2, true).valid);
    track.Anchor(371.1, pose(30.), 2);
    CHECK(!observe(372.2, pose(1481.), 2, true).valid);
    track.Anchor(372.2, pose(30.), 2);
    CHECK(!observe(372.1, pose(1481.), 2, true).valid);
    track.Anchor(372.1, pose(30.), 2);
    CHECK(!observe(372.2, pose(1481.), 2, false).valid);
    CHECK(!observe(372.3, pose(1481.), 2, true).valid);
    track.Anchor(372.3, pose(30.), 2);
    CHECK(!observe(372.4, pose(1520.), 2, true).valid);
    track.Anchor(372.4, pose(30., M_PI), 2);
    obs = observe(372.5, pose(1521.), 2, true);
    CHECK(obs.valid && std::abs(obs.x - 29.) < 1.e-6);
    CHECK(!obs.Compare(372.5, 2, pose(29., -M_PI)).conflict());
    track.Reset();
    CHECK(!observe(372.6, pose(1522.), 2, true).valid);
    // 地图匹配阻塞 2 秒，前端 20 帧连续且中间折返。必须使用累计距离而不是首尾弦长。
    track.Anchor(372.6, pose(10.), 2);
    for (int i = 1; i < 20; ++i) stream.Push(372.6 + .1 * i, pose(1522. + std::min(i, 20-i)), 2, true);
    obs = observe(374.6, pose(1522.), 2, true);
    CHECK(obs.valid && std::abs(obs.path - 20.) < 1e-6);
    CHECK(obs.Compare(374.6, 2, pose(245.)).conflict());
    auto queued = stream.Push(374.7, pose(1522.), 2, true);
    CHECK(!track.Observe(374.7, pose(1522.), 3, true, queued).valid);
    track.Anchor(374.7, pose(0.), 3);
    CHECK(!observe(374.8, pose(1522.), 3, true).valid);
    track.Anchor(374.8, pose(0.), 3);
    queued = stream.Push(374.9, pose(1522.), 3, true);
    CHECK(!track.Observe(375., pose(1522.), 3, true, queued).valid);
    return 0;
}
