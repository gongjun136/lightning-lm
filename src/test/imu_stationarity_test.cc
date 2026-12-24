#include "core/lio/imu_processing.hpp"

#include <cmath>
#include <iostream>

namespace {
using namespace lightning;

// 三个正交平面，每个体素内只取 16 点，避免把重复的同一点当作平面。
CloudPtr Scene(double distance, double yaw, int axes) {
    CloudPtr cloud(new PointCloudType);
    const auto rotation = Eigen::AngleAxisd(yaw, Vec3d::UnitZ());
    for (int axis = 0; axis < axes; ++axis) {
        for (int u = -16; u < 16; ++u) {
            for (int v = -8; v < 8; ++v) {
                Vec3d xyz;
                xyz[axis] = 10.5;
                xyz[(axis + 1) % 3] = .25 * u + .125;
                xyz[(axis + 2) % 3] = .25 * v + .125;
                const Vec3d p = rotation * xyz - distance * Vec3d::UnitX();
                PointType point{};
                point.x = p.x();
                point.y = p.y();
                point.z = p.z();
                cloud->push_back(point);
            }
        }
    }
    return cloud;
}

struct Startup {
    ImuProcess imu;
    ESKF filter;
    CloudPtr out;
    Startup() {
        ImuProcess::InitializationOptions options;
        options.require_lidar_stationarity = true;
        options.min_duration = 2.;
        options.min_samples = 300;
        imu.SetInitializationOptions(options);
        imu.SetAccCov(Vec3d::Ones());
        imu.SetGyrCov(Vec3d::Ones());
    }
    void Feed(int frame, double distance, double yaw, double rate, int axes = 3) {
        MeasureGroup m;
        m.lidar_begin_time_ = 100. + .1 * frame;
        m.lidar_end_time_ = m.lidar_begin_time_ + .1;
        m.scan_ = Scene(distance, yaw, axes);
        for (int i = 0; i < 20; ++i) {
            auto sample = std::make_shared<IMU>();
            sample->timestamp = m.lidar_begin_time_ + i * .005;
            sample->angular_velocity.z() = rate;
            sample->linear_acceleration.z() = 1.;
            m.imu_.push_back(sample);
        }
        imu.Process(m, filter, out);
    }
};
}  // namespace

int main() {
    Startup translation, turning, wall, vibration;
    const auto before = translation.filter.GetX();
    for (int i = 0; i < 21; ++i) {
        translation.Feed(i, .01 * i, 0., .001);
        turning.Feed(i, 0., .001 * i, .01);
        wall.Feed(i, 0., 0., 0., 1);
        vibration.Feed(i, 0., 0., i < 10 ? .01 : -.01);
    }
    if (translation.imu.IsIMUInited() || turning.imu.IsIMUInited() ||
        wall.imu.IsIMUInited() || vibration.imu.IsIMUInited()) {
        std::cerr << "匀速直行、匀速转弯、单墙退化或往复运动被误判为静止\n";
        return 1;
    }
    const auto after = translation.filter.GetX();
    if (before.timestamp_ != after.timestamp_ || (before.bg_ - after.bg_).norm() > 1e-12) {
        std::cerr << "运动窗口污染了滤波状态\n";
        return 1;
    }
    for (int i = 21; i < 42; ++i) translation.Feed(i, .21, 0., .0002);
    if (!translation.imu.IsIMUInited() || std::abs(translation.filter.GetX().bg_.z() - .0002) > 1e-12) {
        std::cerr << "静止后的新窗口未能独立估计零偏\n";
        return 1;
    }
    Startup gap;
    for (int i = 0; i < 22; ++i) {
        if (i != 10) gap.Feed(i, 0., 0., 0.);
    }
    if (gap.imu.IsIMUInited()) {
        std::cerr << "跨断流拼接了静止窗口\n";
        return 1;
    }
    return 0;
}
