#pragma once

#include <Eigen/Eigenvalues>
#include <cmath>
#include "common/point_def.h"

namespace lightning {

struct InitialMapReadiness {
    std::size_t finite_points = 0;
    bool primary_present = false;
    double second_variance_m2 = 0.0;
    bool ready = false;
    const char* reason = "too_few_points";
};

// 只检查首帧是否足以建立局部地图；不作为跟踪匹配质量或绝对位置正确性的判据。
inline InitialMapReadiness EvaluateInitialMapReadiness(const PointCloudType& cloud, int primary_id) {
    InitialMapReadiness result;
    Eigen::Vector3d mean = Eigen::Vector3d::Zero();
    Eigen::Matrix3d scatter = Eigen::Matrix3d::Zero();
    for (const auto& point : cloud.points) {
        const Eigen::Vector3d sample(point.x, point.y, point.z);
        if (!sample.allFinite()) continue;
        ++result.finite_points;
        result.primary_present = result.primary_present || point.lidar_id == primary_id;
        const Eigen::Vector3d delta = sample - mean;
        mean += delta / static_cast<double>(result.finite_points);
        scatter.noalias() += delta * (sample - mean).transpose();
    }
    if (result.finite_points < 500) return result;
    if (!result.primary_present) {
        result.reason = "primary_missing";
        return result;
    }
    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(
        scatter / static_cast<double>(result.finite_points));
    result.reason = "degenerate_geometry";
    if (solver.info() != Eigen::Success || !solver.eigenvalues().allFinite()) return result;
    result.second_variance_m2 = solver.eigenvalues()[1];
    // 平面场景允许通过；只排除点团和近似单线，不要求第三个方向有厚度。
    result.ready = result.second_variance_m2 >= 0.01;
    if (result.ready) result.reason = "ready";
    return result;
}

}  // namespace lightning
