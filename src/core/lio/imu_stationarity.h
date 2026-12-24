#pragma once

#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>
#include <cmath>
#include <algorithm>
#include <cstddef>
#include <unordered_map>

namespace lightning::startup {

// 只有跨时段可观测的位姿增量接近零时，才有证据把角速度均值解释为零偏。
// 这里只检验零运动假设。线性化不成立时不能把增量用于里程计或初始化速度。
struct StaticEvidence {
    int planes = 0;
    bool observable = false;
    double offset_m = 0;
    double angle_rad = 0;
    double rms_m = 0;

    bool Passed() const {
        return observable && offset_m <= .035 && angle_rad <= .003 && rms_m <= .025;
    }
};

struct Surface {
    int count = 0;
    Eigen::Vector3d sum = Eigen::Vector3d::Zero();
    Eigen::Matrix3d second = Eigen::Matrix3d::Zero();

    void Add(const Eigen::Vector3d &v) {
        ++count;
        sum += v;
        second.noalias() += v * v.transpose();
    }
    Eigen::Vector3d Mean() const { return sum / count; }
    Eigen::Matrix3d Scatter() const { return second / count - Mean() * Mean().transpose(); }
};

// 在主雷达坐标系内把连续扫描分为前后两半。避开车体和远处稀疏回波，
// 按 1 m 体素对同一区域的两片局部表面做点到平面检验，无需地图和外部位姿。
template <class Scans>
StaticEvidence CheckStaticSurfaces(const Scans &scans) {
    StaticEvidence out;
    if (scans.size() < 4) return out;
    struct Pair { Surface halves[2]; };
    std::unordered_map<int, Pair> cells;
    cells.reserve(4096);
    for (std::size_t i = 0; i < scans.size(); ++i) {
        const auto &cloud = scans[i];
        if (!cloud || cloud->points.empty()) return out;
        const auto half = i < scans.size() / 2 ? 0 : 1;
        for (const auto &point : cloud->points) {
            const Eigen::Vector3d p(point.x, point.y, point.z);
            const double norm2 = p.squaredNorm();
            if (!(norm2 >= 36 && norm2 <= 900)) continue;
            const auto voxel = p.array().floor().cast<int>().eval();
            const int key = voxel.x() + 64 * voxel.y() + 4096 * voxel.z();
            cells[key].halves[half].Add(p);
        }
    }

    using Twist = Eigen::Matrix<double, 6, 1>;
    using Information = Eigen::Matrix<double, 6, 6>;
    Information h = Information::Zero();
    Twist b = Twist::Zero();
    double squared_error = 0;
    // 用 10 m 名义力臂统一角度、位移列的尺度。每个体素等权，避免地面密点淹没立面。
    constexpr double kArm = 10.;
    for (const auto &entry : cells) {
        const auto &a = entry.second.halves[0], &d = entry.second.halves[1];
        if (a.count < 5 || d.count < 5) continue;
        // 独立去均值，防止沿法向的真实平移被平面拟合吸收。
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver;
        solver.computeDirect(.5 * (a.Scatter() + d.Scatter()));
        if (solver.info() != Eigen::Success) continue;
        const auto &e = solver.eigenvalues();
        if (e[1] < .003 || e[0] > .0016 || e[0] > .09 * e[1]) continue;
        const Eigen::Vector3d n = solver.eigenvectors().col(0);
        const Eigen::Vector3d c = .5 * (a.Mean() + d.Mean());
        const double shift = n.dot(d.Mean() - a.Mean());
        Twist jac;
        jac << n, c.cross(n) / kArm;
        h.noalias() += jac * jac.transpose();
        b += jac * shift;
        squared_error += shift * shift;
        ++out.planes;
    }
    if (out.planes < 24) return out;
    // 六个自由度均需有约束。只有地面、单墙或长廊缺少轴向约束时拒绝推定静止。
    const double floor = std::max(.15, .0005 * out.planes);
    if ((h - floor * Information::Identity()).llt().info() != Eigen::Success) return out;
    const Twist motion = h.llt().solve(b);
    out.observable = motion.allFinite();
    out.offset_m = motion.head<3>().norm();
    out.angle_rad = motion.tail<3>().norm() / kArm;
    out.rms_m = std::sqrt(squared_error / out.planes);
    return out;
}

}  // namespace lightning::startup
