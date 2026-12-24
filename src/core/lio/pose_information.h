#pragma once

#include <algorithm>
#include <cmath>
#include <Eigen/Eigenvalues>

namespace lightning::lio {

// 六维增量按 [位置(m), 旋转(rad)] 排列。返回保留的秩，负数表示输入或分解异常。
// 只改变判秩用的坐标尺度，返回的法方程仍在原来的位姿切空间中。
inline int ProjectPoseInformation(const Eigen::Matrix<double, 6, 6>& hessian,
                                  const Eigen::Matrix<double, 6, 1>& gradient,
                                  double ratio, bool lidar,
                                  Eigen::Matrix<double, 6, 6>& information,
                                  Eigen::Matrix<double, 6, 1>& residual) {
    using Matrix = Eigen::Matrix<double, 6, 6>;
    using Vector = Eigen::Matrix<double, 6, 1>;
    if (!hessian.allFinite() || !gradient.allFinite() || !std::isfinite(ratio) || ratio < 0.) {
        return -1;
    }
    const Matrix h = 0.5 * (hessian + hessian.transpose());
    Vector scale = Vector::Ones();
    if (lidar) {
        // 点面雅可比的旋转列含力臂 p×n。用加权均方根力臂平衡两组列，
        // 保留同组内的方向强弱，避免在长走廊里把真正不可观的平移轴放大。
        const double translation = h.topLeftCorner<3, 3>().trace();
        const double rotation = h.bottomRightCorner<3, 3>().trace();
        if (rotation > translation && translation > 1e-12) {
            scale.tail<3>().setConstant(std::sqrt(translation / rotation));
        }
    }
    const Matrix balanced = scale.asDiagonal() * h * scale.asDiagonal();
    if (!balanced.allFinite() || scale.minCoeff() <= 0.) return -1;
    Eigen::SelfAdjointEigenSolver<Matrix> eigen(balanced);
    if (eigen.info() != Eigen::Success || !eigen.eigenvalues().allFinite()) return -1;
    const auto& values = eigen.eigenvalues();
    const double largest = std::max(1e-12, values.maxCoeff());
    if (values.minCoeff() < -1e-9 * largest) return -1;
    const Vector mask = (values.array() > largest * ratio).cast<double>();
    const int rank = static_cast<int>(mask.sum());
    if (rank == 6) {
        information = h;
        residual = gradient;
    } else {
        // dx = S dy，在 dy 空间投影。反变换时 H 和 g 必须使用相同的投影。
        const Matrix q = eigen.eigenvectors() * mask.asDiagonal() * eigen.eigenvectors().transpose();
        const Matrix transform = scale.cwiseInverse().asDiagonal() * q * scale.asDiagonal();
        information = transform * h * transform.transpose();
        information = (0.5 * (information + information.transpose())).eval();
        residual = transform * gradient;
    }
    return information.allFinite() && residual.allFinite() ? rank : -1;
}

}  // namespace lightning::lio
