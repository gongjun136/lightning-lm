#pragma once

#include <cstdint>
#include <deque>
#include <string>
#include <vector>

#include <Eigen/Core>
#include <yaml-cpp/yaml.h>
#include "common/point_def.h"
#include "core/localization/lidar_loc/recovery_odometry.h"
#include "core/localization/lidar_loc/implement_input_buffer.h"
#include "core/localization/lidar_loc/sw956e_model.h"

namespace lightning::loc {

// 随这帧去畸变点云一起入队。匹配线程不能读取已经推进到下一帧的 LIO 状态。
struct ImplementEchoFrame {
    ImplementInputs inputs;
    double stamp = 0.0;
    bool healthy = false;
    std::uint64_t health_generation = 0;
    double scan_interval = 0.0;
    // 随扫描一起排队。即使第一帧排队被覆盖，下一帧仍保留新的积分代次。
    std::uint64_t integration_reset_generation = 0;
    // T_odom_lidar，已合入主雷达到 IMU 的杆臂和旋转。
    Eigen::Matrix4d lo_pose = Eigen::Matrix4d::Identity();
    Eigen::Matrix3f body_rotation = Eigen::Matrix3f::Identity();
    RecoverySample recovery;
};

// 只在地图匹配线程使用。候选框以主雷达为原点，轴向与前端自车过滤一致。
class ImplementEchoFilter {
   public:
    struct Decision {
        CloudPtr cloud;
        const char* reason = "disabled";
        const char* mechanism = "off";
        std::size_t model_hits = 0, predicted_support = 0, added_support = 0;
        std::size_t candidates = 0, supported = 0, removed = 0;
        std::vector<std::size_t> removed_indices;
        std::string RemovedMask() const;
        int background_matches = 0, background_tests = 0;
        double background_gain_m = 0;
        double dt = 0, travel = 0;
    };

    bool Configure(const YAML::Node& root, std::string* error);
    bool Enabled() const { return mode_ != "disabled"; }
    bool UsesSw956e() const { return sw956e_; }
    const std::string& Mode() const { return mode_; }
    void Reset() { history_.clear(); }
    Decision Apply(const CloudPtr& input, const ImplementEchoFrame& frame);

   private:
    struct Reference {
        double stamp;
        std::uint64_t health_generation;
        Eigen::Matrix4d lo_pose;
        Eigen::Matrix3f body_rotation;
        Sw956ePose mechanism;
        std::vector<Eigen::Vector3f> near, all;
    };

    bool sw956e_ = false;
    std::string mode_ = "disabled";
    Eigen::Vector3f min_body_ = Eigen::Vector3f::Zero();
    Eigen::Vector3f max_body_ = Eigen::Vector3f::Zero();
    std::deque<Reference> history_;
};
}  // namespace lightning::loc
