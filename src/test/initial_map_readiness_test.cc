#include "core/lio/laser_mapping.h"
#include "core/lio/initial_map_readiness.h"

#include <iostream>
#include <limits>
#include <stdexcept>
#include <filesystem>
#include <fstream>
#include <unistd.h>

namespace lightning {
class LaserMappingSeedTestPeer {
 public:
    static bool ImuReady(const LaserMapping& mapping) { return mapping.p_imu_->IsIMUInited(); }
    static NavState FilterState(const LaserMapping& mapping) { return mapping.kf_.GetX(); }
    static bool TimedOut(const LaserMapping& mapping) { return mapping.seed_timeout_reported_; }
    static std::size_t Rejected(const LaserMapping& mapping) { return mapping.seed_rejected_frames_; }
};
}  // namespace lightning

namespace {
using namespace lightning;
void Require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
CloudPtr Cloud(std::size_t count, double stamp, int id = 0) {
    CloudPtr cloud(new PointCloudType());
    cloud->header.stamp = static_cast<uint64_t>(std::llround(stamp * 1e9));
    for (std::size_t i = 0; i < count; ++i) {
        PointType point;
        point.x = 20.0 + 0.2 * (i % 30);
        point.y = -3.0 + 0.2 * (i / 30);
        point.z = 0.5;
        point.lidar_id = id;
        point.time = count > 1 ? 95.0 * i / (count - 1) : 0.0;
        cloud->push_back(point);
    }
    return cloud;
}
void TestGeometry() {
    Require(!EvaluateInitialMapReadiness(*Cloud(13, 1), 0).ready, "13 点不能建种子");
    Require(!EvaluateInitialMapReadiness(*Cloud(96, 1), 0).ready, "96 点碎帧不能建种子");
    auto cloud = Cloud(900, 1);
    Require(EvaluateInitialMapReadiness(*cloud, 0).ready, "单主雷达平面应该允许初始化");
    Require(!EvaluateInitialMapReadiness(*cloud, 1).ready, "缺失主雷达不能初始化");
    for (auto& point : cloud->points) point.y = 0.0;
    Require(!EvaluateInitialMapReadiness(*cloud, 0).ready, "单线不能初始化");
    for (auto& point : cloud->points) point.x = 0.0;
    Require(!EvaluateInitialMapReadiness(*cloud, 0).ready, "点团不能初始化");
    cloud = Cloud(900, 1);
    for (std::size_t i = 0; i < 401; ++i) cloud->points[i].x = std::numeric_limits<float>::quiet_NaN();
    Require(EvaluateInitialMapReadiness(*cloud, 0).finite_points == 499 &&
                !EvaluateInitialMapReadiness(*cloud, 0).ready, "NaN 不得计入有限点数");
    cloud->points[401].y = std::numeric_limits<float>::infinity();
    Require(EvaluateInitialMapReadiness(*cloud, 0).finite_points == 498, "Inf 不得计入有限点数");
}
void TestFragmentStream(const char* config) {
    LaserMapping::Options options;
    options.is_in_slam_mode_ = false;
    LaserMapping mapping(options);
    auto root = YAML::LoadFile(config);
    root["multi_lidar"]["topics"] = YAML::Node(YAML::NodeType::Map);
    root["multi_lidar"]["extrinsics"] = YAML::Node(YAML::NodeType::Map);
    for (int id = 0; id < 3; ++id) {
        root["multi_lidar"]["topics"]["lidar_" + std::to_string(id)] = "/synthetic/lidar" + std::to_string(id);
        root["multi_lidar"]["topics"]["imu_" + std::to_string(id)] = "/synthetic/imu" + std::to_string(id);
        root["multi_lidar"]["extrinsics"]["lidar" + std::to_string(id)]["T"] =
            std::vector<double>{1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
    }
    root["multi_lidar"]["adaptive_load"]["relocalization_min_lidars"] = 1;
    root["multi_lidar"]["adaptive_load"]["cloud_publish_min_lidars"] = 3;
    const auto resolved = std::filesystem::temp_directory_path() /
        ("initial_map_readiness_" + std::to_string(getpid()) + ".yaml");
    {
        std::ofstream out(resolved);
        out << root;
        Require(out.good(), "合成配置写入失败");
    }
    const bool initialized = mapping.Init(resolved.string());
    if (!initialized) std::cerr << "测试多雷达配置：" << root["multi_lidar"] << '\n';
    if (initialized) std::filesystem::remove(resolved);
    Require(initialized, "配置加载失败");
    Require(mapping.IsMultiLidarEnabled(), "测试必须经过真实多雷达组帧路径");
    const int primary = mapping.GetMultiLidarConfig().primary_lidar_id;
    const Vec3d bias(0.002, -0.001, 0.003);
    for (int frame = 0; frame <= 150; ++frame) {
        const double begin = 100.0 + frame * 0.1;
        Require(mapping.ProcessPointCloud2(Cloud(frame < 150 ? 96 : 900, begin, primary), primary),
                "组帧器应接收测试点云");
        mapping.FlushMultiLidar();
        for (int step = 0; step < 20; ++step) {
            auto imu = std::make_shared<IMU>();
            imu->timestamp = begin + 0.005 * (step + 1);
            imu->angular_velocity = bias;
            imu->linear_acceleration = Vec3d(0.0, 0.0, 1.0);
            mapping.ProcessIMU(imu);
            while (mapping.RunDetailed() != LaserMapping::RunStatus::kNoData) {}
        }
        if (frame < 150) {
            Require(!mapping.IsInitialized() && !mapping.IsTrackingHealthy(),
                    "碎帧或超时不得建立种子或报告健康");
        }
        if (frame == 149) {
            Require(LaserMappingSeedTestPeer::ImuReady(mapping), "拒绝种子不能阻止 IMU 初始化");
            Require((LaserMappingSeedTestPeer::FilterState(mapping).bg_ - bias).norm() < 1e-9,
                    "拒绝种子不能改变 IMU 初始化零偏");
            Require(LaserMappingSeedTestPeer::TimedOut(mapping), "超过十秒应报告未就绪超时");
            Require(LaserMappingSeedTestPeer::Rejected(mapping) > 100, "测试应覆盖持续碎帧");
        }
    }
    Require(mapping.IsInitialized() && mapping.IsTrackingHealthy(), "首个合格帧应完成初始化");
    Require(std::abs(mapping.GetState().timestamp_ - 115.095) < 1e-5,
            "不能额外延迟首个合格帧的初始化");
}
}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    TestGeometry();
    TestFragmentStream(argv[1]);
    std::cout << "首帧就绪判据及持续碎帧回归通过\n";
    return 0;
}
