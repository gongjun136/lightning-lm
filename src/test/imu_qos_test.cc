#include "core/system/imu_qos.h"

#include <stdexcept>

namespace {

void Check(const YAML::Node& root, size_t depth, rmw_qos_reliability_policy_t reliability) {
    const auto qos = lightning::LoadImuQoS(root);
    if (!qos) throw std::runtime_error("IMU QoS 配置解析失败");
    const auto& profile = qos->get_rmw_qos_profile();
    if (profile.history != RMW_QOS_POLICY_HISTORY_KEEP_LAST || profile.depth != depth ||
        profile.reliability != reliability || profile.durability != RMW_QOS_POLICY_DURABILITY_VOLATILE) {
        throw std::runtime_error("IMU QoS 与预期不符");
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    Check(YAML::LoadFile(argv[1]), 256, RMW_QOS_POLICY_RELIABILITY_RELIABLE);
    Check(YAML::Load("{}"), 256, RMW_QOS_POLICY_RELIABILITY_RELIABLE);
    Check(YAML::Load("system: {lidar_qos: {reliability: best_effort, depth: 16}}"),
          256, RMW_QOS_POLICY_RELIABILITY_RELIABLE);
    Check(YAML::Load("system: {imu_qos: {depth: 100}}"), 100, RMW_QOS_POLICY_RELIABILITY_RELIABLE);
    Check(YAML::Load("system: {imu_qos: {reliability: best_effort}}"), 256, RMW_QOS_POLICY_RELIABILITY_BEST_EFFORT);
    Check(YAML::Load("system: {imu_qos: {reliability: best_effort, depth: 5}}"),
          5, RMW_QOS_POLICY_RELIABILITY_BEST_EFFORT);
    for (const std::string value : {"123", "[]", "null", "{depth: 0}", "{depth: -1}", "{depth: 1.5}",
                                    "{depth: text}", "{depth: 4294967296}", "{reliability: unknown}"}) {
        if (lightning::LoadImuQoS(YAML::Load("system: {imu_qos: " + value + "}"))) {
            throw std::runtime_error("未拒绝无效 IMU QoS 配置 " + value);
        }
    }
    return 0;
}
