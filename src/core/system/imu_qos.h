#pragma once

#include <glog/logging.h>
#include <rclcpp/qos.hpp>
#include <yaml-cpp/yaml.h>

#include <optional>
#include <string>

namespace lightning {

// 定位订阅与内嵌回放发布共用配置，避免 Reliable 订阅无法匹配 Best Effort 发布。
inline std::optional<rclcpp::QoS> LoadMotionQoS(const YAML::Node& root, const char* key) {
    const auto system = root["system"];
    const auto config = system ? system[key] : YAML::Node(YAML::NodeType::Undefined);
    if (config && !config.IsMap()) {
        LOG(ERROR) << "event=LOC_CONFIG_INVALID system." << key << " 必须为映射";
        return std::nullopt;
    }

    const int depth = config && config["depth"] ? config["depth"].as<int>(0) : 512;
    if (depth <= 0) {
        LOG(ERROR) << "event=LOC_CONFIG_INVALID system." << key << ".depth 必须为正整数";
        return std::nullopt;
    }
    const std::string reliability = config && config["reliability"]
                                        ? config["reliability"].as<std::string>("")
                                        : "reliable";
    rclcpp::QoS qos{rclcpp::KeepLast(static_cast<size_t>(depth))};
    qos.durability_volatile();
    if (reliability == "reliable") {
        qos.reliable();
    } else if (reliability == "best_effort") {
        qos.best_effort();
    } else {
        LOG(ERROR) << "event=LOC_CONFIG_INVALID system." << key << ".reliability 必须为 reliable 或 best_effort";
        return std::nullopt;
    }
    return qos;
}

inline std::optional<rclcpp::QoS> LoadImuQoS(const YAML::Node& root) {
    return LoadMotionQoS(root, "imu_qos");
}

inline std::optional<rclcpp::QoS> LoadWheelSpeedQoS(const YAML::Node& root) {
    return LoadMotionQoS(root, "wheel_speed_qos");
}

}  // namespace lightning
