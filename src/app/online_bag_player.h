#ifndef LIGHTNING_APP_ONLINE_BAG_PLAYER_H
#define LIGHTNING_APP_ONLINE_BAG_PLAYER_H

#include <glog/logging.h>
#include <rclcpp/rclcpp.hpp>
#include <sensor_msgs/msg/imu.hpp>
#include <sensor_msgs/msg/point_cloud2.hpp>
#include <yaml-cpp/yaml.h>

#include <chrono>
#include <cstddef>
#include <cstdlib>
#include <map>
#include <memory>
#include <string>
#include <thread>

#include "core/system/imu_qos.h"
#include "livox_ros_driver2/msg/custom_msg.hpp"
#include "wrapper/bag_io.h"

namespace lightning {

/// A deterministic 1x bag publisher for online regression. It shares the
/// process-wide RMW participant with the system under test, while messages
/// still traverse normal ROS 2 publisher/subscription callbacks.
class OnlineBagPlayer {
   public:
    bool Init(const std::string& config_path, const std::string& bag_path, double playback_rate) {
        if (bag_path.empty()) return false;
        playback_rate_ = playback_rate;
        bag_ = std::make_unique<RosbagIO>(bag_path);
        node_ = std::make_shared<rclcpp::Node>("lightning_online_bag_player");
        const YAML::Node root = YAML::LoadFile(config_path);
        const auto imu_qos = LoadImuQoS(root);
        if (!imu_qos) return false;
        const YAML::Node lidar_qos_config = root["system"] ? root["system"]["lidar_qos"] : YAML::Node();
        const size_t lidar_qos_depth =
            lidar_qos_config && lidar_qos_config["depth"]
                ? lidar_qos_config["depth"].as<size_t>()
                : 1000;
        if (lidar_qos_depth == 0) {
            LOG(ERROR) << "event=LOC_CONFIG_INVALID system.lidar_qos.depth 必须为正数";
            return false;
        }
        const std::string lidar_qos_reliability =
            lidar_qos_config && lidar_qos_config["reliability"]
                ? lidar_qos_config["reliability"].as<std::string>()
                : "best_effort";
        rclcpp::QoS lidar_qos{rclcpp::KeepLast(lidar_qos_depth)};
        lidar_qos.durability_volatile();
        if (lidar_qos_reliability == "reliable") {
            lidar_qos.reliable();
        } else if (lidar_qos_reliability == "best_effort") {
            lidar_qos.best_effort();
        } else {
            LOG(ERROR) << "event=LOC_CONFIG_INVALID system.lidar_qos.reliability 必须为 reliable 或 best_effort";
            return false;
        }

        const std::string imu_topic = root["common"]["imu_topic"].as<std::string>();
        imu_pub_ = node_->create_publisher<sensor_msgs::msg::Imu>(imu_topic, *imu_qos);
        bag_->AddRosImuHandle(imu_topic, [this](const sensor_msgs::msg::Imu::SharedPtr msg) {
            imu_pub_->publish(*msg);
            return rclcpp::ok();
        });

        const YAML::Node system = root["system"];
        bool wheel_speed_observation_enabled =
            system && system["enable_wheel_speed_observation"]
                ? system["enable_wheel_speed_observation"].as<bool>()
                : true;
        if (const char* override_value = std::getenv("SANY_ENABLE_CAN_OBSERVATION")) {
            const std::string value(override_value);
            if (value == "0") {
                wheel_speed_observation_enabled = false;
            } else if (value == "1") {
                wheel_speed_observation_enabled = true;
            } else {
                LOG(ERROR) << "event=LOC_CONFIG_INVALID SANY_ENABLE_CAN_OBSERVATION 必须为 0 或 1";
                return false;
            }
        }
        const std::string wheel_speed_topic =
            system && system["wheel_speed_topic"]
                ? system["wheel_speed_topic"].as<std::string>()
                : "/SpeThrCAN4_topic";
        const std::string selected_wheel_speed_topic =
            std::getenv("SANY_WHEEL_SPEED_TOPIC")
                ? std::getenv("SANY_WHEEL_SPEED_TOPIC")
                : wheel_speed_topic;
        if (wheel_speed_observation_enabled && !selected_wheel_speed_topic.empty()) {
            const auto wheel_qos = LoadWheelSpeedQoS(root);
            if (!wheel_qos) return false;
            wheel_speed_pub_ = node_->create_generic_publisher(
                selected_wheel_speed_topic, "geosun_msgs/msg/SpeThrCAN4",
                *wheel_qos);
            bag_->AddHandle(selected_wheel_speed_topic, [this](const RosbagIO::MsgType& serialized) {
                // Historical SANY bags predate TopicCommHeader. Preserve their
                // wire layout so LocSystem's checked dual-layout decoder sees
                // the original timestamp and signed RPM, just as in live ROS.
                rclcpp::SerializedMessage data(*serialized->serialized_data);
                wheel_speed_pub_->publish(data);
                return rclcpp::ok();
            });
        }

        if (root["lidar_loc"] && root["lidar_loc"]["implement_echo_filter"]) {
            const auto echo = root["lidar_loc"]["implement_echo_filter"];
            if (echo["vehicle_model"].as<std::string>("none") == "sw956e" &&
                echo["mode"].as<std::string>("disabled") != "disabled") {
                auto forward = [&](const char* topic, const char* type) {
                    auto pub = node_->create_generic_publisher(topic, type, rclcpp::SensorDataQoS());
                    bag_->AddHandle(topic, [pub](const RosbagIO::MsgType& msg) {
                        rclcpp::SerializedMessage data(*msg->serialized_data);
                        pub->publish(data);
                        return rclcpp::ok();
                    });
                };
                forward("/Boom_Bkt_angle", "geosun_msgs/msg/Point3Value");
                forward("/Angle_sensor_topic", "geosun_msgs/msg/AngleSensor");
            }
        }

        const bool multi_lidar = root["multi_lidar"] && root["multi_lidar"]["enabled"] &&
                                 root["multi_lidar"]["enabled"].as<bool>();
        if (multi_lidar) {
            const YAML::Node topics = root["multi_lidar"]["topics"];
            if (!topics || !topics.IsMap()) {
                LOG(ERROR) << "event=LOC_CONFIG_INVALID 内嵌在线回放需要配置 multi_lidar.topics";
                return false;
            }
            for (const auto& entry : topics) {
                const std::string key = entry.first.as<std::string>();
                if (key.rfind("lidar_", 0) != 0) continue;
                const std::string topic = entry.second.as<std::string>();
                auto publisher = node_->create_publisher<sensor_msgs::msg::PointCloud2>(topic, lidar_qos);
                cloud_pubs_[topic] = publisher;
                bag_->AddPointCloud2Handle(topic, [publisher](const sensor_msgs::msg::PointCloud2::SharedPtr msg) {
                    publisher->publish(*msg);
                    return rclcpp::ok();
                });
            }
            if (cloud_pubs_.empty()) {
                LOG(ERROR) << "event=LOC_CONFIG_INVALID 未配置多雷达 PointCloud2 话题";
                return false;
            }
        } else {
            const std::string cloud_topic = root["common"]["lidar_topic"].as<std::string>();
            const std::string livox_topic = root["common"]["livox_lidar_topic"].as<std::string>();
            if (!cloud_topic.empty()) {
                cloud_pub_ = node_->create_publisher<sensor_msgs::msg::PointCloud2>(cloud_topic, lidar_qos);
                bag_->AddPointCloud2Handle(cloud_topic, [this](const sensor_msgs::msg::PointCloud2::SharedPtr msg) {
                    cloud_pub_->publish(*msg);
                    return rclcpp::ok();
                });
            }
            if (!livox_topic.empty()) {
                livox_pub_ = node_->create_publisher<livox_ros_driver2::msg::CustomMsg>(livox_topic, lidar_qos);
                bag_->AddLivoxCloudHandle(livox_topic,
                                          [this](const livox_ros_driver2::msg::CustomMsg::SharedPtr msg) {
                                              livox_pub_->publish(*msg);
                                              return rclcpp::ok();
                                          });
            }
            if (!cloud_pub_ && !livox_pub_) {
                LOG(ERROR) << "event=LOC_CONFIG_INVALID 未配置内嵌在线回放的单雷达话题";
                return false;
            }
        }
        return true;
    }

    void Run() {
        // Allow the executor to spin once before the first sensor message.
        if (!rclcpp::sleep_for(std::chrono::seconds(1)) || !rclcpp::ok()) return;
        bag_->GoRealtime(playback_rate_);
    }

   private:
    double playback_rate_ = 1.0;  ///< bag 传感器时间相对实际播放时间的倍率。
    std::unique_ptr<RosbagIO> bag_;  ///< 读取 bag 并分派消息的输入对象。
    rclcpp::Node::SharedPtr node_;  ///< 将 bag 消息重新发布到在线流程的 ROS 节点。
    rclcpp::Publisher<sensor_msgs::msg::Imu>::SharedPtr imu_pub_;  ///< 回放 IMU 消息的发布器。
    rclcpp::Publisher<sensor_msgs::msg::PointCloud2>::SharedPtr cloud_pub_;  ///< 单雷达 PointCloud2 回放发布器。
    rclcpp::Publisher<livox_ros_driver2::msg::CustomMsg>::SharedPtr livox_pub_;  ///< Livox CustomMsg 回放发布器。
    rclcpp::GenericPublisher::SharedPtr wheel_speed_pub_;  ///< 保留新旧 CAN 消息原始 CDR 布局的回放发布器。
    std::map<std::string, rclcpp::Publisher<sensor_msgs::msg::PointCloud2>::SharedPtr> cloud_pubs_;  ///< 多雷达模式按话题保存的点云回放发布器。
};

}  // namespace lightning

#endif  // LIGHTNING_APP_ONLINE_BAG_PLAYER_H
