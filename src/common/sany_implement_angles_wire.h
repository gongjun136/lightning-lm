#pragma once

#include <cstdint>
#include <limits>

#include <diagnostic_monitor_interfaces/msg/topic_comm_header.hpp>
#include <geosun_msgs/msg/angle_sensor.hpp>
#include <geosun_msgs/msg/point3_value.hpp>

namespace lightning {

struct SanyImplementAnglesWire {
    double stamp = 0.0;
    double daa1_deg = 0.0;
    double ade_deg = 0.0;
};

struct SanyImplementSteeringWire {
    double stamp = 0.0;
    double steering_mv = 0.0;
};

// 两路共用源端 Unix 微秒。转向的 ROS Header、接收时间和回放时钟均不替代该时间。
inline bool ValidImplementSource(const diagnostic_monitor_interfaces::msg::TopicCommHeader& header) {
    constexpr auto max_sec = std::numeric_limits<std::int32_t>::max();
    return header.source_id != 0 && header.stamp_us != 0 && header.stamp_us / 1000000ULL <= max_sec;
}

// 带有效时间的坏值也必须送到对时缓冲，否则前一个有效角度会被错误复用。
inline bool DecodeSanyImplementAngles(const geosun_msgs::msg::Point3Value& message,
                                      SanyImplementAnglesWire& result) {
    if (!ValidImplementSource(message.comm_header)) return false;
    result = {static_cast<double>(message.comm_header.stamp_us) / 1e6, message.x, message.y};
    return true;
}

inline bool DecodeSanyImplementSteering(const geosun_msgs::msg::AngleSensor& message,
                                        SanyImplementSteeringWire& result) {
    if (!ValidImplementSource(message.comm_header)) return false;
    result = {static_cast<double>(message.comm_header.stamp_us) / 1e6, message.x};
    return true;
}

}  // namespace lightning
