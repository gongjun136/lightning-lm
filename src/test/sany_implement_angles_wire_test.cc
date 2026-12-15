#include "common/sany_implement_angles_wire.h"

#include <rclcpp/serialization.hpp>
#include <rclcpp/serialized_message.hpp>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
using Angles = geosun_msgs::msg::Point3Value;
using Steering = geosun_msgs::msg::AngleSensor;

void Require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

template <typename Message, std::size_t N>
Message FromCdr(const std::uint8_t (&bytes)[N]) {
    rclcpp::SerializedMessage serialized(N);
    auto& raw = serialized.get_rcl_serialized_message();
    std::memcpy(raw.buffer, bytes, N);
    raw.buffer_length = N;
    Message message;
    rclcpp::Serialization<Message> codec;
    codec.deserialize_message(&serialized, &message);
    return message;
}

template <typename Message>
Message RoundTrip(const Message& input) {
    rclcpp::Serialization<Message> codec;
    rclcpp::SerializedMessage serialized;
    codec.serialize_message(&input, &serialized);
    Message output;
    codec.deserialize_message(&serialized, &output);
    return output;
}
}  // namespace

int main() {
    // Synthetic little-endian ROS 2 CDR1. Source 7, seq 0xabcd42cd, Unix 1700000000123456 us.
    // Point3Value contains no std_msgs/Header. Its third component is not an angle.
    const std::uint8_t angles_cdr[] = {
        0x00, 0x01, 0x00, 0x00, 0x07, 0x00, 0x00, 0x00, 0xcd, 0x42, 0xcd, 0xab,
        0x40, 0x22, 0x20, 0x18, 0x24, 0x0a, 0x06, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x90, 0x51, 0x40, 0x00, 0x00, 0x00, 0x00, 0x00, 0x80, 0x3f, 0xc0,
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x06, 0x40};
    // AngleSensor includes a different ROS stamp and a variable-length frame_id before x.
    const std::uint8_t steering_cdr[] = {
        0x00, 0x01, 0x00, 0x00, 0x07, 0x00, 0x00, 0x00, 0xcd, 0x42, 0xcd, 0xab,
        0x40, 0x22, 0x20, 0x18, 0x24, 0x0a, 0x06, 0x00, 0x16, 0xf1, 0x53, 0x65,
        0x00, 0x08, 0xaf, 0x2f, 0x0d, 0x00, 0x00, 0x00, 0x61, 0x6e, 0x67, 0x6c,
        0x65, 0x5f, 0x73, 0x65, 0x6e, 0x73, 0x6f, 0x72, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x19, 0xa5, 0x40};
    auto angles = FromCdr<Angles>(angles_cdr);
    auto steering = FromCdr<Steering>(steering_cdr);
    Require(angles.comm_header.source_id == 7 && angles.comm_header.seq == 0xabcd42cdU &&
                angles.comm_header.stamp_us == 1700000000123456ULL && angles.z == 2.75,
            "Point3Value CDR layout");
    Require(steering.comm_header == angles.comm_header && steering.header.stamp.sec == 1700000022 &&
                steering.header.stamp.nanosec == 800000000U && steering.header.frame_id == "angle_sensor",
            "AngleSensor CDR layout");

    constexpr double source_time = 1700000000.123456;
    lightning::SanyImplementAnglesWire a;
    lightning::SanyImplementSteeringWire s;
    Require(lightning::DecodeSanyImplementAngles(angles, a) && a.stamp == source_time &&
                a.daa1_deg == 70.25 && a.ade_deg == -31.5, "x and y are distinct angles in degrees");
    for (const auto& frame : {std::string(), std::string("angle_sensor"), std::string(31, 'a')}) {
        steering.header.frame_id = frame;
        Require(lightning::DecodeSanyImplementSteering(RoundTrip(steering), s) &&
                    s.stamp == source_time && s.steering_mv == 2700.5, "steering mV and source time");
    }

    const auto header = angles.comm_header;
    for (const std::uint64_t stamp : {0ULL, 1700000000123456000ULL}) {
        angles.comm_header.stamp_us = steering.comm_header.stamp_us = stamp;
        Require(!lightning::DecodeSanyImplementAngles(angles, a) &&
                    !lightning::DecodeSanyImplementSteering(steering, s),
                "invalid source time must not fall back to any other clock");
    }
    angles.comm_header = steering.comm_header = header;
    angles.comm_header.source_id = steering.comm_header.source_id = 0;
    Require(!lightning::DecodeSanyImplementAngles(angles, a) &&
                !lightning::DecodeSanyImplementSteering(steering, s),
            "invalid source ID");
    Require(a.stamp == source_time && a.daa1_deg == 70.25 && a.ade_deg == -31.5 &&
                s.stamp == source_time && s.steering_mv == 2700.5, "rejected input mutated sample");

    angles.comm_header = steering.comm_header = header;
    angles.comm_header.seq = steering.comm_header.seq = 0;  // Sequence wrap is valid.
    angles.comm_header.stamp_us += 20000;
    steering.comm_header.stamp_us += 20000;
    angles.x = std::numeric_limits<double>::quiet_NaN();
    angles.y = std::numeric_limits<double>::infinity();
    steering.x = -1.0;
    Require(lightning::DecodeSanyImplementAngles(RoundTrip(angles), a) && a.stamp > source_time &&
                std::isnan(a.daa1_deg) && std::isinf(a.ade_deg), "forward timestamped invalid angles");
    Require(lightning::DecodeSanyImplementSteering(RoundTrip(steering), s) && s.stamp == a.stamp &&
                s.steering_mv == -1.0, "forward timestamped invalid steering");
}
