#include "core/localization/lidar_loc/implement_echo_filter.h"
#include "core/localization/lidar_loc/implement_input_buffer.h"

#include <Eigen/Geometry>
#include <yaml-cpp/yaml.h>

#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
using lightning::CloudPtr;
using lightning::PointCloudType;
using lightning::PointType;
using lightning::loc::ImplementEchoFilter;
using lightning::loc::ImplementEchoFrame;
using lightning::loc::ImplementInputBuffer;
using lightning::loc::ImplementInputs;

constexpr double kStart = 1700000000.0;
constexpr double kStraight = 2684.5;
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr std::size_t kStrip = 96;
constexpr std::size_t kWall = 20;
constexpr std::size_t kFar = 1280;

void Require(bool ok, const std::string& what) {
    if (!ok) throw std::runtime_error(what);
}

void ExpectStatus(const ImplementInputs& input, const std::string& expected) {
    Require(input.status == expected && input.ready == (expected == "aligned"),
            "expected " + expected + ", got " + input.status);
}

void CheckTimeSelection() {
    ImplementInputBuffer q;
    q.ObserveAngles(kStart + .005, 130., 96.);
    q.ObserveSteering(kStart + .003, 2567.);
    ExpectStatus(q.At(kStart), "missing_angles");
    q.ObserveAngles(kStart - .010, 125., 87.);
    ExpectStatus(q.At(kStart), "missing_steering");
    q.ObserveSteering(kStart - .016, 2650.);
    q.ObserveAngles(kStart - .030, 129., 91.);  // Earlier sample arrives later.
    q.ObserveSteering(kStart - .026, 2800.);
    q.ObserveAngles(kStart - .010, 126., 96.);
    q.ObserveSteering(kStart - .016, kStraight);
    q.ObserveAngles(kNan, 1., 2.);
    q.ObserveSteering(0., 0.);
    const auto v = q.At(kStart);
    ExpectStatus(v, "aligned");
    Require(v.daa1_deg == 126. && v.ade_deg == 96. && v.steering_mv == kStraight &&
                std::abs(v.angles_age - .010) < 1e-6 && std::abs(v.steering_age - .016) < 1e-6,
            "expected latest past sample with duplicate replaced");
    const auto ahead = q.At(kStart + .006);
    Require(ahead.ready && ahead.daa1_deg == 130. && ahead.steering_mv == 2567.,
            "future sample must remain queued until due");
    ExpectStatus(q.At(kStart - .01), "clock_reset");
    ExpectStatus(q.At(kStart + .006), "missing_angles");
    q.ObserveAngles(kStart, 128., 96.);
    q.ObserveSteering(12.3, kStraight);  // Different clock origins.
    ExpectStatus(q.At(kStart + .010), "expired");
    q.ObserveSteering(kStart + .051, kStraight);
    ExpectStatus(q.At(kStart + .060), "skew");
    q.ObserveAngles(kStart + .055, 128., 96.);
    ExpectStatus(q.At(kStart + .130), "aligned");
    ExpectStatus(q.At(kStart + .132), "expired");
    ExpectStatus(q.At(kNan), "clock_reset");
    const double epoch = 1797259115045000. / 1e6;
    q.ObserveAngles(1797259114965000. / 1e6, 132., 96.);
    q.ObserveSteering(1797259115005000. / 1e6, 2650.);
    ExpectStatus(q.At(epoch), "aligned");
    ExpectStatus(q.At(epoch + .000001), "expired");
    q.Reset();
    q.ObserveAngles(kStart, 128., 96.);
    ExpectStatus(q.At(kStart), "missing_steering");
    q.Reset();
    ExpectStatus(q.At(5.), "missing_angles");
}

void Configure(ImplementEchoFilter& filter, const std::string& mode, const std::string& model) {
    auto yaml = YAML::Load("lidar_loc:\n  implement_echo_filter:\n    min_body: [0.9, -1.643, 0.15]\n"
                           "    max_body: [3.1, 1.643, 1.6]\n");
    auto cfg = yaml["lidar_loc"]["implement_echo_filter"];
    cfg["mode"] = mode;
    cfg["vehicle_model"] = model;
    std::string error;
    const bool ok = filter.Configure(yaml, &error);
    Require(ok && filter.UsesSw956e() == (model == "sw956e"), "configure " + model + " " + error);
}

// Independent XZ samples of one bucket strip at link-local (0.48, y, 0.57).
// The loader is straight, ADE=96 degrees, DAA1=124,126,...,132 degrees.
// Avoid generating the observation with the motion predictor under test.
struct Xz { float x, z; };
constexpr Xz kLift[] = {{2.776342f, .562341f}, {2.707470f, .641387f}, {2.635881f, .717982f},
                        {2.561663f, .792032f}, {2.484906f, .863446f}};

ImplementEchoFrame Frame(int i, double dx, const ImplementInputs& inputs) {
    ImplementEchoFrame f;
    f.stamp = kStart + i * .1;
    f.healthy = true;
    f.inputs = inputs;
    f.body_rotation = Eigen::AngleAxisf(.35f, Eigen::Vector3f::UnitY()).toRotationMatrix();
    f.lo_pose.topLeftCorner<3, 3>() = f.body_rotation.cast<double>();
    f.lo_pose(0, 3) = dx;
    return f;
}

CloudPtr Scan(const ImplementEchoFrame& f, int strip, bool fixed_wall = false) {
    CloudPtr cloud(new PointCloudType);
    const float dx = static_cast<float>(f.lo_pose(0, 3));
    auto add = [&](float x, float y, float z) {
        PointType p{};
        p.getVector3fMap() = f.body_rotation.transpose() * Eigen::Vector3f(x, y, z);
        p.lidar_id = 0;
        p.intensity = static_cast<float>(cloud->size());
        cloud->push_back(p);
    };
    // A world-fixed background plane makes the longitudinal baseline observable.
    for (std::size_t i = 0; i < kFar; ++i)
        add(10.f - dx, .2f * (i % 40) - 4.f, .1f * (i / 40) - 1.4f);
    for (std::size_t i = 0; i < kWall; ++i) add(1.4f - dx, -.9f + .1f * i, .75f);
    auto band = [&](const Xz& pt) {
        for (std::size_t i = 0; i < kStrip; ++i)
            add(pt.x, -1.14f + .024f * i, pt.z);
    };
    band(kLift[strip]);
    // Give the predicted position a real return *and* put a stationary wall at
    // the final strip. A model hit alone must not override static-world support.
    if (fixed_wall && strip != 4) band(kLift[4]);
    return cloud;
}

void CheckLift(const std::string& mode, bool fixed_wall, bool future_only) {
    ImplementEchoFilter filter;
    Configure(filter, mode, "sw956e");
    ImplementInputBuffer q;
    for (int i = 0; i <= 4; ++i) {
        const double t = kStart + i * .1;
        q.ObserveAngles(t + (future_only && i == 4 ? .001 : -.008), 124. + i * 2., 96.);
        q.ObserveSteering(t - .011, kStraight);
        const auto f = Frame(i, 0., q.At(t));
        const auto cloud = Scan(f, i, fixed_wall);
        const auto result = filter.Apply(cloud, f);
        if (i != 4) continue;
        Require(result.travel == 0., "stationary chassis");
        if (future_only || fixed_wall) {
            Require(result.removed == 0 && result.cloud == cloud && result.predicted_support == 0,
                    "future measurement or stationary wall triggered deletion");
            if (future_only) ExpectStatus(f.inputs, "expired");
            else Require(result.model_hits >= kStrip && result.dt > .39, "wall did not challenge the model");
            continue;
        }
        Require(result.added_support == kStrip && result.predicted_support == kStrip &&
                    result.supported == kStrip && result.background_tests >= 24,
                "stationary lift lacks independent motion support");
        if (mode == "shadow") {
            Require(result.cloud == cloud && !result.removed && std::string(result.reason) == "shadow",
                    "shadow must observe without changing the scan");
        } else {
            Require(result.removed == kStrip && result.cloud->size() == kFar + kWall &&
                        cloud->size() == kFar + kWall + kStrip,
                    "only the moving strip should be removed");
            for (std::size_t j = 0; j < kStrip; ++j)
                Require(result.removed_indices.at(j) == kFar + kWall + j, "removed static wall");
        }
    }
}

void CheckFalseYaw() {
    ImplementEchoFilter filter;
    Configure(filter, "apply", "sw956e");
    ImplementInputBuffer q;
    const double yaw = std::acos(-1.) / 30.;  // Six degrees of spurious LO yaw.
    for (const int i : {0, 2}) {
        const double t = kStart + .1 * i;
        q.ObserveAngles(t - .008, 132., 96.);
        q.ObserveSteering(t - .011, kStraight);
        auto f = Frame(i, 0., q.At(t));
        if (i) {
            f.lo_pose.topLeftCorner<3, 3>() =
                Eigen::AngleAxisd(yaw, Eigen::Vector3d::UnitZ()) * f.body_rotation.cast<double>();
        }
        CloudPtr cloud(new PointCloudType);
        auto add = [&](float x, float y, float z) {
            PointType p{};
            p.getVector3fMap() = f.body_rotation.transpose() * Eigen::Vector3f(x, y, z);
            p.lidar_id = 0;
            cloud->push_back(p);
        };
        // The far field is exactly invariant to a three-bin shift. Both
        // hypotheses match it equally well, so it cannot confirm the yaw.
        for (int k = 0; k < 180; ++k) {
            const double a = yaw * k / 3.;
            for (int j = 0; j < 10; ++j)
                add(8.f * std::cos(a), 8.f * std::sin(a), .2f * j - 1.f);
        }
        // Two static posts in the envelope, with no actual movement of the
        // mechanism. False yaw alone shifts each projection by 0.268 m.
        for (const float y : {-0.6f, 0.6f})
            for (std::size_t j = 0; j < kStrip / 2; ++j)
                add(kLift[4].x, y, .80f + .1f * j / (kStrip / 2 - 1));
        const auto result = filter.Apply(cloud, f);
        Require(result.model_hits == kStrip, "static posts must challenge the bucket envelope");
        Require(!result.removed && result.cloud == cloud, "false yaw removed static posts");
    }
}

void CheckWallHiddenInOldestFrame() {
    ImplementEchoFilter filter;
    Configure(filter, "apply", "sw956e");
    ImplementInputBuffer q;
    for (int i = 0; i <= 4; ++i) {
        const double t = kStart + .1 * i;
        q.ObserveAngles(t - .008, 124. + i * 2., 96.);
        q.ObserveSteering(t - .011, kStraight);
        const auto f = Frame(i, 0., q.At(t));
        // The oldest frame only sees the lift. From frame 1 the fixed wall
        // is visible, already separated by 0.314 m from the moving strip.
        const auto cloud = Scan(f, i, i >= 1);
        const auto result = filter.Apply(cloud, f);
        if (i != 4) continue;
        Require(result.model_hits >= kStrip && result.travel == 0., "wall must challenge the bucket envelope");
        Require(!result.removed && result.cloud == cloud, "ignored static wall seen in intermediate frames");
    }
}

void CheckBrokenHistory() {
    ImplementInputBuffer q;
    q.ObserveAngles(kStart - .008, 132., 96.);
    q.ObserveAngles(kStart - 1., 70., 96.);
    q.ObserveSteering(kStart - .011, kStraight);
    ExpectStatus(q.At(kStart), "clock_reset");
    q.ObserveSteering(kStart + .1, kStraight);
    ExpectStatus(q.At(kStart + .1), "missing_angles");
    ImplementEchoFilter model;
    Configure(model, "apply", "sw956e");
    for (int i = 0; i <= 4; ++i) {
        const double t = kStart + .2 + i * .1;
        q.ObserveAngles(t - .008, i == 2 ? kNan : 124. + i * 2., 96.);
        q.ObserveSteering(t - .011, kStraight);
        auto f = Frame(i, 0., q.At(t));
        auto result = model.Apply(Scan(f, i), f);
        Require(!result.removed, "must not predict across an invalid frame");
    }
}

void CheckFallback(const std::string& status) {
    ImplementEchoFilter model, baseline;
    Configure(model, "apply", "sw956e");
    Configure(baseline, "apply", "none");
    ImplementInputBuffer q;
    for (int i = 0; i <= 4; ++i) {
        const double t = kStart + i * .1;
        if (status != "missing_angles") q.ObserveAngles(t - .021, 132., 96.);
        if (status != "missing_steering") q.ObserveSteering(t - .020, kStraight);
        if (status == "invalid_pose") {
            if (i % 2 == 0) q.ObserveAngles(t - .002, kNan, 96.);
            else q.ObserveSteering(t - .002, -1.);
        }
        const auto f = Frame(i, .07 * i, q.At(t));
        const auto cloud = Scan(f, 4);
        const auto actual = model.Apply(cloud, f);
        const auto control = baseline.Apply(cloud, f);
        Require(actual.mechanism == status && !actual.model_hits && !actual.predicted_support,
                "unexpected model activation for " + status);
        Require(actual.removed_indices == control.removed_indices && actual.supported == control.supported &&
                    actual.removed == control.removed && actual.cloud->size() == control.cloud->size() &&
                    std::string(actual.reason) == control.reason,
                "fallback differs from vehicle-only baseline for " + status);
        Require(control.removed == (i == 4 ? kStrip : 0), "expected motion only at fourth interval");
    }
}
}  // namespace

int main() {
    CheckTimeSelection();
    CheckLift("apply", false, false);
    CheckLift("shadow", false, false);
    CheckLift("apply", true, false);
    CheckLift("apply", false, true);
    CheckBrokenHistory();
    CheckFalseYaw();
    CheckWallHiddenInOldestFrame();
    for (const auto* status : {"missing_angles", "missing_steering", "invalid_pose"}) CheckFallback(status);
    std::cout << "SW956E timestamp and motion fusion tests passed\n";
}
