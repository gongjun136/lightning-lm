#include "core/localization/lidar_loc/sw956e_model.h"

#include <Eigen/Geometry>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>

namespace {
using Eigen::Vector3d;
using Eigen::Vector3f;
using lightning::loc::ComputeSw956ePose;
using lightning::loc::Sw956ePose;

void Require(bool ok, const char* message) {
    if (!ok) {
        std::cerr << "FAILED: " << message << '\n';
        std::exit(1);
    }
}

Sw956ePose Pose(double x, double y, double mv) {
    Sw956ePose p;
    Require(ComputeSw956ePose(x, y, mv, &p) && p.valid, "valid linkage");
    return p;
}

Vector3f Body(const Sw956ePose& p, const Vector3d& local, bool boom = false) {
    const Vector3d origin = boom ? Vector3d(0.92578, 0., 1.56047) : p.f_front;
    const auto pitch = Eigen::AngleAxisd(boom ? p.boom_pitch_rad : p.bucket_pitch_rad, Vector3d::UnitY());
    const auto yaw = Eigen::AngleAxisd(p.steering_rad, Vector3d::UnitZ());
    const Vector3d rear = Vector3d(1.75084, -0.000555, -0.19144) + yaw * (origin + pitch * local);
    return (rear - Vector3d(2.199, 0., 2.740)).cast<float>();
}

void CheckGeometry() {
    // Reference positions from an independent planar angle and triangle solution.
    const auto first = Pose(134.76, 96.48, 2652.);
    const auto second = Pose(131.96, 94.88, 2648.);
    Require((first.f_front - Vector3d(3.168435028, 0, 3.233782792)).norm() < 1e-8, "first F");
    Require((second.f_front - Vector3d(3.240867825, 0, 3.102092277)).norm() < 1e-8, "second F");
    Require((first.d_front - Vector3d(2.342088333, 0, 2.964962521)).norm() < 1e-8, "first D");
    Require((second.g_front - Vector3d(3.664678878, 0, 2.973719046)).norm() < 1e-8, "second G");
    Require(std::abs(first.bucket_pitch_rad + 1.1645185404) < 1e-8 &&
            std::abs(second.bucket_pitch_rad + 1.1635351356) < 1e-8, "bucket pitch about +Y");
    Require(std::abs(first.boom_pitch_rad + 0.4765341415) < 1e-8 &&
            std::abs(second.boom_pitch_rad + 0.4276649224) < 1e-8, "boom pitch about +Y");
    Require(std::abs(first.tilt_length_m - 1.6405782003) < 1e-8 &&
            std::abs(second.lift_length_m - 1.9683901158) < 1e-8, "cylinder pin lengths");
    Require(std::abs(first.steering_rad - 0.0138484022) < 1e-8 &&
            std::abs(second.steering_rad - 0.0155528210) < 1e-8, "millivolt calibration");

    const auto low = Pose(70., 96., 2684.5);
    Require(low.steering_rad == 0. && std::abs(low.bucket_pitch_rad + 0.0486757058) < 1e-8,
            "low bucket and neutral steering");
    const Vector3f high_point(2.50293715f, 0.04031559f, 0.96180256f);
    const Vector3f low_point(3.43816076f, -0.000555f, -2.20222664f);
    Require(first.ContainsUnpadded(high_point) && !low.Contains(high_point), "high bucket only");
    Require(low.ContainsUnpadded(low_point) && !first.Contains(low_point), "low bucket only");
    Require(Pose(80.26, 73., 2684.5).valid, "controller lower ADE boundary");
    const auto left = Pose(110., 100., 1600.);
    const auto right = Pose(110., 100., 3769.);
    const Vector3f port = Body(left, {0.6, 1.4, 0.1});
    Require(left.steering_rad > 0 && right.steering_rad < 0 && left.ContainsUnpadded(port) &&
            !right.Contains(port), "steering moves the front body about the hinge");
}

void CheckEnvelopeAndMotion() {
    const auto p = Pose(131.96, 94.88, 2648.);
    const auto prev = Pose(94., 110., 3000.);
    Require(p.ContainsUnpadded(Body(p, {1.485, 1.548, -0.694})), "cutting edge");
    Require(!p.Contains(Body(p, {1.4, 1., 0.6})), "empty corner of bucket bounding box");
    const Vector3f margin = Body(p, {0.5, 1.58, 0.1});
    Require(!p.ContainsUnpadded(margin) && p.Contains(margin), "small lateral margin");
    Require(!p.Contains(Body(p, {0.5, 1.61, 0.1})), "outside margin");
    Require(!p.Contains(Body(p, {1.525, 1.588, -0.694})), "Euclidean corner distance");
    Require(!p.Contains(Body(p, {0.9, 0., 0.2}, true)), "gap between boom plates");
    Require(p.ContainsUnpadded(Body(p, {1.5, 0., 0.25}, true)), "cross member");
    Require(p.ContainsUnpadded(Body(p, {1.9, -0.16, 0.61}, true)), "rocker mount");
    auto round_trip = [&](Vector3d local, bool boom) {
        const Vector3f now = Body(p, local, boom);
        Vector3f before, back;
        Require(p.PredictPrevious(prev, now, &before) &&
                (before - Body(prev, local, boom)).norm() < 2e-6f, "same link in previous pose");
        Require(prev.PredictPrevious(p, before, &back) && (back - now).norm() < 2e-6f, "round trip");
    };
    round_trip({0.6, 0.5, 0.2}, false);
    round_trip({0.5, -1.58, 0.1}, false);
    round_trip({0.9, 0.56, 0.2}, true);
    round_trip({0.9, -0.56, 0.2}, true);
    round_trip({0.08, 0.56, -0.44}, false);  // Near G both volumes overlap, bucket wins.
}

void CheckInvalid() {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const auto good = Pose(131.96, 94.88, 2648.);
    const Vector3f probe = Body(good, {0.45, 0., 0.2});
    auto reject = [&](double x, double y, double mv) {
        auto p = good;
        Vector3f previous;
        Require(!ComputeSw956ePose(x, y, mv, &p) && !p.valid && !p.Contains(probe) &&
                !p.PredictPrevious(good, probe, &previous) &&
                !good.PredictPrevious(p, probe, &previous), "reject and invalidate stale pose");
    };
    reject(nan, 96., 2650.);
    reject(130., inf, 2650.);
    reject(130., 96., nan);
    reject(130., 96., 0.);
    reject(130., 96., 4500.);
    reject(64., 96., 2684.5);   // Boom lower travel bound.
    reject(160., 96., 2684.5);
    reject(90., 70., 2684.5);   // No real EF/FG closure, below the controller minimum.
    reject(90., 133., 2684.5);  // Tilt cylinder below minimum length.
    reject(135., 75., 2684.5);  // Tilt cylinder above maximum length.
    reject(135., 150., 2684.5); // Folded, opposite assembly branch.
    reject(135., 175., 2684.5);
    reject(135., 180., 2684.5);
    Vector3f previous;
    Require(!ComputeSw956ePose(130., 96., 2650., nullptr) &&
            !good.PredictPrevious(good, probe, nullptr), "null output");
    Require(!good.Contains(Vector3f::Constant(static_cast<float>(nan))) &&
            !good.ContainsUnpadded(Vector3f::Constant(static_cast<float>(inf))) &&
            !good.PredictPrevious(good, Vector3f::Zero(), &previous), "bad or unrelated points");
}
}  // namespace

int main() {
    CheckGeometry();
    CheckEnvelopeAndMotion();
    CheckInvalid();
    std::cout << "SW956E pose tests passed\n";
}
