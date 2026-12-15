#include "core/localization/lidar_loc/sw956e_model.h"

#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <cstddef>

namespace lightning::loc {
namespace {
using Xz = Eigen::Vector2d;
constexpr double kPi = 3.14159265358979323846;
constexpr double kDeg = kPi / 180.0;
constexpr float kPadding = 0.05f;  // Combined XYZ distance to the nominal envelope.

// Front body anchors and link-local pins from SW956E URDF and kinematics.yaml.
// These two-dimensional vectors hold X and Z, so a +Y pitch reduces elevation.
const Xz kA(0.92578, 1.56047), kB(1.33958, 1.53439), kK(0.82578, 0.93749);
const Xz kAD(1.902761320, 0.598354323), kAG(3.078365628, 0.150016631);
const Xz kAM(1.547603140, -0.000000925);
const Xz kCD(0.073910776, -0.677870938), kCE(-0.18871, -1.49694);
const Xz kEF(0.80824, 0.15078), kFG(0.049996402, -0.439995289);

double Elevation(const Xz& v) { return std::atan2(v.y(), v.x()); }
double Cross(const Xz& u, const Xz& v) { return u.x() * v.y() - u.y() * v.x(); }
Eigen::Vector3d Xyz(const Xz& p) { return {p.x(), 0.0, p.y()}; }

bool StrokeInRange(double length, double zero_x, double offset_z, double lo, double hi) {
    // Rod travel is along the cylinder X axis, whereas the measured length
    // is pin-to-pin and includes a small fixed transverse component.
    return length >= std::hypot(zero_x + lo, offset_z) && length <= std::hypot(zero_x + hi, offset_z);
}

// Simplified counterclockwise XZ profiles of the SW956E visual meshes, in
// their link frames. The bucket profile is relative to F, the boom to A.
struct Vertex {
    float x, z;
};
constexpr Vertex kBucket[] = {
    {-0.095f, 0.f}, {-0.038f, -0.4582f}, {-0.0131f, -0.5231f}, {0.2062f, -0.6578f},
    {0.2523f, -0.676f}, {1.485f, -0.694f}, {0.964f, 0.742f}, {0.6547f, 0.7364f},
    {0.5448f, 0.6956f}, {0.4814f, 0.6419f}, {-0.066f, 0.0683f}};
constexpr Vertex kBoomSide[] = {
    {-0.105f, -0.0012f}, {-0.0774f, -0.0709f}, {-0.0015f, -0.105f}, {1.5475f, -0.085f},
    {2.8951f, 0.0065f}, {3.1216f, 0.0655f}, {3.1726f, 0.1622f}, {3.1036f, 0.2416f},
    {2.3100f, 0.4270f}, {1.4406f, 0.4956f}, {1.0405f, 0.4361f}, {-0.0315f, 0.1002f}};
constexpr Vertex kCrossMember[] = {
    {1.2507f, 0.2071f}, {1.3191f, 0.1204f}, {1.6775f, 0.1099f}, {1.7379f, 0.1741f},
    {1.7406f, 0.3327f}, {1.6764f, 0.3931f}, {1.4093f, 0.4273f}, {1.2721f, 0.3705f}};
constexpr Vertex kRockerMount[] = {
    {1.226f, 0.3569f}, {1.2549f, 0.1808f}, {1.3018f, 0.1266f}, {1.6775f, 0.1099f},
    {1.7769f, 0.1834f}, {1.9965f, 0.5408f}, {2.0052f, 0.6384f}, {1.9533f, 0.696f},
    {1.8599f, 0.6996f}, {1.271f, 0.4484f}};

// Extrude a convex profile over a pair of symmetric lateral intervals.
// Use segment distance at corners so two simultaneous errors cannot each
// consume the entire padding. Keep the opening between the side plates.
template <std::size_t N>
bool InProfile(const Vertex (&polygon)[N], float inner, float outer, const Eigen::Vector3f& p, float pad) {
    const float y = std::abs(p.y());
    const float dy = y - std::clamp(y, inner, outer);
    const float remaining = pad * pad - dy * dy;
    if (remaining < 0.f) return false;
    bool inside = true;
    Vertex a = polygon[N - 1];
    for (const Vertex b : polygon) {
        const float dx = b.x - a.x, dz = b.z - a.z;
        const float x = p.x() - a.x, z = p.z() - a.z;
        const float cross = dx * z - dz * x;
        if (cross < 0.f) {
            inside = false;
            const float length2 = dx * dx + dz * dz;
            if (cross * cross > remaining * length2) return false;
            const float t = std::clamp((dx * x + dz * z) / length2, 0.f, 1.f);
            const float rx = x - t * dx, rz = z - t * dz;
            if (rx * rx + rz * rz <= remaining) return true;
        }
        a = b;
    }
    return inside;
}
}  // namespace

bool ComputeSw956ePose(double daa1_deg, double ade_deg, double steering_mv, Sw956ePose* out) {
    if (!out) return false;
    *out = Sw956ePose{};
    if (!std::isfinite(daa1_deg) || !std::isfinite(ade_deg) || !std::isfinite(steering_mv) ||
        daa1_deg < 64.0 || daa1_deg > 180.0 || ade_deg < 73.0 || ade_deg >= 180.0 ||
        steering_mv < 0.0 || steering_mv > 5000.0) return false;

    // SW956E downbody_ctrl06: lower sensor voltage turns the front body left.
    const double yaw = (2684.5 - steering_mv) * 0.024414 * kDeg;
    const double ad_elevation = (daa1_deg - 90.0) * kDeg;
    const double boom = Elevation(kAD) - ad_elevation;
    const double q_boom = boom - 0.71332;
    if (std::abs(yaw) > 0.650 || q_boom < -1.544 || q_boom > 0.029) return false;

    const Eigen::Rotation2Dd boom_xz(-boom);
    const Xz d = kA + boom_xz * kAD;
    const Xz g = kA + boom_xz * kAG;
    const Xz m = kA + boom_xz * kAM;
    const double km = (m - kK).norm();
    if (!StrokeInRange(km, 1.328716907, -0.000106638, -0.018, 0.775)) return false;

    // In the reference assembly the signed XZ angle DA -> DE is positive.
    // Recover the rocker about D, checking the cylinder-side branch at B.
    const double de_elevation = ad_elevation - kPi + ade_deg * kDeg;
    const Eigen::Rotation2Dd rocker_xz(de_elevation - Elevation(kCE - kCD));
    const Xz c = d - rocker_xz * kCD;
    const Xz e = c + rocker_xz * kCE;
    const double bc = (c - kB).norm();
    if (Cross(d - kB, c - kB) <= 1e-8 || !StrokeInRange(bc, 1.34560, -0.00064, -0.302, 0.451))
        return false;

    // EF and FG close the linkage. In the reference assembly F lies on
    // the positive XZ side of EG. Tangency loses the branch information.
    const Xz eg = g - e;
    const double span = eg.norm();
    if (span <= 1e-8) return false;
    const double along = (eg.squaredNorm() + kEF.squaredNorm() - kFG.squaredNorm()) / (2.0 * span);
    const double height2 = kEF.squaredNorm() - along * along;
    if (height2 <= 1e-12) return false;
    const Xz f = e + (along * eg + std::sqrt(height2) * Xz(-eg.y(), eg.x())) / span;
    if (Cross(f - d, e - d) >= -1e-8) return false;
    const double bucket = std::remainder(Elevation(kFG) - Elevation(g - f), 2.0 * kPi);

    // Rear axle to steering pivot minus rear axle to front LiDAR. The
    // input point is already levelled, so no sensor rotation is applied.
    const Eigen::Vector3d hinge(-0.44816, -0.000555, -2.93144);
    const Eigen::Matrix3d steer = Eigen::AngleAxisd(yaw, Eigen::Vector3d::UnitZ()).toRotationMatrix();
    auto set_link = [&](Sw956ePose::Link& link, const Xz& origin, double pitch) {
        link.origin = (hinge + steer * Xyz(origin)).cast<float>();
        link.rotation = (steer * Eigen::AngleAxisd(pitch, Eigen::Vector3d::UnitY())).cast<float>();
    };
    set_link(out->bucket_, f, bucket);
    set_link(out->boom_, kA, boom);
    out->d_front = Xyz(d);
    out->e_front = Xyz(e);
    out->f_front = Xyz(f);
    out->g_front = Xyz(g);
    out->boom_pitch_rad = boom;
    out->bucket_pitch_rad = bucket;
    out->steering_rad = yaw;
    out->tilt_length_m = bc;
    out->lift_length_m = km;
    out->valid = true;
    return true;
}

Sw956ePose::Part Sw956ePose::Locate(const Eigen::Vector3f& point, float pad, Eigen::Vector3f* local) const {
    if (!valid || !point.allFinite() || point.cwiseAbs().maxCoeff() > 10.f) return Part::None;
    *local = bucket_.rotation.transpose() * (point - bucket_.origin);
    if (InProfile(kBucket, 0.f, 1.548f, *local, pad)) return Part::Bucket;
    *local = boom_.rotation.transpose() * (point - boom_.origin);
    if (InProfile(kBoomSide, 0.545f, 0.589f, *local, pad) ||
        InProfile(kCrossMember, 0.f, 0.545f, *local, pad) ||
        InProfile(kRockerMount, 0.14f, 0.18f, *local, pad)) return Part::Boom;
    return Part::None;
}

bool Sw956ePose::Contains(const Eigen::Vector3f& point) const {
    Eigen::Vector3f local;
    return Locate(point, kPadding, &local) != Part::None;
}

bool Sw956ePose::ContainsUnpadded(const Eigen::Vector3f& point) const {
    Eigen::Vector3f local;
    return Locate(point, 1e-6f, &local) != Part::None;  // Float transform roundoff only.
}

bool Sw956ePose::PredictPrevious(const Sw956ePose& prev, const Eigen::Vector3f& p_body,
                                 Eigen::Vector3f* previous_body) const {
    if (!prev.valid || !previous_body) return false;
    Eigen::Vector3f local;
    const Part part = Locate(p_body, kPadding, &local);
    if (part == Part::None) return false;
    const Link& link = part == Part::Bucket ? prev.bucket_ : prev.boom_;
    *previous_body = link.rotation * local + link.origin;
    return true;
}

}  // namespace lightning::loc
