#include "core/localization/lidar_loc/implement_echo_filter.h"

#include <algorithm>
#include <Eigen/Geometry>
#include <cmath>
#include <utility>

namespace lightning::loc {
namespace {
// 两项空间证据必须同时成立。车体坐标下相近，并且按静态场景回投后找不到对应点。
constexpr float kVehicleRadius = 0.10f;
constexpr float kWorldRadius = 0.20f;
constexpr double kReferenceAge = 0.41;  // 10 Hz 四个周期，允许扫描末时间小幅波动。
constexpr double kMinTravel = 0.24;
constexpr double kMaxTravel = 1.25;
constexpr std::size_t kMinSupport = 64;
constexpr std::size_t kMinRemaining = 1000;
constexpr std::size_t kMaxPoints = 8192;

bool HasNeighbor(const std::vector<Eigen::Vector3f>& cloud, const Eigen::Vector3f& target, float radius) {
    const float threshold = radius * radius;
    for (const auto& p : cloud) {
        if ((p - target).squaredNorm() <= threshold) return true;
    }
    return false;
}

bool RotationValid(const Eigen::Matrix3f& r) {
    return r.allFinite() && (r.transpose() * r).isApprox(Eigen::Matrix3f::Identity(), 1e-3f)
           && r.col(0).cross(r.col(1)).dot(r.col(2)) > 0.999f;
}
}  // namespace

// 按原始扫描顺序每四个点一个十六进制字符，字符内最低位对应第一个点。
std::string ImplementEchoFilter::Decision::RemovedMask() const {
    if (!removed) return "-";
    std::string mask((cloud->size() + removed + 3) / 4, 0);
    for (auto i : removed_indices) mask[i / 4] |= static_cast<char>(1U << (i % 4));
    for (auto& c : mask) c = "0123456789abcdef"[static_cast<unsigned char>(c)];
    return mask;
}

bool ImplementEchoFilter::Configure(const YAML::Node& root, std::string* error) {
    Reset();
    mode_ = "disabled";
    sw956e_ = false;
    if (error) error->clear();
    try {
        if (!root["lidar_loc"] || !root["lidar_loc"]["implement_echo_filter"]) return true;
        const auto cfg = root["lidar_loc"]["implement_echo_filter"];
        const auto mode = cfg["mode"].as<std::string>();
        if (mode == "disabled") return true;
        if (mode != "apply" && mode != "shadow") {
            if (error) *error = "mode 仅支持 disabled、shadow、apply";
            return false;
        }
        auto read = [&](const char* key, Eigen::Vector3f& v) {
            const auto a = cfg[key].as<std::vector<float>>();
            if (a.size() != 3) return false;
            v = Eigen::Map<const Eigen::Vector3f>(a.data());
            return v.allFinite();
        };
        if (!read("min_body", min_body_) || !read("max_body", max_body_) ||
            (min_body_.array() >= max_body_.array()).any() || min_body_.x() <= 0 ||
            min_body_.cwiseAbs().cwiseMax(max_body_.cwiseAbs()).norm() > 4.5f) {
            if (error) *error = "前方候选框须为主雷达前方 4.5 米内有序的三维有限边界";
            return false;
        }
        const auto model = cfg["vehicle_model"] ? cfg["vehicle_model"].as<std::string>() : "none";
        if (model != "none" && model != "sw956e") {
            if (error) *error = "vehicle_model 仅支持 none、sw956e";
            return false;
        }
        sw956e_ = model == "sw956e";
        mode_ = mode;
        return true;
    } catch (const YAML::Exception& ex) {
        if (error) *error = std::string("作业装置过滤配置格式错误 ") + ex.what();
        return false;
    }
}

ImplementEchoFilter::Decision ImplementEchoFilter::Apply(const CloudPtr& input,
                                                          const ImplementEchoFrame& f) {
    Decision d;
    d.cloud = input;
    if (!Enabled()) return d;
    auto skip = [&](const char* reason) {
        Reset();
        d.reason = reason;
        return d;
    };
    if (!input || !f.healthy || !std::isfinite(f.stamp) || !f.lo_pose.allFinite() ||
        !RotationValid(f.lo_pose.topLeftCorner<3,3>().cast<float>()) || !RotationValid(f.body_rotation))
        return skip("unhealthy");
    if (input->size() < kMinRemaining + kMinSupport || input->size() > kMaxPoints)
        return skip("point_budget");

    Sw956ePose mechanism;
    if (sw956e_) {
        const auto& v = f.inputs;
        d.mechanism = v.status;
        if (v.ready)
            d.mechanism = ComputeSw956ePose(v.daa1_deg, v.ade_deg, v.steering_mv, &mechanism)
                              ? "valid" : "invalid_pose";
    }

    std::vector<std::size_t> candidates;
    candidates.reserve(512);
    for (std::size_t i = 0; i < input->size(); ++i) {
        const auto& p = (*input)[i];
        if (p.lidar_id != 0 || !p.getVector3fMap().allFinite()) return skip("mixed_or_invalid");
        if (p.getVector3fMap().squaredNorm() > 4.5f * 4.5f) continue;
        const Eigen::Vector3f body = f.body_rotation * p.getVector3fMap();
        if ((body.array() >= min_body_.array()).all() && (body.array() <= max_body_.array()).all()) {
            candidates.push_back(i);
            if (mechanism.valid && mechanism.Contains(body)) ++d.model_hits;
        }
    }
    d.candidates = candidates.size();
    if (d.candidates < kMinSupport) return skip("few_candidates");
    if (d.candidates * 4 > input->size() || input->size() - d.candidates < kMinRemaining)
        return skip("insufficient_scene");

    // 10 Hz 下允许相邻两帧间缺一帧，不能跨长空窗、时间回跳或 LO 跳变连接历史。
    if (!history_.empty()) {
        const double dt = f.stamp - history_.back().stamp;
        const double ds = (f.lo_pose.topRightCorner<3,1>() - history_.back().lo_pose.topRightCorner<3,1>()).norm();
        if (f.health_generation != history_.back().health_generation || dt < 0.04 || dt > 0.25 || ds > 8.0 * dt) Reset();
    }
    while (!history_.empty() && f.stamp - history_.front().stamp > kReferenceAge) history_.pop_front();
    // 任一帧角度缺失、过期或解算失败后，不跨失效区间外推机构。原随车历史仍然可用。
    if (sw956e_ && !mechanism.valid)
        for (auto& h : history_) h.mechanism.valid = false;
    const Reference* prev = nullptr;
    Eigen::Matrix3f rotation;
    Eigen::Vector3f translation;
    // 优先使用窗口内较长的基线。短基线下，装置厚度和去畸变会使两种假设重叠。
    // 按时间从老到新挑一帧，超过位移或转角上限时只回退到更近的帧。
    // 原来的随车证据优先。仅当车辆位移不足时，再尝试机构本身相对环境的运动。
    const Reference* moving_link = nullptr;
    for (auto it = history_.begin(); it != history_.end(); ++it) {
        const Eigen::Matrix3d r = it->lo_pose.topLeftCorner<3,3>().transpose();
        translation = (r * (f.lo_pose.topRightCorner<3,1>() - it->lo_pose.topRightCorner<3,1>())).cast<float>();
        rotation = (r * f.lo_pose.topLeftCorner<3,3>()).cast<float>();
        if (translation.norm() > kMaxTravel || rotation.trace() < 2.90f) continue;
        if (translation.norm() < kMinTravel) {
            if (!moving_link && mechanism.valid && it->mechanism.valid && d.model_hits >= kMinSupport)
                moving_link = &*it;
            continue;
        }
        prev = &*it;
        break;
    }
    const bool link_only = !prev && moving_link;
    if (link_only) {
        prev = moving_link;
        const Eigen::Matrix3d r = prev->lo_pose.topLeftCorner<3,3>().transpose();
        translation = (r * (f.lo_pose.topRightCorner<3,1>() - prev->lo_pose.topRightCorner<3,1>())).cast<float>();
        rotation = (r * f.lo_pose.topLeftCorner<3,3>()).cast<float>();
    }
    d.reason = "motion_unavailable";
    if (prev) {
        // 只校验机构新增候选。中间帧如果还分不清静态点与装置点，不能用于否决。
        struct View {
            const Reference* ref;
            Eigen::Matrix3f rotation;
            Eigen::Vector3f translation;
        };
        std::vector<View> checks;
        if (mechanism.valid && prev->mechanism.valid) {
            for (const auto& h : history_) {
                if (h.stamp <= prev->stamp || !h.mechanism.valid) continue;
                const Eigen::Matrix3d r = h.lo_pose.topLeftCorner<3,3>().transpose();
                checks.push_back({&h, (r * f.lo_pose.topLeftCorner<3,3>()).cast<float>(),
                                  (r * (f.lo_pose.topRightCorner<3,1>() - h.lo_pose.topRightCorner<3,1>())).cast<float>()});
            }
        }
        d.travel = translation.norm();
        d.dt = f.stamp - prev->stamp;
        std::vector<std::size_t> marks;
        marks.reserve(candidates.size());
        float ymin = 5.f, ymax = -5.f;
        for (auto i : candidates) {
            const Eigen::Vector3f p = (*input)[i].getVector3fMap();
            const Eigen::Vector3f projected = rotation * p + translation;
            // 静态地物投影有支持时，不论几何包络是否命中均保留。
            const bool fixed = !link_only && (projected - p).squaredNorm() >= kMinTravel * kMinTravel &&
                               HasNeighbor(prev->near, p, kVehicleRadius);
            bool predicted = false;
            Eigen::Vector3f earlier_body;
            if (mechanism.valid && prev->mechanism.valid &&
                mechanism.PredictPrevious(prev->mechanism, f.body_rotation * p, &earlier_body)) {
                const Eigen::Vector3f earlier = prev->body_rotation.transpose() * earlier_body;
                // 底盘近静止时，要求机构自身确有位移且车辆平移、转动引入的点位移都很小。
                const bool lift = !link_only ||
                                  ((earlier - p).squaredNorm() >= kMinTravel * kMinTravel &&
                                   translation.squaredNorm() <= kVehicleRadius * kVehicleRadius &&
                                   (rotation * p - p).squaredNorm() <= kVehicleRadius * kVehicleRadius &&
                                   (projected - p).squaredNorm() <= kVehicleRadius * kVehicleRadius);
                predicted = lift && (projected - earlier).squaredNorm() >= kMinTravel * kMinTravel &&
                            HasNeighbor(prev->near, earlier, kVehicleRadius);
            }
            if ((!fixed && !predicted) || HasNeighbor(prev->near, projected, kWorldRadius)) continue;
            if (!fixed && std::any_of(checks.begin(), checks.end(), [&](const View& view) {
                    Eigen::Vector3f prior_body;
                    if (!mechanism.PredictPrevious(view.ref->mechanism, f.body_rotation * p, &prior_body))
                        return false;
                    const Eigen::Vector3f world = view.rotation * p + view.translation;
                    const Eigen::Vector3f link = view.ref->body_rotation.transpose() * prior_body;
                    return (world - link).squaredNorm() >= kMinTravel * kMinTravel &&
                           HasNeighbor(view.ref->near, world, kWorldRadius);
                })) continue;
            if (predicted) ++d.predicted_support;
            if (!fixed) ++d.added_support;
            marks.push_back(i);
            const float y = f.body_rotation.row(1).dot(p);
            ymin = std::min(ymin, y);
            ymax = std::max(ymax, y);
        }
        d.supported = marks.size();
        d.reason = "ambiguous";
        if (d.supported >= kMinSupport && d.supported * 2 >= d.candidates && ymax - ymin >= 0.8f) {
            // 远景也应能支持这次 LO 运动，避免错位里程计把真实近障误当随车点。
            // 仅看 0.5 米内的命中率，会把静止场景下不足半米的虚假运动也算作命中。
            // 同一批远点比较运动补偿与零运动，两种残差均截断到 0.5 米，限制离群值影响。
            const auto stride = (input->size() + 191) / 192;
            for (std::size_t i = 0; i < input->size(); i += stride) {
                const Eigen::Vector3f p = (*input)[i].getVector3fMap();
                if (p.squaredNorm() < 36.f) continue;
                ++d.background_tests;
                const Eigen::Vector3f projected = rotation * p + translation;
                float still_sq = 0.25f, moved_sq = 0.25f;
                for (const auto& q : prev->all) {
                    still_sq = std::min(still_sq, (q - p).squaredNorm());
                    moved_sq = std::min(moved_sq, (q - projected).squaredNorm());
                }
                if (moved_sq < 0.25f) ++d.background_matches;
                d.background_gain_m += std::sqrt(still_sq) - std::sqrt(moved_sq);
            }
            if (d.background_tests) d.background_gain_m /= d.background_tests;
            if (d.background_tests < 24 || d.background_matches * 2 < d.background_tests ||
                // 慢速举升时，静止远景应对零运动和微小位移给出相近残差。
                (link_only ? d.background_gain_m < -0.01 : d.background_gain_m < 0.03)) {
                d.reason = "background_unconfirmed";
            } else if (mode_ == "shadow") {
                d.reason = "shadow";
            } else {
                // 保持源点次序和全部字段，不更改输入、LIO 或发布云。
                CloudPtr filtered(new PointCloudType);
                filtered->header = input->header;
                filtered->is_dense = input->is_dense;
                filtered->sensor_origin_ = input->sensor_origin_;
                filtered->sensor_orientation_ = input->sensor_orientation_;
                filtered->reserve(input->size() - marks.size());
                auto next = marks.begin();
                for (std::size_t i = 0; i < input->size(); ++i) {
                    if (next != marks.end() && *next == i) ++next;
                    else filtered->push_back((*input)[i]);
                }
                d.cloud = std::move(filtered);
                d.removed = marks.size();
                d.removed_indices = std::move(marks);
                d.reason = "applied";
            }
        }
    }
    // 只留原始观测。回看窗口有上限，且不保留上层共享云。
    Reference ref{f.stamp, f.health_generation, f.lo_pose, f.body_rotation, mechanism, {}, {}};
    ref.all.reserve(input->size());
    ref.near.reserve(candidates.size());
    for (const auto& p : *input) {
        ref.all.push_back(p.getVector3fMap());
        if (ref.all.back().squaredNorm() <= 36.f) ref.near.push_back(ref.all.back());
    }
    if (history_.size() >= 4) history_.pop_front();
    history_.push_back(std::move(ref));
    return d;
}
}  // namespace lightning::loc
