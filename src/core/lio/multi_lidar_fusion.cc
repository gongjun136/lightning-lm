#include "core/lio/multi_lidar_fusion.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>
#include <iomanip>
#include <tuple>
#include <utility>

#include <glog/logging.h>

#include "utils/compute_profiling.h"

namespace lightning {
namespace {

bool ValidLidarPoint(const PointType& point) {
    return std::isfinite(point.x) && std::isfinite(point.y) && std::isfinite(point.z) &&
           std::isfinite(point.time);
}

// 从锚点向两侧扩展，保留的最晚和最早消息仍需满足原有的整帧时间跨度限制。
std::size_t PruneOutsideSpan(std::map<int, double>& stamps, std::map<int, CloudPtr>& clouds,
                             double anchor, double tolerance) {
    const auto original_size = stamps.size();
    double first = anchor, last = anchor;
    for (auto it = stamps.begin(); it != stamps.end();) {
        const double low = std::min(first, it->second), high = std::max(last, it->second);
        if (high - low > tolerance) {
            clouds.erase(it->first);
            it = stamps.erase(it);
        } else {
            first = low;
            last = high;
            ++it;
        }
    }
    return original_size - stamps.size();
}

/// 错误输出指针非空时记录说明。
void SetError(std::string* error, const std::string& message) {
    if (error) {
        *error = message;
    }
}

/// 从雷达话题推断对应 IMU 话题。
std::string InferImuTopic(std::string lidar_topic) {
    const std::string token = "/lidar_";
    const auto pos = lidar_topic.find(token);
    if (pos != std::string::npos) {
        lidar_topic.replace(pos, token.size(), "/imu_");
    }
    return lidar_topic;
}

/// 从配置键中的数字解析雷达 ID。
bool ParseId(const std::string& key, int& id) {
    std::string digits;
    for (const char c : key) {
        if (std::isdigit(static_cast<unsigned char>(c))) {
            digits.push_back(c);
        }
    }
    if (digits.empty()) {
        return false;
    }
    id = std::stoi(digits);
    return true;
}

/// 读取并校验雷达到主雷达的刚体变换。
bool ReadTransform(const YAML::Node& node, Mat3d& R, Vec3d& t, std::string* error) {
    if (!node) {
        SetError(error, "missing lidar transform");
        return false;
    }
    std::vector<double> values;
    try {
        values = node.as<std::vector<double>>();
    } catch (const YAML::Exception& e) {
        SetError(error, e.what());
        return false;
    }
    // [config-extrinsic-shape]
    if (values.size() != 12 && values.size() != 16) {
        SetError(error, "lidar transform must contain 12 or 16 numbers");
        return false;
    }
    if (!std::all_of(values.begin(), values.end(), [](double value) { return std::isfinite(value); })) {
        SetError(error, "lidar transform contains a non-finite value");
        return false;
    }
    if (values.size() == 16 &&
        (std::abs(values[12]) > 1e-9 || std::abs(values[13]) > 1e-9 || std::abs(values[14]) > 1e-9 ||
         std::abs(values[15] - 1.0) > 1e-9)) {
        SetError(error, "lidar transform bottom row must be [0, 0, 0, 1]");
        return false;
    }
    // [config-extrinsic-shape]
    // [config-extrinsic-rotation]
    R << values[0], values[1], values[2], values[4], values[5], values[6], values[8], values[9], values[10];
    t << values[3], values[7], values[11];
    const double orthogonality_error = (R.transpose() * R - Mat3d::Identity()).cwiseAbs().maxCoeff();
    if (orthogonality_error > 1e-3 || std::abs(R.determinant() - 1.0) > 1e-3) {
        SetError(error, "lidar rotation is not a valid SO(3) matrix");
        return false;
    }
    // [config-extrinsic-rotation]
    return true;
}

/// 校验启用的多雷达配置及负载阈值。
bool ValidateConfig(const MultiLidarConfig& config, std::string* error) {
    if (!config.enabled) {
        return true;
    }
    // [config-multi-timing]
    if (config.frame_period <= 0.0 || config.match_tolerance <= 0.0 ||
        config.match_tolerance >= 0.5 * config.frame_period || config.reorder_window < config.frame_period) {
        SetError(error, "invalid multi_lidar timing parameters");
        return false;
    }
    // [config-multi-timing]
    if (config.online_extrinsic_estimation) {
        SetError(error, "online multi-lidar extrinsic estimation is not supported in the stable V1 frontend");
        return false;
    }
    if (config.min_lidars < 1 || config.min_lidars > static_cast<int>(config.lidars.size())) {
        SetError(error, "multi_lidar.min_lidars is outside the configured lidar count");
        return false;
    }
    const auto& adaptive = config.adaptive_load;
    const int lidar_count = static_cast<int>(config.lidars.size());
    if (!adaptive.ndt_degraded_point_budgets.empty()) {
        if (adaptive.ndt_degraded_point_budgets.size() + 1 != adaptive.point_strides.size()) {
            SetError(error, "ndt_degraded_point_budgets needs one cap per degradation step after step 0");
            return false;
        }
        int previous = 1000000;
        for (const int cap : adaptive.ndt_degraded_point_budgets) {
            if (cap < 100 || cap > previous) {
                SetError(error, "ndt_degraded_point_budgets must be non-increasing and within [100, 1000000]");
                return false;
            }
            previous = cap;
        }
    }
    if (adaptive.enabled) {
        if (adaptive.tracking_min_lidars < 1 || adaptive.tracking_min_lidars > lidar_count ||
            adaptive.relocalization_min_lidars < adaptive.tracking_min_lidars ||
            adaptive.relocalization_min_lidars > lidar_count ||
            adaptive.cloud_publish_min_lidars < 1 || adaptive.cloud_publish_min_lidars > lidar_count) {
            SetError(error, "invalid multi_lidar.adaptive_load lidar-count thresholds");
            return false;
        }
        if (!std::isfinite(adaptive.target_latency_sec) ||
            !std::isfinite(adaptive.hard_latency_sec) || adaptive.target_latency_sec <= 0.0 ||
            adaptive.hard_latency_sec <= adaptive.target_latency_sec ||
            adaptive.degrade_processing_ratio <= 0.0 || adaptive.degrade_processing_ratio > 1.0 ||
            adaptive.recover_processing_ratio <= 0.0 ||
            adaptive.recover_processing_ratio >= adaptive.degrade_processing_ratio ||
            adaptive.degrade_consecutive_frames <= 0 || adaptive.recover_consecutive_frames <= 0 ||
            adaptive.point_strides.empty()) {
            SetError(error, "invalid multi_lidar.adaptive_load timing parameters");
            return false;
        }
        int previous_stride = 0;
        for (const int stride : adaptive.point_strides) {
            if (stride <= 0 || stride < previous_stride) {
                SetError(error, "multi_lidar.adaptive_load.point_strides must be positive and ordered");
                return false;
            }
            previous_stride = stride;
        }
        if (adaptive.tracking_lidar_count != 0 &&
            (adaptive.tracking_lidar_count < adaptive.tracking_min_lidars ||
             adaptive.tracking_lidar_count > lidar_count)) {
            SetError(error, "tracking_lidar_count must be zero or within the tracking lidar limits");
            return false;
        }
        if (adaptive.recovery_lio_point_budget < 0 ||
            (adaptive.recovery_lio_point_budget > 0 &&
             (adaptive.recovery_lio_point_budget < 100 || adaptive.lio_point_budgets.empty()))) {
            SetError(error, "recovery_lio_point_budget must be zero or at least 100 with lio_point_budgets configured");
            return false;
        }
        if (!adaptive.lio_point_budgets.empty()) {
            if (adaptive.lio_point_budgets.size() != adaptive.point_strides.size()) {
                SetError(error, "lio_point_budgets must have one cap per point_strides entry");
                return false;
            }
            int previous_cap = std::numeric_limits<int>::max();
            for (const int cap : adaptive.lio_point_budgets) {
                if (cap < 100 || cap > previous_cap) {
                    SetError(error, "lio_point_budgets must be non-increasing and at least 100");
                    return false;
                }
                previous_cap = cap;
            }
        }
    }
    std::set<int> ids;
    bool has_primary = false;
    for (const auto& sensor : config.lidars) {
        if (sensor.id < 0 || sensor.id > 255 || sensor.lidar_topic.empty() || !ids.insert(sensor.id).second) {
            SetError(error, "invalid or duplicate multi-lidar sensor entry");
            return false;
        }
        has_primary = has_primary || sensor.id == config.primary_lidar_id;
    }
    if (!has_primary) {
        SetError(error, "primary lidar id is not configured");
        return false;
    }
    return true;
}

}  // namespace

const MultiLidarSensorConfig* MultiLidarConfig::FindLidar(int id) const {
    for (const auto& lidar : lidars) {
        if (lidar.id == id) {
            return &lidar;
        }
    }
    return nullptr;
}

bool LoadMultiLidarConfig(const YAML::Node& root, MultiLidarConfig& config, std::string* error) {
    // [config-multi-enable]
    config = MultiLidarConfig();
    const YAML::Node multi = root["multi_lidar"];
    if (!multi) {
        return true;
    }
    try {
        config.enabled = multi["enabled"] ? multi["enabled"].as<bool>() : true;
        if (!config.enabled) {
            return true;
        }
        // [config-multi-enable]
        if (multi["primary_lidar_id"]) config.primary_lidar_id = multi["primary_lidar_id"].as<int>();
        if (multi["frame_period"]) config.frame_period = multi["frame_period"].as<double>();
        if (multi["match_tolerance"]) config.match_tolerance = multi["match_tolerance"].as<double>();
        if (multi["reorder_window"]) config.reorder_window = multi["reorder_window"].as<double>();
        if (multi["min_lidars"]) config.min_lidars = multi["min_lidars"].as<int>();
        if (multi["online_extrinsic_estimation"]) {
            config.online_extrinsic_estimation = multi["online_extrinsic_estimation"].as<bool>();
        }
        const YAML::Node adaptive = multi["adaptive_load"];
        if (adaptive) {
            auto& load = config.adaptive_load;
            load.enabled = adaptive["enabled"] ? adaptive["enabled"].as<bool>() : true;
            if (adaptive["tracking_min_lidars"]) {
                load.tracking_min_lidars = adaptive["tracking_min_lidars"].as<int>();
            }
            if (adaptive["relocalization_min_lidars"]) {
                load.relocalization_min_lidars = adaptive["relocalization_min_lidars"].as<int>();
            }
            if (adaptive["cloud_publish_min_lidars"]) {
                load.cloud_publish_min_lidars = adaptive["cloud_publish_min_lidars"].as<int>();
            }
            if (adaptive["cloud_publish_require_primary"]) load.cloud_publish_require_primary = adaptive["cloud_publish_require_primary"].as<bool>();
            if (adaptive["target_latency_sec"]) load.target_latency_sec = adaptive["target_latency_sec"].as<double>();
            if (adaptive["hard_latency_sec"]) load.hard_latency_sec = adaptive["hard_latency_sec"].as<double>();
            if (adaptive["degrade_processing_ratio"]) load.degrade_processing_ratio = adaptive["degrade_processing_ratio"].as<double>();
            if (adaptive["recover_processing_ratio"]) load.recover_processing_ratio = adaptive["recover_processing_ratio"].as<double>();
            if (adaptive["degrade_consecutive_frames"]) load.degrade_consecutive_frames = adaptive["degrade_consecutive_frames"].as<int>();
            if (adaptive["recover_consecutive_frames"]) load.recover_consecutive_frames = adaptive["recover_consecutive_frames"].as<int>();
            if (adaptive["point_strides"]) load.point_strides = adaptive["point_strides"].as<std::vector<int>>();
            if (adaptive["lio_point_budgets"]) load.lio_point_budgets = adaptive["lio_point_budgets"].as<std::vector<int>>();
            if (adaptive["ndt_degraded_point_budgets"]) {
                load.ndt_degraded_point_budgets = adaptive["ndt_degraded_point_budgets"].as<std::vector<int>>();
            }
            if (adaptive["recovery_lio_point_budget"]) load.recovery_lio_point_budget = adaptive["recovery_lio_point_budget"].as<int>();
            if (adaptive["tracking_lidar_count"]) load.tracking_lidar_count = adaptive["tracking_lidar_count"].as<int>();
            if (adaptive["rotate_secondary_lidars"]) load.rotate_secondary_lidars = adaptive["rotate_secondary_lidars"].as<bool>();
            if (adaptive["predictive"]) load.predictive = adaptive["predictive"].as<bool>();
        }

        const YAML::Node topics = multi["topics"];
        const YAML::Node extrinsics = multi["extrinsics"];
        if (!topics || !extrinsics) {
            SetError(error, "multi_lidar.topics and multi_lidar.extrinsics are required");
            return false;
        }
        std::map<int, MultiLidarSensorConfig> sensors;
        for (const auto& item : topics) {
            const std::string key = item.first.as<std::string>();
            if (key.rfind("lidar", 0) != 0) {
                continue;
            }
            int id = 0;
            if (!ParseId(key, id)) {
                continue;
            }
            MultiLidarSensorConfig sensor;
            sensor.id = id;
            sensor.lidar_topic = item.second.as<std::string>();
            const std::string imu_key = "imu_" + std::to_string(id);
            sensor.imu_topic = topics[imu_key] ? topics[imu_key].as<std::string>() : InferImuTopic(sensor.lidar_topic);
            YAML::Node extrinsic = extrinsics["lidar" + std::to_string(id)];
            if (!extrinsic) extrinsic = extrinsics["lidar_" + std::to_string(id)];
            if (!extrinsic || !ReadTransform(extrinsic["T"], sensor.R_lidar_to_primary,
                                             sensor.t_lidar_to_primary, error)) {
                return false;
            }
            sensors.emplace(id, std::move(sensor));
        }
        for (auto& [id, sensor] : sensors) {
            (void)id;
            config.lidars.push_back(std::move(sensor));
        }
    } catch (const YAML::Exception& e) {
        SetError(error, e.what());
        return false;
    }
    return ValidateConfig(config, error);
}

bool LoadSelfPointFilterConfig(const YAML::Node& root, SelfPointFilterConfig& config,
                               std::string* error) {
    config = SelfPointFilterConfig();
    const YAML::Node filter = root["self_point_filter"];
    if (!filter) return true;

    try {
        config.enabled = filter["enabled"] ? filter["enabled"].as<bool>() : true;
        if (!config.enabled) return true;

        const double padding = filter["padding"] ? filter["padding"].as<double>() : 0.0;
        if (!std::isfinite(padding) || padding < 0.0) {
            SetError(error, "self_point_filter.padding must be finite and non-negative");
            return false;
        }
        if (filter["min_body"] || filter["max_body"]) {
            if (!filter["min_body"] || !filter["max_body"]) {
                SetError(error, "self_point_filter.min_body and max_body must be specified together");
                return false;
            }
            const auto minimum = filter["min_body"].as<std::vector<double>>();
            const auto maximum = filter["max_body"].as<std::vector<double>>();
            if (minimum.size() != 3 || maximum.size() != 3) {
                SetError(error, "self_point_filter.min_body and max_body must contain three values");
                return false;
            }
            config.min_body = Vec3d(minimum[0], minimum[1], minimum[2]);
            config.max_body = Vec3d(maximum[0], maximum[1], maximum[2]);
            if (!config.min_body.allFinite() || !config.max_body.allFinite() ||
                (config.min_body.array() >= config.max_body.array()).any()) {
                SetError(error, "self_point_filter explicit body bounds are invalid");
                return false;
            }
            config.min_body.array() -= padding;
            config.max_body.array() += padding;
            return true;
        }

        const char* required[] = {"front", "back", "left", "right", "bottom", "top"};
        for (const char* key : required) {
            if (!filter[key]) {
                SetError(error, std::string("self_point_filter.") + key + " is required");
                return false;
            }
        }
        const double front = filter["front"].as<double>();
        const double back = filter["back"].as<double>();
        const double left = filter["left"].as<double>();
        const double right = filter["right"].as<double>();
        const double bottom = filter["bottom"].as<double>();
        const double top = filter["top"].as<double>();
        const double values[] = {front, back, left, right, bottom, top, padding};
        if (!std::all_of(std::begin(values), std::end(values),
                         [](double value) { return std::isfinite(value) && value >= 0.0; })) {
            SetError(error, "self_point_filter extents and padding must be finite and non-negative");
            return false;
        }
        config.min_body = Vec3d(-back - padding, -right - padding, -bottom - padding);
        config.max_body = Vec3d(front + padding, left + padding, top + padding);
    } catch (const YAML::Exception& e) {
        SetError(error, e.what());
        return false;
    }
    return true;
}

std::size_t FilterSelfPoints(PointCloudType& cloud, const SelfPointFilterConfig& config,
                             const Mat3d& R_primary_to_body) {
    if (!config.enabled || cloud.empty()) return 0;
    const auto old_size = cloud.size();
    cloud.erase(std::remove_if(cloud.begin(), cloud.end(), [&](const PointType& point) {
                    const Vec3d p_body = R_primary_to_body * point.getVector3fMap().cast<double>();
                    return (p_body.array() >= config.min_body.array()).all() &&
                           (p_body.array() <= config.max_body.array()).all();
                }),
                cloud.end());
    cloud.width = cloud.size();
    cloud.height = 1;
    cloud.is_dense = false;
    return old_size - cloud.size();
}

CloudPtr DownsamplePreservingSource(const CloudPtr& cloud, double leaf_size) {
    CloudPtr filtered(new PointCloudType);
    if (!cloud || cloud->empty() || leaf_size <= 0.0) {
        if (cloud) *filtered = *cloud;
        return filtered;
    }
    using Key = std::tuple<long long, long long, long long>;
    struct Representative {
        PointType point;  // 该体素目前选中的原始点。
        double center_distance = std::numeric_limits<double>::max();  // 到体素中心的平方距离。
    };
    std::map<Key, Representative> representatives;
    for (const auto& point : cloud->points) {
        const Vec3d p = point.getVector3fMap().cast<double>();
        const long long ix = static_cast<long long>(std::floor(p.x() / leaf_size));
        const long long iy = static_cast<long long>(std::floor(p.y() / leaf_size));
        const long long iz = static_cast<long long>(std::floor(p.z() / leaf_size));
        const Vec3d center((ix + 0.5) * leaf_size, (iy + 0.5) * leaf_size, (iz + 0.5) * leaf_size);
        const double distance = (p - center).squaredNorm();
        const Key key{ix, iy, iz};
        auto it = representatives.find(key);
        if (it == representatives.end() || distance < it->second.center_distance) {
            representatives[key] = Representative{point, distance};
        }
    }
    filtered->reserve(representatives.size());
    for (const auto& [key, representative] : representatives) {
        (void)key;
        filtered->push_back(representative.point);
    }
    filtered->header = cloud->header;
    filtered->width = filtered->size();
    filtered->height = 1;
    filtered->is_dense = false;
    return filtered;
}

void AdaptiveLidarLoadController::Reset(const MultiLidarConfig& config) {
    config_ = config;
    localization_good_ = false;
    const auto& load = config_.adaptive_load;
    pending_match_sec_.store(load.enabled && !load.ndt_degraded_point_budgets.empty() ? 0.0 : -1.0,
                             std::memory_order_relaxed);
    degradation_step_ = 0;
    overload_frames_ = 0;
    recovery_frames_ = 0;
    tracking_healthy_ = false;
    predicted_processing_sec_ = 0.0;
    last_secondary_id_ = -1;
}

void AdaptiveLidarLoadController::RecordTrackingMatchTime(double seconds) {
    if (!std::isfinite(seconds) || seconds <= 0.0) return;
    double previous = pending_match_sec_.load(std::memory_order_relaxed);
    while (previous >= 0.0 && seconds > previous) {
        if (pending_match_sec_.compare_exchange_weak(previous, seconds, std::memory_order_relaxed)) return;
    }
}

int AdaptiveLidarLoadController::MaximumDegradationStep() const {
    if (!config_.adaptive_load.enabled) return 0;
    const int point_steps = std::max(0, static_cast<int>(config_.adaptive_load.point_strides.size()) - 1);
    const int lidar_steps = config_.adaptive_load.tracking_lidar_count > 0 ? 0 :
        std::max(0, static_cast<int>(config_.lidars.size()) - config_.adaptive_load.tracking_min_lidars);
    return point_steps + lidar_steps;
}

int AdaptiveLidarLoadController::PointStride() const {
    if (!config_.adaptive_load.enabled || config_.adaptive_load.point_strides.empty()) return 1;
    const int index = std::min(degradation_step_,
                               static_cast<int>(config_.adaptive_load.point_strides.size()) - 1);
    return config_.adaptive_load.point_strides[index];
}

int AdaptiveLidarLoadController::TargetLidarCount() const {
    const int total = static_cast<int>(config_.lidars.size());
    if (!config_.adaptive_load.enabled) return total;
    const int point_steps = std::max(0, static_cast<int>(config_.adaptive_load.point_strides.size()) - 1);
    const int lidar_reduction = std::max(0, degradation_step_ - point_steps);
    const int minimum = localization_good_.load() ? config_.adaptive_load.tracking_min_lidars
                                           : config_.adaptive_load.relocalization_min_lidars;
    return std::max(minimum, total - lidar_reduction);
}

/**
 * @brief 按处理耗时、延迟及前端健康度更新下一帧降载级别。
 *
 * @par 主要流程
 * 1. <b>更新耗时预测及健康状态</b>：降载启用时记录健康度；点数预算模式下不健康立即恢复完整预算。
 * 2. <b>累计过载并决定降级</b>：延迟或处理耗时越界时累计健康帧，达到连续帧阈值才增加级别。
 * 3. <b>累计恢复并决定升级</b>：未过载时按恢复或不健康条件逐级减小降载级别。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 3”对应，可按阶段定位源码。
 *
 * @param processing_sec 本帧处理耗时（s）。
 * @param latency_sec 本帧处理滞后（s）。
 * @param tracking_healthy 前端跟踪是否健康。
 * @note Observe() 更新策略状态，不直接裁剪点云。
 * 过载分支会直接返回，不继续执行阶段 3；选择下一帧观测来源和点数由 Select() 完成。
 */
void AdaptiveLidarLoadController::Observe(double processing_sec, double latency_sec,
                                           bool tracking_healthy) {
    // 阶段 1：更新耗时预测及健康状态。
    if (!config_.adaptive_load.enabled) return;
    const auto& load = config_.adaptive_load;
    tracking_healthy_ = tracking_healthy;
    if (std::isfinite(processing_sec) && processing_sec >= 0.0) {
        predicted_processing_sec_ = std::max(processing_sec, predicted_processing_sec_ * 0.95);
    }
    // LIO 与地图匹配流水并行。预测只使用前端耗时，反馈只影响本次降载与恢复判断。
    if (!load.ndt_degraded_point_budgets.empty()) {
        const double match_sec = pending_match_sec_.exchange(0.0, std::memory_order_relaxed);
        processing_sec = std::max(processing_sec, match_sec);
    }
    if (!tracking_healthy && !load.lio_point_budgets.empty()) {
        degradation_step_ = 0;
        overload_frames_ = recovery_frames_ = 0;
        return;
    }
    // 阶段 2：累计过载并决定降级。
    const bool overloaded = latency_sec >= load.target_latency_sec ||
                            processing_sec >= load.target_latency_sec * load.degrade_processing_ratio;
    const bool recovered = latency_sec <= load.target_latency_sec * load.recover_processing_ratio &&
                           processing_sec <= load.target_latency_sec * load.recover_processing_ratio;
    if (overloaded) {
        recovery_frames_ = 0;
        if (!tracking_healthy) {
            overload_frames_ = 0;
            return;
        }
        if (++overload_frames_ >= load.degrade_consecutive_frames) {
            degradation_step_ = std::min(MaximumDegradationStep(), degradation_step_ + 1);
            overload_frames_ = 0;
        }
        return;
    }
    // 阶段 3：累计恢复并决定升级。
    overload_frames_ = 0;
    const int required_recovery_frames = tracking_healthy ? load.recover_consecutive_frames
                                                          : load.degrade_consecutive_frames;
    if ((!tracking_healthy || recovered) && degradation_step_ > 0) {
        if (++recovery_frames_ >= required_recovery_frames) {
            --degradation_step_;
            recovery_frames_ = 0;
        }
    } else {
        recovery_frames_ = 0;
    }
}

/**
 * @brief 根据帧可用雷达和当前健康度选择 LIO 观测预算。
 *
 * @par 主要流程
 * 1. <b>判断健康度并预测降载</b>：联合地图定位和前端跟踪状态，在预测超时条件下推进降载级别。
 * 2. <b>生成点数或步长预算</b>：预算模式使用空间点数上限；质量下降时恢复不封顶点数。
 * 3. <b>检查必需来源并排序候选雷达</b>：主雷达缺失或数量不足时返回空来源，否则先选主雷达。
 * 4. <b>确定雷达数量并选择辅助来源</b>：计算目标数量，按配置轮换辅助雷达并记录选择进度。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 4”对应，可按阶段定位源码。
 *
 * @param stats 当前帧的来源和点数统计。
 * @param latency_sec 当前处理滞后（s）。
 * @return 选择的来源、采样步长和点数预算。
 * @note 健康状态同时要求 localization_good_ 和 tracking_healthy_；预算模式不健康时恢复全部可用来源，前端匹配采用独立的恢复期点数上限。
 * 返回空 lidar_ids 表示来源门槛未满足；max_points 为 0 表示不限制点数，实际采样由后续点云处理完成。
 */
AdaptiveLidarSelection AdaptiveLidarLoadController::Select(const MultiLidarFrameStats& stats,
                                                         double latency_sec) {
    // 阶段 1：判断健康度并预测降载。
    const auto& load = config_.adaptive_load;
    // [sensor-budget-health]
    const bool budget_mode = load.enabled && !load.lio_point_budgets.empty();
    const bool localization_good = localization_good_.load();
    const bool healthy = localization_good && tracking_healthy_;
    // [sensor-budget-health]
    if (load.enabled && load.predictive && healthy &&
        latency_sec + predicted_processing_sec_ >= load.target_latency_sec) {
        degradation_step_ = std::min(MaximumDegradationStep(), degradation_step_ + 1);
        recovery_frames_ = 0;
    }
    // 阶段 2：生成点数或步长预算。
    AdaptiveLidarSelection selection;
    selection.point_stride = PointStride();
    selection.degradation_step = degradation_step_;
    // 把当前档位随本帧一起交给异步地图匹配，勿读取下帧已变化的控制器状态。
    if (load.enabled && degradation_step_ > 0 && !load.ndt_degraded_point_budgets.empty()) {
        const auto index = std::min(static_cast<std::size_t>(degradation_step_ - 1),
                                    load.ndt_degraded_point_budgets.size() - 1);
        selection.ndt_max_points = load.ndt_degraded_point_budgets[index];
    }
    // [sensor-budget-cap]
    if (budget_mode) {
        // 空间采样代替按采集顺序抽点。质量下降时恢复全部来源，
        // 但可独立限制前端匹配点数，避免未定位期间的积压阻断重定位确认。
        selection.point_stride = 1;
        if (healthy) {
            selection.max_points = load.lio_point_budgets[
                std::min(degradation_step_, static_cast<int>(load.lio_point_budgets.size()) - 1)];
        } else {
            selection.max_points = load.recovery_lio_point_budget;
        }
    }
    // [sensor-budget-cap]
    // 阶段 3：检查必需来源并排序候选雷达。
    const auto primary_it = std::find(stats.present_lidar_ids.begin(), stats.present_lidar_ids.end(),
                                      config_.primary_lidar_id);
    const int minimum = localization_good ? load.tracking_min_lidars : load.relocalization_min_lidars;
    if (primary_it == stats.present_lidar_ids.end() ||
        static_cast<int>(stats.present_lidar_ids.size()) < minimum) {
        return selection;
    }
    selection.lidar_ids.push_back(config_.primary_lidar_id);
    std::vector<int> secondary;
    for (const int id : stats.present_lidar_ids) {
        if (id != config_.primary_lidar_id) secondary.push_back(id);
    }
    std::sort(secondary.begin(), secondary.end(), [&](int lhs, int rhs) {
        if (load.rotate_secondary_lidars) return lhs < rhs;
        const std::size_t lhs_points = stats.points_by_lidar.count(lhs) ? stats.points_by_lidar.at(lhs) : 0;
        const std::size_t rhs_points = stats.points_by_lidar.count(rhs) ? stats.points_by_lidar.at(rhs) : 0;
        return lhs_points != rhs_points ? lhs_points > rhs_points : lhs < rhs;
    });
    // 阶段 4：确定雷达数量并选择辅助来源。
    // [sensor-budget-sources]
    int target_count = TargetLidarCount();
    if (load.enabled && load.tracking_lidar_count > 0 && healthy) {
        target_count = load.tracking_lidar_count;
    }
    if (budget_mode && !healthy) target_count = static_cast<int>(config_.lidars.size());
    const int target = std::min(target_count, static_cast<int>(stats.present_lidar_ids.size()));
    // [sensor-budget-sources]
    if (load.enabled && load.rotate_secondary_lidars && target > 1 &&
        target < static_cast<int>(stats.present_lidar_ids.size())) {
        auto next = std::upper_bound(secondary.begin(), secondary.end(), last_secondary_id_);
        if (next == secondary.end()) next = secondary.begin();
        std::rotate(secondary.begin(), next, secondary.end());
    }
    for (const int id : secondary) {
        if (static_cast<int>(selection.lidar_ids.size()) >= target) break;
        selection.lidar_ids.push_back(id);
    }
    if (selection.lidar_ids.size() > 1 && target < static_cast<int>(stats.present_lidar_ids.size())) {
        last_secondary_id_ = selection.lidar_ids.back();
    }
    return selection;
}

bool AdaptiveLidarLoadController::CanPublishCloud(const MultiLidarFrameStats& stats) const {
    if (!config_.adaptive_load.enabled) return true;
    const auto& load = config_.adaptive_load;
    if (static_cast<int>(stats.present_lidar_ids.size()) < load.cloud_publish_min_lidars) return false;
    return !load.cloud_publish_require_primary ||
           std::find(stats.present_lidar_ids.begin(), stats.present_lidar_ids.end(),
                     config_.primary_lidar_id) != stats.present_lidar_ids.end();
}

bool AdaptiveLidarLoadController::IsHardStale(double latency_sec) const {
    return config_.adaptive_load.enabled && latency_sec >= config_.adaptive_load.hard_latency_sec;
}

CloudPtr SelectLidarPoints(const CloudPtr& cloud, const AdaptiveLidarSelection& selection) {
    CloudPtr selected(new PointCloudType);
    if (!cloud || selection.lidar_ids.empty()) return selected;
    const std::set<int> allowed(selection.lidar_ids.begin(), selection.lidar_ids.end());
    std::map<int, std::size_t> source_counters;
    const int stride = std::max(1, selection.point_stride);
    selected->reserve(cloud->size());
    for (const auto& point : cloud->points) {
        const int id = static_cast<int>(point.lidar_id);
        if (allowed.count(id) == 0) continue;
        const std::size_t index = source_counters[id]++;
        if (index % static_cast<std::size_t>(stride) == 0) selected->push_back(point);
    }
    selected->header = cloud->header;
    selected->width = selected->size();
    selected->height = 1;
    selected->is_dense = false;
    return selected;
}

CloudPtr SampleSpatiallyBalanced(const CloudPtr& cloud, std::size_t max_points,
                                bool preserve_density) {
    // 阶段 1：未超上限时直接返回输入。
    if (!cloud || max_points == 0 || cloud->size() <= max_points) return cloud;
    // 阶段 2：将有限坐标点按来源和空间特征分桶。
    // 每个来源分为 8 个方位扇区、2 个高度符号和 2 个距离区间。
    constexpr std::size_t kBins = 256 * 32;
    constexpr std::uint16_t kInvalid = kBins;
    std::array<std::size_t, kBins> counts{}, quotas{}, seen{};
    std::vector<std::uint16_t> bins(cloud->size(), kInvalid);
    std::vector<std::uint16_t> active;
    active.reserve(128);
    std::size_t valid_points = 0;
    for (std::size_t i = 0; i < cloud->size(); ++i) {
        const auto& p = cloud->points[i];
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) continue;
        const int azimuth = std::min(7, static_cast<int>((std::atan2(p.y, p.x) + M_PI) * (4.0 / M_PI)));
        const int range = p.x * p.x + p.y * p.y + p.z * p.z >= 100.0F ? 1 : 0;
        const auto bin = static_cast<std::uint16_t>(p.lidar_id * 32 + azimuth * 4 + (p.z >= 0) * 2 + range);
        bins[i] = bin;
        ++valid_points;
        if (counts[bin]++ == 0) active.push_back(bin);
    }
    // 阶段 3：按配置分配各桶配额。
    std::sort(active.begin(), active.end());
    const auto target = std::min(max_points, valid_points);
    std::size_t remaining = target;
    if (preserve_density && valid_points > 0) {
        for (const auto bin : active) {
            quotas[bin] = counts[bin] * target / valid_points;
            remaining -= quotas[bin];
        }
        std::stable_sort(active.begin(), active.end(), [&](auto lhs, auto rhs) {
            return counts[lhs] * target % valid_points > counts[rhs] * target % valid_points;
        });
    }
    bool assigned = true;
    while (remaining > 0 && assigned) {
        assigned = false;
        for (const auto bin : active) {
            if (remaining == 0) break;
            if (quotas[bin] < counts[bin]) {
                ++quotas[bin];
                --remaining;
                assigned = true;
            }
        }
    }
    // 按密度舍入时，点数很少的一路可能被分到零点。仅在确实漏掉某路时
    // 从仍有余量的最大桶借一个名额，不放宽总上限，不改变通常的配额。
    if (preserve_density) {
        std::array<std::size_t, 256> per_source{};
        for (const auto bin : active) per_source[bin / 32] += quotas[bin];
        for (const auto bin : active) {
            if (per_source[bin / 32] != 0) continue;
            auto donor = kInvalid;
            for (const auto other : active) {
                if (per_source[other / 32] > 1 && quotas[other] > 0 &&
                    (donor == kInvalid || quotas[other] > quotas[donor])) donor = other;
            }
            if (donor == kInvalid) break;
            --quotas[donor];
            --per_source[donor / 32];
            ++quotas[bin];
            ++per_source[bin / 32];
        }
    }
    // 阶段 4：按输入顺序选取原始点并设置元数据。
    CloudPtr selected(new PointCloudType);
    selected->reserve(target - remaining);
    // [sensor-sampling-real-points]
    for (std::size_t i = 0; i < bins.size(); ++i) {
        const auto bin = bins[i];
        if (bin == kInvalid) continue;
        const auto index = seen[bin]++;
        if ((index + 1) * quotas[bin] / counts[bin] != index * quotas[bin] / counts[bin]) {
            selected->push_back(cloud->points[i]);
        }
    }
    // [sensor-sampling-real-points]
    selected->header = cloud->header;
    selected->sensor_origin_ = cloud->sensor_origin_;
    selected->sensor_orientation_ = cloud->sensor_orientation_;
    selected->width = selected->size();
    selected->height = 1;
    selected->is_dense = true;
    return selected;
}

void MultiLidarFrameAssembler::Reset(MultiLidarConfig config, Mode mode) {
    config_ = std::move(config);
    mode_ = mode;
    expected_lidar_ids_.clear();
    for (const auto& sensor : config_.lidars) expected_lidar_ids_.insert(sensor.id);
    frames_.clear();
    ready_frames_.clear();
    anchor_initialized_ = false;
    anchor_time_ = 0.0;
    max_seen_time_ = -std::numeric_limits<double>::infinity();
    last_emitted_bucket_ = std::numeric_limits<long long>::min();
    late_drop_count_ = 0;
    duplicate_drop_count_ = 0;
    tolerance_drop_count_ = 0;
    invalid_drop_count_ = 0;
    emitted_frame_count_ = 0;
    insufficient_lidar_drop_count_ = 0;
}

// [sensor-frame-bin-and-expiry]
long long MultiLidarFrameAssembler::BucketFor(double timestamp) const {
    return static_cast<long long>(std::llround((timestamp - anchor_time_) / config_.frame_period));
}

double MultiLidarFrameAssembler::BucketTime(long long bucket) const {
    return anchor_time_ + static_cast<double>(bucket) * config_.frame_period;
}

bool MultiLidarFrameAssembler::IsComplete(const PartialFrame& frame) const {
    return frame.clouds.size() == expected_lidar_ids_.size();
}

bool MultiLidarFrameAssembler::IsExpired(long long bucket) const {
    return max_seen_time_ - BucketTime(bucket) >= config_.reorder_window;
}
// [sensor-frame-bin-and-expiry]

/**
 * @brief 将单雷达输入归入时间桶并尝试推进待输出帧。
 *
 * @par 主要流程
 * 1. <b>验证输入并确定时间桶</b>：检查雷达 ID、点云及时间戳，首条有效输入建立分桶时间原点。
 * 2. <b>拒绝晚到重复及超容差输入</b>：拒绝已排出桶、同源重复和桶内时间跨度过大的消息。
 * 3. <b>缓存输入并尝试排出就绪帧</b>：写入点云和时间，更新最新已见时刻后调用 PromoteReady。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 3”对应，可按阶段定位源码。
 *
 * @note timestamp 单位为秒；匹配容差检查同桶最晚与最早输入的时间差，不是到桶中心的距离。
 * 返回 true 只表示输入被接纳，可能仍在等待其他雷达；是否形成输出需调用 PopReady()。
 *
 * @param lidar_id 输入雷达 ID，须在配置中。
 * @param timestamp 扫描开始的传感器时间戳（s）。
 * @param cloud 输入雷达坐标系的点云，须非空指针；点内 time 单位为毫秒，缓存期间调用者不得改写。
 * @return 合格输入已缓存时返回 true，否则计入对应丢弃统计并返回 false。
 */
bool MultiLidarFrameAssembler::AddCloud(int lidar_id, double timestamp, CloudPtr cloud) {
    // 正常帧首个有效点即停止检查。空源不占时间桶，同源有效重传仍可加入。
    if (mode_ != Mode::kClouds || !cloud ||
        std::none_of(cloud->points.begin(), cloud->points.end(), ValidLidarPoint)) {
        ++invalid_drop_count_;
        return false;
    }
    return AddInput(lidar_id, timestamp, std::move(cloud));
}

bool MultiLidarFrameAssembler::AddStamp(int lidar_id, double timestamp) {
    if (mode_ != Mode::kInputStamps) { ++invalid_drop_count_; return false; }
    return AddInput(lidar_id, timestamp, {});
}

bool MultiLidarFrameAssembler::AddInput(int lidar_id, double timestamp, CloudPtr cloud) {
    // 阶段 1：验证输入并确定时间桶。
    if (!std::isfinite(timestamp) || expected_lidar_ids_.count(lidar_id) == 0) {
        ++invalid_drop_count_;
        return false;
    }
    if (!anchor_initialized_) {
        anchor_time_ = timestamp;
        anchor_initialized_ = true;
    }
    const long long bucket = BucketFor(timestamp);
    // 阶段 2：拒绝晚到重复及超容差输入。
    if (bucket <= last_emitted_bucket_) {
        ++late_drop_count_;
        return false;
    }
    auto& frame = frames_[bucket];
    if (frame.clouds.count(lidar_id) != 0) {
        ++duplicate_drop_count_;
        return false;
    }
    // [sensor-frame-tolerance]
    // 主雷达还未到时先按来源暂存。等主雷达到达再判断哪路错时，避免
    // 第一条错时消息导致后到的同步副雷达也被拒。纯时间戳监测保留原规则。
    const bool awaiting_primary = mode_ == Mode::kClouds && !frame.timestamps.count(config_.primary_lidar_id);
    if (awaiting_primary && lidar_id == config_.primary_lidar_id) {
        tolerance_drop_count_ += PruneOutsideSpan(frame.timestamps, frame.clouds, timestamp, config_.match_tolerance);
    }
    if (!awaiting_primary && !frame.timestamps.empty()) {
        double min_timestamp = timestamp;
        double max_timestamp = timestamp;
        for (const auto& [id, existing_timestamp] : frame.timestamps) {
            (void)id;
            min_timestamp = std::min(min_timestamp, existing_timestamp);
            max_timestamp = std::max(max_timestamp, existing_timestamp);
        }
        if (max_timestamp - min_timestamp > config_.match_tolerance) {
            ++tolerance_drop_count_;
            return false;
        }
    }
    // [sensor-frame-tolerance]
    // 阶段 3：缓存输入并尝试排出就绪帧。
    frame.clouds.emplace(lidar_id, std::move(cloud));
    frame.timestamps.emplace(lidar_id, timestamp);
    max_seen_time_ = std::max(max_seen_time_, timestamp);
    PromoteReady(false);
    return true;
}

/**
 * @brief 按时间顺序将可排出的时间桶转为融合帧或丢弃。
 *
 * @par 主要流程
 * 1. <b>检查最早桶是否可排出</b>：完整、过期或 force 满足其一才继续，否则停止并保留后续桶。
 * 2. <b>按最低雷达数融合或丢弃</b>：满足当前组帧最低数量才 Assemble 入就绪队列。
 * 3. <b>标记排出进度并移除时间桶</b>：无论融合还是丢弃都更新最后排出桶，继续检查下一桶。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 3”对应，可按阶段定位源码。
 *
 * @note 三个阶段对最早待处理桶循环执行；不越过尚未就绪的早桶去排出后面的完整桶。
 * force 只跳过完整性和过期等待，仍要求最低雷达数；过期依据已接收的最新传感器时间，不是墙上时钟。
 * 启用自适应负载时组帧门槛使用 tracking_min_lidars；主雷达与定位来源门槛由后续 Select() 再检查。
 *
 * @param force true 强制处理现有桶，供 Flush() 在流结束时调用。
 */
// [sensor-frame-promote]
void MultiLidarFrameAssembler::PromoteReady(bool force) {
    while (!frames_.empty()) {
        // 阶段 1：检查最早桶是否可排出。
        auto it = frames_.begin();
        if (!IsComplete(it->second) && !force && !IsExpired(it->first)) {
            break;
        }
        // 整桶到期仍无主雷达时也不融合超差点云。后续 Select 禁止用纯副雷达校正。
        auto& pending = it->second;
        if (mode_ == Mode::kClouds && !pending.timestamps.empty() &&
            !pending.timestamps.count(config_.primary_lidar_id)) {
            tolerance_drop_count_ += PruneOutsideSpan(pending.timestamps, pending.clouds,
                                                       pending.timestamps.begin()->second, config_.match_tolerance);
        }
        // 阶段 2：按最低雷达数融合或丢弃。
        const int assembly_min_lidars = config_.adaptive_load.enabled
                                            ? config_.adaptive_load.tracking_min_lidars
                                            : config_.min_lidars;
        if (static_cast<int>(it->second.clouds.size()) >= assembly_min_lidars) {
            ready_frames_.push_back(mode_ == Mode::kInputStamps ? DescribeInputFrame(it->second) : Assemble(it->second));
            ++emitted_frame_count_;
        } else {
            ++insufficient_lidar_drop_count_;
        }
        // 阶段 3：标记排出进度并移除时间桶。
        last_emitted_bucket_ = it->first;
        frames_.erase(it);
    }
}
// [sensor-frame-promote]

bool MultiLidarFrameAssembler::PopReady(FusedLidarFrame& frame) {
    if (ready_frames_.empty()) return false;
    frame = std::move(ready_frames_.front());
    ready_frames_.pop_front();
    return true;
}

void MultiLidarFrameAssembler::Flush() { PromoteReady(true); }

bool MultiLidarFrameAssembler::DescribeOldestPending(MultiLidarFrameStats& stats, double& sensor_progress) const {
    if (frames_.empty()) return false;
    stats = DescribeInputFrame(frames_.begin()->second).stats;
    sensor_progress = max_seen_time_ - BucketTime(frames_.begin()->first);
    return true;
}

FusedLidarFrame MultiLidarFrameAssembler::DescribeInputFrame(const PartialFrame& frame) const {
    FusedLidarFrame result;
    auto& stats = result.stats;
    stats.begin_time = std::numeric_limits<double>::infinity();
    for (const auto& [id, stamp] : frame.timestamps) {
        stats.begin_time = std::min(stats.begin_time, stamp);
        stats.present_lidar_ids.push_back(id);
    }
    for (const auto id : expected_lidar_ids_)
        if (frame.timestamps.count(id) == 0) stats.missing_lidar_ids.push_back(id);
    stats.end_time = stats.begin_time;
    stats.partial = !stats.missing_lidar_ids.empty();
    return result;  // No point-cloud allocation, transform, filtering or LIO work.
}

/**
 * @brief 把一个时间桶的点云合并到主雷达坐标系及统一时间轴。
 *
 * @par 主要流程
 * 1. <b>统计来源并确定公共起点</b>：取最早消息时间，记录存在和缺失雷达及总点数。
 * 2. <b>变换坐标并统一点内时间</b>：应用各雷达到主雷达的外参，叠加消息起点差并保留来源 ID。
 * 3. <b>排序并写入输出元数据</b>：按公共相对时间排序，填写点云头、扫描结束时刻及统计。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 3”对应，可按阶段定位源码。
 *
 * @note 外参只做空间变换，此处不执行 IMU 运动去畸变；完整融合点云随后进入 ImuProcess。
 * 输入消息时间为秒，点内 time 为毫秒，输出 header.stamp 为纳秒；输出起点使用实际最早输入而非桶中心。
 *
 * @param frame 已通过输入及最低雷达数检查的时间桶。
 * @return 合并点云与来源、缺失雷达及时间范围统计。
 */
FusedLidarFrame MultiLidarFrameAssembler::Assemble(const PartialFrame& frame) const {
    // 阶段 1：统计来源并确定公共起点。
    const bool profiling_enabled = profiling::ComputeProfilingEnabled();
    profiling::Stopwatch outer_timer(profiling_enabled);
    profiling::Stopwatch metadata_timer(profiling_enabled);
    FusedLidarFrame fused;
    fused.cloud.reset(new PointCloudType);
    auto& stats = fused.stats;
    stats.begin_time = std::numeric_limits<double>::infinity();
    std::size_t total_points = 0;
    for (const auto& [id, cloud] : frame.clouds) {
        stats.begin_time = std::min(stats.begin_time, frame.timestamps.at(id));
        stats.present_lidar_ids.push_back(id);
        stats.points_by_lidar[id] = cloud ? cloud->size() : 0;
        total_points += stats.points_by_lidar[id];
    }
    for (const int id : expected_lidar_ids_) {
        if (frame.clouds.count(id) == 0) {
            stats.missing_lidar_ids.push_back(id);
            stats.points_by_lidar[id] = 0;
        }
    }
    stats.partial = !stats.missing_lidar_ids.empty();
    fused.cloud->reserve(total_points);
    const profiling::TimingSample metadata_timing = metadata_timer.Stop();
    profiling::Stopwatch transform_timer(profiling_enabled);
    // 阶段 2：变换坐标并统一点内时间。
    double max_relative_ms = 0.0;
    for (const auto& [id, cloud] : frame.clouds) {
        if (!cloud) continue;
        const auto* sensor = config_.FindLidar(id);
        // [sensor-fusion-transform-time]
        const double header_offset_ms = (frame.timestamps.at(id) - stats.begin_time) * 1e3;
        for (const auto& point : cloud->points) {
            if (!ValidLidarPoint(point)) {
                --stats.points_by_lidar[id];
                continue;
            }
            PointType transformed = point;
            const Vec3d p_primary = sensor->R_lidar_to_primary * point.getVector3fMap().cast<double>() +
                                    sensor->t_lidar_to_primary;
            transformed.x = p_primary.x();
            transformed.y = p_primary.y();
            transformed.z = p_primary.z();
            transformed.time = std::max(0.0, point.time + header_offset_ms);
            transformed.lidar_id = static_cast<std::uint8_t>(id);
            max_relative_ms = std::max(max_relative_ms, transformed.time);
            fused.cloud->push_back(transformed);
        }
        // [sensor-fusion-transform-time]
    }
    // 阶段 3：排序并写入输出元数据。
    const profiling::TimingSample transform_timing = transform_timer.Stop();
    profiling::Stopwatch sort_timer(profiling_enabled);
    std::sort(fused.cloud->points.begin(), fused.cloud->points.end(),
              [](const PointType& lhs, const PointType& rhs) { return lhs.time < rhs.time; });
    const profiling::TimingSample sort_timing = sort_timer.Stop();
    fused.cloud->width = fused.cloud->size();
    fused.cloud->height = 1;
    fused.cloud->is_dense = false;
    fused.cloud->header.stamp = static_cast<std::uint64_t>(std::llround(stats.begin_time * 1e9));
    stats.merged_points = fused.cloud->size();
    stats.end_time = stats.begin_time + max_relative_ms * 1e-3;
    if (profiling_enabled) {
        const profiling::TimingSample outer_timing = outer_timer.Stop();
        LOG(INFO) << std::fixed << std::setprecision(6) << "COMPUTE_BENCH_FRAME module=multi_lidar_assemble"
                  << " frame_id=" << fused.cloud->header.stamp
                  << " timestamp_s=" << stats.begin_time
                  << " lidar_count=" << stats.present_lidar_ids.size()
                  << " missing_lidars=" << stats.missing_lidar_ids.size()
                  << " input_points=" << total_points
                  << " output_points=" << stats.merged_points
                  << ' ' << profiling::FormatTimingSample("metadata_reserve", metadata_timing)
                  << ' ' << profiling::FormatTimingSample("transform_merge", transform_timing)
                  << ' ' << profiling::FormatTimingSample("time_sort", sort_timing)
                  << ' ' << profiling::FormatTimingSample("outer", outer_timing);
    }
    return fused;
}

}  // namespace lightning
